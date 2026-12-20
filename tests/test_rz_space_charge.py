"""Axisymmetric self-field option: configuration, mean vane profile and a short run."""
import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import h5py
import numpy as np
import pandas as pd

from rfq_pipeline.case import load_case, parameters
from rfq_pipeline.tracking import tracking_plan

ROOT = Path(__file__).resolve().parents[1]


class RZConfigTests(unittest.TestCase):
    def setUp(self):
        self.case = load_case(ROOT/"configs/mirfq1.yaml")
        self.case["space_charge"]["enabled"] = True

    def test_default_keeps_tracking_inputs(self):
        tracking = parameters(self.case, ROOT)[3]
        self.assertNotIn("space_charge_solver", tracking)
        self.case["space_charge"]["solver"] = "3d"
        self.assertEqual(tracking, parameters(self.case, ROOT)[3])

    def test_rz_choices(self):
        sc = self.case["space_charge"]
        sc["solver"] = "rz"
        for vanes in ("none", "mean_profile"):
            sc["vanes"] = vanes
            tracking = parameters(self.case, ROOT)[3]
            self.assertEqual((tracking["space_charge_solver"], tracking["space_charge_vanes"]),
                             ("rz", vanes))
        sc["vanes"] = "native"
        with self.assertRaisesRegex(ValueError, "mean_profile"):
            parameters(self.case, ROOT)
        sc["solver"], sc["vanes"] = "3d", "mean_profile"
        with self.assertRaisesRegex(ValueError, "native"):
            parameters(self.case, ROOT)
        sc["solver"] = "xy"
        with self.assertRaisesRegex(ValueError, "3d or rz"):
            parameters(self.case, ROOT)

    def test_plan_checks(self):
        with tempfile.TemporaryDirectory() as tmp:
            field = Path(tmp)/"empty.h5"
            with h5py.File(field, "w"):
                pass
            with self.assertRaisesRegex(ValueError, "rz solver"):
                tracking_plan(field, dict(space_charge=True, space_charge_solver="rz",
                                          space_charge_vanes="native"))
            with self.assertRaisesRegex(ValueError, "geometry_manifest"):
                tracking_plan(field, dict(space_charge=True, space_charge_solver="rz",
                                          space_charge_vanes="mean_profile"))


@unittest.skipUnless(importlib.util.find_spec("warpoptions"), "Accelerator Warp required")
class RZTrackingTests(unittest.TestCase):
    def test_mean_profile_tracking(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pd.DataFrame(dict(z_cm=[0., .5, 1.], x_plus_cm=[.3, .35, .3],
                              x_minus_cm=[-.3, -.35, -.3], y_plus_cm=[.35, .3, .35],
                              y_minus_cm=[-.35, -.3, -.35], metal_profile=True,
                              A10=[.1, .1, .1], spatial_phase_rad=[0., 3.14, 6.28])
                         ).to_csv(root/"profile.csv", index=False)
            dc = dict(profiles="profile.csv", tip_radius_m=.0015, body_radius_m=.008,
                      domain_radius_m=.01, nx=24, ny=24, nz=32, intervane_voltage_v=200.,
                      geometry_method="native", z_min_m=-.002, z_max_m=.012)
            track = dict(geometry_manifest="vanes_manifest.json", space_charge=True,
                         space_charge_solver="rz", space_charge_vanes="mean_profile",
                         mode="continuous", injection_periods=1,
                         steps_per_period=20, particles_per_step=8, rf_frequency_hz=162e6,
                         planes_m=[.002, .008], injection_z_m=0., beam_radius_m=.0002,
                         beam_current_a=.001, transverse_velocity_sigma_mps=0.,
                         kinetic_energy_ev=30000., intervane_voltage_v=200.,
                         solver_nx=24, solver_ny=24, solver_nz=32)

            def run(code):
                subprocess.run([sys.executable, "-c", code], cwd=root, check=True,
                               timeout=90, stdout=subprocess.DEVNULL)
            run("from pathlib import Path\n"
                "from rfq_pipeline.config import PipelineConfig\n"
                "from rfq_pipeline.warp_vanes import prepare_warp\n"
                f"prepare_warp(PipelineConfig(Path('.'),Path.cwd(),dict(project=dict(output_dir='.'),warp_vanes={dc!r})))")
            from rfq_pipeline.space_charge import mean_vane_profile
            z, radius = mean_vane_profile(root/"vanes_manifest.json")
            # x and y tips alternate between 3.0 and 3.5 mm: the mean stays at 3.25 mm.
            np.testing.assert_allclose(radius, 3.25e-3, rtol=1e-9)
            run("from rfq_pipeline.tracking import run_warp_tracking\n"
                f"s=run_warp_tracking('fieldmap.h5','final.npz',{track!r})\n"
                "import numpy as np, warp as wp\n"
                "phi=wp.getregisteredsolver().getphi()\n"
                "assert s['space_charge_solver']=='rz' and s['vane_scraper_installed']\n"
                "assert s['empty_sc_peak_v']==0 and s['last_sc_residual_v']<=1e-4\n"
                "np.save('self.npy',phi)")
            phi = np.load(root/"self.npy")
            self.assertEqual(phi.ndim, 2)                 # (r, z)
            self.assertGreater(phi[0].max(), 0.)          # positive beam on the axis
            # Grounded mean surface at 3.25 mm: zero potential at and beyond it.
            dr = .01/(phi.shape[0]-1)
            outside = int(np.ceil(3.25e-3/dr)) + 1
            self.assertLess(abs(phi[outside:, 5:-5]).max(), 1e-9)


if __name__ == "__main__":
    unittest.main()
