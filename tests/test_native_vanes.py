"""Validate the separation of the RF map and space-charge boundary conditions."""
import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import h5py
import numpy as np
import pandas as pd

from rfq_pipeline.native_vanes import union_balanced
from rfq_pipeline.tracking import tracking_plan


class NativeTests(unittest.TestCase):
    def test_balanced(self):
        class Node:
            def __init__(self, depth=0):
                self.depth = depth

            def __add__(self, other):
                return Node(max(self.depth, other.depth) + 1)
        self.assertEqual(union_balanced([Node() for _ in range(10000)]).depth, 14)

    def test_missing_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            field = Path(tmp)/"empty.h5"
            with h5py.File(field, "w"):
                pass
            with self.assertRaisesRegex(ValueError, "geometry_manifest"):
                tracking_plan(field, dict(space_charge=True, space_charge_vanes="native"))

    @unittest.skipUnless(importlib.util.find_spec("warpoptions"), "Accelerator Warp required")
    def test_grounded_native_tracking(self):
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
                         space_charge_vanes="native", mode="continuous", injection_periods=1,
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
            with h5py.File(root/"fieldmap.h5") as h:
                phi = h["fields/phi_per_v"][:]
                self.assertAlmostEqual(phi[18, 12, 10], .5)
                self.assertAlmostEqual(phi[12, 18, 10], -.5)
            run("from rfq_pipeline.tracking import run_warp_tracking\n"
                f"s=run_warp_tracking('fieldmap.h5','final.npz',{track!r})\n"
                "import warp as wp, numpy as np\n"
                "assert s['empty_sc_peak_v']==0 and s['last_sc_residual_v']<=1e-4\n"
                "np.save('self.npy',wp.getphi())")
            self_phi = np.load(root/"self.npy")
            self.assertGreater(self_phi[12, 12, 10], 0.)
            for i in (6, 18):
                self.assertAlmostEqual(self_phi[i, 12, 10], 0.)
                self.assertAlmostEqual(self_phi[12, i, 10], 0.)
