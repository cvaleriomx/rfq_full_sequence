"""Validate the separation of the RF map and space-charge boundary conditions."""
import importlib.util
import json
from unittest.mock import MagicMock
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import h5py
import numpy as np
import pandas as pd

from rfq_pipeline.geometry.native_vanes import check_clearance, transverse_gap
from rfq_pipeline.native_vanes import native_conductors, union_balanced
from rfq_pipeline.tracking import tracking_plan


class NativeTests(unittest.TestCase):
    def test_balanced(self):
        class Node:
            def __init__(self, depth=0):
                self.depth = depth

            def __add__(self, other):
                return Node(max(self.depth, other.depth) + 1)
        self.assertEqual(union_balanced([Node() for _ in range(10000)]).depth, 14)

    def test_native_midpoint_clearance(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = root / "vanes_manifest.json"
            item = dict(name="x_plus", mesh="x.npz", condid=1, voltage_v=27600.)
            manifest.write_text(json.dumps(dict(tip_radius_m=.003, body_radius_m=.018,
                                                conductors=[item])))
            warp = MagicMock()

            def build(a, b):
                np.savez(root / item["mesh"], vertices_m=[[a, 0., 0.], [b, 0., .001]])
                return list(native_conductors(warp, manifest, grounded=False))

            # Endpoint roundoff in MIRFQ1 leaves the actual cylinder inside the body.
            self.assertEqual(len(build(.01200000000000034, .01199934)), 1)
            self.assertLess(warp.ZCylinder.call_args.kwargs["xcent"] + .003, .018)
            warp.ZCylinder.return_value.__mul__.assert_not_called()
            build(.01201, .012)
            warp.ZCylinder.return_value.__mul__.assert_called_once()
            with self.assertRaisesRegex(ValueError, "body_radius"):
                build(.0151, .012)
            self.assertEqual(len(build(.003, .005)), 1)

    def test_transverse_gap(self):
        for stepped in (False, True):
            self.assertAlmostEqual(transverse_gap([3, 3], [3, 3], 6, stepped=stepped),
                                   np.sqrt(2)*9 - 12)
            profiles = {"x_plus": (0, [3, 3]), "y_plus": (1, [7, 7]),
                        "y_minus": (1, [3, 3])}
            with self.assertRaisesRegex(ValueError, "x_plus and y_minus"):
                check_clearance(profiles, 3*(1+np.sqrt(2)), stepped=stepped)

    def test_clearance_between_nodes_and_at_shared_end_faces(self):
        # Both endpoints clear, but the interpolated midpoint overlaps.
        self.assertLess(transverse_gap([.1, 4.7], [4.7, .1], 6, stepped=False), 0)
        # The two steps clear individually but touch across their shared plane.
        self.assertLess(transverse_gap([1, 1, 11], [11, 1, 1], 4, stepped=True), 0)

    def test_missing_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            field = Path(tmp)/"empty.h5"
            with h5py.File(field, "w"):
                pass
            with self.assertRaisesRegex(ValueError, "geometry_manifest"):
                tracking_plan(field, dict(space_charge=True, space_charge_vanes="native"))

    @unittest.skipUnless(importlib.util.find_spec("warpoptions"), "Accelerator Warp required")
    def test_grounded_native_tracking(self):
        for extended in (False, True):
            with self.subTest(extended=extended):
                self._check_native_tracking(extended)

    def _check_native_tracking(self, extended):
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
            if extended:
                dc.update(extend_to_boundary=True, body_radius_m=.01,
                          boundaries=dict(transverse="neumann"))
                track["boundaries"] = dict(transverse="neumann", longitudinal_min="dirichlet",
                                           longitudinal_max="dirichlet")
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
                self.assertAlmostEqual(phi[-1, 12, 10], .5 if extended else 0.)
                self.assertAlmostEqual(phi[12, -1, 10], -.5 if extended else 0.)
                self.assertEqual(h.attrs["dfill"], 4)
                self.assertEqual(h.attrs["extend_to_boundary"], extended)
                if extended:
                    self.assertEqual(abs(h["fields/ex_vpm_per_v"][:][[0,-1],:,:]).max(), 0.)
                    self.assertEqual(abs(h["fields/ey_vpm_per_v"][:][:,[0,-1],:]).max(), 0.)
                self.assertEqual(np.max(abs(phi[:, :, [0,-1]])), 0.)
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
