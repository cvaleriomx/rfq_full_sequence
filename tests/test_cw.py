import csv
import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

from rfq_pipeline.continuous import E_CHARGE, crossings, cw_plan
from rfq_pipeline.config import load_config
from rfq_pipeline.tracking import tracking_plan


class ContinuousTests(unittest.TestCase):
    def test_current_and_rf_duration(self):
        cfg = load_config("configs/mirfq1_cw.toml").section("tracking")
        plan = cw_plan(cfg, [-.01, 2.41], 2.4e6, 1e-11)
        self.assertGreater(plan["steps_per_period"], 150)
        self.assertAlmostEqual(plan["steps"]*plan["dt_s"]*162e6, 370)
        self.assertAlmostEqual(plan["macro_weight"]*E_CHARGE*4/plan["dt_s"], .01)
        for bad in ({"planes_m": [0.]}, {"particles_per_step": 0},
                    {"beam_current_a": 0, "space_charge": True}):
            with self.assertRaises(ValueError):
                cw_plan(cfg | bad, [-.01, 2.41], 2.4e6, 1e-11)

    def test_pid_reordering_losses_and_direction(self):
        before = np.zeros((3, 6))
        before[:, 2] = [-1., 1., -1.]
        after = before[:2].copy()
        events = list(crossings((np.array([7, 8, 9]), before),
                                (np.array([8, 7]), after), [0.], 1., .5))
        self.assertEqual([(e[0], e[-2], e[-1]) for e in events],
                         [(1.25, 7, 1), (1.25, 8, -1)])

    def test_one_shot_default(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"test.h5"
            drift_map(path)
            plan = tracking_plan(path, load_config("configs/isac2_quick.toml").section("tracking"))
            self.assertEqual((plan["mode"], plan["particles"]), ("single", 1000))

    @unittest.skipUnless(importlib.util.find_spec("warpoptions"), "Accelerator Warp required")
    def test_warp_drift(self):
        # Warp has global Fortran state. Each case needs an independent interpreter.
        for sc in (False, True):
            with self.subTest(space_charge=sc), tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp)
                drift_map(path/"test.h5")
                case = dict(mode="continuous", particles_per_step=3, steps_per_period=32,
                            injection_periods=2, coast_periods=1, kinetic_energy_ev=30000.,
                            rf_frequency_hz=162e6, injection_z_m=-.003, planes_m=[-.001, .002],
                            beam_current_a=.00001, intervane_voltage_v=0., beam_radius_m=.0002,
                            transverse_velocity_sigma_mps=0., solver_nx=8, solver_ny=8,
                            solver_nz=16, space_charge=sc)
                subprocess.run([sys.executable, "-c",
                    "from rfq_pipeline.tracking import run_warp_tracking\n"
                    f"run_warp_tracking('test.h5', 'final.npz', {case!r})"],
                    cwd=tmp, check=True, stdout=subprocess.DEVNULL, timeout=60)
                with (path/"crossings.csv").open() as stream:
                    events = list(csv.DictReader(stream))
                self.assertEqual(len(events), 384)
                self.assertTrue((path/"crossings.png").is_file())
                for z in case["planes_m"]:
                    ids = {int(e["pid"]) for e in events if float(e["z"]) == z and e["dir"] == "1"}
                    self.assertEqual(len(ids), 192)
                self.assertEqual(any(abs(float(e["vx"])) > 1e-8 for e in events), sc)


def drift_map(path):
    with h5py.File(path, "w") as h:
        for name in "xyz":
            h["axes/"+name+"_m"] = np.linspace(-.005, .005, 17)
            h["fields/e"+name+"_vpm_per_v"] = np.zeros((17,)*3)
