import unittest
from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pandas as pd

from rfq_pipeline.case import load_case, parameters
from rfq_pipeline.diagnostics.acceptance import classify, acceptance_table
from rfq_pipeline.tracking import LIGHT_SPEED_MPS, PROTON_REST_ENERGY_EV, proton_speed
from rfq_pipeline.tracking.continuous import inject
from rfq_pipeline.tracking.matching import minimax, periodic_targets
from rfq_transop_design.check_f65 import reference


class AcceptanceTests(unittest.TestCase):
    def test_first_forward_and_survival(self):
        rows = [(i, 1, 1, 0, .03) for i in range(5)]
        rows += [(0, 2, -1, 1, .2), (0, 2, 1, 3, .1), (0, 2, 1, 2, 1),
                 (1, 2, 1, 2, .8), (2, 2, 1, 2, 1.1)]
        events = pd.DataFrame(rows, columns="pid z dir t_cross energy".split())
        first = classify(events, [1, 2], 1, .05, [0, 3])
        source = first[first.z == 1].sort_values("pid")
        self.assertEqual(list(source.group), ["captured", "low", "high", "remaining", "missing"])
        bins = [("pid", np.array([-2, -1, 4]))]
        table = acceptance_table(source, bins)
        self.assertTrue(np.isnan(table.capture_pct[0]))
        self.assertEqual(table.capture_pct[1], 20)
        self.assertEqual(table.transmission_pct[1], 60)
        self.assertTrue(acceptance_table(source.iloc[:0], bins).capture_pct.isna().all())

    def test_periodic_focus(self):
        maps = np.array([[[np.cos(t), 3*np.sin(t)], [-np.sin(t)/3, np.cos(t)]]
                         for t in np.arange(7)*.4])
        targets, stable = periodic_targets(maps)
        self.assertTrue(stable.all())
        fit = minimax(targets, 30)
        self.assertAlmostEqual(fit["beta_m"], .03)
        self.assertAlmostEqual(fit["worst_bmag"], 1)
        with self.assertRaises(ValueError):
            periodic_targets(np.stack([np.eye(2)]*4))

    def test_matched_source(self):
        twiss = dict(alpha=.8, beta_m=.03, emittance_m_rad=1e-6)
        cfg = dict(beam_radius_m=.001, transverse_velocity_sigma_mps=1000,
                   kinetic_energy_ev=30000, energy_sigma_ev=300,
                   matched_twiss=dict(x=twiss, y=twiss))
        plan = dict(particles_per_step=100000, injection_z_m=0,
                    speed_m_per_s=proton_speed(30000), dt_s=1e-11)
        beam = Mock()
        inject(beam, cfg, plan, np.random.default_rng(42))
        p = beam.addparticles.call_args.kwargs
        v2 = sum(p[k]**2 for k in ("vx", "vy", "vz"))
        energies = PROTON_REST_ENERGY_EV*((1-v2/LIGHT_SPEED_MPS**2)**-.5-1)
        self.assertLess(max(abs(energies-30000)), 1200)
        self.assertAlmostEqual(energies.std(), 300, delta=4)
        for axis in "xy":
            matrix = np.cov(p[axis], p["v"+axis]/p["vz"])/1e-6
            self.assertAlmostEqual(matrix[0, 0], .03, delta=.001)
            self.assertAlmostEqual(matrix[0, 1], -.8, delta=.02)
            self.assertAlmostEqual(np.linalg.det(matrix), 1, delta=.03)

    def test_design_inputs(self):
        root = Path(__file__).resolve().parents[1]
        case = load_case(root/"configs/mirfq1.yaml")
        design = parameters(case, root)[0]
        case["beam"]["energy_sigma_ev"] = 100
        case["matching"]["enabled"] = True
        self.assertEqual(parameters(case, root)[0], design)
        case["transoptr"]["f65_gradient"] = True
        override = parameters(case, root)[0]["transoptr"]["rfq_source_override"]
        self.assertTrue(Path(override).exists())

    def test_drift(self):
        table = np.zeros((4, 4))
        table[:, 0] = np.arange(4)
        energy, m55 = reference(table, .03, 938., .05, 162e6, 0)
        self.assertAlmostEqual(energy, .03)
        self.assertAlmostEqual(m55, 1)
