import unittest

import numpy as np

from rfq_pipeline.diagnostics.analysis import LONGITUDINAL, longitudinal


class LongitudinalTest(unittest.TestCase):
    def test_correlated_bunch_across_zero(self):
        rng = np.random.default_rng(1)
        n = 200000
        dphi = rng.normal(0, 10, n)
        dw = 0.6*dphi + rng.normal(0, 8, n)  # keV
        phase = (355 + dphi) % 360  # straddles 0/360
        result = longitudinal(phase, 1 + dw/1000)
        self.assertAlmostEqual(result["phase_center_deg"], 355, delta=.1)
        self.assertAlmostEqual(result["phase_rms_deg"], 10, delta=.1)
        self.assertAlmostEqual(result["energy_rms_keV"], np.hypot(6, 8), delta=.1)
        self.assertAlmostEqual(result["phase_90_deg"], 16.45, delta=.2)
        # The correlation adds nothing to the area: sqrt(10² · 8²).
        self.assertAlmostEqual(result["eps_long_rms_deg_keV"], 80, delta=1)

    def test_too_few_particles(self):
        self.assertEqual(longitudinal([10.], [1.]), dict.fromkeys(LONGITUDINAL))


if __name__ == "__main__":
    unittest.main()
