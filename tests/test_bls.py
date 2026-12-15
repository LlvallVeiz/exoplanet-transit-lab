import unittest

import numpy as np

from exoplanet_transit_lab.bls import box_least_squares, make_period_grid
from exoplanet_transit_lab.detrend import detrend_flux
from exoplanet_transit_lab.scenarios import get_scenario


def run_bls(name):
    scenario = get_scenario(name)
    curve = scenario.build()
    flux = detrend_flux(curve.time_days, curve.flux)
    periods = make_period_grid(
        scenario.search_min_period, scenario.search_max_period,
        curve.baseline_days, min_duty_cycle=scenario.search_min_duty_cycle)
    return scenario, box_least_squares(
        curve.time_days, flux, curve.flux_err, periods=periods)


class TestPeriodGrid(unittest.TestCase):
    def test_grid_ascending_and_bounded(self):
        grid = make_period_grid(1.0, 13.0, 27.0, min_duty_cycle=0.03)
        self.assertTrue(np.all(np.diff(grid) > 0))
        self.assertGreaterEqual(grid.min(), 1.0)
        self.assertLessEqual(grid.max(), 13.0)

    def test_narrower_duty_cycle_needs_finer_grid(self):
        coarse = make_period_grid(1.0, 13.0, 27.0, min_duty_cycle=0.05)
        fine = make_period_grid(1.0, 13.0, 27.0, min_duty_cycle=0.01)
        self.assertGreater(len(fine), len(coarse))


class TestBLSDetection(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.hj_scenario, cls.hj = run_bls("hot_jupiter")
        cls.se_scenario, cls.se = run_bls("super_earth")
        cls.eb_scenario, cls.eb = run_bls("eclipsing_binary")
        cls.noise_scenario, cls.noise = run_bls("noise_only")

    def test_hot_jupiter_period_recovered(self):
        truth = self.hj_scenario.params.period_days
        self.assertLess(abs(self.hj.period_days - truth) / truth, 0.005)
        self.assertGreater(self.hj.sde, 7.0)
        self.assertGreater(self.hj.snr, 50.0)

    def test_hot_jupiter_depth_recovered(self):
        self.assertAlmostEqual(self.hj.depth, 0.01, delta=0.0015)

    def test_super_earth_detected_despite_low_snr(self):
        truth = self.se_scenario.params.period_days
        self.assertLess(abs(self.se.period_days - truth) / truth, 0.01)
        self.assertGreater(self.se.snr, 7.0)
        self.assertLess(self.se.snr, 30.0)  # genuinely the hard case

    def test_eclipsing_binary_found_at_half_period(self):
        truth = self.eb_scenario.params.period_days
        self.assertLess(abs(self.eb.period_days - truth / 2) / truth, 0.005)

    def test_noise_only_stays_below_threshold(self):
        self.assertLess(self.noise.snr, 7.0)

    def test_periodogram_shape(self):
        self.assertEqual(len(self.hj.periods), len(self.hj.powers))
        self.assertAlmostEqual(self.hj.power, float(np.max(self.hj.powers)),
                               places=6)


if __name__ == "__main__":
    unittest.main()
