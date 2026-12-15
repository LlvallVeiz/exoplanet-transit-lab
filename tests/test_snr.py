import math
import unittest

from exoplanet_transit_lab.detrend import detrend_flux
from exoplanet_transit_lab.scenarios import get_scenario
from exoplanet_transit_lab.snr import (
    count_in_transit, expected_snr, measured_snr, transit_snr)


class TestSNRFormula(unittest.TestCase):
    def test_sqrt_n_scaling(self):
        base = transit_snr(0.01, 1e-3, 100)
        quadruple = transit_snr(0.01, 1e-3, 400)
        self.assertAlmostEqual(quadruple / base, 2.0, places=9)

    def test_depth_and_noise_scaling(self):
        base = transit_snr(0.01, 1e-3, 100)
        self.assertAlmostEqual(transit_snr(0.02, 1e-3, 100), 2 * base)
        self.assertAlmostEqual(transit_snr(0.01, 2e-3, 100), base / 2)

    def test_expected_snr_baseline_scaling(self):
        short = expected_snr(4e-4, 3.5e-4, 9.87, 0.13, 40.0, 20.0)
        long = expected_snr(4e-4, 3.5e-4, 9.87, 0.13, 160.0, 20.0)
        self.assertAlmostEqual(long / short, 2.0, delta=0.05)

    def test_super_earth_forecast_is_marginal(self):
        # The scenario is designed near threshold: forecast SNR ~10.
        snr = expected_snr(4e-4, 3.5e-4, 9.87, 0.13, 80.0, 20.0)
        self.assertGreater(snr, 7.0)
        self.assertLess(snr, 15.0)


class TestMeasuredSNR(unittest.TestCase):
    def test_hot_jupiter_measured(self):
        scenario = get_scenario("hot_jupiter")
        curve = scenario.build()
        flux = detrend_flux(curve.time_days, curve.flux)
        info = measured_snr(curve.time_days, flux, 3.524, 1.31, 0.16, 1e-3)
        self.assertAlmostEqual(info["depth"], 0.01, delta=0.0015)
        self.assertGreater(info["snr"], 50.0)
        self.assertGreater(info["n_in_transit_core"], 50)

    def test_count_in_transit(self):
        scenario = get_scenario("hot_jupiter")
        curve = scenario.build()
        n = count_in_transit(curve.time_days, 3.524, 1.31, 0.16)
        # ~8 transits x 0.16 d x 144 points/day, minus edge effects.
        self.assertGreater(n, 120)
        self.assertLess(n, 220)
        self.assertTrue(math.isfinite(n))


if __name__ == "__main__":
    unittest.main()
