import unittest

import numpy as np

from exoplanet_transit_lab.detrend import detrend_flux, median_trend
from exoplanet_transit_lab.folding import (
    binned_fold, fold_hours, fold_phase, transit_epoch_index)
from exoplanet_transit_lab.scenarios import get_scenario


class TestFolding(unittest.TestCase):
    def test_phase_zero_at_transit(self):
        phase = fold_phase(np.array([1.31, 1.31 + 3.524]), 3.524, 1.31)
        np.testing.assert_allclose(phase, [0.0, 0.0], atol=1e-9)

    def test_phase_range(self):
        time = np.linspace(0, 27, 5000)
        phase = fold_phase(time, 3.524, 1.31)
        self.assertTrue(np.all(phase >= -0.5) and np.all(phase < 0.5))

    def test_fold_hours_centre(self):
        hours = fold_hours(np.array([1.31 + 1 / 24]), 3.524, 1.31)
        self.assertAlmostEqual(hours[0], 1.0, places=9)

    def test_epoch_index_parity_alternates(self):
        centres = 0.85 + np.arange(6) * 3.107
        epochs = transit_epoch_index(centres, 3.107, 0.85)
        self.assertEqual(list(epochs), [0, 1, 2, 3, 4, 5])

    def test_binned_fold_shows_dip_at_centre(self):
        scenario = get_scenario("hot_jupiter")
        curve = scenario.build()
        flux = detrend_flux(curve.time_days, curve.flux)
        centres, means, counts = binned_fold(
            curve.time_days, flux, 3.524, 1.31, half_width_hours=6.0)
        centre_bin = np.nanargmin(np.abs(centres))
        edge_bin = 2
        self.assertLess(means[centre_bin], means[edge_bin] - 0.005)
        self.assertTrue(np.all(counts[counts > 0] > 0))


class TestDetrend(unittest.TestCase):
    def test_median_trend_tracks_sinusoid_not_transit(self):
        scenario = get_scenario("super_earth")
        curve = scenario.build()
        trend = median_trend(curve.time_days, curve.flux, window_days=1.5)
        # Trend follows the 150 ppm variability but never dips by the
        # 400 ppm transit depth.
        self.assertGreater(np.std(trend), 5e-5)
        self.assertGreater(trend.min(), 1.0 - 3.5e-4)

    def test_detrended_flux_baseline_near_one(self):
        scenario = get_scenario("hot_jupiter")
        curve = scenario.build()
        flux = detrend_flux(curve.time_days, curve.flux)
        self.assertAlmostEqual(float(np.median(flux)), 1.0, delta=5e-4)


if __name__ == "__main__":
    unittest.main()
