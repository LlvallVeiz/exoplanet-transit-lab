import unittest

import numpy as np

from exoplanet_transit_lab.generator import (
    generate_light_curve, phase_distance, trapezoid_fraction, transit_model)
from exoplanet_transit_lab.models import TransitParams

PARAMS = TransitParams(period_days=3.524, t0_days=1.31, duration_days=0.16,
                       depth=0.01, ingress_fraction=0.12)


class TestTrapezoidShape(unittest.TestCase):
    def test_flat_bottom_and_outside(self):
        dt = np.array([0.0, 0.05, 0.2, -0.2])
        frac = trapezoid_fraction(dt, 0.16, 0.12)
        self.assertEqual(frac[0], 1.0)
        self.assertEqual(frac[1], 1.0)   # inside flat bottom (half=0.0608)
        self.assertEqual(frac[2], 0.0)
        self.assertEqual(frac[3], 0.0)

    def test_ingress_ramp_is_linear(self):
        # total half 0.08, flat half 0.0608, ingress width 0.0192;
        # midpoint of ingress is at 0.0704 and must give fraction 0.5.
        frac = trapezoid_fraction(np.array([0.0704]), 0.16, 0.12)
        self.assertAlmostEqual(frac[0], 0.5, places=6)

    def test_box_when_no_ingress(self):
        frac = trapezoid_fraction(np.array([0.079, 0.081]), 0.16, 0.0)
        self.assertEqual(list(frac), [1.0, 0.0])

    def test_model_depth_at_centre(self):
        flux = transit_model(np.array([1.31, 1.31 + 1.0]), PARAMS)
        self.assertAlmostEqual(flux[0], 0.99, places=9)
        self.assertAlmostEqual(flux[1], 1.0, places=9)

    def test_phase_distance_wraps(self):
        dt = phase_distance(np.array([1.31 + 3.524 * 5]), 3.524, 1.31)
        self.assertAlmostEqual(dt[0], 0.0, places=9)

    def test_secondary_eclipse_dip(self):
        params = TransitParams(period_days=4.0, t0_days=1.0,
                               duration_days=0.2, depth=0.02,
                               secondary_depth=0.005)
        flux = transit_model(np.array([3.0]), params)  # t0 + P/2
        self.assertAlmostEqual(flux[0], 0.995, places=9)

    def test_limb_darkening_rounds_bottom_but_keeps_area(self):
        time = np.linspace(1.31 - 0.08, 1.31 + 0.08, 401)
        plain = transit_model(time, PARAMS)
        darkened = transit_model(time, PARAMS, limb_darkening=(0.3, 0.2))
        centre = len(time) // 2
        # Centre deeper than near the edge of the flat bottom: rounded.
        self.assertLess(darkened[centre], darkened[centre + 120])
        # Transit area (depth x duration) is preserved by construction:
        # limb darkening reshapes the dip without rescaling its area.
        self.assertAlmostEqual(np.sum(1 - darkened), np.sum(1 - plain),
                               delta=0.02 * np.sum(1 - plain))
        self.assertAlmostEqual(plain[centre], 0.99, places=9)


class TestGeneration(unittest.TestCase):
    def test_reproducible_with_seed(self):
        a = generate_light_curve(PARAMS, seed=42)
        b = generate_light_curve(PARAMS, seed=42)
        np.testing.assert_array_equal(a.flux, b.flux)
        c = generate_light_curve(PARAMS, seed=43)
        self.assertFalse(np.array_equal(a.flux, c.flux))

    def test_truth_and_metadata_attached(self):
        curve = generate_light_curve(PARAMS, seed=1)
        self.assertEqual(curve.truth, PARAMS)
        self.assertTrue(curve.meta["synthetic"])
        self.assertAlmostEqual(curve.cadence_minutes, 10.0, places=6)

    def test_noise_level_matches_sigma(self):
        flat = TransitParams(period_days=4.0, t0_days=1.0,
                             duration_days=0.15, depth=0.0)
        curve = generate_light_curve(flat, noise_sigma=2e-3, seed=3)
        self.assertAlmostEqual(np.std(curve.flux), 2e-3, delta=2e-4)

    def test_outliers_widen_distribution(self):
        flat = TransitParams(period_days=4.0, t0_days=1.0,
                             duration_days=0.15, depth=0.0)
        clean = generate_light_curve(flat, noise_sigma=1e-3, seed=3)
        dirty = generate_light_curve(flat, noise_sigma=1e-3,
                                     outlier_fraction=0.05, seed=3)
        self.assertGreater(np.std(dirty.flux), 1.5 * np.std(clean.flux))

    def test_invalid_params_rejected(self):
        with self.assertRaises(ValueError):
            TransitParams(period_days=-1, t0_days=0, duration_days=0.1,
                          depth=0.01)
        with self.assertRaises(ValueError):
            generate_light_curve(PARAMS, noise_sigma=0.0)

    def test_rp_rs_from_depth(self):
        self.assertAlmostEqual(PARAMS.rp_rs, 0.1, places=12)


if __name__ == "__main__":
    unittest.main()
