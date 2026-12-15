import unittest

import numpy as np

from exoplanet_transit_lab.bls import box_least_squares, make_period_grid
from exoplanet_transit_lab.detrend import detrend_flux
from exoplanet_transit_lab.fit import fit_trapezoid, initial_from_bls, nelder_mead
from exoplanet_transit_lab.scenarios import get_scenario
from exoplanet_transit_lab.uncertainty import (
    bootstrap_uncertainties, covariance_uncertainties)


class TestNelderMead(unittest.TestCase):
    def test_quadratic_minimum(self):
        func = lambda v: float((v[0] - 1.5) ** 2 + 3.0 * (v[1] + 0.5) ** 2)
        best, value, _ = nelder_mead(func, np.array([0.0, 0.0]),
                                     np.array([0.5, 0.5]))
        np.testing.assert_allclose(best, [1.5, -0.5], atol=1e-4)
        self.assertLess(value, 1e-7)


class TestTrapezoidFit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.scenario = get_scenario("hot_jupiter")
        cls.curve = cls.scenario.build()
        cls.flux = detrend_flux(cls.curve.time_days, cls.curve.flux)
        periods = make_period_grid(
            cls.scenario.search_min_period, cls.scenario.search_max_period,
            cls.curve.baseline_days,
            min_duty_cycle=cls.scenario.search_min_duty_cycle)
        bls = box_least_squares(cls.curve.time_days, cls.flux,
                                cls.curve.flux_err, periods=periods)
        cls.fit = fit_trapezoid(cls.curve.time_days, cls.flux,
                                cls.curve.flux_err, initial_from_bls(bls))

    def test_period_recovered_precisely(self):
        truth = self.scenario.params
        self.assertLess(
            abs(self.fit.params.period_days - truth.period_days), 0.002)

    def test_depth_and_rp_rs_recovered(self):
        self.assertAlmostEqual(self.fit.params.depth, 0.01, delta=0.001)
        self.assertAlmostEqual(self.fit.params.rp_rs, 0.1, delta=0.005)

    def test_duration_recovered(self):
        self.assertAlmostEqual(self.fit.params.duration_days, 0.16,
                               delta=0.016)

    def test_reduced_chi2_near_one(self):
        self.assertGreater(self.fit.reduced_chi2, 0.8)
        self.assertLess(self.fit.reduced_chi2, 1.4)

    def test_bootstrap_uncertainties_sane(self):
        unc = bootstrap_uncertainties(
            self.curve.time_days, self.flux, self.curve.flux_err, self.fit,
            n_bootstrap=12, seed=5)
        self.assertEqual(unc["method"], "residual_bootstrap")
        self.assertGreater(unc["depth"]["sigma"], 0)
        self.assertLess(unc["depth"]["sigma"], 0.05 * self.fit.params.depth)
        self.assertGreater(unc["period_days"]["sigma"], 0)
        self.assertLess(unc["period_days"]["sigma"], 0.01)

    def test_covariance_uncertainties_positive(self):
        unc = covariance_uncertainties(
            self.curve.time_days, self.flux, self.curve.flux_err, self.fit)
        for key in ("period_days", "duration_days", "depth"):
            self.assertGreater(unc[key]["sigma"], 0)


if __name__ == "__main__":
    unittest.main()
