import unittest
from dataclasses import replace

from exoplanet_transit_lab.detrend import detrend_flux
from exoplanet_transit_lab.generator import generate_light_curve
from exoplanet_transit_lab.models import TransitParams
from exoplanet_transit_lab.scenarios import get_scenario
from exoplanet_transit_lab.vetting import (
    odd_even_test, secondary_eclipse_test, vet_candidate)


class TestOddEven(unittest.TestCase):
    def test_eclipsing_binary_flagged_at_half_period(self):
        scenario = get_scenario("eclipsing_binary")
        curve = scenario.build()
        flux = detrend_flux(curve.time_days, curve.flux)
        # What BLS reports: half the true period, mean eclipse depth.
        detected = TransitParams(
            period_days=scenario.params.period_days / 2,
            t0_days=scenario.params.t0_days,
            duration_days=scenario.params.duration_days,
            depth=0.0205, ingress_fraction=0.15)
        result = odd_even_test(curve.time_days, flux, 1.2e-3, detected)
        self.assertTrue(result["flagged"])
        self.assertGreater(result["difference_significance_sigma"], 10.0)
        self.assertGreater(result["relative_difference"], 0.2)

    def test_planet_not_flagged(self):
        scenario = get_scenario("hot_jupiter")
        curve = scenario.build()
        flux = detrend_flux(curve.time_days, curve.flux)
        result = odd_even_test(curve.time_days, flux, 1.0e-3,
                               scenario.params)
        self.assertFalse(result["flagged"])
        self.assertLess(result["difference_significance_sigma"], 3.0)


class TestSecondaryEclipse(unittest.TestCase):
    def test_injected_secondary_flagged(self):
        params = TransitParams(period_days=4.2, t0_days=1.0,
                               duration_days=0.18, depth=0.02,
                               secondary_depth=0.008)
        curve = generate_light_curve(params, baseline_days=30.0,
                                     noise_sigma=1e-3, seed=11)
        result = secondary_eclipse_test(
            curve.time_days, curve.flux, 1e-3, params)
        self.assertTrue(result["flagged"])
        self.assertAlmostEqual(result["secondary_depth"], 0.008, delta=0.001)

    def test_planet_secondary_absent(self):
        scenario = get_scenario("hot_jupiter")
        curve = scenario.build()
        flux = detrend_flux(curve.time_days, curve.flux)
        result = secondary_eclipse_test(
            curve.time_days, flux, 1.0e-3, scenario.params)
        self.assertFalse(result["flagged"])


class TestVerdict(unittest.TestCase):
    def test_v_shaped_flagged(self):
        scenario = get_scenario("hot_jupiter")
        curve = scenario.build()
        flux = detrend_flux(curve.time_days, curve.flux)
        grazing = replace(scenario.params, ingress_fraction=0.45)
        verdict = vet_candidate(curve.time_days, flux, 1e-3, grazing,
                                snr=50.0)
        self.assertTrue(verdict["v_shaped"])
        self.assertEqual(verdict["verdict"], "false_positive_suspect")

    def test_low_snr_inconclusive(self):
        scenario = get_scenario("hot_jupiter")
        curve = scenario.build()
        flux = detrend_flux(curve.time_days, curve.flux)
        verdict = vet_candidate(curve.time_days, flux, 1e-3,
                                scenario.params, snr=5.0)
        self.assertEqual(verdict["verdict"], "inconclusive_low_snr")

    def test_clean_planet_candidate(self):
        scenario = get_scenario("hot_jupiter")
        curve = scenario.build()
        flux = detrend_flux(curve.time_days, curve.flux)
        verdict = vet_candidate(curve.time_days, flux, 1e-3,
                                scenario.params, snr=50.0)
        self.assertEqual(verdict["verdict"], "planet_candidate_synthetic")


if __name__ == "__main__":
    unittest.main()
