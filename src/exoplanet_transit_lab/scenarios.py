"""Named synthetic scenarios with known ground truth.

Each scenario is a complete recipe (injected parameters + observing
setup) so examples, tests, the CLI demo, and the preview figure all run
*identical* data.  Seeds are fixed; changing a seed changes every number
quoted in the README, which is intentional -- the README numbers are
copied from real runs of these exact recipes.

All scenarios are synthetic.  The names describe signal regimes
("hot Jupiter-like depth"), not real planets.
"""

from __future__ import annotations

from dataclasses import dataclass

from .generator import generate_light_curve
from .models import LightCurve, TransitParams


@dataclass(frozen=True)
class Scenario:
    name: str
    description: str
    params: TransitParams
    generate_kwargs: dict
    search_min_period: float
    search_max_period: float
    search_min_duty_cycle: float = 0.02

    def build(self, seed_offset: int = 0) -> LightCurve:
        kwargs = dict(self.generate_kwargs)
        kwargs["seed"] = kwargs.get("seed", 42) + seed_offset
        return generate_light_curve(self.params, label=self.name, **kwargs)


def hot_jupiter() -> Scenario:
    """Deep, short-period transit: the unambiguous detection case."""
    return Scenario(
        name="hot_jupiter",
        description="Synthetic hot-Jupiter-like signal: 1% depth, P=3.524 d, "
                    "27 d baseline at 10 min cadence, 1000 ppm noise, "
                    "quadratic limb darkening, mild stellar variability.",
        params=TransitParams(
            period_days=3.524, t0_days=1.31, duration_days=0.16,
            depth=0.0100, ingress_fraction=0.12, impact_parameter=0.2,
        ),
        generate_kwargs=dict(
            baseline_days=27.0, cadence_minutes=10.0, noise_sigma=1.0e-3,
            variability_amplitude=5.0e-4, variability_period_days=6.3,
            outlier_fraction=0.002, limb_darkening=(0.30, 0.20), seed=42,
        ),
        search_min_period=1.0, search_max_period=13.0,
        search_min_duty_cycle=0.03,
    )


def super_earth() -> Scenario:
    """Shallow, longer-period transit near the detection threshold."""
    return Scenario(
        name="super_earth",
        description="Synthetic super-Earth-like signal: 400 ppm depth "
                    "(Rp/Rs=0.02), P=9.87 d, 80 d baseline at 20 min "
                    "cadence, 350 ppm noise.",
        params=TransitParams(
            period_days=9.87, t0_days=2.40, duration_days=0.13,
            depth=0.0004, ingress_fraction=0.10, impact_parameter=0.3,
        ),
        generate_kwargs=dict(
            baseline_days=80.0, cadence_minutes=20.0, noise_sigma=3.5e-4,
            variability_amplitude=1.5e-4, variability_period_days=11.0,
            outlier_fraction=0.001, limb_darkening=None, seed=7,
        ),
        search_min_period=3.0, search_max_period=20.0,
        search_min_duty_cycle=0.01,
    )


def eclipsing_binary() -> Scenario:
    """False positive: unequal primary/secondary eclipses.

    True period 6.214 d with a 2.5% primary and 1.6% secondary eclipse.
    BLS is expected to lock onto half the true period, and the odd-even
    test is expected to flag it.
    """
    return Scenario(
        name="eclipsing_binary",
        description="Synthetic eclipsing binary false positive: true "
                    "P=6.214 d, primary depth 2.5%, secondary depth 1.6%.",
        params=TransitParams(
            period_days=6.214, t0_days=0.85, duration_days=0.22,
            depth=0.025, ingress_fraction=0.15, secondary_depth=0.016,
            impact_parameter=0.1,
        ),
        generate_kwargs=dict(
            baseline_days=30.0, cadence_minutes=10.0, noise_sigma=1.2e-3,
            variability_amplitude=3.0e-4, variability_period_days=8.0,
            outlier_fraction=0.002, limb_darkening=None, seed=123,
        ),
        search_min_period=1.0, search_max_period=14.0,
        search_min_duty_cycle=0.025,
    )


def noise_only() -> Scenario:
    """No injected transit: the false-alarm control case."""
    return Scenario(
        name="noise_only",
        description="Synthetic noise-only control: no transit injected.",
        params=TransitParams(
            period_days=4.0, t0_days=1.0, duration_days=0.15, depth=0.0,
        ),
        generate_kwargs=dict(
            baseline_days=27.0, cadence_minutes=10.0, noise_sigma=1.0e-3,
            variability_amplitude=4.0e-4, variability_period_days=5.1,
            outlier_fraction=0.002, limb_darkening=None, seed=99,
        ),
        search_min_period=1.0, search_max_period=13.0,
        search_min_duty_cycle=0.02,
    )


SCENARIOS = {
    "hot_jupiter": hot_jupiter,
    "super_earth": super_earth,
    "eclipsing_binary": eclipsing_binary,
    "noise_only": noise_only,
}


def get_scenario(name: str) -> Scenario:
    if name not in SCENARIOS:
        raise ValueError(
            f"unknown scenario {name!r}; choose from {sorted(SCENARIOS)}")
    return SCENARIOS[name]()
