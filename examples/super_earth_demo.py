"""Super-Earth-like synthetic transit: the low-SNR detection case.

400 ppm depth at P=9.87 d over an 80 d baseline.  Stellar variability
(150 ppm sinusoid) must be detrended first, or BLS locks onto the
variability trough instead of the transit -- try disabling detrending in
analyze_light_curve to see the failure mode.

    python3 examples/super_earth_demo.py
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from exoplanet_transit_lab.report import (  # noqa: E402
    analyze_light_curve, summarise_report)
from exoplanet_transit_lab.scenarios import get_scenario  # noqa: E402
from exoplanet_transit_lab.snr import expected_snr  # noqa: E402


def main() -> int:
    scenario = get_scenario("super_earth")
    curve = scenario.build()
    forecast = expected_snr(
        depth=scenario.params.depth, sigma_point=3.5e-4,
        period_days=scenario.params.period_days,
        duration_days=scenario.params.duration_days,
        baseline_days=80.0, cadence_minutes=20.0)
    report = analyze_light_curve(
        curve,
        min_period_days=scenario.search_min_period,
        max_period_days=scenario.search_max_period,
        min_duty_cycle=scenario.search_min_duty_cycle,
        n_bootstrap=40,
    )
    fit = report["fit"]["params"]
    print(f"forecast SNR (analytic): {forecast:.1f}")
    print(summarise_report(report))
    print(f"fit period      : {fit['period_days']:.6f} d "
          f"(truth {curve.truth.period_days:.6f} d)")
    print(f"fit depth       : {fit['depth']*1e6:.0f} ppm "
          f"(truth {curve.truth.depth*1e6:.0f} ppm)")
    print(f"verdict         : {report['vetting']['verdict']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
