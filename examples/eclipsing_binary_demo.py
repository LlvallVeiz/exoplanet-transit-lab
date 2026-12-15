"""Eclipsing-binary false positive: BLS finds half the period, vetting flags it.

True period 6.214 d, primary eclipse 2.5%, secondary 1.6%.  BLS reports
P/2 = 3.107 d because folding primary+secondary together beats folding
the primary alone; the odd-even depth test then exposes the alternating
depths at high significance.

    python3 examples/eclipsing_binary_demo.py
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from exoplanet_transit_lab.report import (  # noqa: E402
    analyze_light_curve, summarise_report)
from exoplanet_transit_lab.scenarios import get_scenario  # noqa: E402


def main() -> int:
    scenario = get_scenario("eclipsing_binary")
    curve = scenario.build()
    report = analyze_light_curve(
        curve,
        min_period_days=scenario.search_min_period,
        max_period_days=scenario.search_max_period,
        min_duty_cycle=scenario.search_min_duty_cycle,
        n_bootstrap=20,
    )
    odd_even = report["vetting"]["odd_even"]
    print(summarise_report(report))
    print(f"true period     : {curve.truth.period_days:.4f} d "
          f"(BLS found {report['bls']['period_days']:.5f} d = P/2)")
    print(f"odd depth       : {odd_even['depth_odd']*1e6:.0f} ppm")
    print(f"even depth      : {odd_even['depth_even']*1e6:.0f} ppm")
    print(f"odd-even diff   : {odd_even['difference_significance_sigma']:.1f} sigma "
          f"({odd_even['relative_difference']:.0%} relative)")
    print(f"verdict         : {report['vetting']['verdict']}")
    for reason in report["vetting"]["reasons"]:
        print(f"flag            : {reason}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
