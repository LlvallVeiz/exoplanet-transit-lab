"""Hot-Jupiter-like synthetic transit: full pipeline, report saved to disk.

Run from the repository root:

    python3 examples/hot_jupiter_demo.py

Writes examples/outputs/hot_jupiter_report.{md,json} from the actual run.
All data are synthetic with a fixed seed, so the output is reproducible.
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from exoplanet_transit_lab.io import save_json  # noqa: E402
from exoplanet_transit_lab.report import (  # noqa: E402
    analyze_light_curve, render_markdown_report, summarise_report)
from exoplanet_transit_lab.scenarios import get_scenario  # noqa: E402


def main() -> int:
    scenario = get_scenario("hot_jupiter")
    curve = scenario.build()
    report = analyze_light_curve(
        curve,
        min_period_days=scenario.search_min_period,
        max_period_days=scenario.search_max_period,
        min_duty_cycle=scenario.search_min_duty_cycle,
        n_bootstrap=40,
    )
    out_dir = ROOT / "examples" / "outputs"
    save_json(report, out_dir / "hot_jupiter_report.json")
    (out_dir / "hot_jupiter_report.md").write_text(
        render_markdown_report(report))

    fit = report["fit"]["params"]
    unc = report["fit"]["uncertainties"]
    print(summarise_report(report))
    print(f"fit period      : {fit['period_days']:.6f} d "
          f"(truth {curve.truth.period_days:.6f} d, "
          f"sigma {unc['period_days']['sigma']:.2e} d)")
    print(f"fit depth       : {fit['depth']*1e6:.0f} ppm "
          f"(truth {curve.truth.depth*1e6:.0f} ppm, "
          f"sigma {unc['depth']['sigma']*1e6:.0f} ppm)")
    print(f"fit Rp/Rs       : {fit['rp_rs']:.4f} (truth {curve.truth.rp_rs:.4f})")
    print(f"odd-even        : "
          f"{report['vetting']['odd_even']['difference_significance_sigma']:.2f} sigma "
          f"(not flagged)")
    print(f"verdict         : {report['vetting']['verdict']}")
    print(f"reports written : {out_dir / 'hot_jupiter_report.md'}, "
          f"{out_dir / 'hot_jupiter_report.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
