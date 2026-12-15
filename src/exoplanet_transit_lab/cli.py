"""Command-line interface: generate / detect / fit / report / demo / batch.

Examples (from the repository root, without installing):

    PYTHONPATH=src python -m exoplanet_transit_lab demo
    PYTHONPATH=src python -m exoplanet_transit_lab generate --scenario hot_jupiter --out /tmp/lc.csv
    PYTHONPATH=src python -m exoplanet_transit_lab report --scenario eclipsing_binary --out-dir /tmp/out
    PYTHONPATH=src python -m exoplanet_transit_lab batch --seeds 5

Every scenario is synthetic with fixed seeds; see scenarios.py.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .bls import box_least_squares, make_period_grid
from .detrend import detrend_flux
from .fit import fit_trapezoid, initial_from_bls
from .io import load_light_curve_csv, save_json, save_light_curve_csv
from .report import analyze_light_curve, render_markdown_report, summarise_report
from .scenarios import SCENARIOS, get_scenario


def _add_scenario_arg(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--scenario", default="hot_jupiter",
                        choices=sorted(SCENARIOS))
    parser.add_argument("--seed-offset", type=int, default=0,
                        help="shift the scenario seed (batch experiments)")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="exoplanet-transit-lab",
        description="Synthetic exoplanet transit detection lab: "
                    "generate, search (BLS), fit, vet, report.")
    sub = parser.add_subparsers(dest="command", required=True)

    gen = sub.add_parser("generate", help="write a synthetic light curve CSV")
    _add_scenario_arg(gen)
    gen.add_argument("--out", default="light_curve.csv")

    det = sub.add_parser("detect", help="run the BLS search only")
    _add_scenario_arg(det)
    det.add_argument("--input", help="CSV light curve instead of a scenario")

    fit = sub.add_parser("fit", help="BLS + trapezoid fit")
    _add_scenario_arg(fit)
    fit.add_argument("--input", help="CSV light curve instead of a scenario")

    rep = sub.add_parser("report", help="full analysis -> JSON + Markdown")
    _add_scenario_arg(rep)
    rep.add_argument("--out-dir", default="report_out")
    rep.add_argument("--bootstrap", type=int, default=40)

    demo = sub.add_parser("demo", help="run all scenarios, print headlines")
    demo.add_argument("--bootstrap", type=int, default=20)

    batch = sub.add_parser("batch", help="repeat scenarios over seed offsets")
    batch.add_argument("--seeds", type=int, default=3)
    batch.add_argument("--bootstrap", type=int, default=0)
    return parser


def _curve_for(args):
    if getattr(args, "input", None):
        return load_light_curve_csv(args.input), 0.5, None, 0.02
    scenario = get_scenario(args.scenario)
    return (scenario.build(seed_offset=args.seed_offset),
            scenario.search_min_period, scenario.search_max_period,
            scenario.search_min_duty_cycle)


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)

    if args.command == "generate":
        scenario = get_scenario(args.scenario)
        curve = scenario.build(seed_offset=args.seed_offset)
        path = save_light_curve_csv(curve, args.out)
        print(f"wrote {len(curve)} synthetic points to {path} "
              f"(scenario={args.scenario}, truth P="
              f"{curve.truth.period_days} d, depth={curve.truth.depth*1e6:.0f} ppm)")
        return 0

    if args.command == "detect":
        curve, p_min, p_max, duty = _curve_for(args)
        periods = make_period_grid(p_min, p_max or curve.baseline_days / 2,
                                   curve.baseline_days, min_duty_cycle=duty)
        flux = detrend_flux(curve.time_days, curve.flux)
        bls = box_least_squares(curve.time_days, flux, curve.flux_err,
                                periods=periods)
        print(json.dumps(bls.to_dict(), indent=2))
        return 0

    if args.command == "fit":
        curve, p_min, p_max, duty = _curve_for(args)
        periods = make_period_grid(p_min, p_max or curve.baseline_days / 2,
                                   curve.baseline_days, min_duty_cycle=duty)
        flux = detrend_flux(curve.time_days, curve.flux)
        bls = box_least_squares(curve.time_days, flux, curve.flux_err,
                                periods=periods)
        fit = fit_trapezoid(curve.time_days, flux, curve.flux_err,
                            initial_from_bls(bls))
        print(json.dumps(fit.to_dict(), indent=2))
        return 0

    if args.command == "report":
        scenario = get_scenario(args.scenario)
        curve = scenario.build(seed_offset=args.seed_offset)
        report = analyze_light_curve(
            curve, min_period_days=scenario.search_min_period,
            max_period_days=scenario.search_max_period,
            min_duty_cycle=scenario.search_min_duty_cycle,
            n_bootstrap=args.bootstrap)
        out_dir = Path(args.out_dir)
        save_json(report, out_dir / f"{args.scenario}_report.json")
        (out_dir / f"{args.scenario}_report.md").write_text(
            render_markdown_report(report))
        print(summarise_report(report))
        print(f"wrote {out_dir / (args.scenario + '_report.json')} and "
              f"{out_dir / (args.scenario + '_report.md')}")
        return 0

    if args.command == "demo":
        for name in ("hot_jupiter", "super_earth", "eclipsing_binary",
                     "noise_only"):
            scenario = get_scenario(name)
            report = analyze_light_curve(
                scenario.build(),
                min_period_days=scenario.search_min_period,
                max_period_days=scenario.search_max_period,
                min_duty_cycle=scenario.search_min_duty_cycle,
                n_bootstrap=args.bootstrap)
            print(summarise_report(report))
        return 0

    if args.command == "batch":
        for name in ("hot_jupiter", "super_earth", "eclipsing_binary"):
            scenario = get_scenario(name)
            for offset in range(args.seeds):
                report = analyze_light_curve(
                    scenario.build(seed_offset=offset),
                    min_period_days=scenario.search_min_period,
                    max_period_days=scenario.search_max_period,
                    n_bootstrap=args.bootstrap)
                print(f"seed_offset={offset} " + summarise_report(report))
        return 0

    return 2


if __name__ == "__main__":
    sys.exit(main())
