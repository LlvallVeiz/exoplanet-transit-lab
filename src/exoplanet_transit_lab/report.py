"""End-to-end analysis pipeline and Markdown/JSON reporting.

``analyze_light_curve`` wires the stages together exactly as the CLI and
examples use them: BLS search -> trapezoid refinement -> bootstrap
uncertainties -> SNR -> vetting -> report dictionary.  When the curve
carries injected ground truth, the report includes a recovery comparison;
that comparison is the honest core of this project, since every data set
here is synthetic.
"""

from __future__ import annotations

import numpy as np

from .bls import box_least_squares, make_period_grid
from .constants import depth_to_ppm, rp_rs_to_earth_radii
from .detrend import detrend_flux
from .fit import fit_trapezoid, initial_from_bls
from .models import LightCurve
from .snr import measured_snr
from .stats import mad_sigma
from .uncertainty import bootstrap_uncertainties
from .vetting import vet_candidate


def analyze_light_curve(
    curve: LightCurve,
    min_period_days: float = 0.5,
    max_period_days: float | None = None,
    min_duty_cycle: float = 0.02,
    detrend_window_days: float = 1.5,
    n_bootstrap: int = 40,
    seed: int = 1234,
) -> dict:
    """Run BLS + fit + uncertainties + vetting; return a report dict."""
    sigma = float(np.median(curve.flux_err)) if np.all(curve.flux_err > 0) \
        else mad_sigma(curve.flux)
    if max_period_days is None:
        max_period_days = curve.baseline_days / 2.0
    # Flatten stellar variability first, as real pipelines do; searching
    # the raw curve lets slow variability masquerade as a broad transit.
    flux = detrend_flux(curve.time_days, curve.flux,
                        window_days=detrend_window_days)
    periods = make_period_grid(
        min_period_days, max_period_days, curve.baseline_days,
        min_duty_cycle=min_duty_cycle,
    )
    bls = box_least_squares(
        curve.time_days, flux, curve.flux_err, periods=periods)
    fit = fit_trapezoid(
        curve.time_days, flux, curve.flux_err, initial_from_bls(bls))
    if n_bootstrap > 0:
        fit = type(fit)(
            params=fit.params, baseline=fit.baseline, chi2=fit.chi2,
            reduced_chi2=fit.reduced_chi2, n_points=fit.n_points,
            uncertainties=bootstrap_uncertainties(
                curve.time_days, flux, curve.flux_err, fit,
                n_bootstrap=n_bootstrap, seed=seed),
        )
    snr_info = measured_snr(
        curve.time_days, flux, fit.params.period_days,
        fit.params.t0_days, fit.params.duration_days, sigma)
    vetting = vet_candidate(
        curve.time_days, flux, sigma, fit.params, snr=bls.snr)

    report = {
        "label": curve.label,
        "synthetic_data": True,
        "disclaimer": "Synthetic light curve generated in-repo; "
                      "not a real exoplanet detection.",
        "n_points": len(curve),
        "baseline_days": curve.baseline_days,
        "cadence_minutes": curve.cadence_minutes,
        "noise_sigma_ppm": depth_to_ppm(sigma),
        "detrend_window_days": detrend_window_days,
        "bls": bls.to_dict(),
        "fit": fit.to_dict(),
        "derived": {
            "rp_rs": fit.params.rp_rs,
            "depth_ppm": depth_to_ppm(fit.params.depth),
            "planet_radius_earth_radii_if_sunlike_host":
                rp_rs_to_earth_radii(fit.params.rp_rs),
            "duty_cycle": fit.params.duty_cycle,
        },
        "measured_snr": snr_info,
        "vetting": vetting,
    }
    if curve.truth is not None:
        truth = curve.truth
        report["ground_truth"] = truth.to_dict()
        report["recovery"] = {
            "period_error_days": fit.params.period_days - truth.period_days,
            "period_relative_error":
                (fit.params.period_days - truth.period_days) / truth.period_days,
            "depth_error_ppm": depth_to_ppm(fit.params.depth - truth.depth),
            "duration_error_days": fit.params.duration_days - truth.duration_days,
            "bls_period_relative_error":
                (bls.period_days - truth.period_days) / truth.period_days,
        }
    return report


def _fmt(value: float, digits: int = 6) -> str:
    return f"{value:.{digits}g}"


def render_markdown_report(report: dict) -> str:
    """Render an analysis report dict as a readable Markdown document."""
    bls, fit, derived = report["bls"], report["fit"], report["derived"]
    params = fit["params"]
    vetting = report["vetting"]
    lines = [
        f"# Transit analysis report: {report['label']}",
        "",
        f"> {report['disclaimer']}",
        "",
        "## Data",
        "",
        f"- Points: {report['n_points']}",
        f"- Baseline: {_fmt(report['baseline_days'], 5)} d, "
        f"cadence {_fmt(report['cadence_minutes'], 4)} min",
        f"- Per-point noise: {_fmt(report['noise_sigma_ppm'], 5)} ppm",
        "",
        "## BLS detection",
        "",
        f"- Period: {_fmt(bls['period_days'], 8)} d "
        f"({bls['n_periods_searched']} trial periods)",
        f"- Duration: {_fmt(bls['duration_days'], 5)} d, "
        f"depth {_fmt(bls['depth'] * 1e6, 6)} ppm",
        f"- SNR: {_fmt(bls['snr'], 5)}, SDE: {_fmt(bls['sde'], 5)}, "
        f"signal residue: {_fmt(bls['signal_residue'], 5)}",
        "",
        "## Trapezoid fit",
        "",
        f"- Period: {_fmt(params['period_days'], 9)} d",
        f"- Epoch t0: {_fmt(params['t0_days'], 8)} d",
        f"- Duration T14: {_fmt(params['duration_days'], 6)} d",
        f"- Depth: {_fmt(derived['depth_ppm'], 7)} ppm "
        f"(Rp/Rs = {_fmt(derived['rp_rs'], 5)})",
        f"- Ingress fraction: {_fmt(params['ingress_fraction'], 4)}",
        f"- Reduced chi-square: {_fmt(fit['reduced_chi2'], 5)}",
    ]
    uncertainties = fit.get("uncertainties") or {}
    if uncertainties.get("method") == "residual_bootstrap":
        lines += [
            "",
            f"Bootstrap uncertainties ({uncertainties['n_bootstrap']} resamples):",
            "",
            f"- sigma(period) = {_fmt(uncertainties['period_days']['sigma'], 4)} d",
            f"- sigma(depth) = {_fmt(uncertainties['depth']['sigma'] * 1e6, 5)} ppm",
            f"- sigma(Rp/Rs) = {_fmt(uncertainties['rp_rs']['sigma'], 4)}",
        ]
    lines += [
        "",
        "## Vetting",
        "",
        f"- Verdict: **{vetting['verdict']}**",
        f"- Odd-even depth difference: "
        f"{_fmt(vetting['odd_even']['difference_significance_sigma'], 4)} sigma "
        f"({_fmt(vetting['odd_even']['relative_difference'] * 100, 4)}% relative)",
        f"- Secondary eclipse: "
        f"{_fmt(vetting['secondary_eclipse']['significance_sigma'], 4)} sigma, "
        f"{_fmt(vetting['secondary_eclipse']['depth_ratio_to_primary'] * 100, 4)}% "
        "of primary depth",
    ]
    for reason in vetting["reasons"]:
        lines.append(f"- Flag: {reason}")
    if "ground_truth" in report:
        truth, recovery = report["ground_truth"], report["recovery"]
        lines += [
            "",
            "## Ground-truth recovery (synthetic injection)",
            "",
            f"- Injected period {_fmt(truth['period_days'], 8)} d, "
            f"depth {_fmt(truth['depth'] * 1e6, 7)} ppm, "
            f"duration {_fmt(truth['duration_days'], 5)} d",
            f"- Period error: {_fmt(recovery['period_error_days'], 4)} d",
            f"- Depth error: {_fmt(recovery['depth_error_ppm'], 5)} ppm",
            f"- Duration error: {_fmt(recovery['duration_error_days'], 4)} d",
        ]
    lines.append("")
    return "\n".join(lines)


def summarise_report(report: dict) -> str:
    """One-line headline summary used by the CLI demo and batch modes."""
    bls, params = report["bls"], report["fit"]["params"]
    truth = report.get("ground_truth")
    truth_text = (
        f" truth P={truth['period_days']:.4f} d depth={truth['depth']*1e6:.0f} ppm |"
        if truth else ""
    )
    return (
        f"{report['label']:<18} |{truth_text} BLS P={bls['period_days']:.5f} d "
        f"SDE={bls['sde']:.1f} SNR={bls['snr']:.1f} | fit depth="
        f"{params['depth']*1e6:.0f} ppm Rp/Rs={params['rp_rs']:.4f} "
        f"T14={params['duration_days']:.3f} d | {report['vetting']['verdict']}"
    )
