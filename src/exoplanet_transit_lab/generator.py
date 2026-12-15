"""Synthetic exoplanet transit light-curve generator.

The model is deliberately transparent rather than a full Mandel & Agol
(2002) analytic integration:

* the geometric transit shape is a trapezoid (box with linear ingress and
  egress), which captures depth, total duration T14, flat-bottom duration,
  and epoch -- the parameters a BLS search and a trapezoid fit recover;
* an optional quadratic limb-darkening *approximation* scales the
  instantaneous depth by the local disc brightness along the transit chord,
  normalised by the disc-averaged brightness, producing the familiar
  rounded bottom.  It is labelled an approximation everywhere it is used;
* stellar variability is a single sinusoid, noise is Gaussian, and a small
  fraction of points can be replaced by wide outliers.

All output is synthetic.  Nothing here is, or claims to be, a real planet.
"""

from __future__ import annotations

import numpy as np

from .models import LightCurve, TransitParams


def phase_distance(time_days: np.ndarray, period: float, t0: float) -> np.ndarray:
    """Signed time from the nearest transit centre, in days, in [-P/2, P/2)."""
    return ((time_days - t0 + 0.5 * period) % period) - 0.5 * period


def trapezoid_fraction(
    dt_days: np.ndarray, duration_days: float, ingress_fraction: float
) -> np.ndarray:
    """Fraction of full depth at offset ``dt`` from transit centre (0..1)."""
    total_half = 0.5 * duration_days
    ingress = ingress_fraction * duration_days
    flat_half = total_half - ingress
    adt = np.abs(dt_days)
    fraction = np.zeros_like(adt, dtype=float)
    fraction[adt <= flat_half] = 1.0
    if ingress > 0:
        ramp = (adt > flat_half) & (adt < total_half)
        fraction[ramp] = (total_half - adt[ramp]) / ingress
    return fraction


def limb_darkening_factor(
    dt_days: np.ndarray,
    duration_days: float,
    impact_parameter: float,
    u1: float,
    u2: float,
) -> np.ndarray:
    """Quadratic limb-darkening brightness factor along the transit chord.

    The projected separation is approximated by mapping the transit window
    onto the chord at impact parameter ``b``; the factor is the local
    specific intensity I(mu)/I_disc-average with
    I(mu) = 1 - u1(1-mu) - u2(1-mu)^2.  Outside the transit window the
    factor is 1 (it multiplies a zero trapezoid fraction there anyway).
    """
    b = min(abs(impact_parameter), 0.99)
    half_chord = np.sqrt(max(1.0 - b * b, 1e-6))
    x = np.clip(dt_days / (0.5 * duration_days), -1.0, 1.0) * half_chord
    z = np.sqrt(np.clip(b * b + x * x, 0.0, 1.0))  # separation in R_star
    mu = np.sqrt(np.clip(1.0 - z * z, 0.0, 1.0))
    intensity = 1.0 - u1 * (1.0 - mu) - u2 * (1.0 - mu) ** 2
    disc_average = 1.0 - u1 / 3.0 - u2 / 6.0
    return intensity / disc_average


def transit_model(
    time_days: np.ndarray,
    params: TransitParams,
    baseline: float = 1.0,
    limb_darkening: tuple[float, float] | None = None,
) -> np.ndarray:
    """Noiseless relative-flux model for ``params`` (primary + secondary)."""
    time_days = np.asarray(time_days, dtype=float)
    dt = phase_distance(time_days, params.period_days, params.t0_days)
    fraction = trapezoid_fraction(dt, params.duration_days, params.ingress_fraction)
    dip = params.depth * fraction
    if limb_darkening is not None:
        u1, u2 = limb_darkening
        factor = limb_darkening_factor(
            dt, params.duration_days, params.impact_parameter, u1, u2
        )
        # Normalise so the transit area (depth x duration) is preserved:
        # limb darkening then changes the transit *shape* (rounded bottom)
        # without silently rescaling the injected signal.
        grid_dt = np.linspace(-0.5 * params.duration_days,
                              0.5 * params.duration_days, 401)
        grid_fraction = trapezoid_fraction(
            grid_dt, params.duration_days, params.ingress_fraction)
        grid_factor = limb_darkening_factor(
            grid_dt, params.duration_days, params.impact_parameter, u1, u2)
        mean_factor = np.sum(grid_fraction * grid_factor) / np.sum(grid_fraction)
        dip = dip * factor / mean_factor
    flux = baseline - dip
    if params.secondary_depth > 0:
        dt_sec = phase_distance(
            time_days, params.period_days, params.t0_days + 0.5 * params.period_days
        )
        flux = flux - params.secondary_depth * trapezoid_fraction(
            dt_sec, params.duration_days, params.ingress_fraction
        )
    return flux


def generate_light_curve(
    params: TransitParams,
    baseline_days: float = 27.0,
    cadence_minutes: float = 10.0,
    noise_sigma: float = 1.0e-3,
    variability_amplitude: float = 0.0,
    variability_period_days: float = 6.3,
    variability_phase: float = 0.7,
    outlier_fraction: float = 0.0,
    outlier_scale: float = 6.0,
    limb_darkening: tuple[float, float] | None = None,
    seed: int = 42,
    label: str = "synthetic",
    start_day: float = 0.0,
) -> LightCurve:
    """Generate one synthetic light curve with known ground truth.

    Noise is Gaussian with per-point sigma ``noise_sigma`` (also reported
    as ``flux_err``).  Outliers, when requested, are drawn from a Gaussian
    ``outlier_scale`` times wider.  The same ``seed`` always reproduces the
    same curve, which is what makes the example outputs in this repository
    exactly reproducible.
    """
    if baseline_days <= 0 or cadence_minutes <= 0:
        raise ValueError("baseline and cadence must be positive")
    if noise_sigma <= 0:
        raise ValueError("noise_sigma must be positive")
    if not 0 <= outlier_fraction < 0.5:
        raise ValueError("outlier_fraction must be in [0, 0.5)")

    rng = np.random.default_rng(seed)
    cadence_days = cadence_minutes / 1440.0
    n_points = int(np.floor(baseline_days / cadence_days)) + 1
    time = start_day + np.arange(n_points) * cadence_days

    flux = transit_model(time, params, limb_darkening=limb_darkening)
    if variability_amplitude > 0:
        flux = flux + variability_amplitude * np.sin(
            2.0 * np.pi * time / variability_period_days + variability_phase
        )
    noise = rng.normal(0.0, noise_sigma, size=n_points)
    if outlier_fraction > 0:
        is_outlier = rng.random(n_points) < outlier_fraction
        noise[is_outlier] = rng.normal(
            0.0, outlier_scale * noise_sigma, size=int(is_outlier.sum())
        )
    flux = flux + noise
    return LightCurve(
        time_days=time,
        flux=flux,
        flux_err=np.full(n_points, noise_sigma),
        truth=params,
        label=label,
        meta={
            "synthetic": True,
            "seed": seed,
            "noise_sigma": noise_sigma,
            "variability_amplitude": variability_amplitude,
            "variability_period_days": variability_period_days,
            "outlier_fraction": outlier_fraction,
            "limb_darkening": limb_darkening,
            "cadence_minutes": cadence_minutes,
            "baseline_days": baseline_days,
        },
    )
