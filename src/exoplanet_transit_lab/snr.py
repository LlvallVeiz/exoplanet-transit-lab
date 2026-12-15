"""Transit signal-to-noise estimates.

The textbook scaling (e.g. Kovacs et al. 2002; Winn 2010) is

    SNR = depth / sigma_point * sqrt(N_in_transit_points)

so SNR grows with the square root of the number of in-transit points:
doubling the number of observed transits, or halving the cadence, each
multiply SNR by sqrt(2).  The tests verify exactly that scaling.
"""

from __future__ import annotations

import math

import numpy as np

from .generator import phase_distance


def transit_snr(depth: float, sigma_point: float, n_in_transit: int) -> float:
    """SNR of a box transit of given depth from ``n_in_transit`` points."""
    if sigma_point <= 0 or n_in_transit <= 0:
        raise ValueError("sigma_point and n_in_transit must be positive")
    return depth / sigma_point * math.sqrt(n_in_transit)


def expected_snr(
    depth: float,
    sigma_point: float,
    period_days: float,
    duration_days: float,
    baseline_days: float,
    cadence_minutes: float,
) -> float:
    """Forecast SNR for a survey configuration before generating data."""
    n_transits = baseline_days / period_days
    points_per_transit = duration_days * 1440.0 / cadence_minutes
    return transit_snr(depth, sigma_point, max(int(n_transits * points_per_transit), 1))


def count_in_transit(
    time_days: np.ndarray, period_days: float, t0_days: float, duration_days: float
) -> int:
    """Number of timestamps falling inside the transit window."""
    dt = phase_distance(np.asarray(time_days, dtype=float), period_days, t0_days)
    return int(np.sum(np.abs(dt) <= 0.5 * duration_days))


def measured_snr(
    time_days: np.ndarray,
    flux: np.ndarray,
    period_days: float,
    t0_days: float,
    duration_days: float,
    sigma_point: float,
) -> dict:
    """Empirical depth and SNR measured directly from folded data.

    Uses the flat-bottom core (central 70% of the window) for the in-transit
    level so ingress/egress points do not dilute the depth.
    """
    time = np.asarray(time_days, dtype=float)
    y = np.asarray(flux, dtype=float)
    dt = phase_distance(time, period_days, t0_days)
    in_core = np.abs(dt) <= 0.35 * duration_days
    out = np.abs(dt) > duration_days
    if in_core.sum() < 3 or out.sum() < 10:
        raise ValueError("not enough in/out-of-transit points to measure SNR")
    depth = float(np.median(y[out]) - np.median(y[in_core]))
    n_in = int(in_core.sum())
    return {
        "depth": depth,
        "n_in_transit_core": n_in,
        "n_out_of_transit": int(out.sum()),
        "snr": transit_snr(max(depth, 0.0), sigma_point, n_in),
    }
