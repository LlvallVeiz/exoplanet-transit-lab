"""Phase folding utilities."""

from __future__ import annotations

import numpy as np

from .generator import phase_distance
from .stats import binned_means


def fold_phase(
    time_days: np.ndarray, period_days: float, t0_days: float
) -> np.ndarray:
    """Orbital phase in [-0.5, 0.5), with 0 at transit centre."""
    return phase_distance(time_days, period_days, t0_days) / period_days


def fold_hours(
    time_days: np.ndarray, period_days: float, t0_days: float
) -> np.ndarray:
    """Time from transit centre in hours, wrapped to half an orbit."""
    return phase_distance(time_days, period_days, t0_days) * 24.0


def binned_fold(
    time_days: np.ndarray,
    flux: np.ndarray,
    period_days: float,
    t0_days: float,
    half_width_hours: float = 6.0,
    n_bins: int = 61,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Binned folded light curve around transit.

    Returns bin centres (hours from centre), mean flux, and counts.
    Bins with no points have NaN means.
    """
    hours = fold_hours(time_days, period_days, t0_days)
    keep = np.abs(hours) <= half_width_hours
    bins = np.linspace(-half_width_hours, half_width_hours, n_bins + 1)
    return binned_means(hours[keep], np.asarray(flux)[keep], bins)


def transit_epoch_index(
    time_days: np.ndarray, period_days: float, t0_days: float
) -> np.ndarray:
    """Integer index k of the transit nearest each timestamp (t0 + k*P)."""
    return np.rint((np.asarray(time_days) - t0_days) / period_days).astype(int)
