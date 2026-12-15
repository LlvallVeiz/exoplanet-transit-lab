"""Stellar-variability detrending with a running median.

Real transit pipelines (Kepler, TESS) flatten each light curve before
searching, because slow stellar variability otherwise produces broad
box-like troughs that BLS happily reports as long-duration "transits".
A running median with a window much longer than the transit duration
tracks the variability while leaving the transit itself essentially
untouched: in-transit points are always a small minority inside any
window, so the median stays at the out-of-transit level.
"""

from __future__ import annotations

import numpy as np


def median_trend(time_days: np.ndarray, flux: np.ndarray,
                 window_days: float = 1.5) -> np.ndarray:
    """Running-median trend of ``flux`` with the given window length."""
    time = np.asarray(time_days, dtype=float)
    y = np.asarray(flux, dtype=float)
    cadence = float(np.median(np.diff(np.sort(time))))
    window = int(round(window_days / cadence))
    window = max(window, 5)
    if window % 2 == 0:
        window += 1
    if window >= len(y):
        return np.full_like(y, np.median(y))
    pad = window // 2
    padded = np.pad(y, pad, mode="reflect")
    windows = np.lib.stride_tricks.sliding_window_view(padded, window)
    return np.median(windows, axis=1)


def detrend_flux(time_days: np.ndarray, flux: np.ndarray,
                 window_days: float = 1.5) -> np.ndarray:
    """Divide out the running-median trend (flatten the light curve)."""
    trend = median_trend(time_days, flux, window_days=window_days)
    return np.asarray(flux, dtype=float) / trend
