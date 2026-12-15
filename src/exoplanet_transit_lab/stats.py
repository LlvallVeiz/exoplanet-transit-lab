"""Small robust-statistics helpers (no SciPy dependency)."""

from __future__ import annotations

import numpy as np


def mad_sigma(values: np.ndarray) -> float:
    """Robust Gaussian-equivalent sigma from the median absolute deviation."""
    values = np.asarray(values, dtype=float)
    med = np.median(values)
    mad = np.median(np.abs(values - med))
    sigma = 1.4826 * mad
    if sigma <= 0:
        sigma = float(np.std(values))
    return float(sigma) if sigma > 0 else 1.0


def weighted_mean(values: np.ndarray, weights: np.ndarray) -> float:
    weights = np.asarray(weights, dtype=float)
    return float(np.sum(weights * values) / np.sum(weights))


def clip_outliers(values: np.ndarray, n_sigma: float = 5.0) -> np.ndarray:
    """Boolean mask keeping points within ``n_sigma`` robust sigmas."""
    values = np.asarray(values, dtype=float)
    med = np.median(values)
    return np.abs(values - med) <= n_sigma * mad_sigma(values)


def binned_means(
    x: np.ndarray, y: np.ndarray, bins: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Mean of ``y`` in each bin of ``x``; returns centres, means, counts.

    Empty bins get a NaN mean and a zero count so callers can mask them.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    index = np.clip(np.digitize(x, bins) - 1, 0, len(bins) - 2)
    counts = np.bincount(index, minlength=len(bins) - 1).astype(float)
    sums = np.bincount(index, weights=y, minlength=len(bins) - 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        means = np.where(counts > 0, sums / np.maximum(counts, 1), np.nan)
    centres = 0.5 * (bins[:-1] + bins[1:])
    return centres, means, counts
