"""Box Least Squares (BLS) transit search, implemented from scratch.

Follows Kovacs, Zucker & Mazeh (2002): for each trial period the folded
light curve is divided into phase bins (as the original paper suggests for
practical implementations) and every box -- start bin x width -- is scored.
Two statistics are reported at the peak:

* the Signal Residue SR = |s| / sqrt(r (1 - r)), with s the weighted sum
  of mean-subtracted flux inside the box and r the in-box weight fraction;
* an SNR-like power, (depth / sigma_depth)^2, whose square root is the
  familiar detection SNR and whose peak height relative to the periodogram
  scatter gives the Signal Detection Efficiency (SDE).

Binning keeps the search O(n_periods * (n_points + n_bins * n_widths))
with small NumPy constants, fast enough for sector-length light curves in
pure Python.  The price is phase resolution: with the default 400 bins a
box edge is resolved to 1/400 of an orbit, which the trapezoid refinement
in :mod:`.fit` then sharpens on the unbinned data.
"""

from __future__ import annotations

import numpy as np

from .models import BLSResult
from .stats import mad_sigma


def make_period_grid(
    min_period_days: float,
    max_period_days: float,
    baseline_days: float,
    min_duty_cycle: float = 0.01,
    oversample: float = 1.0,
) -> np.ndarray:
    """Frequency-uniform period grid fine enough not to smear a transit.

    A frequency step df drifts the folded phase by ``baseline * df`` cycles
    across the data set.  Requiring that drift to stay below half the
    narrowest duty cycle searched gives df = min_duty_cycle /
    (2 * oversample * baseline).  Narrow transits on long baselines
    therefore need many trial periods -- that is the real cost driver of
    any BLS search, and this helper makes it explicit.
    """
    if not 0 < min_period_days < max_period_days:
        raise ValueError("need 0 < min_period < max_period")
    df = min_duty_cycle / (2.0 * oversample * baseline_days)
    frequencies = np.arange(1.0 / max_period_days, 1.0 / min_period_days, df)
    return 1.0 / frequencies[::-1]  # ascending period


def box_least_squares(
    time_days: np.ndarray,
    flux: np.ndarray,
    flux_err: np.ndarray | None = None,
    periods: np.ndarray | None = None,
    min_period_days: float = 0.5,
    max_period_days: float | None = None,
    duration_fractions: tuple[float, ...] = (0.01, 0.02, 0.035, 0.05, 0.08),
    n_bins: int = 400,
    min_in_transit_points: int = 5,
) -> BLSResult:
    """Search ``flux`` for a periodic box-shaped dip.

    Parameters mirror the classic BLS inputs: trial ``periods`` (built by
    :func:`make_period_grid` when omitted) and trial box widths as
    fractions of the period (the duty cycle q).  Returns the best
    detection plus the full periodogram for plotting and SDE estimation.
    """
    time = np.asarray(time_days, dtype=float)
    y = np.asarray(flux, dtype=float)
    order = np.argsort(time)
    time, y = time[order], y[order]
    baseline = float(time.max() - time.min())
    if max_period_days is None:
        max_period_days = baseline / 2.0
    if periods is None:
        periods = make_period_grid(
            min_period_days,
            max_period_days,
            baseline,
            min_duty_cycle=min(duration_fractions),
        )
    periods = np.asarray(periods, dtype=float)

    sigma = float(np.median(flux_err)) if flux_err is not None else mad_sigma(y)
    if sigma <= 0:
        sigma = mad_sigma(y)
    total_sum = float(np.sum(y))
    n_points = len(y)
    t_ref = float(time[0])
    widths = sorted({max(1, int(round(q * n_bins))) for q in duration_fractions})

    powers = np.zeros(len(periods))
    best = {"power": -1.0}

    for i, period in enumerate(periods):
        phase = ((time - t_ref) / period) % 1.0
        bin_index = np.minimum((phase * n_bins).astype(int), n_bins - 1)
        counts = np.bincount(bin_index, minlength=n_bins).astype(float)
        sums = np.bincount(bin_index, weights=y, minlength=n_bins)
        # Doubled cumulative sums turn every box sum into one subtraction.
        cum_counts = np.concatenate(([0.0], np.cumsum(np.tile(counts, 2))))
        cum_sums = np.concatenate(([0.0], np.cumsum(np.tile(sums, 2))))

        period_best_power = 0.0
        for width in widths:
            n_in = cum_counts[width : width + n_bins] - cum_counts[:n_bins]
            sum_in = cum_sums[width : width + n_bins] - cum_sums[:n_bins]
            valid = (n_in >= min_in_transit_points) & (n_in < 0.5 * n_points)
            if not np.any(valid):
                continue
            # Algebraically identical to depth/sigma_depth with
            # depth = mean_out - mean_in, but with far fewer temporaries:
            #   depth = -N*s_c / (n_in*(N-n_in)),
            #   SNR   = -s_c/sigma * sqrt(N / (n_in*(N-n_in)))
            # where s_c = sum_in - n_in*mean is the centred in-box sum.
            s_centred = sum_in - n_in * (total_sum / n_points)
            denom = np.maximum(n_in * (n_points - n_in), 1.0)
            snr = np.where(
                valid & (s_centred < 0),
                -s_centred / sigma * np.sqrt(n_points / denom), 0.0)
            depth = -n_points * s_centred / denom
            start = int(np.argmax(snr))
            power = float(snr[start] ** 2)
            if power > period_best_power:
                period_best_power = power
            if power > best["power"]:
                n_in_best = float(n_in[start])
                r = n_in_best / n_points
                # s: weighted sum of mean-subtracted flux inside the box,
                # uniform weights normalised to sum to 1 (Kovacs eq. 5).
                s = (float(sum_in[start]) - n_in_best * total_sum / n_points) / n_points
                best = {
                    "power": power,
                    "period": float(period),
                    "start_bin": start,
                    "width_bins": width,
                    "depth": float(depth[start]),
                    "snr": float(snr[start]),
                    "signal_residue": abs(s) / np.sqrt(max(r * (1.0 - r), 1e-12)),
                }
        powers[i] = period_best_power

    if best["power"] < 0:
        raise ValueError("no valid BLS box found; widen the search grid")

    scatter = float(np.std(powers))
    sde = (best["power"] - float(np.mean(powers))) / scatter if scatter > 0 else 0.0
    phase_centre = (best["start_bin"] + 0.5 * best["width_bins"]) / n_bins
    t0 = t_ref + phase_centre * best["period"]
    return BLSResult(
        period_days=best["period"],
        t0_days=float(t0),
        duration_days=best["width_bins"] / n_bins * best["period"],
        depth=best["depth"],
        power=best["power"],
        snr=best["snr"],
        sde=float(sde),
        signal_residue=float(best["signal_residue"]),
        periods=periods,
        powers=powers,
    )
