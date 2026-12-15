"""False-positive vetting: odd-even depth, secondary eclipse, shape.

These are the classic first-pass checks from Kepler-style vetting,
reduced to what photometry alone can say:

* **Odd-even depth test** -- an eclipsing binary whose primary and
  secondary eclipses differ is often detected by BLS at half its true
  period; alternating ("odd" vs "even") transits then have measurably
  different depths, while a planet's do not.
* **Secondary eclipse check** -- a deep dip half an orbit after transit
  means the companion emits/reflects far too much light to be a planet
  (or is a second star).
* **V-shape check** -- a very long ingress fraction means a grazing or
  blended eclipsing binary rather than a small planet crossing the disc.

Centroid / difference-image vetting needs pixel data and is out of scope.
"""

from __future__ import annotations

import math

import numpy as np

from .folding import transit_epoch_index
from .generator import phase_distance
from .models import TransitParams


def _depth_in_window(flux, mask, baseline_level, sigma):
    n = int(mask.sum())
    if n < 3:
        return float("nan"), float("nan"), n
    depth = float(baseline_level - np.median(flux[mask]))
    return depth, float(sigma / math.sqrt(n)), n


def odd_even_test(
    time_days, flux, sigma_point: float, params: TransitParams
) -> dict:
    """Compare depths of odd- and even-numbered transits."""
    time = np.asarray(time_days, dtype=float)
    y = np.asarray(flux, dtype=float)
    dt = phase_distance(time, params.period_days, params.t0_days)
    core = np.abs(dt) <= 0.35 * params.duration_days
    baseline_level = float(np.median(y[np.abs(dt) > params.duration_days]))
    epochs = transit_epoch_index(time, params.period_days, params.t0_days)

    depth_odd, err_odd, n_odd = _depth_in_window(
        y, core & (epochs % 2 == 1), baseline_level, sigma_point)
    depth_even, err_even, n_even = _depth_in_window(
        y, core & (epochs % 2 == 0), baseline_level, sigma_point)
    difference = abs(depth_odd - depth_even)
    err_diff = math.sqrt(err_odd ** 2 + err_even ** 2)
    significance = difference / err_diff if err_diff > 0 else 0.0
    mean_depth = 0.5 * (depth_odd + depth_even)
    relative = difference / mean_depth if mean_depth > 0 else 0.0
    return {
        "depth_odd": depth_odd, "depth_even": depth_even,
        "depth_odd_err": err_odd, "depth_even_err": err_even,
        "n_odd_points": n_odd, "n_even_points": n_even,
        "difference": difference,
        "difference_significance_sigma": float(significance),
        "relative_difference": float(relative),
        "flagged": bool(significance > 3.0 and relative > 0.2),
    }


def secondary_eclipse_test(
    time_days, flux, sigma_point: float, params: TransitParams
) -> dict:
    """Measure any dip half an orbit after the primary transit."""
    time = np.asarray(time_days, dtype=float)
    y = np.asarray(flux, dtype=float)
    dt_primary = phase_distance(time, params.period_days, params.t0_days)
    dt_secondary = phase_distance(
        time, params.period_days, params.t0_days + 0.5 * params.period_days)
    baseline_level = float(np.median(
        y[(np.abs(dt_primary) > params.duration_days)
          & (np.abs(dt_secondary) > params.duration_days)]))
    core = np.abs(dt_secondary) <= 0.35 * params.duration_days
    depth, err, n = _depth_in_window(y, core, baseline_level, sigma_point)
    significance = depth / err if err and not math.isnan(err) else 0.0
    ratio = depth / params.depth if params.depth > 0 else 0.0
    return {
        "secondary_depth": depth,
        "secondary_depth_err": err,
        "n_secondary_points": n,
        "significance_sigma": float(significance),
        "depth_ratio_to_primary": float(ratio),
        "flagged": bool(significance > 3.0 and ratio > 0.1),
    }


def vet_candidate(
    time_days, flux, sigma_point: float, params: TransitParams, snr: float
) -> dict:
    """Combine the checks into one labelled verdict (synthetic data only)."""
    odd_even = odd_even_test(time_days, flux, sigma_point, params)
    secondary = secondary_eclipse_test(time_days, flux, sigma_point, params)
    v_shaped = bool(params.ingress_fraction > 0.4)
    reasons = []
    if odd_even["flagged"]:
        reasons.append(
            "odd-even depths differ by "
            f"{odd_even['difference_significance_sigma']:.1f} sigma "
            f"({odd_even['relative_difference']:.0%} relative): "
            "classic eclipsing-binary-at-half-period signature")
    if secondary["flagged"]:
        reasons.append(
            f"secondary eclipse at {secondary['significance_sigma']:.1f} sigma, "
            f"{secondary['depth_ratio_to_primary']:.0%} of primary depth")
    if v_shaped:
        reasons.append(
            f"V-shaped transit (ingress fraction {params.ingress_fraction:.2f}): "
            "grazing/blended binary suspect")
    if snr < 7.0:
        reasons.append(f"low detection SNR ({snr:.1f} < 7): inconclusive")

    if odd_even["flagged"] or secondary["flagged"] or v_shaped:
        verdict = "false_positive_suspect"
    elif snr < 7.0:
        verdict = "inconclusive_low_snr"
    else:
        verdict = "planet_candidate_synthetic"
    return {
        "verdict": verdict,
        "reasons": reasons,
        "odd_even": odd_even,
        "secondary_eclipse": secondary,
        "v_shaped": v_shaped,
    }
