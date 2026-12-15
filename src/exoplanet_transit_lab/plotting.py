"""Matplotlib figures: light curve, folded transit, BLS periodogram.

Matplotlib is imported lazily inside functions so the numerical core of
the package works without it; only figure generation needs it.
"""

from __future__ import annotations

import numpy as np

from .folding import binned_fold
from .generator import transit_model
from .models import BLSResult, LightCurve, TransitParams


def make_preview_figure(
    curve: LightCurve,
    bls: BLSResult,
    fitted: TransitParams,
    baseline: float = 1.0,
    title: str = "Synthetic exoplanet transit: detection pipeline",
):
    """Three-panel preview: light curve, folded transit, BLS periodogram."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(12, 7))
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 1.15], hspace=0.38, wspace=0.24)
    ax_lc = fig.add_subplot(grid[0, :])
    ax_fold = fig.add_subplot(grid[1, 0])
    ax_bls = fig.add_subplot(grid[1, 1])

    ax_lc.plot(curve.time_days, curve.flux, ".", ms=2.5, alpha=0.45,
               color="#3366aa", label="synthetic photometry")
    model_time = np.linspace(curve.time_days.min(), curve.time_days.max(), 4000)
    ax_lc.plot(model_time, transit_model(model_time, fitted, baseline=baseline),
               color="#cc3311", lw=1.2, label="trapezoid fit")
    ax_lc.set_xlabel("Time [days]")
    ax_lc.set_ylabel("Relative flux")
    ax_lc.set_title(title, fontsize=12, loc="left")
    ax_lc.legend(frameon=False, fontsize=9, loc="lower left")

    centres, means, counts = binned_fold(
        curve.time_days, curve.flux, fitted.period_days, fitted.t0_days,
        half_width_hours=max(4.0, fitted.duration_days * 36.0), n_bins=61)
    good = counts > 0
    ax_fold.plot(centres[good], means[good], "o", ms=4, color="#3366aa",
                 label="binned folded data")
    fold_time = fitted.t0_days + np.linspace(
        centres.min(), centres.max(), 400) / 24.0
    ax_fold.plot((fold_time - fitted.t0_days) * 24.0,
                 transit_model(fold_time, fitted, baseline=baseline),
                 color="#cc3311", lw=1.6, label="trapezoid fit")
    ax_fold.set_xlabel("Hours from transit centre")
    ax_fold.set_ylabel("Relative flux")
    ax_fold.set_title(
        f"Folded transit: depth {fitted.depth*1e6:.0f} ppm, "
        f"Rp/Rs {fitted.rp_rs:.3f}", fontsize=11, loc="left")
    ax_fold.legend(frameon=False, fontsize=9)

    ax_bls.plot(bls.periods, bls.powers, lw=0.9, color="#3366aa")
    ax_bls.axvline(bls.period_days, color="#cc3311", lw=1.4,
                   label=f"BLS peak {bls.period_days:.4f} d")
    if curve.truth is not None:
        ax_bls.axvline(curve.truth.period_days, color="#228833", ls="--",
                       lw=1.2, label=f"injected {curve.truth.period_days:.4f} d")
    ax_bls.set_xscale("log")
    ax_bls.set_xlabel("Trial period [days] (log scale)")
    ax_bls.set_ylabel("BLS power (SNR$^2$)")
    ax_bls.set_title(f"BLS periodogram: SDE {bls.sde:.1f}, SNR {bls.snr:.1f}",
                     fontsize=11, loc="left")
    ax_bls.legend(frameon=False, fontsize=9)

    fig.text(0.01, 0.005,
             "All data synthetic, generated in-repo with fixed seeds; "
             "not a real exoplanet detection.",
             fontsize=8, color="#555555")
    return fig


def save_preview_png(curve, bls, fitted, path, baseline=1.0, dpi=150):
    """Render :func:`make_preview_figure` to ``path`` and close it."""
    import matplotlib.pyplot as plt

    fig = make_preview_figure(curve, bls, fitted, baseline=baseline)
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return path
