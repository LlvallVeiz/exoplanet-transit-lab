"""Parameter uncertainties: residual bootstrap and linearised covariance.

The bootstrap is the headline estimator in reports: residuals from the
best fit are resampled with replacement, added back to the model, and the
trapezoid is refit.  The spread of refit parameters captures the
period/epoch correlation that a diagonal covariance would miss.  A
Jacobian-based covariance is provided as a fast cross-check.
"""

from __future__ import annotations

import numpy as np

from .fit import fit_trapezoid
from .generator import transit_model
from .models import FitResult

_KEYS = ("period_days", "t0_days", "duration_days", "depth", "ingress_fraction")


def bootstrap_uncertainties(
    time_days: np.ndarray,
    flux: np.ndarray,
    flux_err: np.ndarray,
    fit: FitResult,
    n_bootstrap: int = 40,
    seed: int = 1234,
) -> dict:
    """Residual-bootstrap 1-sigma uncertainties for the fitted parameters."""
    time = np.asarray(time_days, dtype=float)
    y = np.asarray(flux, dtype=float)
    sigma = np.asarray(flux_err, dtype=float)
    model = transit_model(time, fit.params, baseline=fit.baseline)
    residuals = y - model
    rng = np.random.default_rng(seed)

    samples = {key: [] for key in _KEYS}
    samples["rp_rs"] = []
    for _ in range(n_bootstrap):
        resampled = model + rng.choice(residuals, size=len(residuals), replace=True)
        try:
            refit = fit_trapezoid(time, resampled, sigma, fit.params, max_iter=700)
        except (ValueError, FloatingPointError):
            continue
        for key in _KEYS:
            samples[key].append(getattr(refit.params, key))
        samples["rp_rs"].append(refit.params.rp_rs)

    result = {"method": "residual_bootstrap", "n_bootstrap": n_bootstrap}
    for key, values in samples.items():
        arr = np.asarray(values, dtype=float)
        # t0 can wrap by whole periods between refits; fold it back first.
        if key == "t0_days" and len(arr):
            period = fit.params.period_days
            arr = fit.params.t0_days + ((arr - fit.params.t0_days + 0.5 * period) % period) - 0.5 * period
        result[key] = {
            "sigma": float(np.std(arr, ddof=1)) if len(arr) > 1 else float("nan"),
            "p16": float(np.percentile(arr, 16)) if len(arr) else float("nan"),
            "p84": float(np.percentile(arr, 84)) if len(arr) else float("nan"),
            "n_successful": int(len(arr)),
        }
    return result


def covariance_uncertainties(
    time_days: np.ndarray,
    flux: np.ndarray,
    flux_err: np.ndarray,
    fit: FitResult,
) -> dict:
    """Linearised (Jacobian) 1-sigma uncertainties at the best fit."""
    time = np.asarray(time_days, dtype=float)
    sigma = np.asarray(flux_err, dtype=float)
    base = np.array([
        fit.params.period_days, fit.params.t0_days, fit.params.duration_days,
        fit.params.depth, fit.params.ingress_fraction, fit.baseline,
    ])
    steps = np.array([1e-6, 1e-5, 1e-5, 1e-7, 1e-4, 1e-6])

    def model_of(vector: np.ndarray) -> np.ndarray:
        from .models import TransitParams

        params = TransitParams(
            period_days=vector[0], t0_days=vector[1], duration_days=vector[2],
            depth=vector[3], ingress_fraction=np.clip(vector[4], 0.0, 0.5),
        )
        return transit_model(time, params, baseline=vector[5])

    jacobian = np.empty((len(time), len(base)))
    for i, step in enumerate(steps):
        plus = base.copy(); plus[i] += step
        minus = base.copy(); minus[i] -= step
        jacobian[:, i] = (model_of(plus) - model_of(minus)) / (2.0 * step)
    weighted = jacobian / sigma[:, None]
    try:
        covariance = np.linalg.inv(weighted.T @ weighted)
        sigmas = np.sqrt(np.clip(np.diag(covariance), 0.0, None))
    except np.linalg.LinAlgError:
        sigmas = np.full(len(base), np.nan)
    names = [*_KEYS, "baseline"]
    return {
        "method": "linearised_covariance",
        **{name: {"sigma": float(sigmas[i])} for i, name in enumerate(names)},
    }
