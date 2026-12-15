"""Trapezoid transit fitting by grid-seeded Nelder-Mead refinement.

The BLS stage supplies a period, epoch, duration, and depth that are
already close; this module refines all of them (plus ingress fraction and
baseline level) against the *unbinned* data by weighted least squares.
The optimiser is a from-scratch Nelder-Mead simplex -- small, derivative
free, and robust for the piecewise-linear trapezoid model whose gradients
are discontinuous at the contact points.
"""

from __future__ import annotations

import numpy as np

from .generator import transit_model
from .models import BLSResult, FitResult, TransitParams

# Parameter vector layout: [period, t0, duration, depth, ingress, baseline]
_SCALES = np.array([0.01, 0.02, 0.02, 0.002, 0.05, 0.001])


def _unpack(vector: np.ndarray, template: TransitParams) -> tuple[TransitParams, float]:
    period, t0, duration, depth, ingress, baseline = vector
    params = TransitParams(
        period_days=float(period),
        t0_days=float(t0),
        duration_days=float(duration),
        depth=float(depth),
        ingress_fraction=float(ingress),
        secondary_depth=template.secondary_depth,
        impact_parameter=template.impact_parameter,
    )
    return params, float(baseline)


def _penalised_chi2(vector, time, flux, sigma, template) -> float:
    period, t0, duration, depth, ingress, _baseline = vector
    if period <= 0.1 or not 0 < duration < 0.3 * period:
        return 1e18
    if not 0 <= depth < 0.5 or not 0.0 <= ingress <= 0.5:
        return 1e18
    params, baseline = _unpack(vector, template)
    model = transit_model(time, params, baseline=baseline)
    return float(np.sum(((flux - model) / sigma) ** 2))


def nelder_mead(func, x0: np.ndarray, step: np.ndarray, max_iter: int = 1500,
                tol: float = 1e-8) -> tuple[np.ndarray, float, int]:
    """Minimise ``func`` from ``x0``; returns (best x, best f, iterations)."""
    n = len(x0)
    simplex = [np.array(x0, dtype=float)]
    for i in range(n):
        point = np.array(x0, dtype=float)
        point[i] += step[i]
        simplex.append(point)
    values = np.array([func(p) for p in simplex])

    for iteration in range(max_iter):
        order = np.argsort(values)
        simplex = [simplex[i] for i in order]
        values = values[order]
        if np.max(np.abs(values[1:] - values[0])) < tol * (abs(values[0]) + tol):
            return simplex[0], float(values[0]), iteration
        centroid = np.mean(simplex[:-1], axis=0)
        reflected = centroid + (centroid - simplex[-1])
        f_reflected = func(reflected)
        if f_reflected < values[0]:
            expanded = centroid + 2.0 * (centroid - simplex[-1])
            f_expanded = func(expanded)
            if f_expanded < f_reflected:
                simplex[-1], values[-1] = expanded, f_expanded
            else:
                simplex[-1], values[-1] = reflected, f_reflected
        elif f_reflected < values[-2]:
            simplex[-1], values[-1] = reflected, f_reflected
        else:
            contracted = centroid + 0.5 * (simplex[-1] - centroid)
            f_contracted = func(contracted)
            if f_contracted < values[-1]:
                simplex[-1], values[-1] = contracted, f_contracted
            else:
                for i in range(1, n + 1):
                    simplex[i] = simplex[0] + 0.5 * (simplex[i] - simplex[0])
                    values[i] = func(simplex[i])
    order = np.argsort(values)
    return simplex[order[0]], float(values[order[0]]), max_iter


def fit_trapezoid(
    time_days: np.ndarray,
    flux: np.ndarray,
    flux_err: np.ndarray,
    initial: TransitParams,
    max_iter: int = 1500,
) -> FitResult:
    """Refine ``initial`` trapezoid parameters by weighted least squares."""
    time = np.asarray(time_days, dtype=float)
    y = np.asarray(flux, dtype=float)
    sigma = np.asarray(flux_err, dtype=float)
    x0 = np.array([
        initial.period_days, initial.t0_days, initial.duration_days,
        initial.depth, initial.ingress_fraction, float(np.median(y)),
    ])
    # Scale the period step to the coherence limit P^2 / baseline so the
    # simplex can actually move the period without destroying the fold.
    baseline_days = float(time.max() - time.min())
    step = _SCALES.copy()
    step[0] = max(initial.period_days ** 2 / baseline_days * 0.25, 1e-5)
    step[1] = max(0.25 * initial.duration_days, 1e-3)
    step[2] = max(0.2 * initial.duration_days, 1e-3)
    step[3] = max(0.2 * initial.depth, 1e-5)

    objective = lambda v: _penalised_chi2(v, time, y, sigma, initial)  # noqa: E731
    best, chi2, _ = nelder_mead(objective, x0, step, max_iter=max_iter)
    # One restart from the optimum with a smaller simplex polishes the
    # piecewise-linear corners the first pass tends to stop short of.
    best, chi2, _ = nelder_mead(objective, best, step * 0.25, max_iter=max_iter)

    params, baseline_level = _unpack(best, initial)
    # Normalise t0 into the first period after the data start so reports
    # from different runs are directly comparable.
    t0 = params.t0_days
    while t0 < time.min():
        t0 += params.period_days
    while t0 - params.period_days >= time.min():
        t0 -= params.period_days
    params = TransitParams(
        period_days=params.period_days, t0_days=float(t0),
        duration_days=params.duration_days, depth=params.depth,
        ingress_fraction=params.ingress_fraction,
        secondary_depth=params.secondary_depth,
        impact_parameter=params.impact_parameter,
    )
    dof = max(len(time) - 6, 1)
    return FitResult(
        params=params, baseline=baseline_level, chi2=float(chi2),
        reduced_chi2=float(chi2 / dof), n_points=len(time),
    )


def initial_from_bls(bls: BLSResult, ingress_fraction: float = 0.12) -> TransitParams:
    """Turn a BLS detection into trapezoid-fit starting parameters."""
    return TransitParams(
        period_days=bls.period_days,
        t0_days=bls.t0_days,
        duration_days=bls.duration_days,
        depth=max(bls.depth, 1e-6),
        ingress_fraction=ingress_fraction,
    )
