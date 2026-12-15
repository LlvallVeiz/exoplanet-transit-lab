"""Typed data containers shared by the generator, search, and fitting code."""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field

import numpy as np


@dataclass(frozen=True)
class TransitParams:
    """Ground-truth / model parameters of one periodic transit signal.

    Attributes
    ----------
    period_days: orbital period P.
    t0_days: epoch of one transit centre (same time system as the data).
    duration_days: total transit duration T14 (first to fourth contact).
    depth: fractional flux loss at flat bottom, (Rp/Rs)^2 for a dark planet
        on a uniform disc.
    ingress_fraction: ingress (and egress) duration as a fraction of
        ``duration_days``; 0 gives a pure box, 0.5 a triangle (grazing).
    secondary_depth: fractional depth of a secondary eclipse half an orbit
        after the primary (0 for an idealised planet in reflected light).
    impact_parameter: chord offset b in stellar radii, used only by the
        optional limb-darkening approximation in the generator.
    """

    period_days: float
    t0_days: float
    duration_days: float
    depth: float
    ingress_fraction: float = 0.12
    secondary_depth: float = 0.0
    impact_parameter: float = 0.2

    def __post_init__(self) -> None:
        if self.period_days <= 0:
            raise ValueError("period_days must be positive")
        if not 0 < self.duration_days < self.period_days:
            raise ValueError("duration_days must be in (0, period_days)")
        if not 0 <= self.depth < 1:
            raise ValueError("depth must be in [0, 1)")
        if not 0 <= self.ingress_fraction <= 0.5:
            raise ValueError("ingress_fraction must be in [0, 0.5]")
        if not 0 <= self.secondary_depth < 1:
            raise ValueError("secondary_depth must be in [0, 1)")

    @property
    def rp_rs(self) -> float:
        """Radius ratio implied by the depth, sqrt(depth)."""
        return math.sqrt(self.depth)

    @property
    def duty_cycle(self) -> float:
        """Fraction of the orbit spent in transit, q = T14 / P."""
        return self.duration_days / self.period_days

    def to_dict(self) -> dict:
        data = asdict(self)
        data["rp_rs"] = self.rp_rs
        data["duty_cycle"] = self.duty_cycle
        return data


@dataclass
class LightCurve:
    """A synthetic (or loaded) photometric time series.

    ``truth`` carries the injected parameters when the curve was generated
    by this package; it is ``None`` for data loaded from disk.  Every curve
    produced here is synthetic and must never be presented as a real
    observation.
    """

    time_days: np.ndarray
    flux: np.ndarray
    flux_err: np.ndarray
    truth: TransitParams | None = None
    label: str = "synthetic"
    meta: dict = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.time_days = np.asarray(self.time_days, dtype=float)
        self.flux = np.asarray(self.flux, dtype=float)
        self.flux_err = np.asarray(self.flux_err, dtype=float)
        if not (len(self.time_days) == len(self.flux) == len(self.flux_err)):
            raise ValueError("time, flux, and flux_err must have equal length")
        if len(self.time_days) < 10:
            raise ValueError("light curve needs at least 10 points")

    def __len__(self) -> int:
        return len(self.time_days)

    @property
    def baseline_days(self) -> float:
        return float(self.time_days.max() - self.time_days.min())

    @property
    def cadence_minutes(self) -> float:
        return float(np.median(np.diff(np.sort(self.time_days))) * 1440.0)


@dataclass(frozen=True)
class BLSResult:
    """Best box-least-squares detection plus the full periodogram."""

    period_days: float
    t0_days: float
    duration_days: float
    depth: float
    power: float          # peak periodogram power (SNR^2 of the best box)
    snr: float            # sqrt(power)
    sde: float            # signal detection efficiency of the peak
    signal_residue: float # Kovacs et al. SR statistic at the peak
    periods: np.ndarray = field(repr=False)
    powers: np.ndarray = field(repr=False)

    @property
    def rp_rs(self) -> float:
        return math.sqrt(max(self.depth, 0.0))

    def to_dict(self) -> dict:
        return {
            "period_days": self.period_days,
            "t0_days": self.t0_days,
            "duration_days": self.duration_days,
            "depth": self.depth,
            "rp_rs": self.rp_rs,
            "power": self.power,
            "snr": self.snr,
            "sde": self.sde,
            "signal_residue": self.signal_residue,
            "n_periods_searched": int(len(self.periods)),
        }


@dataclass(frozen=True)
class FitResult:
    """Trapezoid-model fit result with optional bootstrap uncertainties."""

    params: TransitParams
    baseline: float
    chi2: float
    reduced_chi2: float
    n_points: int
    uncertainties: dict = field(default_factory=dict)

    def to_dict(self) -> dict:
        return {
            "params": self.params.to_dict(),
            "baseline": self.baseline,
            "chi2": self.chi2,
            "reduced_chi2": self.reduced_chi2,
            "n_points": self.n_points,
            "uncertainties": self.uncertainties,
        }
