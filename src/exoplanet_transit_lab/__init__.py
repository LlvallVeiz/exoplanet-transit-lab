"""Exoplanet Transit Lab: synthetic light curves, BLS search, fitting, vetting.

A from-scratch, NumPy-only pipeline for learning and demonstrating how
transit surveys detect planets: generate a synthetic light curve with
known ground truth, find the period with Box Least Squares, refine a
trapezoid model, estimate uncertainties by bootstrap, and run classic
false-positive vetting checks.  All data are synthetic.
"""

from .bls import box_least_squares, make_period_grid
from .detrend import detrend_flux
from .fit import fit_trapezoid, initial_from_bls
from .folding import binned_fold, fold_phase
from .generator import generate_light_curve, transit_model
from .models import BLSResult, FitResult, LightCurve, TransitParams
from .report import analyze_light_curve, render_markdown_report
from .scenarios import get_scenario
from .vetting import vet_candidate

__version__ = "1.0.0"

__all__ = [
    "BLSResult", "FitResult", "LightCurve", "TransitParams",
    "analyze_light_curve", "binned_fold", "box_least_squares", "detrend_flux",
    "fit_trapezoid", "fold_phase", "generate_light_curve", "get_scenario",
    "initial_from_bls", "make_period_grid", "render_markdown_report",
    "transit_model", "vet_candidate", "__version__",
]
