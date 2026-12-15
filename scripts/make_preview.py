"""Generate assets/preview.png from a real hot-Jupiter pipeline run.

Panels: detrended synthetic light curve with trapezoid fit, phase-folded
transit with binned data, and the BLS periodogram with detected vs
injected period markers.  Every number in the figure comes from the run
itself; nothing is hard-coded.

    python3 scripts/make_preview.py
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from exoplanet_transit_lab.bls import box_least_squares, make_period_grid  # noqa: E402
from exoplanet_transit_lab.detrend import detrend_flux  # noqa: E402
from exoplanet_transit_lab.fit import fit_trapezoid, initial_from_bls  # noqa: E402
from exoplanet_transit_lab.models import LightCurve  # noqa: E402
from exoplanet_transit_lab.plotting import save_preview_png  # noqa: E402
from exoplanet_transit_lab.scenarios import get_scenario  # noqa: E402


def main() -> int:
    scenario = get_scenario("hot_jupiter")
    curve = scenario.build()
    flux = detrend_flux(curve.time_days, curve.flux)
    periods = make_period_grid(
        scenario.search_min_period, scenario.search_max_period,
        curve.baseline_days, min_duty_cycle=scenario.search_min_duty_cycle)
    bls = box_least_squares(curve.time_days, flux, curve.flux_err,
                            periods=periods)
    fit = fit_trapezoid(curve.time_days, flux, curve.flux_err,
                        initial_from_bls(bls))
    detrended = LightCurve(
        time_days=curve.time_days, flux=flux, flux_err=curve.flux_err,
        truth=curve.truth, label=curve.label, meta=curve.meta)
    out_path = ROOT / "assets" / "preview.png"
    save_preview_png(detrended, bls, fit.params, out_path,
                     baseline=fit.baseline)
    print(f"wrote {out_path} ({out_path.stat().st_size} bytes)")
    print(f"BLS period {bls.period_days:.5f} d (injected "
          f"{curve.truth.period_days:.4f} d), SDE {bls.sde:.1f}, "
          f"SNR {bls.snr:.1f}")
    print(f"fit depth {fit.params.depth*1e6:.0f} ppm "
          f"(injected {curve.truth.depth*1e6:.0f} ppm), "
          f"Rp/Rs {fit.params.rp_rs:.4f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
