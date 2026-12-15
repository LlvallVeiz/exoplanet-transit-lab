# API reference (summary)

Full docstrings live in the source; this page is the map.

## Top-level (`exoplanet_transit_lab`)

```python
from exoplanet_transit_lab import (
    TransitParams, LightCurve, BLSResult, FitResult,
    generate_light_curve, transit_model,
    box_least_squares, make_period_grid,
    fit_trapezoid, initial_from_bls,
    detrend_flux, fold_phase, binned_fold,
    get_scenario, analyze_light_curve, render_markdown_report,
    vet_candidate,
)
```

## Key functions

### `generator.generate_light_curve(params, baseline_days=27, cadence_minutes=10, noise_sigma=1e-3, variability_amplitude=0, variability_period_days=6.3, outlier_fraction=0, limb_darkening=None, seed=42, label="synthetic") -> LightCurve`

Synthetic light curve with known ground truth attached. `limb_darkening`
is an optional `(u1, u2)` quadratic pair (approximation, area-preserving).

### `detrend.detrend_flux(time, flux, window_days=1.5) -> ndarray`

Divide out a running-median trend. Run before searching whenever stellar
variability is present.

### `bls.make_period_grid(min_period, max_period, baseline, min_duty_cycle=0.01, oversample=1.0) -> ndarray`

Frequency-uniform trial periods; step set so folded phase drift stays
below half the narrowest duty cycle.

### `bls.box_least_squares(time, flux, flux_err=None, periods=None, duration_fractions=(0.01, 0.02, 0.035, 0.05, 0.08), n_bins=400) -> BLSResult`

Binned BLS search. `BLSResult` carries period, t0, duration, depth,
power, SNR, SDE, signal residue, and the full periodogram arrays.

### `fit.fit_trapezoid(time, flux, flux_err, initial: TransitParams) -> FitResult`

Nelder-Mead weighted-least-squares refinement of period, t0, duration,
depth, ingress fraction, and baseline. `fit.initial_from_bls(bls)`
builds the starting point from a detection.

### `uncertainty.bootstrap_uncertainties(time, flux, flux_err, fit, n_bootstrap=40, seed=1234) -> dict`

Residual-bootstrap 1-sigma / p16 / p84 per parameter.
`covariance_uncertainties(...)` is the linearised cross-check.

### `vetting.vet_candidate(time, flux, sigma_point, params, snr) -> dict`

Odd-even depth test, secondary-eclipse check, V-shape check, and a
combined verdict. Individual tests are also exposed as
`odd_even_test` / `secondary_eclipse_test`.

### `snr.transit_snr(depth, sigma_point, n_in_transit)`, `snr.expected_snr(...)`, `snr.measured_snr(...)`

Analytic forecast and empirical measurement of detection SNR.

### `report.analyze_light_curve(curve, min_period_days=0.5, max_period_days=None, min_duty_cycle=0.02, detrend_window_days=1.5, n_bootstrap=40) -> dict`

The full pipeline: detrend → BLS → fit → bootstrap → SNR → vetting →
report dict (JSON-serialisable). `render_markdown_report(report)` and
`summarise_report(report)` format it.

### `scenarios.get_scenario(name) -> Scenario`

`hot_jupiter`, `super_earth`, `eclipsing_binary`, `noise_only`.
`scenario.build(seed_offset=0)` returns the `LightCurve`; the scenario
also carries the recommended search range and minimum duty cycle.

### `io.save_light_curve_csv / load_light_curve_csv / save_json / load_json`

CSV columns: `time_days,flux,flux_err`.
