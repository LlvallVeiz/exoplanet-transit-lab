# Architecture

## Pipeline

```
scenarios.py ──► generator.py ──► detrend.py ──► bls.py ──► fit.py
 (recipes)       (synthetic LC)   (flatten)     (search)   (refine)
                                                              │
              report.py ◄── vetting.py ◄── uncertainty.py ◄───┘
              (JSON/MD)     (odd-even,      (bootstrap)
                             secondary,
                             V-shape)
```

`report.analyze_light_curve` is the single orchestration entry point used
by the CLI, the examples, and the tests, so every quoted number comes
from the same code path.

## Module map

| Module | Responsibility |
| --- | --- |
| `constants.py` | IAU radii, ppm conversion, Rp/Rs scale translation |
| `models.py` | `TransitParams`, `LightCurve`, `BLSResult`, `FitResult` dataclasses |
| `generator.py` | Trapezoid + limb-darkening-approximation synthetic light curves |
| `detrend.py` | Running-median flattening of stellar variability |
| `folding.py` | Phase folding, binned folded curves, epoch indexing |
| `bls.py` | Binned Box Least Squares search (Kovács et al. 2002) from scratch |
| `fit.py` | Nelder-Mead trapezoid refinement on unbinned data |
| `uncertainty.py` | Residual bootstrap + linearised covariance |
| `snr.py` | Analytic and measured transit SNR |
| `vetting.py` | Odd-even, secondary-eclipse, and V-shape false-positive checks |
| `scenarios.py` | Named ground-truth recipes (hot Jupiter, super-Earth, EB, noise) |
| `report.py` | End-to-end analysis + Markdown/JSON rendering |
| `io.py` | CSV light-curve and JSON report input/output |
| `plotting.py` | Matplotlib preview figure (lazy import; core needs NumPy only) |
| `cli.py` | `generate / detect / fit / report / demo / batch` subcommands |
| `stats.py` | Robust sigma (MAD), outlier clipping, binned means |

## Design decisions

- **NumPy-only core.** Matplotlib is used solely for the preview figure
  and imported lazily, so the numerical pipeline runs anywhere NumPy does.
- **Binned BLS.** Phase-binning (as Kovács et al. suggest for practical
  implementations) plus doubled cumulative sums makes every trial box an
  O(1) subtraction. Cost is O(n_periods × (n_points + n_bins × n_widths))
  with small constants; the trapezoid fit then sharpens parameters on
  unbinned data, so binning resolution does not limit final precision.
- **Explicit period grid.** `make_period_grid` derives the frequency step
  from the narrowest duty cycle searched (phase drift < q/2 across the
  baseline), exposing the real cost driver of transit searches instead of
  hiding it behind a magic oversampling factor.
- **Ground truth travels with the data.** `LightCurve.truth` carries the
  injected parameters, and reports include a recovery comparison. Since
  every data set is synthetic, honest recovery numbers are the product.
- **Fixed seeds everywhere.** Scenarios, bootstrap, and examples are
  deterministic; README numbers are copied from real runs and can be
  reproduced byte-for-byte.
- **No SciPy.** The optimiser (Nelder-Mead), robust statistics, and
  bootstrap are implemented directly — fewer dependencies, and the
  algorithms stay readable as teaching material.
