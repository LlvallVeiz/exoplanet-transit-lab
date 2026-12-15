# User guide

## Setup

Requires Python 3.10+ and NumPy. Matplotlib is only needed for the
preview figure.

```bash
pip install -r requirements.txt   # numpy, matplotlib
```

No installation step is required to run the code: put `src/` on
`PYTHONPATH`, or install the package with `pip install .`.

## Quick start

```bash
# All four scenarios end to end (hot Jupiter, super-Earth,
# eclipsing binary, noise-only control)
PYTHONPATH=src python3 -m exoplanet_transit_lab demo

# One scenario, full JSON + Markdown report
PYTHONPATH=src python3 -m exoplanet_transit_lab report \
    --scenario eclipsing_binary --out-dir /tmp/out

# Generate a synthetic light curve CSV, then search it back
PYTHONPATH=src python3 -m exoplanet_transit_lab generate \
    --scenario super_earth --out /tmp/lc.csv
PYTHONPATH=src python3 -m exoplanet_transit_lab detect --input /tmp/lc.csv

# Repeat scenarios over different noise seeds
PYTHONPATH=src python3 -m exoplanet_transit_lab batch --seeds 5

# Worked examples with saved outputs
python3 examples/hot_jupiter_demo.py
python3 scripts/run_all_examples.py   # refreshes examples/outputs/demo_summary.txt
python3 scripts/make_preview.py       # refreshes assets/preview.png
```

## CLI reference

| Command | What it does |
| --- | --- |
| `generate --scenario NAME --out FILE` | Write a synthetic light curve CSV (time_days, flux, flux_err) |
| `detect [--scenario NAME \| --input CSV]` | Detrend + BLS search; prints detection JSON |
| `fit [--scenario NAME \| --input CSV]` | BLS + trapezoid refinement; prints fit JSON |
| `report --scenario NAME --out-dir DIR [--bootstrap N]` | Full pipeline; writes `<name>_report.json/.md` |
| `demo [--bootstrap N]` | All four scenarios, one headline line each |
| `batch --seeds N [--bootstrap N]` | Planet/EB scenarios repeated over seed offsets |

Scenarios: `hot_jupiter`, `super_earth`, `eclipsing_binary`, `noise_only`.
`--seed-offset` shifts a scenario's noise seed for repeatability studies.

## Using the library

```python
import sys
sys.path.insert(0, "src")

from exoplanet_transit_lab import get_scenario, analyze_light_curve

scenario = get_scenario("super_earth")
report = analyze_light_curve(
    scenario.build(),
    min_period_days=scenario.search_min_period,
    max_period_days=scenario.search_max_period,
    min_duty_cycle=scenario.search_min_duty_cycle,
    n_bootstrap=40,
)
print(report["bls"]["period_days"], report["vetting"]["verdict"])
```

Or build a custom signal:

```python
from exoplanet_transit_lab import TransitParams, generate_light_curve
from exoplanet_transit_lab.detrend import detrend_flux
from exoplanet_transit_lab.bls import box_least_squares, make_period_grid

params = TransitParams(period_days=5.2, t0_days=0.7, duration_days=0.14,
                       depth=0.003, ingress_fraction=0.1)
curve = generate_light_curve(params, baseline_days=40, noise_sigma=8e-4,
                             variability_amplitude=3e-4, seed=1)
flux = detrend_flux(curve.time_days, curve.flux)
periods = make_period_grid(1.0, 15.0, curve.baseline_days,
                           min_duty_cycle=0.02)
result = box_least_squares(curve.time_days, flux, curve.flux_err,
                           periods=periods)
print(result.period_days, result.sde, result.snr)
```

## Reading a report

- **BLS period / SDE / SNR** — the search result. SDE ≳ 7 and SNR ≳ 7
  are the usual "worth a second look" regime (Kovács et al. 2002).
- **Fit depth / Rp/Rs** — trapezoid refinement on unbinned data;
  Rp/Rs = sqrt(depth).
- **Bootstrap sigmas** — parameter spread over residual resamples.
- **Vetting verdict** — `planet_candidate_synthetic`,
  `false_positive_suspect`, or `inconclusive_low_snr`, with the
  odd-even / secondary-eclipse numbers behind it.
- **Ground-truth recovery** — present for synthetic scenarios; the
  difference between injected and recovered parameters.

Every report carries the synthetic-data disclaimer. Nothing produced by
this project is a real exoplanet detection.
