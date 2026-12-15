# Examples

Each example runs the full pipeline (detrend → BLS → trapezoid fit →
bootstrap → vetting) on one synthetic scenario with a fixed seed, so the
output is exactly reproducible.

| Script | Scenario | What it demonstrates |
| --- | --- | --- |
| `hot_jupiter_demo.py` | 1% depth, P = 3.524 d | Unambiguous detection; saves `outputs/hot_jupiter_report.{md,json}` |
| `super_earth_demo.py` | 400 ppm depth, P = 9.87 d | Low-SNR detection (forecast SNR 9.9, BLS SNR 9.1); detrending is essential |
| `eclipsing_binary_demo.py` | True P = 6.214 d, eclipses 2.5% / 1.6% | BLS finds P/2; odd-even test flags it at 53.7 sigma |

Run one:

```bash
python3 examples/hot_jupiter_demo.py
```

Run all three and refresh the saved combined output:

```bash
python3 scripts/run_all_examples.py
```

`outputs/demo_summary.txt` is the verbatim stdout of the three scripts
from the latest run; the numbers in the top-level README are copied from
it. All data are synthetic — no real planets are involved.
