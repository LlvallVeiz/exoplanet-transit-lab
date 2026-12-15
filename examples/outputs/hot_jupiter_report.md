# Transit analysis report: hot_jupiter

> Synthetic light curve generated in-repo; not a real exoplanet detection.

## Data

- Points: 3889
- Baseline: 27 d, cadence 10 min
- Per-point noise: 1000 ppm

## BLS detection

- Period: 3.5262206 d (1662 trial periods)
- Duration: 0.12342 d, depth 9982.64 ppm
- SNR: 117.16, SDE: 12.645, signal residue: 0.0018787

## Trapezoid fit

- Period: 3.52376061 d
- Epoch t0: 1.3111876 d
- Duration T14: 0.160881 d
- Depth: 10296.94 ppm (Rp/Rs = 0.10147)
- Ingress fraction: 0.154
- Reduced chi-square: 1.0679

Bootstrap uncertainties (40 resamples):

- sigma(period) = 0.0001816 d
- sigma(depth) = 103.84 ppm
- sigma(Rp/Rs) = 0.000511

## Vetting

- Verdict: **planet_candidate_synthetic**
- Odd-even depth difference: 0.7534 sigma (1.259% relative)
- Secondary eclipse: 0.59 sigma, 0.5366% of primary depth

## Ground-truth recovery (synthetic injection)

- Injected period 3.524 d, depth 10000 ppm, duration 0.16 d
- Period error: -0.0002394 d
- Depth error: 296.94 ppm
- Duration error: 0.0008814 d
