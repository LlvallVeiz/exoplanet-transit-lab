# Changelog

## 1.0.0

- Synthetic transit light-curve generator: trapezoid model, optional
  quadratic limb-darkening approximation (area-preserving), sinusoidal
  stellar variability, Gaussian noise, outliers, secondary eclipses.
- Running-median detrending so stellar variability cannot masquerade as
  a broad transit during the search.
- Box Least Squares period search implemented from scratch (binned
  folded light curve, cumulative-sum box scoring, SR/SNR/SDE statistics)
  following Kovács, Zucker & Mazeh (2002).
- Trapezoid parameter refinement by from-scratch Nelder-Mead weighted
  least squares; residual-bootstrap and linearised-covariance
  uncertainties.
- False-positive vetting: odd-even depth test, secondary-eclipse check,
  V-shape check, combined verdict.
- Four ground-truth scenarios (hot Jupiter, super-Earth, eclipsing
  binary, noise-only control), CLI
  (`generate/detect/fit/report/demo/batch`), Markdown/JSON reports,
  worked examples with saved outputs, preview figure, and a 57-test
  stdlib-unittest suite.
