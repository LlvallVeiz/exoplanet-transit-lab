# Research notes: exoplanet transit detection

This project re-implements, from scratch and at teaching scale, the core
signal-processing chain used by transit surveys such as Kepler and TESS.
This document records the background theory and the sources each design
choice is based on. **All data in this repository are synthetic**; the
papers below describe the real methods and missions that inspired it.

## 1. The transit signal

When a planet crosses the disc of its host star, the relative flux drops
by approximately

    depth = (Rp / Rs)^2

for a dark planet on a uniformly bright disc, so the depth directly
measures the planet-to-star radius ratio. The total duration T14 (first
to fourth contact), the flat-bottom duration, the ingress/egress time,
and the period together constrain the impact parameter, the scaled
semi-major axis a/Rs, and — remarkably — the mean stellar density from
the light curve alone. Seager & Mallén-Ornelas (2003) showed this system
has a unique solution under circular-orbit, negligible-limb-darkening
assumptions, and gave the quick-estimate equations still used for first
looks at candidates.

Real stars are limb-darkened: the disc centre is brighter than the edge,
so transit bottoms are rounded rather than flat. Mandel & Agol (2002)
derived the analytic light curves for quadratic (and other) limb-darkening
laws that production fitting codes evaluate. This lab uses a trapezoid
plus a normalised quadratic limb-darkening *approximation* along the
transit chord (see `generator.py`); it reproduces the rounded shape and
preserves transit area, but it is not a substitute for the exact
Mandel & Agol integration when fitting real photometry.

Winn (2010) is the standard review of transit geometry, observables, and
the degeneracies between them, and is the best single background read
for this codebase.

## 2. Searching: Box Least Squares

A transit is, to first order, a periodic box: brief dips occupying a
small duty cycle q = T14/P of the orbit. Kovács, Zucker & Mazeh (2002)
introduced the Box-fitting Least Squares (BLS) algorithm, which fits
exactly that two-level step function to the phase-folded light curve over
a grid of trial periods, durations, and phases, and scores each box with
the Signal Residue

    SR = |s| / sqrt(r (1 - r)),

where s is the weighted sum of mean-subtracted flux inside the box and r
is the in-box weight fraction. Their key result is that detectability is
governed by the effective signal-to-noise ratio — depth divided by the
uncertainty of the in-transit mean — and that a value above roughly 6
yields a reliable detection. This lab reports both SR and an SNR-like
power, (depth/sigma_depth)^2, plus the Signal Detection Efficiency
(SDE): the peak power's height above the periodogram mean in units of
the periodogram scatter.

Two practical points from the original paper are implemented literally
here: the folded curve is divided into phase bins before box sums are
evaluated (with cumulative sums making every box an O(1) subtraction),
and the frequency grid must be fine enough that phase drift across the
baseline does not smear the transit — df ≲ q/(2T). The second point is
why narrow transits on long baselines dominate the compute cost of any
BLS search; `make_period_grid` makes that trade-off explicit.

Production implementations (e.g. the fast BLS of Hartman & Bakos and the
version in Astropy) add likelihood-based scoring, duration grids tied to
stellar density priors, and C-speed loops. The pure-NumPy binned version
here is deliberately transparent instead: every statistic can be traced
to the equations above.

## 3. Why detrending comes first

Stellar variability (spots, rotation, granulation) and instrumental
trends produce slow flux wander whose troughs look like very broad,
shallow transits. Kepler's pipeline (Borucki et al. 2010 describe the
mission and its first results) therefore flattens each light curve
before searching. This lab uses a running-median filter with a 1.5 d
window — much longer than any transit duration searched, so in-transit
points are always a minority inside a window and the median tracks the
out-of-transit level. The super-Earth example demonstrates the failure
mode concretely: without detrending, BLS prefers the 11 d variability
trough over the true 400 ppm, 9.87 d transit.

## 4. Fitting and uncertainties

BLS returns a period, epoch, duration, and depth that are already close;
refinement fits a trapezoid model (period, t0, T14, depth, ingress
fraction, baseline) to the unbinned data by weighted least squares. The
optimiser is a from-scratch Nelder-Mead simplex, chosen because the
trapezoid model is piecewise linear and its gradients are discontinuous
at the contact points.

Uncertainties come from a residual bootstrap: resample the fit residuals,
add them back to the model, refit, and measure the parameter spread.
This captures the period/epoch correlation that diagonal error bars
miss. A linearised Jacobian covariance is provided as a fast cross-check.

## 5. Vetting false positives

Most transit-like signals in real surveys are not planets. The classic
photometric checks implemented here are:

- **Odd-even depth test.** An eclipsing binary with unequal primary and
  secondary eclipses is frequently detected at half its true period,
  because folding both eclipses together can beat folding the primary
  alone. Alternating transits then have different depths — a signature
  no planet produces. The `eclipsing_binary` scenario is built to
  trigger exactly this: BLS reports 3.107 d (half of 6.214 d) and the
  odd-even depths differ by 53.7 sigma.
- **Secondary eclipse check.** A deep dip half an orbit after transit
  means the companion emits or reflects far too much light to be a
  planet in the optical, or is a second star.
- **V-shape check.** A very long ingress fraction indicates a grazing or
  blended eclipsing binary rather than a small planet crossing the disc.

Centroid/difference-image vetting, radial-velocity follow-up, and
statistical validation are how real candidates are confirmed; they need
pixel data or spectroscopy and are out of scope here.

## 6. SNR scaling

Detection SNR scales as depth/sigma_point × sqrt(N_in-transit points).
Doubling the baseline or halving the cadence each gain sqrt(2). The
super-Earth scenario (400 ppm, 350 ppm noise, 80 d, 20 min cadence) has
an analytic forecast SNR of 9.9 and a measured BLS SNR of 9.1 — close to
the Kovács et al. threshold regime, which is the point of the exercise.
The test suite verifies the sqrt(N) scaling directly.

## References

- Kovács, G., Zucker, S., & Mazeh, T. (2002). "A box-fitting algorithm in
  the search for periodic transits." *Astronomy & Astrophysics*, 391,
  369–377. https://doi.org/10.1051/0004-6361:20020802
  (preprint: https://arxiv.org/abs/astro-ph/0206099)
- Mandel, K., & Agol, E. (2002). "Analytic Light Curves for Planetary
  Transit Searches." *The Astrophysical Journal*, 580, L171–L175.
  https://arxiv.org/abs/astro-ph/0210099
- Seager, S., & Mallén-Ornelas, G. (2003). "A Unique Solution of Planet
  and Star Parameters from an Extrasolar Planet Transit Light Curve."
  *The Astrophysical Journal*, 585, 1038–1055.
  https://doi.org/10.1086/346105
  (preprint: https://arxiv.org/abs/astro-ph/0206228)
- Borucki, W. J., et al. (2010). "Kepler Planet-Detection Mission:
  Introduction and First Results." *Science*, 327, 977–980.
  https://doi.org/10.1126/science.1185402
- Winn, J. N. (2010). "Exoplanet Transits and Occultations." In
  *Exoplanets* (Univ. of Arizona Press), arXiv:1001.2010.
  https://arxiv.org/abs/1001.2010
