"""Physical constants and unit helpers used across the lab.

Only a handful of constants are needed: the analysis works in relative
flux, days, and the dimensionless radius ratio Rp/Rs.  The constants here
exist so example code can translate a recovered Rp/Rs into an approximate
physical radius for a Sun-like host without hard-coding magic numbers.
"""

# IAU 2015 nominal solar radius / Jupiter radius / Earth radius, in metres.
R_SUN_M = 6.957e8
R_JUPITER_M = 7.1492e7
R_EARTH_M = 6.371e6

MINUTES_PER_DAY = 1440.0
PPM = 1.0e-6  # one part per million of relative flux


def rp_rs_to_earth_radii(rp_rs: float, stellar_radius_solar: float = 1.0) -> float:
    """Convert a radius ratio to planet radii in Earth radii.

    Assumes the host radius is ``stellar_radius_solar`` solar radii.
    This is a scale translation only; the synthetic data in this project
    do not describe any real star or planet.
    """
    return rp_rs * stellar_radius_solar * R_SUN_M / R_EARTH_M


def rp_rs_to_jupiter_radii(rp_rs: float, stellar_radius_solar: float = 1.0) -> float:
    """Convert a radius ratio to planet radii in Jupiter radii."""
    return rp_rs * stellar_radius_solar * R_SUN_M / R_JUPITER_M


def depth_to_ppm(depth: float) -> float:
    """Express a relative-flux transit depth in parts per million."""
    return depth / PPM
