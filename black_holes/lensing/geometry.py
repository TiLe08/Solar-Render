"""Cross-check exterior Schwarzschild rays using the first integral."""
from math import asin, degrees, pi, sin, sqrt
from numpy.polynomial.legendre import leggauss

NODES, WEIGHTS = leggauss(48)


def root(fn, lo, hi):
    """Bracketed bisection. The interval must straddle the requested root."""
    left, right = fn(lo), fn(hi)
    if not left * right <= 0:
        raise ValueError("Root outside the supported ray interval")
    for _ in range(60):
        mid = (lo + hi) / 2
        if fn(mid) * left <= 0:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def check(fit, distance, offset):
    """Angles in degrees. Bound both ordinary images including the soft limb."""
    rg = fit["rg_km"]
    ro, ds, rs = distance / rg, fit["distance_km"] / rg, fit["radius_km"] / rg
    if ro <= 4000 or not 0 < rs < ds or offset * rs >= ds:
        raise ValueError("Camera or source outside the exterior model")
    theta = sqrt(4 / ro * ds / (ds + ro))
    shadow = asin(sqrt(27) * sqrt(1 - 2 / ro) / ro)

    def sweep(angle):
        b = ro * sin(angle) / sqrt(1 - 2 / ro)
        u0 = root(lambda z: z*z * (1 - 2*z/b) - 1, 1., 1.5) / b

        def segment(radius):
            # u = u0(1-t²) cancels the turning point singularity analytically.
            limit = sqrt(1 - 1 / (radius * u0))
            t = (NODES + 1) * (limit / 2)
            s = 1 - t*t
            return limit * (WEIGHTS @ ((1 + s - 2*u0*(1 + s + s*s)) ** -.5))

        return segment(ro) + segment(ds)

    angle = root(lambda a: sweep(a) - pi, .85 * theta, 1.15 * theta)
    rho = asin(offset * rs / ds) + asin(1.017 * rs / ds)
    if sweep(.141 * theta) < pi + rho or sweep(6 * theta) > pi - rho:
        raise ValueError("The ray table would clip a lensed image")
    return dict(einstein_deg=degrees(angle), capture_deg=degrees(shadow))
