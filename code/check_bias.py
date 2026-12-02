"""Check the curved logarithmic bias by direct finite-density integration.

Uses a polynomial curved metric and a field with mixed and nonzero axis terms.
The quadrature evaluates the original mean, independently of the bias expansion.
"""
import math

import numpy as np
from numpy.polynomial.legendre import leggauss


def require(condition, message="check failed"):
    """Explicit check that also runs under python -O (no assert)."""
    if not condition:
        raise SystemExit("CHECK FAILED: " + message)

CURVATURE_TERMS = (0.6, -0.2, 0.3, 0.4)
FIELD_TERMS = (1.0, 0.7, -0.4, 1.1, -0.8)


def exact_mean_quadrature(density, order):
    # s=density*u*v and r=-log(u)/log(density/s).
    nodes, weights = leggauss(order)
    r = ((nodes + 1.0) / 2)[None, :]
    radial_weight = weights[None, :] / 2
    pieces = []
    # z=log(s) flattens the integrable logarithm at the origin.
    for left, right in zip((-80, -30, -15, -7, -3, 0, 2, 4),
                           (-30, -15, -7, -3, 0, 2, 4, 5)):
        z = ((left + right + nodes * (right - left)) / 2)[:, None]
        s = np.exp(z)
        log_range = np.log(density) - z
        u = np.exp(-log_range * r)
        v = np.exp(-log_range * (1-r))
        a, b, c, e = CURVATURE_TERMS
        field_0, field_u, field_v, field_uv, field_22 = FIELD_TERMS
        product = s / density
        h = 1+product*(a+b*u+c*v+e*product)
        volume_argument = s*(1+product*(a/4+b*u/6+c*v/6+e*product/9))
        field = field_0 + field_u*u + field_v*v + field_uv*product + field_22*product**2
        kernel = np.exp(-volume_argument)*(1-2*volume_argument+volume_argument**2/2)
        integrand = s * log_range * np.sum(radial_weight*h*field*kernel, axis=1)[:, None]
        pieces.append(np.sum(weights[:, None]*integrand)*(right-left)/2)
    return density*(-2*FIELD_TERMS[0]+4*math.fsum(pieces))


def verify():
    a, b, c, e = CURVATURE_TERMS
    field_0, field_u, field_v, field_uv, field_22 = FIELD_TERMS
    target = -2*field_uv - a*field_0
    predicted = (8*field_22 + 2*a*field_uv + 4*(b*field_v+c*field_u)
                 + (16*e/3-3*a*a)*field_0)
    print(f"Continuum target {target:.9f}, logarithmic coefficient {predicted:.9f}")
    print("K     finite mean          log-bias slope to 2K    quadrature-order discrepancy")
    for density in (256, 512, 1024, 2048, 4096, 8192, 16384):
        low = exact_mean_quadrature(density, 48)
        mean = exact_mean_quadrature(density, 72)
        next_mean = exact_mean_quadrature(2*density, 72)
        slope = density*(2*(next_mean-target)-(mean-target))/math.log(2)
        print(f"{density:5d} {mean:19.12f} {slope:20.9f} {abs(low-mean):23.2e}")
    require(abs(slope-predicted) < 0.005, 'abs(slope-predicted) < 0.005')


if __name__ == '__main__':
    verify()
