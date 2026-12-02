"""Normal approximation at p = 1 (Proposition 4, lower bound).

At p = 1 the scores f(r) are 1, -2, 1, 0, 0, ... so the flat layer sum S_1 is integer valued.
For N ~ Poisson(lambda) (and for fixed n) this script computes the exact law of S_1 by
convolution of the independent insertion-rank scores, its Kolmogorov distance d_K to the normal
law with the same mean and variance, and the elementary lattice lower bound
    d_K >= 3 / (8 (4 sigma + 1)),
used in the proof of Proposition 4. It also checks Var(S_1 | n) = 6 H_n - 27/4 (n >= 2).
Run: python check_berry_esseen.py   (exit status 0 means every check passed)
"""
import math
from fractions import Fraction

import numpy as np
from scipy.stats import norm, poisson


def require(condition, message):
    """Explicit check that also runs under python -O (no assert)."""
    if not condition:
        raise SystemExit("CHECK FAILED: " + message)


def kolmogorov_to_normal(values, probs):
    mean = float(np.dot(values, probs))
    var = float(np.dot((values - mean) ** 2, probs))
    sd = math.sqrt(var)
    cdf = np.cumsum(probs)
    before = cdf - probs
    z = norm.cdf((values - mean) / sd)
    dk = float(max(np.max(np.abs(cdf - z)), np.max(np.abs(before - z))))
    return mean, var, dk


def main():
    nmax = 3000
    lam_list = [100.0, 1000.0]
    # dist[k + 2*nmax] = P(S_1 = k | n); start with n = 0: S = 0
    size = 3 * nmax + 1
    dist = np.zeros(size)
    dist[2 * nmax] = 1.0
    values = np.arange(size) - 2 * nmax
    mixtures = {lam: poisson.pmf(0, lam) * dist.copy() for lam in lam_list}
    fixed = {}
    for j in range(1, nmax + 1):
        # insertion rank R_j uniform on {0,...,j-1}; score 1 (r=0), -2 (r=1), 1 (r=2), 0 (r>=3)
        new = np.zeros(size)
        w0 = 1.0 / j
        new[1:] += w0 * dist[:-1]                    # +1
        if j >= 2:
            new[:-2] += w0 * dist[2:]                # -2
        if j >= 3:
            new[1:] += w0 * dist[:-1]                # +1 (r = 2)
        if j >= 4:
            new += (j - 3) / j * dist                # 0
        dist = new
        for lam in lam_list:
            mixtures[lam] += poisson.pmf(j, lam) * dist
        if j in (100, 1000, 3000):
            fixed[j] = dist.copy()
    print("Fixed n, p = 1: exact law of S_1 by convolution")
    print("    n    mean      Var    6H_n-27/4    d_K     d_K*sd   lattice bound")
    for n, d in fixed.items():
        mean, var, dk = kolmogorov_to_normal(values, d)
        H = float(sum(Fraction(1, i) for i in range(1, n + 1)))
        require(abs(mean - 0.5) < 1e-9, "mean 1/2")
        require(abs(var - (6 * H - 27 / 4)) < 1e-7, "variance 6H_n - 27/4")
        bound = 3 / (8 * (4 * math.sqrt(var) + 1))
        require(dk >= bound, "lattice lower bound")
        print(f"{n:6d} {mean:7.4f} {var:9.4f} {6*H-27/4:10.4f} {dk:8.5f} {dk*math.sqrt(var):8.4f} {bound:9.5f}")
    print("Poisson N, p = 1 (lambda = rho V = T)")
    print("  lambda     Var      d_K     d_K*sd   lattice bound")
    for lam in lam_list:
        mass = mixtures[lam].sum()
        require(abs(mass - 1) < 1e-9, "Poisson mass within the computed range")
        mean, var, dk = kolmogorov_to_normal(values, mixtures[lam] / mass)
        bound = 3 / (8 * (4 * math.sqrt(var) + 1))
        require(dk >= bound, "lattice lower bound (Poisson)")
        print(f"{lam:8.0f} {var:9.4f} {dk:8.5f} {dk*math.sqrt(var):8.4f} {bound:9.5f}")
    print("check_berry_esseen: ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
