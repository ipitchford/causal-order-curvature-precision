"""Cross-scale covariance and the cost of three-scale bias correction (Theorem 10, Remark 11).

C_ij = 96 (r_i r_j)^4 / (r_i + r_j)^5 is the limiting covariance of the operators at scales r_i K
(divided by phi(x)^2 K^3 log T / rho).  For ratios (c^2, c, 1) the weights w solve
    sum w = 1,  sum w / r = 0,  sum w log(r) / r = 0,
which cancel the K^{-1} and K^{-1} log K bias terms.  The script checks the exact rational value
w^T C w = 156361541/5400000 at c = 1/2 and tabulates w^T C w for other c, together with the two
coefficients sum w/r^2 and sum w log(r)/r^2 that multiply the surviving K^{-2} bias terms.
Run: python check_multiscale.py   (exit status 0 means every check passed)
"""
from fractions import Fraction

import mpmath as mp


def require(condition, message):
    """Explicit check that also runs under python -O (no assert)."""
    if not condition:
        raise SystemExit("CHECK FAILED: " + message)


def C(a, b):
    return 96 * (a * b) ** 4 / (a + b) ** 5


def main():
    # exact check at the paper's ratios (1/4, 1/2, 1) with weights (1, -4, 4)
    r = [Fraction(1, 4), Fraction(1, 2), Fraction(1)]
    w = [Fraction(1), Fraction(-4), Fraction(4)]
    require(sum(w) == 1, "weights sum to one")
    require(sum(wi / ri for wi, ri in zip(w, r)) == 0, "K^-1 cancellation")
    # sum w log(r)/r = log 2 * (-1*4 + 4*2*... ) checked symbolically: coefficients of log 2
    require(sum(wi * k / ri for wi, ri, k in zip(w, r, (-2, -1, 0))) == 0, "K^-1 log K cancellation")
    q = sum(wi * wj * C(ri, rj) for wi, ri in zip(w, r) for wj, rj in zip(w, r))
    require(q == Fraction(156361541, 5400000), "w^T C w exact value")
    require(C(Fraction(1), Fraction(1)) == 3, "single-scale multiplier 3")
    print(f"c = 1/2: w = (1, -4, 4), w^T C w = {q} = {float(q):.6f}, ratio to single scale = {float(q/3):.4f}")
    mp.mp.dps = 30
    print("   c      w^T C w   ratio/3   sum w/r^2   sum w log(r)/r^2")
    for c in ['0.1', '0.2', '0.25', '0.3', '0.4', '0.5', '0.6']:
        c = mp.mpf(c)
        rr = [c * c, c, mp.mpf(1)]
        A = mp.matrix([[1, 1, 1], [1 / x for x in rr], [mp.log(x) / x for x in rr]])
        ww = mp.lu_solve(A, mp.matrix([1, 0, 0]))
        val = sum(ww[i] * ww[j] * C(rr[i], rr[j]) for i in range(3) for j in range(3))
        s2 = sum(ww[i] / rr[i] ** 2 for i in range(3))
        s2l = sum(ww[i] * mp.log(rr[i]) / rr[i] ** 2 for i in range(3))
        if c == mp.mpf('0.5'):
            require(abs(val - mp.mpf(156361541) / 5400000) < mp.mpf(10) ** -20, "c=1/2 agrees with exact value")
        print(f"{float(c):5.2f} {float(val):11.4f} {float(val/3):8.3f} {float(s2):11.3f} {float(s2l):14.3f}")
    print("check_multiscale: ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
