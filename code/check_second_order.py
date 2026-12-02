"""Second-order variance term for the flat constant field (Proposition 5).

Checks, with 40-digit arithmetic, that the constant
    b = int_0^1 G2(t)/t dt + int_1^inf (G2(t)-3/16)/t dt - int_0^inf (G1(t)/t)^2 dt
equals -13/64 + (3/16)(gamma + log 2), so beta = 16 b / 3 = gamma + log 2 - 13/12.
Then evaluates the EXACT Poisson-mixture variance Var(S_1) = E W_N + Var M_N of the
flat layer sum (Section 4) for several (p, T) and compares
    Var(B1) / (3 K^2 p log T)          (leading term only)
    Var(B1) / (3 K^2 p (log T + beta))  (with the second-order term)
Run: python check_second_order.py      (exit status 0 means every check passed)
"""
import math
import sys

import mpmath as mp
import numpy as np
from scipy.stats import poisson


def require(condition, message):
    """Explicit check that also runs under python -O (no assert)."""
    if not condition:
        raise SystemExit("CHECK FAILED: " + message)


def constant_b():
    mp.mp.dps = 40
    E = mp.e
    G1 = lambda t: t * (2 - t) * E**(-t) / 2
    G2 = lambda t: (-t**4 / 8 + 3 * t**3 / 4 - 11 * t**2 / 8 + 5 * t / 8 - mp.mpf(3) / 16) * E**(-2 * t) + mp.mpf(3) / 16
    # G2 is the closed form of int_0^t F(s)^2 ds, F(s) = e^{-s}(1-2s+s^2/2); verify it at two points
    F = lambda s: E**(-s) * (1 - 2 * s + s**2 / 2)
    for t in (mp.mpf('0.7'), mp.mpf(5)):
        require(abs(mp.quad(lambda s: F(s)**2, [0, t]) - G2(t)) < mp.mpf(10)**-30, "closed form of G2")
        require(abs(mp.quad(F, [0, t]) - G1(t)) < mp.mpf(10)**-30, "closed form of G1")
    I1 = mp.quad(lambda t: G2(t) / t, [0, 1])
    I2 = mp.quad(lambda t: (G2(t) - mp.mpf(3) / 16) / t, [1, 10, 40, mp.inf])
    I3 = mp.quad(lambda t: (G1(t) / t)**2, [0, 1, 10, mp.inf])
    b = I1 + I2 - I3
    closed = -mp.mpf(13) / 64 + mp.mpf(3) / 16 * (mp.euler + mp.log(2))
    require(abs(b - closed) < mp.mpf(10)**-30, "b closed form")
    beta = 16 * b / 3
    require(abs(beta - (mp.euler + mp.log(2) - mp.mpf(13) / 12)) < mp.mpf(10)**-30, "beta closed form")
    return b, beta


def exact_variance(p, T):
    """Exact Var(S_1) for N ~ Poisson(lambda), lambda = T/p, flat diamond (tip excluded)."""
    lam = T / p
    nmax = int(lam + 12 * math.sqrt(lam) + 50)
    q = 1.0 - p
    r = np.arange(nmax)
    # f_p(r) = q^r - 2 p r q^(r-1) + p^2 C(r,2) q^(r-2); evaluated stably via logs for p<1
    with np.errstate(divide="ignore", invalid="ignore"):
        lq = math.log(q)
        f = np.exp(r * lq) * (1 - 2 * p * r / q + p * p * r * (r - 1) / (2 * q * q))
    c1 = np.concatenate(([0.0], np.cumsum(f)))       # c1[j] = sum_{r<j} f(r)
    c2 = np.concatenate(([0.0], np.cumsum(f * f)))
    j = np.arange(1, nmax + 1)
    m = c1[1:] / j
    v = c2[1:] / j - m * m
    W = np.concatenate(([0.0], np.cumsum(v)))         # W[n]
    M = np.concatenate(([0.0], np.cumsum(m)))         # M[n] = E(S_1 | n)
    n = np.arange(nmax + 1)
    w = poisson.pmf(n, lam)
    require(abs(w.sum() - 1) < 1e-9, "Poisson truncation (float summation tolerance 1e-9)")
    w = w / w.sum()
    EW = float(np.dot(w, W))
    EM = float(np.dot(w, M))
    VM = float(np.dot(w, (M - EM) ** 2))
    return EW + VM


def main():
    b, beta = constant_b()
    print(f"b    = {mp.nstr(b, 25)}  = -13/64 + (3/16)(gamma + log 2)")
    print(f"beta = {mp.nstr(beta, 25)}  = gamma + log 2 - 13/12")
    beta = float(beta)
    print()
    print("Exact Poisson-mixture variance of B1 on a flat diamond, K^2 p = K^3/rho units")
    print("   p        T     Var/(3K^2p logT)   Var/(3K^2p(logT+beta))")
    rows = [(1/64, 8.0), (1/100, 100.0), (1/1000, 100.0), (1/1000, 1000.0), (1/10000, 1000.0)]
    worst = 0.0
    for p, T in rows:
        var_s = exact_variance(p, T)
        var_b_over_k2p = 16 * p * var_s          # Var(B1) = (4Kp)^2 Var(S_1) = 16 K^2 p (p Var S_1)
        lead = var_b_over_k2p / (3 * math.log(T))
        second = var_b_over_k2p / (3 * (math.log(T) + beta))
        print(f"{p:9.6f} {T:7.0f}   {lead:12.6f}        {second:12.6f}")
        if p <= 1e-3:
            worst = max(worst, abs(second - 1))
    require(worst < 0.01, "second-order formula within 1% for p <= 1e-3, T >= 100")
    print(f"max |ratio - 1| with the second-order term, p <= 1e-3: {worst:.2e}")
    print()
    print("Fixed T, p -> 0 (Corollary 2(b)): c(T) = 16[int_0^T (G2/t - G1^2/t^2) dt + G1(T)^2/T]")
    print("    T      c(T)      3(log T + beta)   exact rho Var(B1)/K^3 at p = 1e-4")
    mp.mp.dps = 30
    E = mp.e
    G1 = lambda t: t * (2 - t) * E**(-t) / 2
    G2 = lambda t: (-t**4 / 8 + 3 * t**3 / 4 - 11 * t**2 / 8 + 5 * t / 8 - mp.mpf(3) / 16) * E**(-2 * t) + mp.mpf(3) / 16
    for T in (1, 2, 8, 20):
        T = mp.mpf(T)
        c = 16 * (mp.quad(lambda t: G2(t) / t - (G1(t) / t)**2, [0, 1, T]) + G1(T)**2 / T)
        exact = 16 * 1e-4 * exact_variance(1e-4, float(T))
        approx = 3 * (mp.log(T) + beta)
        require(c > 0, "c(T) positive")
        require(abs(exact / float(c) - 1) < 2e-3, "c(T) matches exact variance at p = 1e-4 (O(p log n) error)")
        print(f"{float(T):5.0f} {float(c):10.5f} {float(approx):12.5f} {exact:14.5f}")
    print("check_second_order: ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
