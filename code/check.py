"""Independent checks for the fixed-tip causal-set d'Alembertian paper.

Run: python check.py
Requires Python 3.10+, numpy and scipy (only the final quadrature uses scipy).
Coordinates u,v increase away from an adjoined tip (0,0). N excludes the tip.
"""
from fractions import Fraction
from itertools import permutations
from math import comb, exp, factorial, fsum, log
import numpy as np
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss


def require(condition, message="check failed"):
    """Explicit check that also runs under python -O (no assert)."""
    if not condition:
        raise SystemExit("CHECK FAILED: " + message)


def weight(r, p):
    q = 1 - p
    return sum(c * comb(r, k) * p**k * q**(r-k)
               for k, c in enumerate((1, -2, 1)) if k <= r)


def check_enumeration(n, p):
    # Direct two-coordinate order; tally actual intervals to the future tip.
    f = [weight(r, p) for r in range(n)]
    total = squares = Fraction(0)
    prefix_mean = prefix_var = Fraction(0)
    for perm in permutations(range(n)):
        scores = (f[sum(perm[i] < perm[j] for i in range(j))]
                  for j in range(n))
        score = sum(scores)
        total += score
        squares += score * score
    mean = total/factorial(n)
    variance = squares/factorial(n) - mean**2
    for i in range(1, n+1):
        m = sum(f[:i])/i
        prefix_mean += m
        prefix_var += sum(x*x for x in f[:i])/i-m*m
    require(mean == prefix_mean and variance == prefix_var, 'mean == prefix_mean and variance == prefix_var')
    closed = (1-(1-p)**n)/(2*p) + n*(1-p)**(n-1)/2
    require(mean == closed, 'mean == closed')
    if p == 1 and n >= 2:
        require(variance == 6*sum(Fraction(1,j) for j in range(1,n+1))-Fraction(27,4), 'variance == 6*sum(Fraction(1,j) for j in range(1,n+1))-Fraction(27,4)')
    return mean, variance


def check_flat_slopes():
    print("\nFixed-N variance of B/K. Theoretical coefficient is 96p/(2-p)^5.")
    print("p     Var(B1/K), N=1000    increment in Var(B1/K) / log 2   theory    relative error")
    for p in (1., .5, .2, 1/32):
        n = 1000
        ar = np.array([weight(r,p) for r in range(2*n)])
        i = np.arange(1,2*n+1)
        v = np.cumsum(ar*ar)/i-(np.cumsum(ar)/i)**2
        low = (4*p)**2 * fsum(v[:n])
        slope = (4*p)**2 * fsum(v[n:])/log(2)
        coeff = 96*p/(2-p)**5
        print(f"{p:.5f}  {low:12.7f}       {slope:15.9f}   {coeff:11.7f}   {slope/coeff-1:+.2e}")
        require(abs(slope/coeff-1) < 5e-4, 'abs(slope/coeff-1) < 5e-4')
        require(abs(fsum(ar*ar) * p*(2-p)**5/6 - 1) < 2e-13, 'abs(fsum(ar*ar) * p*(2-p)**5/6 - 1) < 2e-13')


def poisson_mean_check():
    print("\nPoisson mixture E(B/K), evaluated from fixed-N means and independently from 2(T-1)exp(-T)")
    for lam, p in ((3.,1.),(20.,.2),(16.,.5)):
        mass, m, terms = exp(-lam), 0., []
        seq = partial = 0.
        for n in range(200):
            if n:
                partial += weight(n-1, p)
                m += partial/n
            terms.append(mass*(-2+4*p*m))
            mass *= lam/(n+1)
        T = p*lam
        exact = 2*(T-1)*exp(-T)
        answer = fsum(terms)
        require(abs(answer-exact) < 4e-14, 'abs(answer-exact) < 4e-14')
        print(f"lambda={lam:4g}, p={p:.4g}, mixture={answer:.12g}, formula={exact:.12g}")


def field(s):
    return np.exp(-s)*(1-2*s+s*s/2)


def curved_integral(K, beta, order, lower=-36.):
    """Return K ∫ m G², with m=1+beta*u*v and M=r+beta*r²/4.
    This is the dimensionless first-chaos integral. F(t)=exp(-t)(1-2t+t²/2).
    h(y)=K ∫_y^1 m(r)F'(K M(r))log(r/y)dr. Geometric overlap gives
    G(a,b)=F(K M(ab))+h(ab)-h(a)-h(b).
    The ODE evolves A(t)=∫_t^cutoff m(w/K)F'(K M(w/K)) dw and h(t/K)
    backwards in log t. This avoids subtraction of two large indefinite integrals.
    All K used here exceed the exponentially negligible cutoff of 90.
    """
    cap = min(K, 90.)
    caplog, L = log(cap), log(K)
    def ode(s, state):
        t = exp(s)
        z = t*(1+beta*t/(4*K))
        derivF = exp(-z)*(-3+3*z-z*z/2)
        return (-t*(1+beta*t/K)*derivF, -state[0])
    sol = solve_ivp(ode, (caplog,lower), (0.,0.), method="DOP853",
                    atol=1e-13,rtol=2e-12,dense_output=True)
    require(sol.success, 'sol.success')
    def h(s):
        return np.where(s>=caplog,0.,sol.sol(np.minimum(s,caplog))[1])
    nodes, weights = leggauss(order)
    def gauss_points(lo,hi):
        return (hi+lo)/2+(hi-lo)*nodes/2
    out = 0.
    for lo,hi in zip([lower,-8.,-2.,1.],[-8.,-2.,1.,caplog]):
        for s,ws in zip(gauss_points(lo,hi),weights*(hi-lo)/2):
            # s=log(K*a*b), v=-log(a), v ∈ [0,log K-s].
            t, u = exp(s), L-s
            v = gauss_points(0.,u)
            g = field(t*(1+beta*t/(4*K)))+h(s)-h(L-v)-h(s+v)
            out += ws*t*(1+beta*t/K)*(u/2)*np.dot(weights,g*g)
    return out


if __name__ == "__main__":
    print("Exact enumeration of 2D orders with a fixed tip. All values below refer to S.")
    for p in (Fraction(1),Fraction(1,2),Fraction(1,5)):
        for n in range(1,8):
            mean, var = check_enumeration(n,p)
        print(f"p={p}, N=1..7 agree exactly; at N=7: mean {mean}; var {var}")
    check_flat_slopes()
    poisson_mean_check()
    print("\nQuadrature of K∫ m G². It measures the first Poisson chaos only.")
    print("Compare β=0 against β=1, with K from 10² to 10³²; slope units per log K.")
    for beta in (0.,1.):
        prev, oldlog = None, None
        for K in (1e2,1e4,1e8,1e16,1e32):
            a = curved_integral(K,beta,64)
            b = curved_integral(K,beta,96)
            require(abs(b-a)<2e-5, 'abs(b-a)<2e-5')
            slope = (b-prev)/(log(K)-oldlog) if prev is not None else float("nan")
            print(f"beta={beta:.0f} log10K={np.log10(K):4.0f}  integral={b:12.8f}  slope={slope:.9f}  quadrature difference={b-a:+.2e}")
            prev, oldlog = b, log(K)
        require(abs(slope-3/16)<2e-6, 'abs(slope-3/16)<2e-6')

def test_field_norms(K, order=96):
    # Exact G for two further test fields on a flat square.
    def primitive(z):
        return np.exp(-z)*z*(1-z/2)
    def h1(z):
        return np.exp(-z)*(1+z-z*z)/2
    nodes, weights = leggauss(order)
    L = log(K)
    out = np.zeros(2)
    for lo,hi in ((-36.,-8.),(-8.,-2.),(-2.,1.),(1.,log(90.))):
        for s,ws in zip((hi+lo)/2+(hi-lo)*nodes/2,weights*(hi-lo)/2):
            t, ulen = exp(s), L-s
            v = ulen*(1+nodes)/2
            ka, kb = np.exp(L-v), np.exp(s+v)
            a = np.exp(-v)
            G_u = a*field(t)+(primitive(K)-primitive(ka))/K-(primitive(kb)-primitive(t))/kb
            G_scaled_uv = t*field(t)+h1(t)-h1(ka)-h1(kb)+h1(K)
            out += ws*t*ulen/2*np.array([np.dot(weights,g*g) for g in (G_u,G_scaled_uv)])
    return out


if __name__ == "__main__":
    print("\nFlat test-field first-chaos norms; Q_u=K∫G_u², Q_uv=K∫(K G_uv)².")
    print("log10K   Q_u -> 3/32   Q_uv              slope of Q_uv -> 11/32")
    prev, oldlog = None, None
    for K in (1e2,1e4,1e8,1e16,1e32):
        a = test_field_norms(K,64)
        b = test_field_norms(K,96)
        require(max(abs(a-b))<2e-6, 'max(abs(a-b))<2e-6')
        slope = (b[1]-prev)/(log(K)-oldlog) if prev is not None else float("nan")
        print(f"{np.log10(K):5.0f}   {b[0]:13.9f}  {b[1]:14.9f}  {slope:.9f}")
        prev, oldlog = b[1],log(K)
    require(abs(slope-11/32)<2e-6 and abs(b[0]-3/32)<2e-6, 'abs(slope-11/32)<2e-6 and abs(b[0]-3/32)<2e-6')

if __name__ == "__main__":
    # Sorkin (2007) p. 12: N=2^9; endpoints t=±1, x=0, volume 2.
    n, p, volume = 512, 1/64, 2.
    j = np.arange(1,n+1)
    q = np.array([weight(k,p) for k in range(n)])
    W = fsum(np.cumsum(q*q)/j-(np.cumsum(q)/j)**2)
    sd = 4*(p*n/volume)*p*np.sqrt(W)
    print(f"\nSorkin historical fixed-N setup (2007, pp. 12–13): N={n}, p=1/64, V=2.")
    print(f"Exact constant-field SD {sd:.10f}; Sorkin's Monte Carlo SD 1.32.")
    require(abs(sd - 1.33207019954237)<1e-12, 'abs(sd - 1.33207019954237)<1e-12')
