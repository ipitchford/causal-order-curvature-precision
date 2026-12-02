"""Finite-density behaviour of the reference order-only estimator (Section 9).

Runs order_curvature.order_curvature with its THEORETICAL bandwidth h = (rho/4)^(-1/(2s+2)), s = 3,
on seeded flat Poisson sprinklings of the unit null square (true scalar curvature 0), with class
constants lower = 0.5, upper = 2, derivative_bound = 5. It reports, per density, the root-mean-square
error, the median absolute estimate, and the fraction of runs whose output equals the clipping bound
R_max = 2(M/c^2 + M^2/c^3) = 440. The purpose is descriptive: it shows that at these densities the
clipping bound, not the data, determines most outputs. It is not a convergence-rate test.
Run: python check_order_risk.py   (deterministic; exit status 0 on completion)
"""
import importlib.util
import math
import pathlib
import random
import statistics


def require(condition, message):
    """Explicit check that also runs under python -O (no assert)."""
    if not condition:
        raise SystemExit("CHECK FAILED: " + message)


HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("order_curvature", HERE / "order_curvature.py")
oc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(oc)


def poisson(rng, lam):
    # exact Poisson sampling: count unit-rate exponential arrivals before time lam
    n, t = 0, rng.expovariate(1.0)
    while t < lam:
        n += 1
        t += rng.expovariate(1.0)
    return n


def main():
    settings = dict(lower=0.5, upper=2.0, derivative_bound=5.0, smoothness=3)
    c, M = settings["lower"], settings["derivative_bound"]
    rmax = 2 * (M / c**2 + M**2 / c**3)
    require(rmax == 440.0, "clipping bound 440")
    print("rho    runs  estimated  RMSE      median|R|  fraction at clip  h")
    for rho, runs in ((800, 24), (3200, 12)):
        rng = random.Random(20261202 + rho)
        out = []
        status = []
        for _ in range(runs):
            n = poisson(rng, rho)
            pts = [(rng.random(), rng.random()) for _ in range(n)]
            relation = oc.from_coordinates(pts)
            marks = [(rng.randrange(4), rng.random()) for _ in pts]
            est = oc.order_curvature(relation, rho, marks=marks, **settings)
            out.append(est.curvature)
            status.append(est.status)
        ok = [x for x, s in zip(out, status) if s == "estimated"]
        rmse = math.sqrt(sum(x * x for x in out) / len(out))
        med = statistics.median(abs(x) for x in out)
        clip = sum(abs(abs(x) - rmax) < 1e-9 for x in out) / len(out)
        h = (rho / 4) ** (-1 / 8)
        print(f"{rho:5d} {runs:5d} {len(ok):9d}  {rmse:8.2f}  {med:9.2f}  {clip:16.2f}  {h:.3f}")
    print("check_order_risk: completed (descriptive output; true curvature is 0)")


if __name__ == "__main__":
    main()
