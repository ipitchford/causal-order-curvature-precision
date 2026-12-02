"""Reference order-only marked-tip curvature estimate and deterministic unit checks.

Each row of the strict *transitive* relation is a Python integer bitset.
Bit j of row i says that i is strictly between the marked future tip and j,
with coordinatewise ordering used only to build test instances. The tip itself
is excluded from the rows; it bounds the entire supplied causal rectangle.
The input has no coordinate labels. Auxiliary colours and priorities must be
independent of the observation for the risk statement. Use fresh independent
randomness for an actual randomised estimate, or supply marks explicitly to
reproduce it. Finite-sample performance depends on the stated class bounds.
"""
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, permutations
import math
import random


def require(condition, message="check failed"):
    """Explicit check that also runs under python -O (no assert)."""
    if not condition:
        raise SystemExit("CHECK FAILED: " + message)


@dataclass(frozen=True)
class Estimate:
    curvature: float
    status: str
    anchors: tuple = ()
    calibration_counts: tuple = ()
    estimation_count: int = 0


def _mask(indices):
    return sum(1 << i for i in indices)


def _indices(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length() - 1
        bits ^= low


def _empirical_coordinates(relation, i, left, bottom):
    return tuple((strip & ~relation[i]).bit_count() / strip.bit_count()
                 for strip in (left, bottom))


def _polynomial(s, derivative):
    """Solve exact beta-weighted moment equations for a one-sided kernel."""
    system = [[Fraction(1, (i + j + 2) * (i + j + 3)) for j in range(s)]
              + [Fraction(int(i == derivative))] for i in range(s)]
    for i in range(s):
        pivot = system[i][i]
        system[i] = [x / pivot for x in system[i]]
        for j in range(s):
            if j != i:
                a = system[j][i]
                system[j] = [x - a*y for x, y in zip(system[j], system[i])]
    return [float(row[-1]) for row in system]


def _kernel(t, coefficients):
    if not 0 < t < 1:
        return 0.0
    value = 0.0
    for a in reversed(coefficients):
        value = value*t + a
    return value*t*(1-t)


def order_curvature(relation, rho, *, lower, upper, derivative_bound,
                    smoothness=3, bandwidth=None, marks=None, seed=None):
    """Estimate R on the unit null rectangle; all scales are in this chart.

    lower/upper bound the unknown physical density m, and derivative_bound
    bounds each derivative of m through order smoothness. Supports integer
    smoothness 3 to 5. A supplied bandwidth overrides the theoretical
    h=(rho/4)^(-1/(2s+2)); it must lie in (0,1]. marks[i]=(colour,priority)
    with four equiprobable colours and distinct independent continuous
    priorities. If marks is omitted, seed initialises random.Random.
    """
    if not (rho >= 4 and 0 < lower <= upper and derivative_bound >= 0
            and smoothness in (3, 4, 5)):
        raise ValueError("Require rho>=4, valid class bounds and s=3,4,5")
    N, n = len(relation), rho/4
    h = n**(-1/(2*smoothness+2)) if bandwidth is None else bandwidth
    if not 0 < h <= 1:
        raise ValueError("Use a bandwidth in (0,1]")
    if marks is None:
        rng = random.Random(seed)
        marks = [(rng.randrange(4), rng.random()) for _ in relation]
    if (len(marks) != N or any(col not in range(4) for col, _ in marks)
            or len(set(key for _, key in marks)) != N):
        raise ValueError("Provide one colour and distinct priority per event")
    if any(row < 0 or row >> N or row & (1 << i) for i,row in enumerate(relation)):
        raise ValueError("Expected strict relation rows as bounded integer masks")

    groups = [[i for i, (col, _) in enumerate(marks) if col == q] for q in range(4)]
    proposal = sorted(groups[0], key=lambda i: marks[i][1])
    validation, calibration, estimation = map(_mask, groups[1:])
    past = {i: _mask(j for j in range(N) if (relation[j] >> i) & 1)
            for i in proposal}
    tau = lower/100
    for a, b in combinations(proposal, 2):
        if (relation[a] >> b) & 1 or (relation[b] >> a) & 1:
            continue
        D = past[a] & past[b]
        L, J = past[a] & ~past[b], past[b] & ~past[a]
        if min((zone & validation).bit_count() for zone in (D, L, J)) > n*tau:
            break
    else:
        return Estimate(0.0, "no validated pair")

    L, J = L & calibration, J & calibration
    counts = (L.bit_count(), J.bit_count())
    if min(counts) < n*tau/4:
        return Estimate(0.0, "insufficient calibration", (a,b), counts)
    polys = [_polynomial(smoothness, k) for k in (0, 1)]
    derivatives = [(0,0), (1,0), (0,1), (1,1)]
    terms = {d: [] for d in derivatives}
    for i in _indices(D & estimation):
        x, y = _empirical_coordinates(relation, i, L, J)
        if 0 < x < h and 0 < y < h:
            kx = [_kernel(x/h, poly) for poly in polys]
            ky = [_kernel(y/h, poly) for poly in polys]
            for d in derivatives:
                terms[d].append(kx[d[0]]*ky[d[1]])
    g, gu, gv, guv = [math.fsum(terms[d])/(n*h**(2+sum(d))) for d in derivatives]

    # On good anchors c/C <= G_i' <= 2C/tau and |G_i''/G_i'| <= M/c.
    c, C, M = lower, upper, derivative_bound
    lo, logder = c/C, M/c
    g = min(max(g, c*(tau/(2*C))**2), C/lo**2)
    first = (M+C*logder)/lo**3
    mixed = (M+2*M*logder+C*logder**2)/lo**4
    gu, gv = (min(first,max(-first,z)) for z in (gu,gv))
    guv = min(mixed,max(-mixed,guv))
    curvature = 2*(g*guv-gu*gv)/g**3
    Rmax = 2*(M/c**2+M**2/c**3)
    return Estimate(min(Rmax,max(-Rmax,curvature)), "estimated", (a,b), counts,
                    (D & estimation).bit_count())


def from_coordinates(points):
    """Test fixture only: remove all coordinate information after forming rows."""
    return [_mask(j for j,(X,Y) in enumerate(points) if x<X and y<Y)
            for x,y in points]


def check():
    checked = 0
    for perm in permutations(range(6)):
        points = list(enumerate(perm))
        relation = from_coordinates(points)
        for a,b in combinations(range(6),2):
            if perm[a] < perm[b]:
                continue
            L = _mask(j for j in range(a) if perm[b] < perm[j] < perm[a])
            J = _mask(j for j in range(a+1,b) if perm[j] < perm[b])
            if not L or not J:
                continue
            for i in range(a):
                if perm[i] < perm[b]:
                    u,v = _empirical_coordinates(relation, i, L, J)
                    require(u == sum(j<i for j in _indices(L))/L.bit_count(), 'u == sum(j<i for j in _indices(L))/L.bit_count()')
                    require(v == sum(perm[j]<perm[i] for j in _indices(J))/J.bit_count(), 'v == sum(perm[j]<perm[i] for j in _indices(J))/J.bit_count()')
                    checked += 1
    require(checked > 0, 'checked > 0')
    print(f"Exact six-point permutation check: {checked} rank pairs")

    rng = random.Random(190733)
    pts = [(rng.random(),rng.random()) for _ in range(800)]
    relation = from_coordinates(pts)
    marks = [(rng.randrange(4),rng.random()) for _ in pts]
    settings = dict(lower=.5,upper=2.,derivative_bound=5.,bandwidth=.9)
    out = order_curvature(relation,800,marks=marks,**settings)
    require(out.status == "estimated", 'out.status == "estimated"')
    require(relation == from_coordinates([(y,x) for x,y in pts]), 'relation == from_coordinates([(y,x) for x,y in pts])')
    ids = list(range(len(pts)))
    rng.shuffle(ids)
    reordered = from_coordinates([pts[i] for i in ids])
    out2 = order_curvature(reordered,800,marks=[marks[i] for i in ids],**settings)
    require(tuple(ids[i] for i in out2.anchors) == out.anchors, 'tuple(ids[i] for i in out2.anchors) == out.anchors')
    require((out2.curvature,out2.status,out2.calibration_counts,out2.estimation_count) == (
        out.curvature,out.status,out.calibration_counts,out.estimation_count),
        "relabelled order gives the same estimate")
    print("Transpose and ID permutation: identical estimate with transported random marks")
    print(f"Fixture diagnostics: anchors={out.anchors}, calibration={out.calibration_counts}, "
          f"evaluation points={out.estimation_count}, numerical estimate={out.curvature:.8g}")
    print("Fixture settings: bandwidth override 0.9 (theoretical h=(rho/4)^(-1/8)=%.3f), validation threshold n*tau with tau=lower/100"
          % (200**(-1/8)))
    print("Single fixture tests implementation symmetry; it does not measure curvature accuracy.")


if __name__ == "__main__":
    check()
