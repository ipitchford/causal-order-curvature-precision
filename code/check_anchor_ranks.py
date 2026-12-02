"""Exact finite check of the strip calibration rule using only the partial order.

Coordinates occur in the generator and verifier. The routine strip_ranks uses
only the Boolean dominance matrix, colours and two anchor indices.
"""
import numpy as np


def require(condition, message="check failed"):
    """Explicit check that also runs under python -O (no assert)."""
    if not condition:
        raise SystemExit("CHECK FAILED: " + message)


def strip_ranks(order, colours, a, b):
    preceding_a, preceding_b = order[:, a], order[:, b]
    target = np.flatnonzero(preceding_a & preceding_b & (colours == 3))
    horizontal = np.flatnonzero(preceding_a & ~preceding_b & (colours == 2))
    vertical = np.flatnonzero(~preceding_a & preceding_b & (colours == 2))
    require(len(horizontal) > 0 and len(vertical) > 0, 'len(horizontal) > 0 and len(vertical) > 0')
    first = np.sum(~order[np.ix_(target, horizontal)], axis=1)
    second = np.sum(~order[np.ix_(target, vertical)], axis=1)
    return target, horizontal, vertical, first, second


def rand_points(rng, n):
    # Nonseparable positive smooth density proportional to 1+.9*u*v.
    points = []
    size = 0
    while size < n:
        xy = rng.random((n, 2))
        keep = rng.random(n)*(1.9) < 1 + .9*xy[:, 0]*xy[:, 1]
        points.append(xy[keep])
        size += np.sum(keep)
    return np.vstack(points)[:n]


def verify(seed):
    rng = np.random.default_rng(seed)
    coords = rand_points(rng, 896)
    colors = rng.integers(4, size=len(coords))
    order = np.logical_and(coords[:, None, 0] < coords[None, :, 0],
                           coords[:, None, 1] < coords[None, :, 1])
    candidates = np.flatnonzero(colors == 0)
    validation = np.flatnonzero(colors == 1)
    chosen = None
    for i, a in enumerate(candidates):
        for b in candidates[i+1:]:
            if order[a,b] or order[b,a]:
                continue
            A, B = order[validation, a], order[validation, b]
            if min(np.sum(A & B), np.sum(A & ~B), np.sum(~A & B)) >= 18:
                chosen = a,b
                break
        if chosen is not None:
            break
    require(chosen is not None, "no qualifying pair in deterministic check")
    a,b = chosen
    for a,b in ((a,b), (b,a)):
        Y,H,J,U,V = strip_ranks(order, colors, a, b)
        u,v = (0,1) if coords[a,0]<coords[b,0] else (1,0)
        u_oracle = np.sum(coords[H,u][None,:] < coords[Y,u][:,None], axis=1)
        v_oracle = np.sum(coords[J,v][None,:] < coords[Y,v][:,None], axis=1)
        require(np.array_equal(u_oracle,U) and np.array_equal(v_oracle,V), 'np.array_equal(u_oracle,U) and np.array_equal(v_oracle,V)')
    return 4*len(Y)


if __name__ == '__main__':
    total = sum(verify(seed) for seed in range(30))
    print(f"30 seeded nonseparable samples, both anchor orientations: {total} integer ranks agreed exactly.")
