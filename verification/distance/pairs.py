"""Random pairs of rotated primitives and their distance without a CAD kernel.

For any two sets the smallest value of d(x, A)^2 + d(x, B)^2 over all points x is D^2 / 2, reached halfway between nearest points. The distances
of a point from a box, sphere, cylinder, cone and torus are closed formulas; the minimum is found from a grid of starts.

    python pairs.py out.json [n]          (writes the n distances; run_sc.py, run_occ.py and compare.py read them)
"""
import json
import sys
import numpy as np

KINDS = ("box", "sphere", "cylinder", "cone", "torus")


def rotation(rng):
    q = rng.normal(size=4)
    w, x, y, z = q / np.linalg.norm(q)
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                     [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])


def pairs(n=200, seed=7):
    """[(A, B)] with A, B = (kind, sizes, rotation, position); the axis of a solid is z, its base is at z = 0, a box starts at the origin."""
    rng, out = np.random.default_rng(seed), []
    for k in range(n):
        p = []
        for i in range(2):
            kind = KINDS[rng.integers(5)]
            a, b, c = rng.uniform(.3, 1.5, 3)
            s = {"box": (a, b, c), "sphere": (a,), "cylinder": (a, b), "cone": (a, 0. if k % 3 == 0 else .5 * a * c / 1.5, b), "torus": (a + .5, .3 * b)}[kind]
            p.append((kind, s, rotation(rng), rng.uniform(-1, 1, 3) * (3.5 if i else 1)))
        out.append(tuple(p))
    return out


def project(S, X):
    """Nearest points of the solid to the points X."""
    kind, s, R, o = S
    Y = (X - o) @ R
    if kind == "box":
        Z = np.clip(Y, 0, s)
    elif kind == "sphere":
        r = np.linalg.norm(Y, axis=1)
        Z = Y * np.minimum(1, s[0] / np.maximum(r, 1e-300))[:, None]
    else:
        h, z = np.hypot(Y[:, 0], Y[:, 1]), Y[:, 2]
        e = Y[:, :2] / np.maximum(h, 1e-300)[:, None]
        if kind == "torus":
            u, v = h - s[0], z
            f = np.minimum(1, s[1] / np.maximum(np.hypot(u, v), 1e-300))
            a, b = s[0] + u * f, v * f
        else:                                               # nearest point of a trapezium in the half plane through the axis
            r0, r1, H = (s[0], s[0], s[1]) if kind == "cylinder" else s
            P = [(0, 0), (r0, 0), (r1, H), (0, H)]
            inside = (z >= 0) & (z <= H) & (h <= r0 + (r1 - r0) * z / H)
            a, b, best = h.copy(), z.copy(), np.where(inside, 0, np.inf)
            for (x0, y0), (x1, y1) in zip(P[:3], P[1:]):
                dx, dy = x1 - x0, y1 - y0
                t = np.clip(((h - x0) * dx + (z - y0) * dy) / max(dx * dx + dy * dy, 1e-300), 0, 1)
                p, q = x0 + t * dx, y0 + t * dy
                d = np.hypot(h - p, z - q)
                m = d < best
                a, b, best = np.where(m, p, a), np.where(m, q, b), np.where(m, d, best)
        Z = np.c_[e * a[:, None], b]
    return Z @ R.T + o


def distance(A, B):
    from scipy.optimize import minimize
    g = np.linspace(0, 1, 9)
    lo, hi = np.minimum(A[3], B[3]) - 1.5, np.maximum(A[3], B[3]) + 1.5
    X = lo + np.array(np.meshgrid(g, g, g)).reshape(3, -1).T * (hi - lo)
    for _ in range(60):                                     # the gradient of d(x, A)^2 + d(x, B)^2 vanishes halfway between the projections
        X = (project(A, X) + project(B, X)) / 2
    d = np.linalg.norm(project(A, X) - project(B, X), axis=1)
    best, X = np.inf, X[np.argsort(d)]
    keep = [X[0]]
    for x in X:
        if len(keep) < 6 and min(np.linalg.norm(x - k) for k in keep) > .05:
            keep.append(x)

    def f(x):
        p, q = project(A, x[None])[0], project(B, x[None])[0]
        return ((x - p)**2).sum() + ((x - q)**2).sum(), 2 * (x - p) + 2 * (x - q)
    for x in keep:
        r = minimize(f, x, jac=True, method="BFGS", options=dict(gtol=1e-11, maxiter=300))
        for y in (x, r.x):
            for _ in range(200):
                y = (project(A, y[None])[0] + project(B, y[None])[0]) / 2
            best = min(best, np.linalg.norm(project(A, y[None])[0] - project(B, y[None])[0]))
    return best


if __name__ == "__main__":
    json.dump([distance(*p) for p in pairs(int(sys.argv[2]) if len(sys.argv) > 2 else 200)], open(sys.argv[1], "w"))
