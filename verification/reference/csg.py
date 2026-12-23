"""Checks the reference itself: volumes and centroids of the Boolean cases without any CAD software.

A shape is an inside test plus the places where a ray can cross its surface. Between two crossings a ray is inside or outside as a whole, so every
ray is integrated exactly; the rays form a midpoint grid. Three ray directions on two grids give six estimates, and their spread is the error.
Gmsh and ESP use OCCT inside and so cannot confirm it.  Usage: csg.py ../occt/out/occ.json ../occt/out/sc.json [N]
"""
import json
import multiprocessing
import os
import sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "occt"))
from cases import cases  # noqa: E402


def frame(a):
    z = np.array(a, float) / np.linalg.norm(a)
    x = np.cross(z, [1., 0, 0] if abs(z[0]) < .6 else [0., 1, 0])
    x /= np.linalg.norm(x)
    return np.array([x, np.cross(z, x), z])


def roots2(a, b, c):
    """Both roots of a t^2 + b t + c; candidates that are no crossings do no harm."""
    a = np.where(np.abs(a) < 1e-14, 1e-14, a)
    q = np.sqrt(np.maximum(b * b - 4 * a * c, 0))
    return np.stack([(-b - q) / (2 * a), (-b + q) / (2 * a)], -1)


class Prim:
    """Primitive in a local frame: X -> R (X - o)."""

    def __init__(self, o, R, box):
        self.o, self.R, self.b = np.array(o, float), R, box        # box: corners in the local frame

    def loc(self, P, d):
        return (P - self.o) @ self.R.T, self.R @ d

    def corners(self):
        lo, hi = self.b
        c = np.array([[(lo, hi)[i][0], (lo, hi)[j][1], (lo, hi)[k][2]] for i in (0, 1) for j in (0, 1) for k in (0, 1)])
        return c @ self.R + self.o


def planes(P, d, k, vals):
    dk = d[k] if abs(d[k]) > 1e-14 else 1e-14
    return np.stack([(v - P[:, k]) / dk for v in vals], -1)


class Box(Prim):
    def cross(self, P, d):
        P, d = self.loc(P, d)
        return np.concatenate([planes(P, d, k, (0, self.b[1][k])) for k in range(3)], -1)

    def inside(self, X):
        X = (X - self.o) @ self.R.T
        return np.all((X > 0) & (X < self.b[1]), -1)


class Cone(Prim):
    """Radius r1 at height 0 and r2 at height h; cylinders too."""

    def cross(self, P, d):
        P, d = self.loc(P, d)
        s = (self.r2 - self.r1) / self.h
        r = self.r1 + s * P[:, 2]
        return np.concatenate([planes(P, d, 2, (0, self.h)), roots2(d[0]**2 + d[1]**2 - (s * d[2])**2, 2 * (P[:, 0] * d[0] + P[:, 1] * d[1] - r * s * d[2]),
                                                                    P[:, 0]**2 + P[:, 1]**2 - r * r)], -1)

    def inside(self, X):
        X = (X - self.o) @ self.R.T
        r = self.r1 + (self.r2 - self.r1) / self.h * X[..., 2]
        return (X[..., 2] > 0) & (X[..., 2] < self.h) & (np.hypot(X[..., 0], X[..., 1]) < r)


class Ball(Prim):
    def cross(self, P, d):
        P, d = self.loc(P, d)
        return roots2(d @ d, 2 * P @ d, (P * P).sum(-1) - self.r**2)

    def inside(self, X):
        return ((X - self.o)**2).sum(-1) < self.r**2


class Torus(Prim):
    def cross(self, P, d):
        P, d = self.loc(P, d)
        k, b, e = (P * P).sum(-1) + self.R0**2 - self.r**2, 2 * P @ d, d[0]**2 + d[1]**2
        c = np.stack([2 * b, b * b + 2 * k - 4 * self.R0**2 * e, 2 * b * k - 8 * self.R0**2 * (P[:, 0] * d[0] + P[:, 1] * d[1]),
                      k * k - 4 * self.R0**2 * (P[:, 0]**2 + P[:, 1]**2)], -1)
        M = np.zeros((len(P), 4, 4))
        M[:, 0], M[:, 1, 0], M[:, 2, 1], M[:, 3, 2] = -c, 1, 1, 1
        return np.linalg.eigvals(M).real

    def inside(self, X):
        X = (X - self.o) @ self.R.T
        return (np.hypot(X[..., 0], X[..., 1]) - self.R0)**2 + X[..., 2]**2 < self.r**2


class Op:
    def __init__(self, a, b, f):
        self.a, self.b, self.f = a, b, f

    def cross(self, P, d):
        return np.concatenate([self.a.cross(P, d), self.b.cross(P, d)], -1)

    def inside(self, X):
        return self.f(self.a.inside(X), self.b.inside(X))

    def corners(self):
        return np.concatenate([self.a.corners(), self.b.corners()])


class Rot:
    def __init__(self, s, o, a, t):
        k = np.array(a, float) / np.linalg.norm(a)
        W = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
        self.s, self.o, self.Q = s, np.array(o, float), np.eye(3) + np.sin(t) * W + (1 - np.cos(t)) * W @ W

    def cross(self, P, d):
        return self.s.cross((P - self.o) @ self.Q + self.o, self.Q.T @ d)

    def inside(self, X):
        return self.s.inside((X - self.o) @ self.Q + self.o)

    def corners(self):
        return (self.s.corners() - self.o) @ self.Q.T + self.o


class K:
    def box(self, o, d):
        return Box(o, np.eye(3), (np.zeros(3), np.array(d, float)))

    def cone(self, o, a, r1, r2, h):
        r = max(r1, r2)
        s = Cone(o, frame(a), ((-r, -r, 0), (r, r, h)))
        s.r1, s.r2, s.h = r1, r2, h
        return s

    def cyl(self, o, a, r, h):
        return self.cone(o, a, r, r, h)

    def sphere(self, c, r):
        s = Ball(c, np.eye(3), ((-r,) * 3, (r,) * 3))
        s.r = r
        return s

    def torus(self, c, a, R, r):
        s = Torus(c, frame(a), ((-R - r, -R - r, -r), (R + r, R + r, r)))
        s.R0, s.r = R, r
        return s

    def rot(self, s, o, a, t): return Rot(s, o, a, t)
    def fuse(self, a, b): return Op(a, b, np.logical_or)
    def cut(self, a, b): return Op(a, b, lambda x, y: x & ~y)
    def common(self, a, b): return Op(a, b, np.logical_and)


def integrate(s, N):
    """Rows (volume, centroid) for three tilted ray directions and two grids. The tilt matters: on a grid along the faces of a box every row
    makes the same error, and equal wrong numbers look like agreement."""
    out = []
    for n, tilt in ((N, .7), (int(N * .73), 1.1)):
        q = Rot(s, (0, 0, 0), (.36, .48, .8), tilt)
        c = q.corners()
        lo, hi = c.min(0), c.max(0)
        for ax in range(3):
            d = np.eye(3)[ax]
            i, j = (ax + 1) % 3, (ax + 2) % 3
            gi, gj = (lo[k] + (hi[k] - lo[k]) * (np.arange(n) + .5) / n for k in (i, j))
            w = (hi[i] - lo[i]) * (hi[j] - lo[j]) / n**2
            V, C = 0.0, np.zeros(3)
            for part in np.array_split(gi, max(1, n // 50)):
                P = np.zeros((len(part) * n, 3))
                P[:, i], P[:, j], P[:, ax] = np.repeat(part, n), np.tile(gj, len(part)), lo[ax] - 1
                t = np.sort(np.clip(q.cross(P, d), 0, hi[ax] - lo[ax] + 2), -1)
                m, L = (t[:, 1:] + t[:, :-1]) / 2, np.diff(t, axis=-1)
                X = P[:, None] + m[..., None] * d
                L = L * q.inside(X)
                V += L.sum() * w
                C += (L[..., None] * X).sum((0, 1)) * w
            out.append([V, *((C / V) @ q.Q if V else C)])
    return np.array(out)


def run(a):
    name, N = a
    r = integrate(dict(cases(K()))[name](), N)
    return name, r.mean(0).tolist(), np.ptp(r, axis=0).tolist()


if __name__ == "__main__":
    ref = {os.path.basename(f)[:-5]: json.load(open(f)) for f in sys.argv[1:3]}
    N = int(sys.argv[3]) if len(sys.argv) > 3 else 600
    bad, worst, spread = 0, 0, 0
    with multiprocessing.Pool(int(os.environ.get("NP", 4))) as p:
        for name, r, e in p.imap(run, [(k, N) for k, _ in cases(K())]):
            txt, ok = "", True
            for k, q in ref.items():
                x = q.get(name, {})
                if "v" not in x:
                    txt += f"  {k}: none"
                    continue
                size = max(abs(r[0]), 1e-3)
                dv, dc = abs(x["v"] - r[0]) / size, max(abs(u - v) for u, v in zip(x["c"], r[1:])) if r[0] > 1e-6 else 0
                good = dv < max(2 * e[0] / size, 1e-6) and dc < max(2 * max(e[1:]), 1e-6)
                ok &= good
                worst = max(worst, dv)
                txt += f"  {k}: dV {dv:.1e} dc {dc:.1e}{'' if good else ' BAD'}"
            bad += not ok
            spread = max(spread, e[0] / max(abs(r[0]), 1e-3))
            if not ok or "-v" in sys.argv:
                print(f"{name:34s} V {r[0]:.7g} (spread {e[0]:.0e}){txt}", flush=True)
    print(f"{bad} of the cases disagree with the rays; largest relative volume difference {worst:.1e}, largest spread of the rays {spread:.1e}")
    sys.exit(bad > 0)
