"""Points of a blended part checked by the definition of a rolling ball, without a CAD kernel: python typical_balls.py OCC.json [words] [-v].

A third kernel K runs the requests of typical.py and keeps nothing but the unbounded surfaces of the parts (planes, cylinders, cones, spheres) and the radii. The sampled
points of both programs, with outward normals, then fall into classes:
    face    on a surface of the part before the blends, with its normal
    ball    a ball of a requested radius that touches the point from inside or outside touches two of these surfaces
    over    it touches one of them (a blend that runs over an earlier blend)
    free    none of these: patches at corners and chamfers"""
import glob
import json
import math
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import typical  # noqa: E402
unit = lambda v: np.asarray(v, float) / np.linalg.norm(v)


class K:
    num, sin, cos = staticmethod(float), staticmethod(math.sin), staticmethod(math.cos)

    def __init__(self):
        self.radii, self.ends = [], []

    # a surface is a function: points (n, 3) -> signed distances
    @staticmethod
    def plane(o, n):
        o, n = np.array(o, float), unit(n)
        f = lambda x: (x - o) @ n
        f.plane = (o, n)
        return f

    @staticmethod
    def tube(o, a, r):
        o, a = np.array(o, float), unit(a)
        f = lambda x: np.linalg.norm((x - o) - ((x - o) @ a)[..., None] * a, axis=-1) - r
        f.tube = (o, a, r)
        return f

    @staticmethod
    def ring(o, a, r, t):
        """Cone with the radius r at o that shrinks by t per length along a."""
        o, a = np.array(o, float), unit(a)

        def f(x):
            h = (x - o) @ a
            return (np.linalg.norm((x - o) - h[..., None] * a, axis=-1) - r + t * h) / math.sqrt(1 + t * t)
        return f

    def box(self, x0, y0, z0, x1, y1, z1):
        return [self.plane(p, n) for p in ((x0, y0, z0), (x1, y1, z1)) for n in np.eye(3)]

    def cylinder(self, o, r, h, axis=(0, 0, 1)):
        a = unit(axis)
        return [self.tube(o, a, r), self.plane(o, a), self.plane(np.array(o) + h * a, a)]

    def sphere(self, c, r):
        c = np.array(c, float)
        return [lambda x: np.linalg.norm(x - c, axis=-1) - r]

    def polyhedron(self, p, f):
        p = np.array(p, float)
        return [self.plane(p[q[0]], np.cross(p[q[1]] - p[q[0]], p[q[2]] - p[q[0]])) for q in f]

    def walls(self, p, at, d):
        p, r = p if any(isinstance(q[0], str) for q in p) else p + p[:1], []
        a = np.array(at(p[0]), float)
        for q in p[1:]:
            q = q if isinstance(q[0], str) else ("line", q)
            b = np.array(at(q[-1]), float)
            if q[0] == "line":
                r.append(self.plane(a, np.cross(b - a, d)))
            else:
                c = np.array(at(q[1]), float)
                u, v = c - a, b - a
                w = np.cross(u, v)
                o = a + (np.cross(w, u) * (v @ v) + np.cross(v, w) * (u @ u)) / (2 * w @ w)
                r.append(self.tube(o, w, np.linalg.norm(a - o)))
            a = b
        return r

    def prism(self, p, z, h):
        return self.walls(p, lambda q: (q[0], q[1], z), (0, 0, 1.)) + [self.plane((0, 0, z), (0, 0, 1)), self.plane((0, 0, z + h), (0, 0, 1))]

    def prism_y(self, p, y, t):
        return self.walls(p, lambda q: (q[0], y, q[1]), (0, 1., 0)) + [self.plane((0, y, 0), (0, 1, 0)), self.plane((0, y + t, 0), (0, 1, 0))]

    def sheet(self, p, d):
        self.ends += [self.plane(p[0], d), self.plane(np.array(p[0]) + d, d)]
        return self.walls(p + [], tuple, np.array(d, float)) if any(isinstance(q[0], str) for q in p) else self.walls([p[0]] + [("line", q) for q in p[1:]], tuple, np.array(d, float))

    def sheets(self, p, d, p2, d2):
        return self.sheet(p, d) + self.sheet(p2, d2)

    fuse = cut = join = staticmethod(lambda a, b: a + b)

    def fillet(self, s, *sets):
        self.radii += [r for r, _ in sets]
        return s

    def chamfer(self, s, *sets):
        return s

    def draft(self, s, a, faces, plane, d, other=None):
        """Walls through the points turn about the plane; which way is not asked, since both are kept."""
        if not isinstance(plane, tuple):
            return s
        r, d = list(s), unit(d)
        for f in s:
            if not any(abs(f(np.array([p], float))[0]) < 1e-9 for p in faces):
                continue
            for t in (math.tan(a), -math.tan(a)):
                if hasattr(f, "plane") and abs(f.plane[1] @ d) < 1e-9:
                    o, n = f.plane
                    r.append(self.plane(o + d * ((np.array(plane) - o) @ d), n + t * d))
                elif hasattr(f, "tube"):
                    o, w, q = f.tube
                    r.append(self.ring(o + d * ((np.array(plane) - o) @ d), d, q, t))
        return r

    def moved(self, s, t):
        return s + [(lambda x, f=f, z=z: f(x) - z) for f in s for z in (t, -t)]

    def shell(self, s, t, open):
        self.radii += [r - t for r in self.radii if r > t]
        return self.moved(s, t)

    def offset(self, s, d, round=False):
        self.radii += [r + d for r in self.radii if r + d > 0] + [abs(d)] * round
        return self.moved(s, d)

    def thicken(self, s, t, inside):
        return self.moved(s, t) + self.ends


def classes(name, points, tol=1e-5):
    c, k = typical.CASES[name], K()
    s = c["make"](k, **c["p"])
    P = np.array(points)
    x, n = P[:, :3], P[:, 3:6]
    r = np.full(len(x), 3)
    for R in k.radii:
        for z in (1, -1):
            m = np.zeros(len(x), int)
            for f in s:
                m += np.abs(np.abs(f(x + z * R * n)) - R) < tol
            r = np.where(m >= 2, np.minimum(r, 1), np.where(m == 1, np.minimum(r, 2), r))
    for f in s:                                             # on the surface, with its normal
        g = np.stack([(f(x + 1e-5 * e) - f(x - 1e-5 * e)) / 2e-5 for e in np.eye(3)], axis=1)
        r[(np.abs(f(x)) < tol) & (np.abs((g * n).sum(1)) > 1 - 1e-6)] = 0
    return r, x


if __name__ == "__main__":
    R = {}
    for f in sorted(glob.glob(sys.argv[1])) or sorted(glob.glob(sys.argv[1] + ".[0-9]")):
        R.update(json.load(open(f)))
    words = [a for a in sys.argv[2:] if a[0] != "-"]
    print(f"{'share of points: face, ball, over, free':40s} OCCT                      structCAD")
    for n in typical.CASES:
        if n not in R or (words and not any(w in n for w in words)):
            continue
        t = []
        for q in (R[n], R[n].get("structcad", {})):
            if not q.get("points"):
                t.append(f"{'-':24s}")
                continue
            r, x = classes(n, q["points"])
            t.append(" ".join(f"{(r == i).mean():.3f}" for i in range(4)) + "  ")
            if "-v" in sys.argv:
                print(n, x[r == 3][:6].round(3).tolist())
        print(f"{n:40s} {t[0]}  {t[1]}")
