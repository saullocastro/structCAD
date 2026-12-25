"""Random pairs of solids for Booleans, as plain numbers: the same case for every kernel, with formulas for volumes and for the place of points.

A solid is a dict: kind, numbers, frame (o: origin, q: columns are the local axes). `depth(s, X)` is positive inside, and its size is the distance to the nearest
wall next to the boundary. Kinds: box (planes), cyl, cone, sphere, torus, wave (a block below a cubic Bezier curve, extruded: a spline face).

Situations (`conf`):
  generic   random places
  touch     a point of a face of B lies above a point of a face of A, with parallel normals and a gap (0, or +-1e-9 ... +-1e-3 of the size)
  pierce    a vertex, or a point of an edge or a seam, of one solid lies on a face or an edge of the other one
  grid      few round numbers and parallel axes: many coincident faces, edges and vertices
  same      the same surface or the same axis, partly covered
"""
import math

import numpy as np

KINDS = ("box", "cyl", "cone", "sphere", "torus", "wave")
PAIRS = [(a, b) for i, a in enumerate(KINDS) for b in KINDS[i:]]
CONFS = ("generic", "touch", "pierce", "grid", "same")


def bern(h, t):
    s = 1 - t
    return h[0] * s**3 + 3 * h[1] * s * s * t + 3 * h[2] * s * t * t + h[3] * t**3


def dbern(h, t):
    s = 1 - t
    return 3 * ((h[1] - h[0]) * s * s + 2 * (h[2] - h[1]) * s * t + (h[3] - h[2]) * t * t)


def depth(s, X):
    p = (np.atleast_2d(X) - s["o"]) @ s["q"]
    x, y, z = p.T
    k = s["kind"]
    if k == "box":
        return np.min([x, y, z, s["a"] - x, s["b"] - y, s["c"] - z], axis=0)
    r = np.hypot(x, y)
    if k == "cyl":
        return np.min([s["r"] - r, z, s["h"] - z], axis=0)
    if k == "cone":
        t = (s["r2"] - s["r1"]) / s["h"]
        return np.min([(s["r1"] + t * z - r) / math.hypot(1, t), z, s["h"] - z], axis=0)
    if k == "sphere":
        return s["r"] - np.sqrt(r * r + z * z)
    if k == "torus":
        return s["r"] - np.hypot(r - s["R"], z)
    t = np.clip(x / s["a"], 0, 1)
    return np.min([x, s["a"] - x, z, s["w"] - z, y, (bern(s["y"], t) - y) / np.hypot(1, dbern(s["y"], t) / s["a"])], axis=0)


def volume(s):
    k = s["kind"]
    return {"box": lambda: s["a"] * s["b"] * s["c"], "cyl": lambda: math.pi * s["r"]**2 * s["h"], "cone": lambda: math.pi * s["h"] / 3 * (s["r1"]**2 + s["r1"] * s["r2"] + s["r2"]**2),
            "sphere": lambda: 4 / 3 * math.pi * s["r"]**3, "torus": lambda: 2 * math.pi**2 * s["R"] * s["r"]**2, "wave": lambda: s["a"] * s["w"] * sum(s["y"]) / 4}[k]()


def corners(s):
    """Points whose box contains the solid."""
    k = s["kind"]
    if k in ("box", "wave"):
        lo, hi = (0, 0, 0), (s["a"], s["b"], s["c"]) if k == "box" else (s["a"], max(s["y"]), s["w"])
    else:
        r = {"cyl": s["r"] if k == "cyl" else 0, "cone": max(s.get("r1", 0), s.get("r2", 0)), "sphere": s["r"] if k == "sphere" else 0, "torus": s.get("R", 0) + s.get("r", 0)}[k]
        z = {"cyl": (0, s.get("h")), "cone": (0, s.get("h")), "sphere": (-r, r), "torus": (-s.get("r", 0), s.get("r", 0))}[k]
        lo, hi = (-r, -r, z[0]), (r, r, z[1])
    return np.array([[(lo, hi)[i >> j & 1][j] for j in range(3)] for i in range(8)]) @ s["q"].T + s["o"]


def solid(kind, g, grid):
    u = (lambda a, b: float(g.choice([v for v in (.25, .5, 1., 1.5, 2., 3.) if a <= v <= b]))) if grid else (lambda a, b: float(g.uniform(a, b)))
    s = {"kind": kind, "o": np.zeros(3), "q": np.eye(3)}
    if kind == "box":
        s.update(a=u(.5, 2.), b=u(.5, 2.), c=u(.5, 2.))
    elif kind == "cyl":
        s.update(r=u(.25, 1.), h=u(1., 3.))
    elif kind == "cone":
        s.update(r1=u(.5, 1.5), h=u(1., 3.))
        s["r2"] = 0. if g.random() < .35 else s["r1"] * float(g.choice([.5, .25]) if grid else g.uniform(.2, .8))
    elif kind == "sphere":
        s.update(r=u(.5, 1.5))
    elif kind == "torus":
        s.update(R=u(1., 1.5), r=u(.25, .5))
    else:
        s.update(a=u(1., 2.), w=u(.5, 1.5), y=[u(.5, 1.5) for _ in range(4)])
    return s


def rotation(g):
    q = np.linalg.qr(g.normal(size=(3, 3)))[0]
    return q * np.sign(np.linalg.det(q))


def frame(n, twist):
    n = np.array(n, float) / np.linalg.norm(n)
    e = np.eye(3)[np.argmin(abs(n))]
    a = e - n * (e @ n)
    a /= np.linalg.norm(a)
    b = np.cross(n, a)
    return np.column_stack([math.cos(twist) * a + math.sin(twist) * b, math.cos(twist) * b - math.sin(twist) * a, n])


def place(s, g, what):
    """A point of the solid in its own frame and an outward direction there. what: face (the curved one, if any), flat, edge, vertex, seam."""
    k, u = s["kind"], lambda a, b: float(g.uniform(a, b))
    seam = what == "seam"
    if k in ("box", "wave"):
        L = np.array([s["a"], s["b"], s["c"]] if k == "box" else [s["a"], 0, s["w"]])
        if k == "wave" and what in ("face", "seam"):
            t = u(.1, .9)
            return np.array([t * s["a"], bern(s["y"], t), u(.1, .9) * s["w"]]), np.array([-dbern(s["y"], t) / s["a"], 1, 0])
        n, x = np.zeros(3), np.array([u(.1, .9) for _ in range(3)])
        ax = list(g.permutation(3)) if k == "box" else [1] + list(g.permutation([0, 2]))
        for i in ax[:{"edge": 2, "vertex": 3}.get(what, 1)]:
            side = int(g.integers(2)) if k == "box" or i != 1 else 0
            x[i], n[i] = side, 2 * side - 1
        return x * L, n
    f = float(g.integers(2)) * math.pi if seam or (what == "vertex") else u(0, 2 * math.pi)
    e = np.array([math.cos(f), math.sin(f), 0])
    z = np.array([0, 0, 1.])
    if k in ("cyl", "cone"):
        r1, r2 = (s["r"], s["r"]) if k == "cyl" else (s["r1"], s["r2"])
        t = (r2 - r1) / s["h"]
        n = e - t * z
        if k == "cone" and r2 == 0 and what == "vertex" and g.random() < .7:
            return z * s["h"], z
        if what in ("edge", "vertex"):
            top = int(g.integers(2)) if r2 > 0 else 0
            return e * (r2 if top else r1) + z * s["h"] * top, n / np.linalg.norm(n) + (2 * top - 1) * z
        if what == "flat":
            top = int(g.integers(2)) if r2 > 0 else 0
            return e * (r2 if top else r1) * u(0, .9) + z * s["h"] * top, (2 * top - 1) * z
        w = u(.1, .9)
        return e * (r1 + (r2 - r1) * w) + z * s["h"] * w, n
    c = u(-1, 1) if k == "sphere" else 0
    if k == "sphere":
        n = np.array([e[0] * math.sqrt(1 - c * c), e[1] * math.sqrt(1 - c * c), c]) if not seam else e         # the seam: the border between the two charts
        return n * s["r"], n
    a = float(g.integers(4)) * math.pi / 2 if seam or what == "vertex" else u(0, 2 * math.pi)
    n = e * math.cos(a) + z * math.sin(a)
    return e * s["R"] + n * s["r"], n


def make(seed, pair=None, conf=None):
    """The case: dict with a, b, pair, conf, gap (of the size) and near, the point of interest."""
    g = np.random.default_rng(seed)
    ka, kb = PAIRS[seed % len(PAIRS)] if pair is None else pair
    conf = conf or str(g.choice(CONFS, p=[.15, .35, .2, .2, .1]))
    if conf == "same" and ka != kb and {ka, kb} not in ({"cyl", "cone"}, {"box", "wave"}, {"cyl", "torus"}, {"cone", "torus"}, {"sphere", "cyl"}, {"sphere", "cone"}, {"sphere", "torus"}):
        conf = "pierce"
    grid = conf == "grid"
    A, B = solid(ka, g, grid), solid(kb, g, grid)
    gap, near = 0., np.zeros(3)
    if conf == "generic":
        B["q"] = rotation(g)
        near = place(A, g, "face")[0]
        B["o"] = near - B["q"] @ (corners(dict(B, q=np.eye(3), o=np.zeros(3))).mean(0) * g.uniform(.3, 1.2)) + g.normal(size=3) * .1
    elif conf == "touch":
        x, n = place(A, g, "face" if g.random() < .8 else "flat")
        y, k = place(B, g, "face" if g.random() < .8 else "flat")
        inner = g.random() < .5
        tw = float(g.choice([0, math.pi / 2, g.uniform(0, 6.28), g.uniform(0, 6.28)]))
        B["q"] = frame(n if inner else -n, tw) @ frame(k, 0).T
        if g.random() < .7:
            gap = float(g.choice([-1, 1]) * 10**g.uniform(-9.5, -2.5))
        B["o"] = x + n / np.linalg.norm(n) * gap - B["q"] @ y
        near = x
    elif conf == "pierce":
        x, n = place(A, g, str(g.choice(["face", "flat", "edge", "seam"])))
        y, k = place(B, g, str(g.choice(["edge", "vertex", "seam"])))
        B["q"] = rotation(g)
        B["o"] = x - B["q"] @ y
        near = x
    elif grid:
        q = [np.eye(3), np.array([[0, 0, 1.], [1, 0, 0], [0, 1, 0]]), np.array([[0, 1., 0], [0, 0, 1], [1, 0, 0]]), np.diag([1., -1, -1])]
        B["q"] = q[int(g.integers(4))]
        B["o"] = g.choice([-1., -.5, 0, 0, .5, 1.], 3)
    else:
        z = np.array([0, 0, 1.])
        near = place(A, g, "face")[0]
        if ka == kb:
            for k in ("r", "R", "r1", "r2", "h", "a", "b", "c", "w", "y"):
                if k in A and (g.random() < .75 or k in ("r1", "r2", "y")):
                    B[k] = A[k]
        if {ka, kb} == {"sphere", "cyl"} or {ka, kb} == {"cyl", "torus"}:         # the radius of the other one
            c, o = (A, B) if ka == "cyl" else (B, A)
            c["r"] = o["r"] if o["kind"] == "sphere" else o["R"] + o["r"] * float(g.choice([-1, 1, 0, .5]))
        if ka in ("box", "wave"):
            B["o"] = np.array([g.choice([0, g.uniform(-.5, .5)]) for _ in range(3)])
            if ka != kb and g.random() < .5:
                B["o"] = np.array([0, 0, 0.])
            if ka == kb == "wave":
                B["o"][0] = B["o"][1] = 0
                B["a"] = A["a"]
        else:
            B["q"] = frame(z, float(g.choice([0, math.pi / 2, g.uniform(0, 6.28)])))
            if g.random() < .3:
                B["q"] = B["q"] @ np.diag([1., -1, -1])
            B["o"] = z * float(g.choice([0, g.uniform(-1, 1)])) if ka != "sphere" or kb != "sphere" else np.zeros(3)
    Q = np.eye(3) if grid and g.random() < .7 or g.random() < .1 else rotation(g)
    size = float(g.choice([1, 1, 1, 1e-3, 1e3]))
    O = g.uniform(-2, 2, 3) * (0 if grid and g.random() < .7 else 1) + (g.uniform(-1, 1, 3) * 1e3 if g.random() < .1 else 0)
    for s in (A, B):
        s["o"], s["q"] = (Q @ s["o"] + O) * size, Q @ s["q"]
        for k in ("a", "b", "c", "r", "h", "r1", "r2", "R", "w"):
            if k in s:
                s[k] *= size
        if "y" in s:
            s["y"] = [v * size for v in s["y"]]
    return dict(seed=seed, pair=f"{ka}-{kb}", conf=conf, gap=gap, a=A, b=B, near=(Q @ near + O) * size, size=size)


def points(c, n=40):
    """Points in the box of both solids and around the place of interest."""
    g = np.random.default_rng(c["seed"] + 10**6)
    P = np.vstack([corners(c["a"]), corners(c["b"])])
    d = np.linalg.norm(np.ptp(P, axis=0))
    return np.vstack([g.uniform(P.min(0), P.max(0), (n, 3))] + [c["near"] + g.normal(size=(n // 2, 3)) * d * r for r in (.05, .005)]), d
