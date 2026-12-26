"""Random drafts with a parting line against an integration of the definition that uses no CAD kernel: walls of revolution and a spline dome that go around the
direction, prisms, and a box with a curved parting surface. Volumes, and derivatives with respect to both angles and the height of the parting line.

    python drafts.py [number] [--part=i/n] [--out=directory]      with a directory, the parts that OCCT may know are written for drafts_occ.py
"""
import json
import os
import sys
import time
from math import pi, radians, sin, sqrt, tan
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))

N = 384
U = np.arange(N) * 2 * pi / N
K = np.fft.fftfreq(N, 1 / N)[:, None] * 1j
GAUSS = np.polynomial.legendre.leggauss(16)


def diff(x):
    """Derivative of a periodic function given at N equal steps."""
    return np.real(np.fft.ifft(np.fft.fft(x, axis=0) * K, axis=0))


def walls(c, lo, hi, above, below):
    """Volume between two heights of the solid with walls through the closed curve c (counter-clockwise), of slope `above` over it and `below` under it, both
    losing material away from it: the flux of x / 3 through walls and end faces."""
    T, V = diff(c), 0
    n = np.hypot(T[:, 0], T[:, 1])
    e = T[:, :2] / n[:, None]
    for t, s, end in ((above, 1, hi), (below, -1, lo)):
        q = -t * s * T[:, 2] / n
        M = e * q[:, None] + np.stack([e[:, 1], -e[:, 0]], 1) * np.sqrt(1 - q * q)[:, None]
        g = np.concatenate([-t * M, np.full((N, 1), s)], 1) * ((end - c[:, 2]) * s)[:, None]
        for a, w in zip(*GAUSS):
            V += s * w * pi / 3 * np.mean(np.sum((c + g * (1 + a) / 2) * np.cross(diff(c + g * (1 + a) / 2), g), 1))
        P = c + g
        D = diff(P)
        V += s * end * pi / 3 * np.mean(P[:, 0] * D[:, 1] - P[:, 1] * D[:, 0])
    return V


def level(A, P, k, up, down, above, below):
    """The same for a level line around the area A of the length P: the sections shrink like A - P t h + k (t h)^2."""
    return sum(A * h - P * t * h * h / 2 + k * t * t * h**3 / 3 for h, t in ((up, above), (down, below)))


def box(a, b, R, h, wx, wy, H, n=24):
    """Box |x| < wx, |y| < wy, 0 < z < H with the parting line z = h - R + sqrt(R^2 - x^2) and drafts a above, b below: sections by quadrature."""
    f, df = lambda x: np.sqrt(R * R - x * x) - R + h, lambda x: -x / np.sqrt(R * R - x * x)
    x0, w0 = np.polynomial.legendre.leggauss(n)

    def width(x, z):
        s = np.where(z > f(x), 1., -1.)
        t = np.where(z > f(x), tan(a), tan(b))

        def point(u):
            q = -t * s * df(u)
            g = (z - f(u)) * s * t
            return u - g * q, wy - g * np.sqrt(1 - q * q)
        u = x.copy()
        for _ in range(30):
            u = u - (point(u)[0] - x) * 2e-6 / (point(u + 1e-6)[0] - point(u - 1e-6)[0])
        return point(u)[1]
    V, z = 0, [0, f(wx), h, H]
    for l, r in zip(z, z[1:]):
        for g, w in zip((1 + x0) / 2, w0):
            y = l + (r - l) * (3 * g * g - 2 * g**3)                         # flat at both ends, where the crossing of the line is a square root
            X = wx - abs(y - f(wx)) * tan(a if y > f(wx) else b)
            c = R * R - (y - h + R)**2
            at = [-X, -sqrt(c), sqrt(c), X] if 0 < c < X * X else [-X, X]
            V += sum(w * (r - l) * 3 * g * (1 - g) * (q - p) * np.dot(w0, width((p + q) / 2 + (q - p) / 2 * x0, y)) for p, q in zip(at, at[1:]))
    return V


# walls of revolution (radius at a height) and a dome: name -> radius(z, direction)
RADIUS = {
    "cylinder": lambda z, e, r, s: r + 0 * z,
    "cone": lambda z, e, r, s: r - s * z,
    "sphere": lambda z, e, r, s: np.sqrt(r * r - z * z),
    "torus": lambda z, e, r, s: r + np.sqrt(.7**2 - z * z),
    "dome": lambda z, e, r, s: np.sqrt((1.4 - z) / (s * e[:, 0]**2 + (s + .1) * e[:, 1]**2)),
}


def around(kind, r, s, q):
    """The curve in which such a wall meets the surface z = q0 + q1 x + q2 y + q3 x^2 + q4 x y."""
    e, z = np.stack([np.cos(U), np.sin(U)], 1), np.full(N, q[0])
    for _ in range(200):
        x, y = (RADIUS[kind](z, e, r, s)[:, None] * e).T
        z = q[0] + q[1] * x + q[2] * y + q[3] * x * x + q[4] * x * y
    return np.stack([x, y, z], 1)


def part(i):
    """Numbers of the part i."""
    g = np.random.default_rng(9000 + i)
    u = lambda a, b: float(g.uniform(a, b))
    kind = ["cylinder", "cone", "sphere", "torus", "dome", "prism", "hole", "box"][i % 8]
    p = dict(kind=kind, a=u(-.15, .2), b=u(-.15, .2), z=u(-.12, .12), r=u(.9, 1.3), s=u(.3, .5), lo=-u(.35, .5), hi=u(.35, .5), whole=bool(g.random() < .3), sheet=int(g.integers(3)))
    p["q"] = [u(-.1, .1), u(-.1, .1), u(-.08, .08), u(-.05, .05)]
    p["w"], p["R"] = [u(.7, 1.2), u(.7, 1.2)], u(2., 5.)
    if kind == "torus":
        p["r"] += .5
    if p["whole"]:
        p["b"] = -p["a"]                                                     # one wall on both sides
    if kind == "prism" or p["sheet"] == 0:
        p["q"] = [0., 0., 0., 0.]
    elif p["sheet"] == 1:
        p["q"][2:] = [0., 0.]
    if kind in ("cylinder", "cone", "sphere", "torus", "dome", "hole"):      # the parting line stays on the wall
        while np.abs(around("cylinder" if kind == "hole" else kind, p["r"], p["s"], [p["z"], *p["q"]])[:, 2]).max() > .32:
            p["q"] = [x / 2 for x in p["q"]]
    return p


def volume(p):
    """Volume by integration."""
    a, b, lo, hi, z = (p[k] for k in ("a", "b", "lo", "hi", "z"))
    if p["kind"] == "prism":
        x, y = p["w"]
        return level(4 * x * y, 4 * (x + y), 4, hi - z, z - lo, tan(a), tan(b))
    if p["kind"] == "box":
        return box(a, b, p["R"], z - lo, *p["w"], hi - lo)
    q = [z, *p["q"]]
    if p["kind"] == "hole":
        return 16 * (hi - lo) - walls(around("cylinder", p["r"], 0, q), lo, hi, -tan(a), -tan(b))
    return walls(around(p["kind"], p["r"], p["s"], q), lo, hi, tan(a), tan(b))


def solid(m, p):
    """The solid before the draft, its walls, and the neutral surface."""
    lo, hi, r, s, z = p["lo"], p["hi"], p["r"], p["s"], m["z"]
    slab = lambda: m.box(16, 16, hi - lo, origin=(-8, -8, lo))
    kind, curved = p["kind"], lambda f: f.type != "plane"
    if kind in ("prism", "box"):
        x, y = p["w"]
        curved = lambda f: abs(f.normal[2]) < .5
        b = m.box(2 * x, 2 * y, hi - lo, origin=(-x, -y, lo))
    elif kind == "hole":
        b = m.box(4, 4, hi - lo, origin=(-2, -2, lo)) - m.cylinder(r, 4, origin=(0, 0, -2))
    elif kind == "cylinder":
        b = m.cylinder(r, hi - lo, origin=(0, 0, lo))
    elif kind == "cone":
        b = m.cone(r - s * lo, r - s * hi, hi - lo, origin=(0, 0, lo))
    elif kind == "sphere":
        b = m.sphere(r) & slab()
    elif kind == "torus":
        b = (m.torus(r, .7) & slab()) + m.cylinder(r, hi - lo, origin=(0, 0, lo))
    else:                                                                    # z = 1.4 - s x^2 - (s + .1) y^2, one Bezier face
        w, k = 2.6, (1, -1, 1)
        b = m.nurbs_face([[(w * (i - 1), w * (j - 1), 1.4 - w * w * (s * k[i] + (s + .1) * k[j])) for j in range(3)] for i in range(3)], 2, knots=([0, 0, 0, 1, 1, 1], [0, 0, 0, 1, 1, 1])).extrude((0, 0, -20)) & slab()
    if kind == "box":
        R = p["R"]
        a = radians(75) if R * sin(radians(75)) < 4 else 1.
        w = R * sin(a)
        g = m.arc(R, pi / 2 - a, pi / 2 + a, (0, -3, z - R), normal=(0, -1, 0), xdir=(1, 0, 0)).extrude((0, 6, 0))
        assert w > p["w"][0] + .2
        return b, curved, g
    q = p["q"]
    if not any(q[2:]):
        return b, curved, ((0, 0, z), (-q[0], -q[1], 1))
    w, k = 3., (1, -1, 1)
    return b, curved, m.nurbs_face([[(w * (i - 1), w * (j - 1), z + w * (q[0] * (i - 1) + q[1] * (j - 1)) + w * w * (q[2] * k[i] + q[3] * (i - 1) * (j - 1))) for j in range(3)] for i in range(3)], 2, knots=([0, 0, 0, 1, 1, 1], [0, 0, 0, 1, 1, 1]))


def made(p):
    """The drafted solid of structCAD, its base, and the time."""
    import structcad as sc
    m = sc.Model(a=p["a"], b=p["b"], z=p["z"])
    b, f, g = solid(m, p)
    t = time.perf_counter()
    s = b.draft(m["a"], f, g, direction=(0, 0, 1), other=None if p["whole"] else m["b"])
    return s, b, f, g, time.perf_counter() - t


def errors(p, s):
    """Relative error of the volume, and errors of its derivatives (fourth differences of the formula)."""
    M, V, h, r = s.measure(), volume(p), 2e-3, []
    for i, k in enumerate("abz"):
        if p["whole"] and k == "b":
            continue
        at = lambda x: volume({**p, k: p[k] + x, **({"b": -p["a"] - x} if p["whole"] and k == "a" else {})})
        r.append(abs(M["d_measure"][i] - (at(-2 * h) - 8 * at(-h) + 8 * at(h) - at(2 * h)) / 12 / h))
    return abs(M["measure"] / V - 1), max(r)


if __name__ == "__main__":
    n = int(([x for x in sys.argv[1:] if x.isdigit()] or [240])[0])
    k, of = map(int, ([x[7:] for x in sys.argv if x.startswith("--part=")] or ["0/1"])[0].split("/"))
    out = ([x[6:] for x in sys.argv if x.startswith("--out=")] or [None])[0]
    worst, bad, refused, times = {}, 0, 0, {}
    for i in range(k, n, of):
        p = part(i)
        try:
            s, b, f, g, t = made(p)
        except (ValueError, RuntimeError) as e:
            refused += 1
            print(f"{i} {p['kind']}: {type(e).__name__} {e}", flush=True)
            continue
        e = errors(p, s)
        w = worst.setdefault(p["kind"], [0, 0, 0])
        w[:] = [max(w[0], e[0]), max(w[1], e[1]), w[2] + 1]
        times.setdefault(p["kind"], []).append(t)
        if e[0] > 1e-9 or e[1] > 1e-7 or s.check() or s.degenerate_parameters():
            bad += 1
            print(f"{i} {p['kind']}: volume {e[0]:.1e}, derivatives {e[1]:.1e} {s.check()} {s.degenerate_parameters()} {p}", flush=True)
        if out and isinstance(g, tuple):
            os.makedirs(out, exist_ok=True)
            b.export(f"{out}/{i}.step")
            json.dump(dict(p, V=s.volume, t=t), open(f"{out}/{i}.json", "w"))
    for q, w in sorted(worst.items()):
        print(f"{q:9s} {w[2]:3d} parts, volume {w[0]:.1e}, derivatives {w[1]:.1e}, {1e3 * np.median(times[q]):.1f} ms")
    print(f"failures: {bad}, refused: {refused}")
