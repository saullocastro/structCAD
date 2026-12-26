"""Blends of edges next to faces that two solids share, on random parts: python shared.py [number] [first seed] [-v].

Two checks. The first needs no kernel: every solid is written as a rule for points, with the space between the edge and the rolling ball (or the chamfer) given to the solid on
its side of the continued shared face, and compared with the signed distances of points near the blend, solid by solid. The second is the volume of the other order: the parts
fused and then blended."""
import collections
import os
import sys
import time
import warnings
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import structcad as sc  # noqa: E402
KINDS = "wedge", "boss", "blades", "pin", "stairs", "tiles"


def box(lo, hi):
    lo, hi = np.array(lo, float), np.array(hi, float)
    return (lambda m: m.box(*(hi - lo), origin=tuple(lo))), lambda x: np.max(np.maximum(lo - x, x - hi), axis=1)


def tube(r, z0, z1):
    return (lambda m: m.cylinder(r, z1 - z0, origin=(0, 0, z0))), lambda x: np.maximum(np.maximum(z0 - x[:, 2], x[:, 2] - z1), np.hypot(x[:, 0], x[:, 1]) - r)


def wedge(phi, side, w):
    """Prism along y below a top that leaves the origin at the angle phi to the horizontal, on one side of x = 0."""
    h, t = 25., np.tan(phi)
    p = [(0, 0, 0), (side * w, 0, w * t), (side * w, 0, -h), (0, 0, -h)]
    c = np.array([(side * -np.sin(phi), 0, np.cos(phi)), (side, 0, 0), (-side, 0, 0), (0, 0, -1), (0, -1, 0), (0, 1, 0)])
    d = np.array([0, w, 0, h, 0, 30])
    return (lambda m: m.polygon(p[::int(side)]).extrude((0, 30, 0))), lambda x: np.max(x @ c.T - d, axis=1)


def corner(p, q, r, blend):
    """Negative between two faces at right angles, at the distances p and q, and the blend."""
    return np.max([-p, -q, r - np.hypot(p - r, q - r) if blend == "fillet" else (p + q - r) / 2**.5, p - r, q - r], axis=0)


def part(seed):
    """Solids (makers and rules), the solids that get the material and its rule for each, or the rule of what is cut off; a point on every edge; a box around the blend."""
    g = np.random.default_rng(seed)
    kind, blend, r, h = KINDS[seed % 6], "chamfer" if g.random() < .3 else "fillet", g.uniform(1, 5), g.uniform(6, 12)
    cut, name = None, f"{kind} {blend} r={r:.2f}"
    if kind == "wedge":                                     # both tops slope, up or down
        a, b = g.uniform(-.7, 1.1, 2)
        a += .3 * (abs(a + b) < .3)
        S = [wedge(a, -1, 30), wedge(b, 1, 30)]
        u, v = np.array([-np.cos(a), np.sin(a)]), np.array([np.cos(b), np.sin(b)])
        half = .5 * np.arccos(u @ v)                        # half the angle between the tops, in the material or in the free space
        e, z = (u + v) / np.linalg.norm(u + v), np.sign(a + b)

        def fill(x):
            y = x[:, [0, 2]]
            s, d = y @ e, np.abs(y @ [-e[1], e[0]])
            face = d * np.cos(half) - s * np.sin(half)      # above both tops
            if blend == "chamfer":
                return np.maximum(face, s - r * np.cos(half))
            c = r / np.sin(half)
            return np.max([face, r - np.hypot(s - c, d), s - c + r * np.sin(half)], axis=0)
        give = {0: lambda x: np.maximum(fill(x), x[:, 0]), 1: lambda x: np.maximum(fill(x), -x[:, 0])} if z > 0 else {}
        cut = None if z > 0 else fill
        at, lim = [(0, 15, 0)], ((-9, 0, -9), (9, 30, 9))
        name += f" {a:.2f} {b:.2f}"
        if blend == "fillet" and r / np.tan(half) > 25 * min(np.cos(a), np.cos(b)):
            r = 1.
    elif kind == "boss":
        R = g.uniform(8, 18)
        S = [box((-40, -40, 0), (40, 40, h)), tube(R, h, h + 25)]
        give = {1: lambda x: corner(np.hypot(x[:, 0], x[:, 1]) - R, x[:, 2] - h, r, blend)}
        at, lim = [(R, 0, h), (-R, 0, h)], ((-R - r, -R - r, h - 2), (R + r, R + r, h + r + 2))
    elif kind == "pin":                                     # in a hole of the plate, which gets the material
        R = g.uniform(8, 18)
        S = [box((-40, -40, 0), (40, 40, h)), tube(R, g.choice([0, -5, 2]), h + 25)]
        flat = S[0][1]
        S[0] = (lambda m, p=S[0][0], c=S[1][0]: p(m) - c(m)), lambda x, c=S[1][1]: np.maximum(flat(x), -c(x))
        give = {0: lambda x: corner(np.hypot(x[:, 0], x[:, 1]) - R, x[:, 2] - h, r, blend)}
        at, lim = [(R, 0, h), (-R, 0, h)], ((-R - r, -R - r, h - 2), (R + r, R + r, h + r + 2))
    elif kind == "blades":
        t, n = g.uniform(2, 6), int(g.integers(1, 4))
        S = [box((-40, 0, 0), (40, 30, h))] + [box((24 * i - 24 - t, 0, h), (24 * i - 24 + t, 30, h + 20)) for i in range(n)]
        give = {i + 1: lambda x, i=i: corner(np.abs(x[:, 0] - 24 * i + 24) - t, x[:, 2] - h, r, blend) for i in range(n)}
        at, lim = [(24 * i - 24 + s * t, 15, h) for i in range(n) for s in (-1, 1)], ((-40, 0, h - 2), (40, 30, h + r + 2))
    elif kind == "stairs":
        S = [box((0, 0, 0), (20, 30, h + 20)), box((20, 0, 0), (40, 30, h + 10)), box((40, 0, 0), (60, 30, h))]
        give = {1: lambda x: corner(x[:, 0] - 20, x[:, 2] - h - 10, r, blend), 2: lambda x: corner(x[:, 0] - 40, x[:, 2] - h, r, blend)}
        at, lim = [(20, 15, h + 10), (40, 15, h)], ((18, 0, h - 2), (48, 30, h + 18))
    else:                                                   # a wall on two plates, or beside them: then the plates share the material
        y, beside = g.uniform(8, 22), g.random() < .5
        S = [box((-10, 0, -5 if beside else h), (0, 30, h + 20)), box((0 if beside else -10, 0, 0), (30, y, h)), box((0 if beside else -10, y, 0), (30, 30, h))]
        f = lambda x: corner(x[:, 0], x[:, 2] - h, r, blend)
        give = {1: lambda x: np.maximum(f(x), x[:, 1] - y), 2: lambda x: np.maximum(f(x), y - x[:, 1])} if beside else {0: f}
        at, lim = [(0, y / 2, h), (0, (y + 30) / 2, h)], ((-2, 0, h - 2), (r + 2, 30, h + r + 2))
        name += " beside" if beside else " above"
    return dict(solids=S, r=r, blend=blend, give=give, cut=cut, at=at, box=lim, name=name)


def run(seed, size=1.):
    q = part(seed)
    m = sc.Model(r=q["r"])
    try:
        P = [f(m) for f, _ in q["solids"]]
    except ValueError as e:                                 # an outline drawn by chance that crosses itself
        return q["name"], "not made", str(e), 0
    s, U = P[0], P[0]
    for p in P[1:]:
        s, U = s.fragment(p), U + p
    on = lambda s: [e for e in s.edges if any(np.min(np.linalg.norm([np.subtract(e.point_at(i / 48), p) for i in range(49)], axis=1)) < .7 and abs(e.midpoint[2] - p[2]) < 1e-6 and abs(e.point_at(.3)[2] - p[2]) < 1e-6 for p in q["at"]) and (len(q["at"]) != 1 or abs(e.midpoint[0]) < 1e-6)]
    if len(s.solids) != len(P):
        return q["name"], "not made", "fragment", 0
    t = time.perf_counter()
    try:
        b = getattr(s, q["blend"])(m["r"], on(s))
    except (ValueError, RuntimeError) as e:
        return q["name"], "refused", str(e), 0
    t = time.perf_counter() - t
    u = getattr(U, q["blend"])(m["r"], on(U))
    x, bad = np.random.default_rng(seed).uniform(*q["box"], (1500, 3)), []
    if len(b.solids) != len(P):
        return q["name"], "WRONG", f"{len(b.solids)} solids", t
    for i, (_, f) in enumerate(q["solids"]):
        v = f(x)
        if i in q["give"]:
            v = np.minimum(v, q["give"][i](x))
        if q["cut"]:
            v = np.maximum(v, -q["cut"](x))
        k = np.abs(v) > 1e-4
        bad += [(i, *p) for p, a, c in zip(x[k], v[k], b.solids[i].distances(x[k]).value) if (a < 0) != (c < 0)]
    dv, dd = b.volume / u.volume - 1, b.measure()["d_measure"][0] - u.measure()["d_measure"][0]
    if bad or abs(dv) > 1e-10 or abs(dd) > 1e-7 * max(1, abs(u.measure()["d_measure"][0])) or b.check():
        return q["name"], "WRONG", f"{len(bad)} points {bad[:1]}, volume {dv:+.1e}, derivative {dd:+.1e}, {b.check()[:1]}", t
    return q["name"], "right", "", t


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    a = [int(x) for x in sys.argv[1:] if x != "-v"]
    n, first, count, T = a[0] if a else 120, a[1] if len(a) > 1 else 0, collections.Counter(), []
    for i in range(first, first + n):
        name, what, why, t = run(i)
        count[what] += 1
        if what == "right":
            T.append(t)
        if what != "right" or "-v" in sys.argv:
            print(i, name, what, why[-260:], f"{1e3 * t:.0f} ms", flush=True)
    print(dict(count), f"median {1e3 * float(np.median(T)):.0f} ms")
