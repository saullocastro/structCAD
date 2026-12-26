"""Blends that run into holes, pockets, slots, bosses and ribs made before them, on random parts: python features.py [number] [first seed] [-v].

Two checks for every part. The first needs no kernel: the part is written as a rule for points, with the blend as the region outside of the rolling ball (or below the
chamfer), and compared with the signed distances of points close to the blend and its ends. The second is the volume of the other order: first the blend, then the features."""
import collections
import os
import sys
import time
import warnings
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import structcad as sc  # noqa: E402


def block(lo, hi):
    lo, hi = np.array(lo, float), np.array(hi, float)
    return (lambda m: m.box(*(hi - lo), origin=tuple(lo))), lambda x: np.max(np.maximum(lo - x, x - hi), axis=1)


def tube(o, a, r, h):
    o, a = np.array(o, float), np.array(a, float) / np.linalg.norm(a)

    def f(x):
        t = (x - o) @ a
        return np.maximum(np.maximum(-t, t - h), np.linalg.norm(x - o - t[:, None] * a, axis=1) - r)
    return (lambda m: m.cylinder(r, h, origin=tuple(o), axis=tuple(a))), f


def cone(o, r, slope, h):
    """Drill point or countersink: radius r at o, growing by `slope` per height."""
    o = np.array(o, float)
    return (lambda m: m.cone(r, r + slope * h, h, origin=tuple(o))), lambda x: np.maximum(np.maximum(o[2] - x[:, 2], x[:, 2] - o[2] - h), (np.linalg.norm((x - o)[:, :2], axis=1) - r - slope * (x[:, 2] - o[2])) / np.hypot(1, slope))


def part(seed):
    """Makers and rules: base, blend (with the edge as a rule), features with their sign, and a box around the blend."""
    g = np.random.default_rng(seed)
    r, h, kind, blend = g.uniform(2, 6), g.uniform(7, 12), ("wall", "boss", "edge", "rim")[seed % 4], "chamfer" if g.random() < .25 else "fillet"
    # the distances (p, q) of a point from the two faces, into the space of the blend
    if kind == "wall":
        base = [block((0, 0, 0), (90, 50, h)), block((0, 0, h), (10, 50, h + 35))]
        pq, edge = (lambda x: (x[:, 0] - 10, x[:, 2] - h)), lambda e: abs(e.midpoint[2] - h) + abs(e.midpoint[0] - 10) < 1e-6
        at, box = (lambda d, s: (10 + d, 25 + s, h)), ((8, 0, h - 3), (12 + r, 50, h + r + 2))
    elif kind == "boss":
        R = g.uniform(12, 20)
        base = [tube((0, 0, 0), (0, 0, 1), 50, h), tube((0, 0, h), (0, 0, 1), R, 35)]
        rad = lambda x: np.hypot(x[:, 0], x[:, 1])
        pq, edge = (lambda x: (rad(x) - R, x[:, 2] - h)), lambda e: all(abs(e.point_at(t)[2] - h) + abs(np.hypot(*e.point_at(t)[:2]) - R) < 1e-6 for t in (.1, .5))
        at, box = (lambda d, s: ((R + d) * np.cos(s / R), (R + d) * np.sin(s / R), h)), ((-R - r, -R - r, h - 3), (R + r, R + r, h + r + 2))
    elif kind == "edge":
        base = [block((0, 0, 0), (60, 50, h + 6))]
        pq, edge = (lambda x: (60 - x[:, 0], h + 6 - x[:, 2])), lambda e: abs(e.midpoint[2] - h - 6) + abs(e.midpoint[0] - 60) < 1e-6
        at, box = (lambda d, s: (60 - d, 25 + s, h + 6)), ((58 - r, 0, h + 3 - r), (61, 50, h + 7))
    else:
        base = [tube((0, 0, 0), (0, 0, 1), 40, h + 6)]
        rad = lambda x: np.hypot(x[:, 0], x[:, 1])
        pq, edge = (lambda x: (40 - rad(x), h + 6 - x[:, 2])), lambda e: all(abs(e.point_at(t)[2] - h - 6) + abs(np.hypot(*e.point_at(t)[:2]) - 40) < 1e-6 for t in (.1, .5))
        at, box = (lambda d, s: ((40 - d) * np.cos(s / 40), (40 - d) * np.sin(s / 40), h + 6)), ((-40, -40, h + 3 - r), (41, 41, h + 7))
    concave = kind in ("wall", "boss")

    def corner(x):                                          # negative in the region between the edge and the blend
        p, q = pq(x)
        return np.max([-p, -q, r - np.hypot(p - r, q - r) if blend == "fillet" else (p + q - r) / 2**.5, p - r, q - r], axis=0)
    strip = 0.
    features, names, places = [], [], [-14, 0, 14] if kind != "boss" else [-22, 0, 22]
    for s in places[:int(g.integers(1, 4))]:
        what, w = str(g.choice(["hole", "inclined", "pocket", "slot", "blind", "bore", "boss", "rib", "side"])), g.uniform(1.5, 4)
        d = g.uniform(-.3, .95) * r + w                     # axis; at a negative number the feature cuts the edge itself
        o = np.array(at(d, s), float)
        top = o[2]
        if what in ("boss", "rib") and not concave:
            what = "hole"
        if what == "hole":
            f = [(-1, tube((o[0], o[1], -5), (0, 0, 1), w, 80))]
        elif what == "inclined":
            a = np.array([g.uniform(-.2, .2), g.uniform(-.2, .2), 1])
            f = [(-1, tube(o - 40 * a, a, w, 90))]
        elif what == "pocket":
            f = [(-1, block((o[0] - w, o[1] - w, top - 4), (o[0] + w, o[1] + w, 90)))]
        elif what == "slot":
            f = [(-1, block((o[0] - w, o[1] - w, top - 3), (o[0] + 200, o[1] + w, 90)))]
        elif what == "blind":
            f = [(-1, tube((o[0], o[1], top - 3), (0, 0, 1), w, 80)), (-1, cone((o[0], o[1], top - 3 - .4 * w), .5 * w, 1.25, .4 * w))]
        elif what == "bore":
            f = [(-1, tube((o[0], o[1], -5), (0, 0, 1), .5 * w, 80)), (-1, tube((o[0], o[1], top - 3), (0, 0, 1), w, 80))]
        elif what == "boss":
            f = [(1, tube((o[0], o[1], top - 2), (0, 0, 1), w, 2 + g.uniform(1.2, 3) * r))]
        elif what == "rib":
            f = [(1, block((o[0] - w, o[1] - w, top - 2), (o[0] + w, o[1] + w, top + g.uniform(1.2, 3) * r)))]
        else:                                               # across the other face
            z = top + (1 if concave else -1) * (g.uniform(-.2, .9) * r + w)
            u = np.array(at(100, s), float) - np.array(at(0, s), float)
            f = [(-1, tube(np.array([*at(-6 if concave else -3, s)[:2], z]), u, w, 60 if concave else 12))]
        features += f
        names.append(what)
        gap = abs(dict(pocket=4, slot=3, blind=3, bore=3).get(what, 1e9) - r)          # a floor this close to the end of the blend: below the tolerance of the kernel both are one,
        if gap < 1e-7 * 100:                                                            # and a strip of this height belongs to either side
            strip += gap * 2 * w * r
    return dict(base=base, r=r, blend=blend, concave=concave, edge=edge, corner=corner, features=features, box=box, strip=strip, name=f"{kind} {blend} r={r:.2f} " + "+".join(names))


def run(seed):
    q = part(seed)
    m = sc.Model()
    s = q["base"][0][0](m)
    for f, _ in q["base"][1:]:
        s = s + f(m)
    blended = lambda s: getattr(s, q["blend"])(q["r"], q["edge"])
    then = blended(s)
    try:
        for z, (f, _) in q["features"]:
            s, then = (s + f(m), then + f(m)) if z > 0 else (s - f(m), then - f(m))
    except (ValueError, RuntimeError) as e:                 # the Boolean of the part itself, not the blend
        return q["name"], "not made", str(e), 0
    border = s.check()                                      # features that pass an edge within the tolerance of the check, before any blend
    t = time.perf_counter()
    try:
        s = blended(s)
    except (ValueError, RuntimeError) as e:
        return q["name"], "refused", str(e), 0
    t = time.perf_counter() - t
    x = np.random.default_rng(seed).uniform(*q["box"], (3000, 3))
    v = np.min([f(x) for _, f in q["base"]], axis=0)
    v = np.minimum(v, q["corner"](x)) if q["concave"] else np.maximum(v, -q["corner"](x))
    for z, (_, f) in q["features"]:
        v = np.minimum(v, f(x)) if z > 0 else np.maximum(v, -f(x))
    x, v = x[np.abs(v) > 1e-4], v[np.abs(v) > 1e-4]
    bad = [tuple(p) for p, a, b in zip(x, v, s.distances(x).value) if (a < 0) != (b < 0)]
    dv, limit = s.volume / then.volume - 1, 1e-9 + q["strip"] / then.volume
    kinds = lambda s: sorted(d.kind for d in s.check())
    if not bad and abs(dv) <= limit and (border or kinds(s) and kinds(s) == kinds(then)):      # or where seams of two faces nearly meet on the blend: the other order has the same short edge
        return q["name"], "right, part with nearly touching edges", "", t
    if bad or abs(dv) > limit or s.check():
        return q["name"], "WRONG", f"{len(bad)} points {bad[:1]}, volume {dv:+.1e}, {s.check()[:1]}", t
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
            print(i, name, what, why.split("added again: ")[-1][-230:], f"{1e3 * t:.0f} ms", flush=True)
    print(dict(count), f"median {1e3 * float(np.median(T)):.0f} ms")
