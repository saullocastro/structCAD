"""Draft of walls that already have blends at the foot or the top, on random parts: python drafts_blended.py [number] [first seed] [-v].

Two checks. For walls with one section (a wall on a plate, a round boss) the first needs no kernel: a rule for points, with the wall turned about its line in the neutral plane
and the rolling ball between it and the plate or the top. The second, for all parts, is the other order: the sharp part is drafted and then blended, which must give the same
volume, the same derivatives and the same points."""
import collections
import os
import sys
import time
import warnings
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import structcad as sc  # noqa: E402
KINDS = "wall", "round", "boss", "pocket", "block", "rounded"


def between(p, r, o, n1, n2):
    """Points of a plane between two lines through o with the unit normals n1, n2 into the empty space (or into the material), and the circle of radius r that touches both."""
    p, s = p - o, (n1 + n2) / np.linalg.norm(n1 + n2)
    c = r / (n1 @ s)                                        # centre at c s, contact points at its feet
    along = p @ s
    return np.max([-(p @ n1), -(p @ n2), r - np.linalg.norm(p - c * s, axis=1), along - (c - r * (n1 @ s))], axis=0)


def part(seed):
    g = np.random.default_rng(seed)
    kind, r, R, a, h, H = KINDS[seed % 6], g.uniform(1.5, 4), g.uniform(5, 8), g.uniform(-.06, .16), g.uniform(8, 12), g.uniform(14, 26)
    foot, top = [(1, 0), (0, 1), (1, 1)][int(g.integers(3))]
    if kind in ("pocket", "block"):
        foot, top = 1, 0
    r2 = r if g.random() < .5 else g.uniform(1.5, 4)        # of the top
    z0 = h + g.choice([0, H, g.uniform(0, H)])              # neutral plane
    return dict(kind=kind, r=r, R=R, a=a, h=h, H=H, foot=foot, top=top, r2=r2, z0=z0, name=f"{kind} r={r:.2f} r2={r2:.2f} R={R:.2f} a={a:.3f} z0-h={z0 - h:.1f} H={H:.1f} " + "+".join(["foot"] * foot + ["top"] * top))


def make(q, m, first):
    """The part; first: blended before the draft."""
    kind, h, H, r, r2, a, z0 = q["kind"], q["h"], q["H"], m["r"], m["r2"], m["a"], q["z0"]
    if kind == "wall":
        s = m.box(60, 30, h) + m.box(20, 30, H, origin=(0, 0, h))
        wall = lambda f: f.type == "plane" and abs(f.normal[0] - 1) < .1 and f.centroid[0] < 30 and f.centroid[2] > h
    elif kind == "round":
        s = m.cylinder(40, h) + m.cylinder(15, H, origin=(0, 0, h))
        wall = lambda f: f.type in ("cylinder", "cone") and f.centroid[2] > h
    elif kind == "pocket":
        s = m.box(70, 60, h + H) - m.box(40, 30, H + 5, origin=(15, 15, h))
        if q["R"] > q["r"] + H * abs(q["a"]) + .5:
            s = s.fillet(q["R"], lambda e: abs(e.midpoint[2] - h - H / 2) < 1e-6 and 14 < e.midpoint[0] < 56 and 14 < e.midpoint[1] < 46)
        wall = lambda f: abs(f.centroid[2] - h - H / 2) < .3 * H and 14 < f.centroid[0] < 56 and 14 < f.centroid[1] < 46
    elif kind == "block":                                   # blended at the top all around
        s = m.box(50, 40, H, origin=(0, 0, h))
        wall = lambda f: abs(f.centroid[2] - h - H / 2) < .3 * H
    else:
        s = m.box(70, 60, h) + m.box(40, 30, H, origin=(15, 15, h))
        if kind == "rounded":
            s = s.fillet(q["R"], lambda e: abs(e.midpoint[2] - h - H / 2) < 1e-6)
        wall = lambda f: abs(f.centroid[2] - h - H / 2) < .3 * H

    def blended(s):
        lo, hi = h, h + H
        if kind == "block":
            lo = hi
        inner = lambda e: (kind != "wall" or abs(e.point_at(.3)[0] - 20) < 9 and abs(e.point_at(.3)[0] - e.point_at(.7)[0]) < 1e-6) and (kind != "round" or np.hypot(*e.point_at(.3)[:2]) < 30) and (kind not in ("boss", "rounded", "pocket") or 8 < e.point_at(.3)[0] < 62 and 8 < e.point_at(.3)[1] < 52)
        at = lambda z: [e for e in s.edges if inner(e) and all(abs(e.point_at(t)[2] - z) < 1e-6 for t in (0, .3, .7, 1))]
        sets = {}
        if q["foot"]:
            sets[tuple(at(lo))] = r
        if q["top"]:
            sets[tuple(at(hi))] = r2
        return s.fillet(sets) if len(sets) > 1 else s.fillet(*[(v, list(k)) for k, v in sets.items()][0])

    def drafted(s):
        w = [f for f in s.faces if wall(f)]
        assert w, "no wall"
        return s.draft(a, w, ((0, 0, z0), (0, 0, 1)), direction=(0, 0, 1))
    if first:
        s = blended(s)
        t = time.perf_counter()
        return drafted(s), time.perf_counter() - t
    return blended(drafted(s)), 0


def rule(q, x):
    """Negative inside, for the kinds "wall" and "round"."""
    X = np.hypot(x[:, 0], x[:, 1]) if q["kind"] == "round" else x[:, 0]
    p, h, H, x0, t = np.c_[X, x[:, 2]], q["h"], q["H"], 15 if q["kind"] == "round" else 20, np.tan(q["a"])
    far = 40 if q["kind"] == "round" else 60
    n = np.array([np.cos(q["a"]), np.sin(q["a"])])           # of the wall: x = x0 - t (z - z0)
    at = lambda z: np.array([x0 - t * (z - q["z0"]), z])
    up = np.array([0, 1.])
    boss = np.max([(p - at(h)) @ n, p[:, 1] - h - H, h - 1 - p[:, 1]], axis=0)
    if q["top"]:
        boss = np.maximum(boss, -between(p, q["r2"], at(h + H), -n, -up))
    v = np.minimum(np.maximum(p[:, 1] - h, p[:, 0] - far), boss)
    return np.minimum(v, between(p, q["r"], at(h), n, up)) if q["foot"] else v


def run(seed):
    q = part(seed)
    p = {k: q[k] for k in ("r", "r2", "a")}
    try:
        then, _ = make(q, sc.Model(**p), False)
        why = None
    except (ValueError, RuntimeError) as e:
        then, why = None, str(e)
    try:
        s, t = make(q, sc.Model(**p), True)
    except (ValueError, RuntimeError) as e:
        return q["name"], "refused" if then else "impossible", str(e) if then else why, 0
    if q["kind"] in ("wall", "round"):
        x = np.random.default_rng(seed).uniform((-22 if q["kind"] == "round" else 8, .01, q["h"] - 1), (26, 26, q["h"] + q["H"] + 1), (2500, 3))
        v = rule(q, x)
        x, v = x[np.abs(v) > 1e-4], v[np.abs(v) > 1e-4]
        bad = [tuple(y) for y, a, b in zip(x, v, s.distances(x).value) if (a < 0) != (b < 0)]
        if bad:
            return q["name"], "WRONG", f"{len(bad)} points {bad[:2]}", t
    elif then is None:
        return q["name"], "WRONG", "the other order is refused: " + why, t
    if then is not None:
        x = np.random.default_rng(seed).uniform((0, 0, q["h"] - 1), (60, 50, q["h"] + q["H"] + 1), (300, 3))
        dv, dd, dx = s.volume / then.volume - 1, np.abs(s.measure()["d_measure"] - then.measure()["d_measure"]).max() / s.volume, np.abs(s.distances(x).value - then.distances(x).value).max()
        if abs(dv) > 1e-9 or dd > 1e-8 or dx > 1e-5 or s.check():
            return q["name"], "WRONG", f"volume {dv:+.1e}, derivatives {dd:.1e}, distances {dx:.1e} {s.check()[:1]}", t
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
            print(i, name, what, why[-230:], f"{1e3 * t:.0f} ms", flush=True)
    print(dict(count), f"median {1e3 * float(np.median(T)):.0f} ms")
