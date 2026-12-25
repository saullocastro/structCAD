"""Random `fragment`s of 2 to 7 shapes (solids, sheets, wires, points): python verification/robust/fragments.py FROM TO [--spend=60]

A shape is a list of plain numbers: [kind, origin, ...]. Checked for every case: the volume of the pieces is that of the union (up to the tolerance: points closer than 1e-6 of the size are one); every random point lies in exactly one piece if it
lies in a solid and in none otherwise, and all points of a piece lie in the same solids; free points are kept; the reversed order gives the same volume. One line for every failure,
with the smallest set of shapes that still fails; the last line counts."""
import json
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import numpy as np
import structcad as sc

KINDS = ("box", "cylinder", "sphere", "cone", "torus", "rect", "disk", "tube", "line", "circle", "point")
SOLIDS = KINDS[:5]


def shapes(seed):
    g = np.random.default_rng(seed)
    grid = g.random() < .5
    place = lambda: [float(v) for v in (g.integers(0, 5, 3) * .25 if grid else g.random(3) * 1.2)]
    size = lambda: float(g.integers(1, 5) * .25 if grid else g.uniform(.2, 1.))
    axis = lambda: [float(v) for v in (np.eye(3)[g.integers(3)] if grid else g.normal(size=3))]
    S = []
    for _ in range(g.integers(2, 8)):
        k = str(g.choice(KINDS, p=[.2, .15, .1, .05, .05, .12, .08, .05, .08, .05, .07]))
        o = place()
        S.append([k, o] + {"box": lambda: [size(), size(), size()], "cylinder": lambda: [size() / 2, size(), axis()], "sphere": lambda: [size() / 2], "cone": lambda: [size() / 2, size(), axis()],
                           "torus": lambda: [axis()], "rect": lambda: [size(), size(), axis()], "disk": lambda: [size() / 2, axis()], "tube": lambda: [size() / 2, size()],
                           "line": lambda: [[a + b + .1 for a, b in zip(o, place())]], "circle": lambda: [size() / 2, axis()], "point": lambda: []}[k]())
    return S


def make(m, q):
    k, o, *a = q
    v = lambda x: tuple(x)
    o = v(o)
    return {"box": lambda: m.box(*a, origin=o), "cylinder": lambda: m.cylinder(a[0], a[1], origin=o, axis=v(a[2])), "sphere": lambda: m.sphere(a[0], o), "cone": lambda: m.cone(a[0], 0, a[1], origin=o, axis=v(a[2])),
            "torus": lambda: m.torus(.5, .125, center=o, axis=v(a[0])), "rect": lambda: m.rect(a[0], a[1], origin=o, normal=v(a[2])), "disk": lambda: m.disk(o, a[0], normal=v(a[1])),
            "tube": lambda: m.circle(o, a[0], normal=(0, 0, 1)).extrude((0, 0, a[1])), "line": lambda: m.line(o, v(a[0])), "circle": lambda: m.circle(o, a[0], normal=v(a[1])), "point": lambda: m.point(o)}[k]()


def check(S, points=25):
    """What is wrong with the fragments of the shapes S, or an empty text."""
    m = sc.Model()
    T = [make(m, q) for q in S]
    try:
        f, r = m.fragment(T), m.fragment(T[::-1])
        solids = [t for t, q in zip(T, S) if q[0] in SOLIDS]
        if solids:
            u = m.fuse(solids) if len(solids) > 1 else solids[0]
            if abs(f.volume - u.volume) > 2e-7 * u.volume:
                return f"volume {f.volume!r} of the pieces, {u.volume!r} of the union"
            cells, kind = f.solids, {}
            for p in np.random.default_rng(0).uniform(*u.bbox, (points, 3)):
                p = tuple(map(float, p))
                w = tuple(s.contains(p) for s in solids)
                if 0 in w:
                    continue
                q = [i for i, c in enumerate(cells) if c.contains(p) == 1]
                if len(q) != (1 in w) or (q and kind.setdefault(q[0], w) != w):
                    return f"point {p}: in pieces {q}, on the sides {w} of the solids"
        if abs(f.volume - r.volume) > 2e-7 * max(f.volume, 1e-3):
            return f"volume {f.volume!r}, {r.volume!r} in the reversed order"
        V = np.array([v.point for v in f.vertices])
        for q in S:
            if q[0] == "point" and np.linalg.norm(V - q[1], axis=1).min() > 1e-6:
                return f"point {q[1]} is lost"
    except Exception as e:
        return f"{type(e).__name__}: {e}"
    return ""


def smallest(S):
    e, go = check(S), True
    while go:
        go = False
        for i in range(len(S)):
            if len(S) > 2 and (x := check(S[:i] + S[i + 1:])):
                S, e, go = S[:i] + S[i + 1:], x, True
                break
    return S, e


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x[0] != "-"]
    spend = float(dict(x[2:].split("=") for x in sys.argv[1:] if x[0] == "-").get("spend", 60))
    t0, n, bad = time.time(), 0, 0
    for i in range(int(a[0]), int(a[1])):
        if time.time() - t0 > spend:
            break
        n += 1
        if check(shapes(i)):
            S, e = smallest(shapes(i))
            bad += 1
            print(json.dumps(dict(seed=i, msg=e, shapes=S)), flush=True)
    print(json.dumps(dict(n=n, failed=bad)))
