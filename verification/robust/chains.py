"""Chains of Booleans: python verification/robust/chains.py FROM TO [--steps=20] [--spend=60]

Every seed starts from a part (box, block with fillets, chamfers, an offset, a loft, a sweep or a shell), of a size of 1e-3, 1 or 1e3 and sometimes far from the origin, and
applies one tool after the other, many of them on a coarse grid, so that faces, edges and vertices coincide. After each step the volumes have to satisfy
V(A&B) + V(A-B) = V(A) and V(A+B) = V(A) + V(B - A), random points have to be on the side that the operands say, and at the end the closed form of the mesh (every edge used
twice in opposite sense) and its volume are checked. One line of JSON per seed; the last line is a summary."""
import json
import math
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import numpy as np
import structcad as sc


def start(m, g, s, o):
    k = g.choice(["box", "fillet", "chamfer", "offset", "loft", "sweep", "shell", "cylinder"])
    a = g.integers(4, 9, 3) * 0.25 * s
    b = m.box(*a, origin=tuple(o))
    if k == "fillet":
        b = b.fillet(0.2 * s, [e for e in b.edges if g.random() < 0.5] or [b.edges[0]])
    elif k == "chamfer":
        b = b.chamfer(0.125 * s, [e for e in b.edges if g.random() < 0.5] or [b.edges[0]])
    elif k == "offset":
        b = b.offset(0.125 * s, joints="round")
    elif k == "shell":
        b = b.shell(0.125 * s)
    elif k == "loft":
        r = [m.rect(x * s, y * s, origin=tuple(o + np.array([0, 0, z * s])), normal=(0, 0, 1)) for x, y, z in ((1, 1, 0), (1.25, .75, .75), (.75, 1.25, 1.5))]
        b = m.loft(r)
    elif k == "sweep":
        p = m.spline([tuple(o + s * np.array(q)) for q in ((0, 0, 0), (0, .25, .75), (0, .75, 1.25), (0, 1.5, 1.5))])
        b = m.sweep(m.disk(tuple(o), 0.375 * s, normal=(0, .3, 1)), p)
    elif k == "cylinder":
        b = m.cylinder(0.5 * s, 1.5 * s, origin=tuple(o))
    return str(k), b


def tool(m, g, A, s, o):
    lo, hi = map(np.array, A.bbox)
    c = lo + g.random(3) * (hi - lo)
    grid = g.random() < 0.6
    if grid:
        c = o + np.round((c - o) / (0.25 * s)) * 0.25 * s
        ax = np.eye(3)[g.integers(3)] * g.choice([-1, 1])
        r = lambda a, b: float(g.integers(max(1, round(4 * a)), round(4 * b) + 1)) * 0.25 * s
    else:
        ax = g.normal(size=3)
        ax /= np.linalg.norm(ax)
        r = lambda a, b: float(g.uniform(a, b)) * s
    k = str(g.choice(["box", "cylinder", "cone", "sphere", "torus", "fillet"]))
    c, ax = tuple(map(float, c)), tuple(map(float, ax))
    if k == "box":
        return k, m.box(r(.25, 1), r(.25, 1), r(.25, 1), origin=c)
    if k == "cylinder":
        return k, m.cylinder(r(.25, .5), r(.25, 1.5), origin=c, axis=ax)
    if k == "cone":
        return k, m.cone(r(.25, .75), 0.25 * s * float(g.integers(0, 2)) * .5, r(.25, 1), origin=c, axis=ax)
    if k == "sphere":
        return k, m.sphere(r(.25, .5), center=c)
    if k == "torus":
        return k, m.torus(0.5 * s, 0.25 * s * float(g.choice([.5, .8])), center=c, axis=ax)
    b = m.box(.5 * s, .5 * s, .75 * s, origin=c)
    return k, b.fillet(.125 * s, b.edges[: int(g.integers(1, 13))])


def closed(x, t):
    e = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
    n = len(x)
    return np.array_equal(np.sort(e[:, 0].astype(np.int64) * n + e[:, 1]), np.sort(e[:, 1].astype(np.int64) * n + e[:, 0]))


def run(seed, steps, hook=None):
    g = np.random.default_rng(seed)
    s = float(g.choice([1, 1, 1e-3, 1e3]))
    o = (np.array([0., 0, 0]) if g.random() < .7 else np.round(g.normal(size=3) * 100) * s)
    m = sc.Model()
    try:
        k, A = start(m, g, s, o)
    except Exception as e:
        return dict(r="start", msg=str(e)[:150])
    log, worst = [k], 0
    for i in range(steps):
        try:
            k, B = tool(m, g, A, s, o)
        except Exception as e:
            return dict(r="tool", msg=str(e)[:150], log=log)
        op = str(g.choice(["-", "+", "&"], p=[.5, .45, .05]))
        log.append(op + k)
        if hook:
            hook(i, op, A, B)
        va, vb = A.volume, B.volume
        try:
            C, D, U, W = A & B, A - B, A + B, B - A
            c, d, u, w = (x.volume if x.solids else 0. for x in (C, D, U, W))
        except Exception as e:
            return dict(r="refused", step=i, msg=str(e)[:200], log=log, size=s)
        err = max(abs(c + d - va), abs(u - va - w), abs(u + c - va - vb)) / max(va, vb)
        worst = max(worst, err)
        lo, hi = map(np.array, B.bbox)
        bad = 0
        for p in lo + (hi - lo) * g.uniform(-.05, 1.05, (12, 3)):
            p = tuple(map(float, p))
            a, b = A.contains(p), B.contains(p)
            if a and b:
                have = [(x.contains(p) if x.solids else -1) > 0 for x in (C, D, U, W)]
                bad += have != [a > 0 and b > 0, a > 0 and b < 0, a > 0 or b > 0, b > 0 and a < 0]
        if bad or err > 1e-6:
            return dict(r="wrong", step=i, msg=f"err {err:.1e}, points {bad}", log=log, size=s)
        n = dict(zip("&-+", (C, D, U)))[op]
        A = n if n.solids and n.volume > .05 * s**3 else A
    try:
        t = A.tessellate(.01 * s)
        x, y = np.asarray(t.nodes), np.asarray(t.triangles)
        ok = closed(x, y)
        v = np.einsum("ij,ij->", x[y[:, 0]] - x[0], np.cross(x[y[:, 1]] - x[0], x[y[:, 2]] - x[0])) / 6
    except Exception as e:
        return dict(r="mesh", msg=str(e)[:200], log=log, size=s)
    if not ok or abs(v / A.volume - 1) > .1:
        return dict(r="mesh", msg=f"closed {ok}, volume {v / A.volume - 1:.1e}", log=log, size=s)
    return dict(r="ok" if worst < 1e-9 else "inexact", err=worst, faces=len(A.faces))


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x[0] != "-"]
    q = dict(x[2:].split("=") for x in sys.argv[1:] if x[0] == "-")
    t0, count = time.time(), {}
    for i in range(int(a[0]), int(a[1])):
        if time.time() - t0 > float(q.get("spend", 60)):
            break
        r = run(i, int(q.get("steps", 20)))
        count[r["r"]] = count.get(r["r"], 0) + 1
        if r["r"] != "ok":
            print(json.dumps(dict(seed=i, **r)), flush=True)
    print(json.dumps(count))
