"""Thin-walled parts as shells of solids with drafted walls, fillets, ribs, and holes that become bosses inside: python thin.py [number] [first seed] [-v] [--count: only made or refused]
[--deep=N: 4000 N points, and 40 N on both sides of every face of the result].

A block with drafted walls, fillets smaller and larger than the thickness, steps, ribs and pads outside, holes, blind holes and slots from below (bosses and ribs of the shell), one or two open faces.
Independent of the offset: the wall is what lies nearer than the thickness to the faces that stay. So a point nearer to one of them belongs to the wall, and one farther from the whole border than
twice the thickness does not (sharp corners between the faces of these parts reach less far). Farther than the thickness from the border and than twice of it from all edges no corner reaches either. Without a point farther away than the thickness nothing is left inwards, and a refusal is right."""
import collections
import json
import math
import sys
import time
import warnings
import numpy as np
from scipy.spatial import cKDTree
import rule  # sets the path
import structcad as sc


def part(m, g):
    """Solid, name and largest fillet radius."""
    u, tags = g.uniform, []
    a, b, h = u(60, 160), u(40, 110), u(18, 50)
    s = m.box(a, b, h)
    if g.random() < .5:
        s = s.draft(np.radians(u(1, 5)), [f for f in s.faces if abs(f.normal[2]) < .1], ((0, 0, 0), (0, 0, 1)))
        tags.append("draft")
    r = 0.
    if g.random() < .7:
        r = u(1, 8)
        s = s.fillet(r, [e for e in s.edges if abs(e.vertices[0].point[2] - e.vertices[1].point[2]) > .9 * h])
        tags.append(f"corners {r:.1f}")
        if g.random() < .5:
            q = u(.8, min(6, .9 * r))
            s = s.fillet(q, [e for e in s.edges if all(abs(v.point[2] - h) < 1e-6 for v in e.vertices)])
            tags.append(f"top {q:.1f}")
    for _ in range(int(g.integers(1, 4))):
        x, y, d, k = a * u(.25, .75), b * u(.3, .7), u(2, 6), str(g.choice(["hole", "blind", "slot", "step", "pad", "rib"]))
        tags.append(k)
        if k == "hole":
            s = s - m.cylinder(d, 3 * h, origin=(x, y, -h))
        elif k == "blind":
            s = s - m.cylinder(d, h * u(.5, .9), origin=(x, y, -h * .2))
        elif k == "slot":
            s = s - m.box(d, b * u(.2, .45), h * u(.4, .7), origin=(x, y - b * .15, -.1 * h))
        elif k == "step":
            s = s - m.box(a * .3, 3 * b, h, origin=(a * .85, -b, h * u(.4, .7)))
        elif k == "pad":
            s = s + m.cylinder(d * 1.5, h * .5 + u(3, 12), origin=(x, y, h * .5))
        else:
            s = s + m.box(a * u(.2, .4), u(2, 6), h * .5 + u(4, 12), origin=(x - .1 * a, y, h * .5))
    return s, "+".join(tags)


def run(seed, count=False):
    g = np.random.default_rng(seed)
    m, q = sc.Model(), dict(seed=seed)
    try:
        s, q["name"] = part(m, g)
        if s.check() or len(s.solids) > 1:
            return dict(q, what="part itself not sound")
    except (ValueError, RuntimeError) as e:
        return dict(q, what="part not made", why=str(e)[:160])
    t, out = float(g.choice([g.uniform(.5, 2), g.uniform(2, 5)])), bool(g.random() < .4)
    low = [f for f in s.faces if f.type == "plane" and f.normal[2] < -.999 and abs(f.point[2]) < 1e-9]
    side = [f for f in s.faces if f.type == "plane" and f.normal[0] < -.9 and f.point[0] < 5]
    sel = low + (side[:1] if g.random() < .2 else [])
    q["name"] = f"shell {'out' if out else 'in'} {t:.2f} {q['name']}{' two open' if len(sel) > len(low) else ''}"
    lo, hi = np.array(s.bbox[0]) - out * 1.5 * t, np.array(s.bbox[1]) + out * 1.5 * t
    edges = cKDTree(np.concatenate([[e.point_at(w) for w in np.linspace(0, 1, 2 + min(400, int(10 * e.length / t)))] for e in s.edges]))

    # a joint between faces that turn by a reaches t / cos(a / 2) along flat ones, farther along a hollow: longer than usual where a hole just cuts into the wall of a slot
    long = [(1.6 * t / max(1e-3, np.cos(e.angle / 2)), cKDTree([e.point_at(w) for w in np.linspace(0, 1, 2 + min(400, int(10 * e.length / t)))])) for e in s.edges if 1.6 / max(1e-3, np.cos(e.angle / 2)) > 2.1]

    def seen(x):
        """The points on the side of the wall, their distance, whether the nearest face is an open one, and how far the next edge is."""
        near = s.distances(x, signed=True)
        x, d, foot = (v[(near.value > 0) == out] for v in (x, near.value, near.foot))
        return x, d, np.any([np.abs((foot - f.point) @ np.array(f.normal)) < 1e-6 for f in sel], axis=0), np.where(np.any([tree.query(x)[0] < reach for reach, tree in long] + [np.zeros(len(x), bool)], axis=0), 0, edges.query(x)[0])
    x, d, opened, edge = seen(g.uniform(lo, hi, (4000, 3)))
    c = time.perf_counter()
    try:
        r = s.shell(t, open=sel, outward=out)
    except (ValueError, RuntimeError) as e:
        return dict(q, what="nothing is left" if not out and np.abs(d[~opened]).max() < t else "refused", why=str(e)[:400])
    q["ms"] = 1e3 * (time.perf_counter() - c)
    if count:
        return dict(q, what="made")
    bad = [f"check: {r.check()[0]}"] if r.check() else []
    if rule.DEEP:
        w = np.random.default_rng(seed)
        x, d, opened, edge = seen(np.concatenate([w.uniform(lo, hi, (4000 * rule.DEEP, 3)), rule.beside(r, t, w, 20 * rule.DEEP, .01 * t), rule.beside(r, t, w, 20 * rule.DEEP, .1 * t)]))
    near, far = ~opened & (np.abs(d) < t - 1e-5), (np.abs(d) > 2 * t) & (edge > 0) | ~opened & (np.abs(d) > t * (1 + 1e-3)) & (edge > 2.1 * t)
    if out:                                                 # past the plane of an open face the wall may end
        near &= np.all([(x - f.point) @ np.array(f.normal) < -1e-6 for f in sel], axis=0)
    wall = r.distances(x, signed=True).value
    near, far, wall = near & (np.abs(wall) > 1e-4 * t), far & (np.abs(wall) > 1e-4 * t), wall < 0      # on the surface itself rounding decides
    if (near & ~wall).any() or (far & wall).any():
        bad.append(f"{(near & ~wall).sum()} points missing, {(far & wall).sum()} too many, as {np.round(x[(near & ~wall) | (far & wall)][0], 3).tolist()}")
    try:
        if abs(r.mesh(max(hi - lo) / 12).measure() / r.volume - 1) > .05:
            bad.append("volume of the mesh")
    except Exception as e:                                  # noqa: BLE001 any failure of the mesher counts
        bad.append("mesh: " + str(e)[:120])
    return dict(q, what="right" if not bad else "WRONG", why="; ".join(bad))


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    a = [int(v) for v in sys.argv[1:] if v[0] != "-"]
    n, first, count = a[0] if a else 100, a[1] if len(a) > 1 else 0, collections.Counter()
    for i in range(first, first + n):
        q = run(i, "--count" in sys.argv)
        count[q["what"]] += 1
        if q["what"] not in ("right", "made") or "-v" in sys.argv:
            print(json.dumps(q), flush=True)
    print(dict(count))
