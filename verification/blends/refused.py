"""Requests that structCAD refuses, and what OCCT makes of them: python refused.py FOLDER [kind ...] [--n=40] [--first=0].

Random parts of features.py, corners.py and blend_parts.py and of the generators below (joints, laws, twisted walls, partly chamfered corners, drafts, offsets, shells).
Every refused request is written to FOLDER as a STEP file with a line in KIND.json; refused_occ.py repeats it in OCCT and judges the answer."""
import collections
import json
import math
import os
import re
import sys
import time
import warnings
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, os.path.join(here, "..", "..", "python")]
import numpy as np  # noqa: E402
import structcad as sc  # noqa: E402
import structcad.io  # noqa: E402
import cases_sc  # noqa: E402
import corners  # noqa: E402
import features  # noqa: E402
import blend_parts as parts  # noqa: E402

near = lambda e, f: all(abs(f(*e.point_at(t))) < 1e-6 for t in (.05, .3, .7, .95))


def feature(g, seed):
    q, m = features.part(seed), sc.Model()
    s = q["base"][0][0](m)
    for f, _ in q["base"][1:]:
        s = s + f(m)
    then = getattr(s, q["blend"])(q["r"], q["edge"])
    for z, (f, _) in q["features"]:
        s, then = (s + f(m), then + f(m)) if z > 0 else (s - f(m), then - f(m))
    return dict(s=s, op=q["blend"], r=q["r"], edges=[e for e in s.edges if q["edge"](e)], volume=then.volume, name=q["name"])


def corner(g, seed):
    p, m = corners.part(seed), sc.Model()
    s = m.polyhedron(*p["low"])
    return dict(s=s, op=p["op"], r=p["r"], edges=[e for e in s.edges if any(max(map(abs, v.point)) < 1e-12 for v in e.vertices)], name=f"{p['n']} edges")


def ends(g, seed):
    """Blends up to four times the usual size, that end at curved faces."""
    kinds, h = list(parts.ENDS), parts.random.Random(seed)
    s, e, r = parts.ENDS[kinds[seed % 5]](h)
    p, m = dict(k=1., solids=s, edges=e), sc.Model(k=1.)
    b = cases_sc.make(m, p)
    return dict(s=b, op="chamfer" if seed % 3 == 2 else "fillet", r=r * h.uniform(1, 4), edges=cases_sc.chosen(b, p), name=kinds[seed % 5])


def wall(m, a, c, h, y=30.):
    """Ruled wall over a pentagon; the corner in the middle of its front lies at the depth a below and c above."""
    P = lambda d, z: m.polygon([(0, 0, z), (20, d, z), (45, 0, z), (45, y, z), (0, y, z)])
    return m.loft([P(a, 0), P(c, h)], ruled=True)


def twisted(g, seed):
    """An edge between ruled walls that is convex below and concave above."""
    m, h = sc.Model(), g.uniform(25, 60)
    s = wall(m, -g.uniform(1, 8), g.uniform(1, 8), h)
    return dict(s=s, op="chamfer" if g.random() < .3 else "fillet", r=g.uniform(1, 4), edges=[e for e in s.edges if near(e, lambda x, y, z: x - 20)][:1], name="twisted")


def joint(g, seed):
    """Rim of a lofted boss or a frame whose outline has a small kink: varying radius, two radii, chamfer."""
    m, d, a, h = sc.Model(), 10**g.uniform(-4, -1.1), g.uniform(20, 40), g.uniform(8, 20)
    t = a * math.tan(d)
    s = m.polygon([(0, 0, 0), (a, 0, 0), (2 * a, t, 0), (2 * a, a, 0), (0, a, 0)]).extrude(h)
    E = [e for e in s.edges if near(e, lambda x, y, z: z - h) and max(e.point_at(0)[1], e.point_at(1)[1]) < 1.01 * t]
    op, r = ("fillet", "chamfer")[int(g.integers(2))], g.uniform(1, 4)
    return dict(s=s, op=op, r=r, r2=r * g.uniform(1.2, 2) if op == "fillet" else None, ends=[(0, 0, h), (2 * a, t, h)], edges=E, name=f"kink {op}", kw=dict(chain_angle=.1))


def law(g, seed):
    """Edges of a corner with a radius given at points, as at the root of a rib or a hub."""
    m, a, b, h = sc.Model(), *g.uniform(20, 40, 3)
    s = m.box(a, b, h)
    k = g.random()
    if k < .3:                                              # all twelve edges, or the edges of the top and the uprights
        c = [v.point for v in s.vertices]
        E = [e for e in s.edges if k < .15 or e.point_at(.5)[2] > 1e-6]
        return dict(s=s, op="fillet", r=None, points=[(tuple(p), g.uniform(1, 4)) for p in c], edges=E, name="law at full corners")
    if k < .6:
        s = m.box(3 * a, 3 * b, 5, origin=(-a, -b, -5)) + s
        E = [e for e in s.edges if near(e, lambda x, y, z: z) and all(-.01 < u < v + .01 for u, v in zip(e.point_at(.5), (a, b)))]
    else:
        E = [e for e in s.edges if near(e, lambda x, y, z: z - h)]
    c = [v.point for v in s.vertices if any(abs(math.dist(v.point, e.point_at(t))) < 1e-9 for e in E for t in (0, 1))]
    return dict(s=s, op="fillet", r=None, points=[(tuple(p), g.uniform(1, 4)) for p in c], edges=E, name="law at corners")


def partly(g, seed):
    """Corners with a curved edge of which only some edges are chamfered or rounded."""
    m, R, h, w = sc.Model(), g.uniform(15, 25), g.uniform(10, 20), g.uniform(.2, .7)
    s = m.cylinder(R, h) - m.box(99, 99, 99, origin=(R * w, -50, -9))
    if seed % 3:                                            # a sloping plane through a corner of the top: four edges meet there
        c, u, v = np.array([R * w, R * math.sqrt(1 - w * w), h]), np.array([-1, -g.uniform(.2, .6), 0]), np.array([-1, 2, -g.uniform(.3, 1.2)])
        z = np.array([0, 0, 60.])
        p = [c + 80 * u, c - 80 * u, c - 80 * u + 60 * v, c + 80 * u + 60 * v]
        s = s - m.polyhedron([tuple(q) for q in p + [q + z for q in p]], [(0, 1, 2, 3), (4, 7, 6, 5), (0, 4, 5, 1), (1, 5, 6, 2), (2, 6, 7, 3), (3, 7, 4, 0)])
    E = [e for e in s.edges if e.point_at(.5)[2] > .4 * h and (e.type != "line" or seed % 4 > 1 and abs(e.point_at(.5)[2] - h) < 1e-9)]
    return dict(s=s, op=("chamfer", "fillet")[seed % 2], r=g.uniform(1, 3), edges=E[:1 + seed % 2], name=f"corner of {4 if seed % 3 else 3} edges")


def draft(g, seed):
    """Walls that do not reach the neutral plane: a pocket, a boss on a plate, a block above its parting plane."""
    m, a, b, h, k, d = sc.Model(), *g.uniform(20, 40, 2), g.uniform(8, 20), seed % 3, g.uniform(2, 10)
    s = m.box(a, b, h) if k == 0 else m.box(2 * a, 2 * b, 6, origin=(-a / 2, -b / 2, -6)) + (m.box(a, b, h) if k == 1 else m.cylinder(a / 3, h, origin=(a / 2, b / 2, 0)))
    F = [f for f in s.faces if f.centroid[2] > 0 and abs(f.normal[2] if f.type == "plane" else 0) < 1e-6]
    return dict(s=s, op="draft", r=math.radians(g.uniform(1, 8)), faces=F, plane=float(-d if g.random() < .5 else h + d), edges=[], name=("block", "rib", "boss")[k])


def offset(g, seed):
    """Offsets of whole solids with sharp or round joints; shells with one open face."""
    m, a, b, h, k = sc.Model(), *g.uniform(20, 40, 2), g.uniform(10, 25), seed % 8
    t, R = float(g.uniform(1, 3)) * (1 if g.random() < .6 else -1), g.uniform(4, 9)
    if k == 0:
        s, name = wall(m, -3, 4, 30), "twisted wall"
    elif k == 1:
        s, name = m.cone(R, 0, h), "cone with a tip"
    elif k == 2:
        s, name = m.box(a, b, h) + m.cone(R, 0, h, origin=(a / 2, b / 2, h)), "tip on a block"
    elif k == 3:
        s, name = m.box(a, b, h) + m.cylinder(b / 2, h, origin=(0, b / 2, 0)), "slot end"
    elif k == 4:
        s, name = m.box(a, b, h).fillet(2 + abs(t) / 2, lambda e: near(e, lambda x, y, z: z - h) and near(e, lambda x, y, z: x)), "small blend"
    elif k == 5:
        s, name = m.cylinder(R, h) + m.cylinder(R, h, origin=(0, 0, h / 2), axis=(1, 0, 0)), "crossing cylinders"
    elif k == 6:
        s, name = m.box(a, b, h) + m.cylinder(R, 3 * h, origin=(a / 2, b / 2, 0)) - m.cylinder(R / 2, 9 * h, origin=(a / 2, b / 2, -h)), "boss with a bore"
    else:
        s, name = m.sphere(R) + m.cylinder(R / 2, 2 * R), "ball and pin"
    op = ("offset", "round", "shell")[seed // 8 % 3]
    top = max(s.faces, key=lambda f: f.centroid[2]) if op == "shell" else None
    return dict(s=s, op=op, r=t if op != "shell" else abs(t), out=t > 0, faces=[top] if top else [], edges=[], name=f"{op} {name}")


KINDS = dict(feature=feature, corner=corner, ends=ends, twisted=twisted, joint=joint, law=law, partly=partly, draft=draft, offset=offset)


def ask(q):
    s, op, kw = q["s"], q["op"], q.get("kw", {})
    if op == "draft":
        return s.draft(q["r"], q["faces"], ((0, 0, q["plane"]), (0, 0, 1)))
    if op in ("offset", "round"):
        return s.offset(q["r"], joints="round" if op == "round" else "sharp")
    if op == "shell":
        return s.shell(q["r"], open=q["faces"], outward=q["out"])
    if "points" in q:
        return s.fillet([r for _, r in q["points"]], q["edges"], between=[p for p, _ in q["points"]])
    if q.get("r2"):
        return s.fillet((q["r"], q["r2"]), q["edges"], between=q["ends"], **kw)
    return getattr(s, op)(q["r"], q["edges"], **kw)


def cause(t):
    t = re.sub(r"\([-+0-9.e, ]+\)", "P", t.split("added again: ")[-1])
    return re.sub(r"-?\d[\d.]*(e-?\d+)?", "#", t)[:300]


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    opt = {a[2:].split("=")[0]: int(a.split("=")[1]) for a in sys.argv if a.startswith("--")}
    out, *names = [a for a in sys.argv[1:] if not a.startswith("--")]
    os.makedirs(out, exist_ok=True)
    first, n = opt.get("first", 0), opt.get("n", 40)
    for kind in names or KINDS:
        R, bad, t0 = [], collections.Counter(), time.time()
        for seed in range(first, first + n):
            try:
                q = KINDS[kind](np.random.default_rng(seed), seed)
            except (ValueError, RuntimeError) as x:
                bad["part not made: " + str(x)[:90]] += 1
                continue
            try:
                r = ask(q)
                defects = r.check()
                bad["made" if not defects else "MADE, NOT VALID"] += 1
                if defects:
                    print(kind, seed, q["name"], len(defects), "defects:", defects[0].kind, flush=True)
                continue
            except (ValueError, RuntimeError, TypeError) as x:
                why = f"{type(x).__name__}: {x}"
            bad["refused"] += 1
            f = f"{kind}{seed}.step"
            sc.io.write_step(q["s"], os.path.join(out, f))
            R.append({**{k: v for k, v in q.items() if k not in ("s", "edges", "faces", "kw")}, "kind": kind, "seed": seed, "step": f, "why": why, "cause": cause(why), "before": q["s"].volume,
                      "edges": [[list(e.point_at(t)) for t in (.2, .5, .8)] for e in q["edges"]], "faces": [list(f.point) for f in q.get("faces", [])]})
        json.dump(R, open(os.path.join(out, f"{kind}.json"), "w"), default=float)
        print(kind, dict(bad), f"{time.time() - t0:.0f} s", flush=True)
