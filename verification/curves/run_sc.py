"""Curves, wire offsets and filling: results of structCAD and the input files for run_occ.py.

    python run_sc.py                          # writes out/*.step and out/sc.json
    (environment of OCCT) python run_occ.py   # solves the same tasks, prints both and the exact values
"""
import json
import os
import sys
import time
import numpy as np
from math import pi
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc

out = os.path.join(here, "out")
os.makedirs(out, exist_ok=True)
m = sc.Model()


def best(f, n=5):
    t = []
    for _ in range(n):
        a = time.perf_counter()
        r = f()
        t.append(time.perf_counter() - a)
    return r, min(t)


def ball():
    return m.arc((0, 0, 0), 1, -pi / 2, pi / 2, normal=(0, -1, 0)).revolve()


def far(s, f):
    """Largest distance of the filled faces to the surface they should continue."""
    return max(abs(f(np.array(x))) for q in s.faces_with("fill") for x in m._m.facets(q.index)[0])


WIRES = {
    "L": m.polyline([(0, 0, 0), (4, 0, 0), (4, 1, 0), (1.5, 1, 0), (1.5, 3, 0), (0, 3, 0)], closed=True),
    "U": m.polyline([(0, 0, 0), (3, 0, 0), (3, 2, 0), (2, 2, 0), (2, .5, 0), (1, .5, 0), (1, 2, 0), (0, 2, 0)], closed=True),
    "arcs": m.wire(m.arc3((0, 0, 0), (1, -.6, 0), (2, 0, 0)), m.arc3((2, 0, 0), (1, .5, 0), (0, 0, 0))),
    "blob": m.spline([(0, 0, 0), (2, -.5, 0), (3, 1, 0), (1, 2, 0), (0, 1, 0)], closed=True),
    "peanut": m.spline([(0, 1, 0), (-2, .8, 0), (-2.5, 0, 0), (-2, -.8, 0), (0, -.3, 0), (2, -.8, 0), (2.5, 0, 0), (2, .8, 0)], closed=True),
}
OFFSETS = [("L", .3), ("L", -.3), ("U", -.2), ("U", -.3), ("U", .55), ("arcs", .2), ("arcs", -.2), ("blob", .3), ("blob", -.3), ("blob", -.55), ("peanut", .7), ("peanut", -.7)]
R = {"offset": [], "fill": [], "curve": [], "surface": []}
for k, w in WIRES.items():
    m.face(w).export(os.path.join(out, k + ".step"))
for k, d in OFFSETS:
    for joint in ("round", "sharp"):
        try:
            o, t = best(lambda: WIRES[k].offset_wire(d, joint))
        except ValueError as e:
            R["offset"].append(dict(wire=k, d=d, joint=joint, refused=str(e)))
            continue
        R["offset"].append(dict(wire=k, d=d, joint=joint, length=o.length, loops=o.info["loops"], time=t))

HOLES = {
    "tube": (m.circle((0, 0, 0), 1).extrude(4) - m.cylinder(.5, 2, origin=(0, 0, 2), axis=(1, 0, 0)), lambda e: .5 < e.midpoint[2] < 3.5, lambda x: np.hypot(x[0], x[1]) - 1, 8 * pi),
    "ball-square": (ball() - m.box(.6, .6, 2, origin=(-.3, -.25, 0)).rotate(.2, (1, 1, 0)), None, lambda x: np.linalg.norm(x) - 1, 4 * pi),
    "ball-corner": (ball() - m.box(2, 2, 2, origin=(.3, .3, .3)), None, lambda x: np.linalg.norm(x) - 1, 4 * pi),
}
for k, (s, rule, f, exact) in HOLES.items():
    s.export(os.path.join(out, k + ".step"))
    for c in (0, 1, 2):
        r, t = best(lambda: s.fill_hole(rule, continuity=c))
        R["fill"].append(dict(hole=k, continuity=c, far=far(r, f), area=sum(q.area for q in r.faces_with("fill")), exact=exact - s.area, angle=r.info.get("angle"), time=t))

x = np.linspace(0, 1, 200)
pts = np.c_[x, .3 * np.sin(6 * x) * np.exp(x), .2 * np.cos(4 * x)].tolist()
for tol in (1e-3, 1e-5):
    c, t = best(lambda: m.approximate(pts, tol=tol))
    R["curve"].append(dict(tol=tol, n=c.info["n_ctrl"], error=c.info["error"], length=c.length, time=t))
grid = [[(a, b, .3 * np.sin(5 * a) * np.cos(4 * b)) for b in np.linspace(0, 1, 25)] for a in np.linspace(0, 1, 30)]
for tol in (1e-2, 1e-4):
    s, t = best(lambda: m.approximate_surface(grid, tol=tol))
    R["surface"].append(dict(tol=tol, n=s.info["n_ctrl"], error=s.info["error"], area=s.area, time=t))
json.dump(dict(R, points=pts, grid=grid), open(os.path.join(out, "sc.json"), "w"))
for k in R:
    for r in R[k]:
        print(k, r)
