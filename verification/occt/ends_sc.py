"""Elliptical arcs, trimmed ellipses, sections close to an end and lofts between closed splines: values and times for ends_occ.py, written to out/ends.json with STEP files.

    python ends_sc.py; <python with pythonocc> ends_occ.py"""
import json
import math
import os
import sys
import time
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc
from structcad.structural import cut_section

ARCS = [(2, 1, .3, 2.), (1, 3, -1., 4.), (1e-3, 4e-3, 0., 1.), (2e3, 1e3, 1., 1.001), (1, 1e-3, .1, 3.)]
DEPTHS = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]


def best(f, n=20):
    t = []
    for _ in range(n):
        a = time.perf_counter()
        r = f()
        t.append(time.perf_counter() - a)
    return r, min(t) * 1e3


def parts(m):
    """Shapes with a plane that lies at the depth d inside an end: the shape, and for d the point and the normal."""
    ring = lambda z, c: m.face(m.spline([(c * math.cos(.6 * k) * (1.2 + .2 * math.cos(1.2 * k)), c * math.sin(.6 * k), z) for k in range(10)], closed=True))
    return {"cylinder, end": (m.cylinder(5, 110), lambda d: ((0, 0, d), (0, 0, 1))), "cylinder, side": (m.cylinder(5, 110), lambda d: ((5 - d, 0, 0), (1, 0, 0))),
            "sphere": (m.sphere(50), lambda d: ((50 - d, 0, 0), (1, 0, 0))), "loft of closed splines": (m.loft([ring(0, 20), ring(50, 24), ring(110, 15)]), lambda d: ((0, 0, 110 - d), (0, 0, 1)))}


if __name__ == "__main__":
    os.makedirs(f"{here}/out", exist_ok=True)
    m, r = sc.Model(), dict(arcs=[], sections=[])
    for a, b, s, t in ARCS:
        w, ms = best(lambda: m.ellipse_arc((0, 0, 0), a, b, s, t))
        r["arcs"].append(dict(a=a, b=b, s=s, t=t, length=w.length, ms=ms))
    e = m.ellipse((0, 0, 0), 2, 1)
    line = m.line((0, .5, 0), (0, 2, 0))
    w, ms = best(lambda: e.trim(end=line))
    r["trim"] = dict(length=w.length, ms=ms)
    for k, (s, plane) in parts(m).items():
        s.export(f"{here}/out/ends_{len(r['sections'])}.step")
        q = dict(name=k, volume=s.volume, cuts=[])
        for d in DEPTHS:
            c, ms = best(lambda: cut_section(s, *plane(d)), 3)
            q["cuts"].append(dict(d=d, plane=plane(d), area=c.area, ms=ms))
        r["sections"].append(q)
    json.dump(r, open(f"{here}/out/ends.json", "w"))
