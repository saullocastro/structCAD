"""Distances of the pairs in structCAD: python run_sc.py out.json [n]"""
import json
import os
import sys
import time
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(here, "..", "..", "python"), here]
import structcad as sc  # noqa: E402
from pairs import pairs  # noqa: E402


def solid(m, S):
    kind, s, R, o = S
    x, y, z = R.T
    o = tuple(o.tolist())
    if kind == "box":
        P = [tuple((o + a * s[0] * x + b * s[1] * y).tolist()) for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))]
        return m.polygon(P).extrude(tuple((s[2] * z).tolist()))
    k = dict(axis=tuple(z.tolist()))
    return {"sphere": lambda: m.sphere(s[0], o), "cylinder": lambda: m.cylinder(*s, origin=o, **k), "cone": lambda: m.cone(*s, origin=o, **k), "torus": lambda: m.torus(*s, center=o, **k)}[kind]()


if __name__ == "__main__":
    out = []
    for A, B in pairs(int(sys.argv[2]) if len(sys.argv) > 2 else 200):
        m = sc.Model()
        a, b = solid(m, A), solid(m, B)
        t = time.perf_counter()
        d = a.distance(b)
        t1 = time.perf_counter() - t
        t = time.perf_counter()
        n = len(d.solutions)
        t2 = time.perf_counter() - t
        gap = 0 if d.value == 0 else abs(np.linalg.norm(d.points[0] - d.points[1]) - d.value)
        out.append(dict(d=d.value, bound=d.bound, t=t1, all=n, t_all=t2, gap=gap, on=max(abs(a.distances([d.points[0]], signed=False).value[0]), abs(b.distances([d.points[1]], signed=False).value[0])) if d.value else 0))
    json.dump(out, open(sys.argv[1], "w"))
