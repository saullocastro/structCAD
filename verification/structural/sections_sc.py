"""Sections cut through solids: area, centroid and second moments, and the time; for sections_occ.py.

    python sections_sc.py out            # writes out/<name>.step and out/sc.json
"""
import json
import os
import sys
import time
from math import pi
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import structcad as sc
from structcad.structural import cut_section, midsurface, stiffened_panel


def wing(m):
    f = lambda c, x, y: m.wire(m.spline([(x + c, y, .01 * c), (x + .6 * c, y, .07 * c), (x + .2 * c, y, .08 * c), (x, y, 0)]), m.spline([(x, y, 0), (x + .2 * c, y, -.05 * c), (x + .6 * c, y, -.03 * c), (x + c, y, -.01 * c)]),
                               m.line((x + c, y, -.01 * c), (x + c, y, .01 * c)))
    return m.loft([f(1, 0, 0), f(.6, .3, 3)], ruled=True)


CASES = {
    "hat-panel": (lambda m: stiffened_panel(m, 500, 300, 2, 3, kind="hat", h=30, tw=2, b=20, tb=4, f=12, tf=3, c=36)["shape"], (210, 0, 0), (1, .2, .1)),
    "cylinder-oblique": (lambda m: m.cylinder(1, 4, origin=(0, 0, -2)) - m.cylinder(.8, 4, origin=(0, 0, -2)), (0, 0, .1), (.3, .2, 1)),
    "sphere-box": (lambda m: m.sphere(1) - m.box(1, 1, 1), (0, 0, .3), (.1, 0, 1)),
    "torus": (lambda m: m.torus(2, .5), (0, .2, 0), (0, 1, .3)),
    "wing": (wing, (0, 1.3, 0), (.2, 1, 0)),
    "filleted-block": (lambda m: m.box(4, 3, 2).fillet(.4), (2, 1.5, 1), (1, 1, 1)),
    "tray": (lambda m: m.box(4, 3, 1).fillet(.4, lambda e: abs(e.midpoint[2] - .5) < 1e-9).shell(.1, open="zmax"), (0, 0, .5), (.1, .05, 1)),
}

if __name__ == "__main__":
    d = sys.argv[1]
    os.makedirs(d, exist_ok=True)
    out = {}
    for k, (f, p, n) in CASES.items():
        s = f(sc.Model())
        t = time.perf_counter()
        c = cut_section(s, p, n)
        q = c.measure()
        t = time.perf_counter() - t
        s.export(os.path.join(d, k + ".step"))
        out[k] = dict(point=p, normal=n, area=q["measure"], centroid=list(q["centroid"]), moments=[list(r) for r in q["moments"]], time=t)
    for k in ("hat-panel", "tray"):
        t = time.perf_counter()
        try:
            midsurface(CASES[k][0](m))
            print(f"midsurface {k}: {time.perf_counter() - t:.3f} s with the solid")
        except ValueError as e:
            print(k, "->", e)
    json.dump(out, open(os.path.join(d, "sc.json"), "w"))
