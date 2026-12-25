"""python thin.py OUT.json [part/parts] [thin]: quadratic tetrahedra in thin walls, with elements 1 to 20 times the wall. `thin` is refine (default), sweep or none.

Six shapes, flat, round and doubly curved, with holes and ribs, each with six ratios wall / size. The wall is 1 and the size 1 / ratio, so parts get larger with it.
python thin.py --table A.json B.json ... prints the files side by side."""
import json
import os
import sys
import time
import warnings
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, os.path.join(here, "..", "..", "python")]
import structcad as sc
from measures import summary

RATIOS = (.05, .1, .2, .35, .6, 1.)


def plate(m, h):
    return m.box(5*h, 4*h, 1)


def plate_hole(m, h):
    return m.box(5*h, 4*h, 1) - m.cylinder(h, 4, origin=(2*h, 2*h, -1))


def rib(m, h):
    return m.box(5*h, 3*h, 1) + m.box(5*h, 1, 1.5*h, origin=(0, 1.5*h, 1)) + m.box(1, 3*h, 1.5*h, origin=(2.5*h, 0, 1))


def tube(m, h):
    return m.cylinder(1.6*h + 1, 4*h) - m.cylinder(1.6*h, 4*h)


def tube_hole(m, h):
    return tube(m, h) - m.cylinder(.7*h, 4*h, origin=(0, 0, 2*h), axis=(1, 0, 0))


def cap(m, h):
    return (m.sphere(2.5*h + 1) - m.sphere(2.5*h)) & m.box(8*h, 8*h, 8*h, origin=(-4*h, -4*h, 1.2*h))


def cases():
    return [(f"{f.__name__} {t:g}", f, 1/t) for f in (plate, plate_hole, rib, tube, tube_hole, cap) for t in RATIOS]


if __name__ == "__main__":
    if sys.argv[1] == "--table":
        R = [json.load(open(p)) for p in sys.argv[2:]]
        print("case".ljust(18) + "".join("  angle  ratio      n   time s" for _ in R))
        for k in (k for k, _, _ in cases() if any(k in r for r in R)):
            print(k.ljust(18) + "".join("  {low:5.1f} {ratio:6.2f} {n:6d} {time:8.2f}".format(**r[k]) if k in r else " "*31 for r in R))
        for r in R:
            a = [x["low"] for x in r.values()]
            print(f"{len(a)} parts: angle least {min(a):.1f}, median {np.median(a):.1f}; largest ratio {max(x['ratio'] for x in r.values()):.3g}; elements {sum(x['n'] for x in r.values())}; time {sum(x['time'] for x in r.values()):.1f} s")
        sys.exit()
    part, parts = map(int, (sys.argv[2] if len(sys.argv) > 2 else "1/1").split("/"))
    thin = {"none": None}.get(*2*[(sys.argv + ["refine"])[3]]) if len(sys.argv) > 3 else "refine"
    R = {}
    for name, make, h in cases()[part - 1::parts]:
        s = make(sc.Model(), h)
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter("always")
            t = time.process_time()
            M = s.mesh(h, order=2, thin=thin)
            t = time.process_time() - t
        X = [c for k, c in M.cells.items() if k == "tet10"]
        if X:
            R[name] = dict(summary(M.nodes, X[0]), time=t, exact=s.volume, warned=sorted({str(w.message)[:60] for w in W}))
        json.dump(R, open(sys.argv[1], "w"), indent=1)
