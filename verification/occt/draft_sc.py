"""Draft angles: volumes, times and STEP files, for draft_occ.py."""
import json
import os
import sys
import time
from math import pi
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc

side = lambda f: abs(f.normal[2]) < .5
arch = lambda m: m.face(m.wire(m.spline([(0, 0, 0), (1, .8, 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1)
curved = lambda f: f.type != "plane"
slab = lambda m, lo, hi: m.box(8, 8, hi - lo, origin=(-4, -4, lo))
ring = lambda m, z, k: m.wire(m.spline([(k * x, k * y, z) for x, y in [(1, 0), (.6, .8), (-.3, .9), (-1, .1), (-.5, -.8), (.5, -.7)]], closed=True))
C = {                                            # solid, walls, height of the neutral plane, its normal
    "box": (lambda m: m.box(2, 3, 4), side, 1.),
    "wedge": (lambda m: m.polygon([(0, 0, 0), (3, 0, 0), (1, 2, 0)]).extrude(1.5), side, 0.),
    "cylinder": (lambda m: m.cylinder(1, 2), side, .5),
    "hole": (lambda m: m.box(4, 4, 1, origin=(-2, -2, 0)) - m.cylinder(1, 3, origin=(0, 0, -1)), lambda f: f.type == "cylinder", 0.),
    "boss": (lambda m: m.box(4, 4, 1, origin=(-2, -2, -1)) + m.cylinder(1, 1), lambda f: f.type == "cylinder", 1.),
    "round-box": (lambda m: m.box(2, 3, 1).fillet(.5, lambda e: abs(e.midpoint[2] - .5) < 1e-9), side, .3),
    "half-disk": (lambda m: m.face(m.wire(m.arc(2, 0, pi, (0, 0, 0)), m.line((-2, 0, 0), (2, 0, 0)))).extrude(1), side, 0.),
    "spline": (lambda m: m.face(m.spline([(0, 0, 0), (2, -.5, 0), (3, 1, 0), (1, 2, 0), (0, 1, 0)], closed=True)).extrude(1), side, .3),
    "spline-plane": (arch, side, .3),
    "spline-only": (arch, lambda f: f.type == "nurbs", .3),
    "sphere": (lambda m: m.sphere(1) & slab(m, -.3, .5), curved, .2),
    "torus": (lambda m: m.torus(2, .5) & slab(m, -.1, .3), curved, .1),
    "loft": (lambda m: m.loft([ring(m, 0, 1), ring(m, 1, .8)]), curved, .4),
    "leaning-spline": (lambda m: m.face(ring(m, 0, 1)).extrude((.2, 0, 1)), curved, .4),
    "leaning-cylinder": (lambda m: m.cylinder(1, 8, origin=(-.8, 0, -4), axis=(.2, 0, 1)) & slab(m, -.5, .6), curved, 0.),
    "oblique-plane": (lambda m: m.cylinder(1, 2), curved, 1., (.3, 0, 1)),
    "oblique-plane-box": (lambda m: m.box(2, 3, 2), side, 1., (.3, 0, 1)),
}
for k, (f, w, z, *n) in C.items():
    b = f(sc.Model())
    b.export(f"{here}/out/draft-{k}-base.step")
    n = n[0] if n else (0, 0, 1)
    t = time.time()
    s = b.draft(.1, w, ((0, 0, z), n), direction=(0, 0, 1))
    t = time.time() - t
    s.export(f"{here}/out/draft-{k}.step")
    json.dump(dict(V=s.volume, a=.1, z=z, n=n, t=t, faces=[list(map(float, x.point)) for x in b.faces if w(x)]), open(f"{here}/out/draft-{k}.json", "w"))
    print(f"{k:16s} V {s.volume:.10g}  {t:.4f} s", flush=True)
