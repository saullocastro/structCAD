"""Offsets, shells and thick sheets: volumes, times and STEP files, for offset_occ.py."""
import json
import os
import sys
import time
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc

arch = lambda m: m.face(m.wire(m.spline([(0, 0, 0), (1, .8, 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1)
drilled = lambda m: m.box(3, 2, 1) - m.cylinder(.4, 1, origin=(1.5, 1, 0))
ell = lambda m: m.polygon([(0, 0, 0), (3, 0, 0), (3, 1, 0), (1, 1, 0), (1, 2, 0), (0, 2, 0)]).extrude(1)
slot = lambda m: m.box(3, 2, 2) - m.box(.3, 2, 1, origin=(1, 0, 1))
step = lambda m: m.box(3, 2, 1) + m.box(1, 2, .1, origin=(0, 0, 1))
roof = lambda m: m.polyhedron([(0, 0, 0), (2, 0, 0), (2, 1, 0), (0, 1, 0), (.9, .5, 1)], [[0, 1, 2, 3], [0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]])
rounded = lambda m: m.box(3, 2, 1).fillet(.1)
C = {                                            # solid, distance, joints ("open": shell without its top)
    "box": (lambda m: m.box(3, 2, 1), .2, "round"),
    "cylinder": (lambda m: m.cylinder(1, 2), .2, "round"),
    "cone": (lambda m: m.cone(1, 0, 2), .2, "round"),
    "drilled": (drilled, .1, "round"),
    "ell": (ell, .2, "round"),
    "ell-in": (ell, -.2, "round"),
    "arch": (arch, .1, "round"),
    "arch-sharp": (arch, .1, "sharp"),
    "drilled-sharp": (drilled, -.1, "sharp"),
    "roof-sharp": (roof, .1, "sharp"),
    "slot": (slot, .2, "round"),
    "slot-sharp": (slot, .2, "sharp"),
    "step-in": (step, -.2, "sharp"),
    "step-out": (step, .2, "round"),
    "fillets-gone": (rounded, -.2, "sharp"),
    "box-open": (lambda m: m.box(3, 2, 1), .1, "open"),
    "drilled-open": (drilled, .1, "open"),
    "arch-open": (arch, .05, "open"),
}
if __name__ == "__main__":
    for k, (f, d, j) in C.items():
        b = f(sc.Model())
        b.export(f"{here}/out/offset-{k}-base.step")
        t = time.time()
        s = b.shell(d, open="zmax" if "arch" not in k else lambda f: f.type == "plane" and f.centroid[2] > .99) if j == "open" else b.offset(d, joints=j)
        t = time.time() - t
        s.export(f"{here}/out/offset-{k}.step")
        json.dump(dict(V=s.volume, d=d, joints=j, t=t, top=float(b.bbox[1][2])), open(f"{here}/out/offset-{k}.json", "w"))
        print(f"{k:16s} V {s.volume:.10g}  {t:.4f} s", flush=True)
