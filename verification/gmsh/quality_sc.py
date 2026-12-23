import json
import os
import sys
import time
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "python"))
import structcad as sc
out = os.path.join(os.path.dirname(__file__), "out")
m = sc.Model()
S = {"box": (m.box(4, 3, 1), .25), "plate-hole": (m.box(4, 3, 1) - m.cylinder(.5, 1, origin=(2, 1.5, 0)), .25), "cylinder": (m.cylinder(1, 4), .25), "sphere": (m.sphere(1), .2),
     "torus": (m.torus(3, 1), .35), "T-pipe": (m.cylinder(1, 6, origin=(0, 0, -3)) + m.cylinder(.6, 3, axis=(1, 0, 0)), .3), "fillet-box": (m.box(4, 3, 2).fillet(.3), .3), "cone": (m.cone(2, 0, 3), .3)}
R = {}
for k, (s, h) in S.items():
    s.export(f"{out}/{k}.step")
    r = {}
    for d, sh in ((2, sc.Shape(m, sc.api._core.Body.of([f.index for f in s.faces], [], []))), (3, s)):
        t = time.time()
        M = sh.mesh(h, angle=None)
        t = time.time() - t
        M.export(f"{out}/{k}_{d}.msh")
        r[d] = dict(t=t, h=h)
    R[k] = r
json.dump(R, open(f"{out}/sc.json", "w"))
