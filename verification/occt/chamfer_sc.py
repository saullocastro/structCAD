"""Chamfers: volumes, times and STEP files, for chamfer_occ.py."""
import json
import os
import sys
import time
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc
from fillet_sc import B, X, curved, half, main, plate, rim, at

shaft = lambda f: f.type == "cylinder" and abs(np.hypot(*f.point[:2]) - 1) < 1e-6
flat = lambda f: abs(f.normal[2]) > .99
tee = lambda m: main(m) + m.cylinder(.6, 3, axis=X)
# solid, edges, distance, then the second distance or angle and the faces of the first one
C = {
    "box-all": (lambda m: m.box(2, 3, 4), None, .3, {}),
    "box-rim-two": (lambda m: m.box(4, 3, 1), rim, .2, dict(length2=.1, on=flat)),
    "box-angle": (lambda m: m.box(4, 3, 1), lambda e: rim(e) and abs(e.midpoint[1]) < 1e-9, .2, dict(angle=.6, on=flat)),
    "boss-root": (lambda m: plate(m) + m.cylinder(1, 2, origin=(0, 0, 1)), at(1, 1.5), .2, {}),
    "T-pipe": (tee, curved, .2, {}),
    "T-pipe-two": (tee, curved, .1, dict(length2=.2, on=shaft)),
    "T-pipe-angle": (tee, curved, .1, dict(angle=.5, on=shaft)),
    "drilled-shaft": (lambda m: main(m) - m.cylinder(.6, 4, axis=X, origin=(-2, 0, 0)), curved, .1, {}),
    "oblique-branch": (lambda m: main(m) + m.cylinder(.6, 3, axis=(1, 0, .6)), curved, .1, {}),
    "offset-branch": (lambda m: main(m) + m.cylinder(.6, 3, axis=X, origin=(0, .2, 0)), curved, .1, {}),
    "groove": (lambda m: plate(m) - m.cylinder(1, 8, axis=X, origin=(-4, 0, 1.5)), lambda e: abs(abs(e.midpoint[1]) - .75**.5) < 1e-6 and abs(e.midpoint[0]) < 1e-6, .1, {}),
    "sphere-on-plate": (lambda m: plate(m) + m.sphere(1, (0, 0, 1.3)), at(1, 1.5), .2, {}),
    "cone-on-plate": (lambda m: plate(m) + m.cone(1, .6, 2, origin=(0, 0, 1), axis=(0, 0, 1)), at(1, 1.5), .2, {}),
    "pipe-on-sphere": (lambda m: m.sphere(1.5) + m.cylinder(.6, 3, origin=(.3, 0, 0)), lambda e: 1 < e.midpoint[2] < 2, .15, {}),
    "pipe-on-torus": (lambda m: m.torus(2, .8) + m.cylinder(.4, 2, origin=(2, 0, 0)), lambda e: curved(e), .1, {}),
    "corner-half-disk": (lambda m: half(m), None, .2, {}),
    "corner-wedge": (lambda m: m.polygon([(0, 0, 0), (3, 0, 0), (1, 2, 0)]).extrude((.3, .2, 1.5)), None, .15, {}),
    "rim-L": (lambda m: m.polygon([(0, 0, 0), (4, 0, 0), (4, .6, 0), (1.5, .6, 0), (1.5, 3, 0), (0, 3, 0)]).extrude(1), rim, .2, {}),
}
C.update({k: (s, e, r, {}) for k, (r, s, e) in B.items()})
if __name__ == "__main__":
    for k in (sys.argv[1:] or C):
        f, e, d, kw = C[k]
        try:
            m = sc.Model(R=.6)
            b = f(m)
            sel = [x for x in b.edges if e is None or e(x)]
            b.export(f"{here}/out/chamfer-{k}-base.step")
            t = time.time()
            s = b.chamfer(d, e, **kw)
            t = time.time() - t
            s.export(f"{here}/out/chamfer-{k}.step")
            on = [[list(map(float, x.point))] for x in b.faces if "on" in kw and kw["on"](x)]
            json.dump(dict(V=s.volume, V0=b.volume, t=t, d=d, d2=kw.get("length2"), angle=kw.get("angle"), faces=len(s.faces), edges=[list(map(float, x.midpoint)) for x in sel], on=on), open(f"{here}/out/chamfer-{k}.json", "w"))
            print(f"{k:16s} V {s.volume:.10g}  faces {len(s.faces)}  {t:.3f} s", flush=True)
        except Exception as x:
            print(f"{k:16s} FAIL {type(x).__name__}: {str(x)[:150]}", flush=True)
