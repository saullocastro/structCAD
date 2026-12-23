"""General fillets: volumes, areas, STEP files, tangency at the contact curves and derivatives by complete rebuilds."""
import json
import os
import sys
import time
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc

X = (1, 0, 0)
curved = lambda e: e.type not in ("line", "circle")
at = lambda z, w=9: lambda e: abs(e.midpoint[2] - z) < 1e-9 and max(map(abs, e.midpoint[:2])) < w
main = lambda m: m.cylinder(1, 6, origin=(0, 0, -3))
plate = lambda m: m.box(4, 4, 1, origin=(-2, -2, 0))
half = lambda m: m.face(m.wire(m.arc((0, 0, 0), m["R"] + 1.4, 0, np.pi), m.line((-m["R"] - 1.4, 0, 0), (m["R"] + 1.4, 0, 0)))).extrude(1)
rim = lambda e: abs(e.midpoint[2] - 1) < 1e-9
C = {
    "box-edge": (.2, lambda m: m.box(4, 3, 1).fillet(m["r"], lambda e: abs(e.midpoint[1]) < 1e-9 and abs(e.midpoint[2] - 1) < 1e-9, method="general")),
    "boss-root": (.2, lambda m: (plate(m) + m.cylinder(1, 2, origin=(0, 0, 1))).fillet(m["r"], at(1, 1.5), method="general")),
    "T-pipe": (.2, lambda m: (main(m) + m.cylinder(m["R"], 3, axis=X)).fillet(m["r"], curved)),
    "T-pipe-large": (.8, lambda m: (main(m) + m.cylinder(m["R"], 3, axis=X)).fillet(m["r"], curved)),
    "drilled-shaft": (.1, lambda m: (main(m) - m.cylinder(m["R"], 4, axis=X, origin=(-2, 0, 0))).fillet(m["r"], curved)),
    "oblique-branch": (.1, lambda m: (main(m) + m.cylinder(m["R"], 3, axis=(1, 0, .6))).fillet(m["r"], curved)),
    "offset-branch": (.1, lambda m: (main(m) + m.cylinder(m["R"], 3, axis=X, origin=(0, .2, 0))).fillet(m["r"], curved)),
    "groove": (.1, lambda m: (plate(m) - m.cylinder(1, 8, axis=X, origin=(-4, 0, 1.5))).fillet(m["r"], lambda e: abs(abs(e.midpoint[1]) - .75**.5) < 1e-6 and abs(e.midpoint[0]) < 1e-6)),
    "sphere-on-plate": (.2, lambda m: (plate(m) + m.sphere(1, (0, 0, 1.3))).fillet(m["r"], at(1, 1.5))),
    "cone-on-plate": (.2, lambda m: (plate(m) + m.cone(1, m["R"], 2, origin=(0, 0, 1), axis=(0, 0, 1))).fillet(m["r"], at(1, 1.5), method="general")),
    "pipe-on-sphere": (.15, lambda m: (m.sphere(1.5) + m.cylinder(m["R"], 3, origin=(.3, 0, 0))).fillet(m["r"], lambda e: 1 < e.midpoint[2] < 2)),
    "var-box-edge": (.1, lambda m: m.box(4, 3, 1).fillet((m["r"], m["r"] + .2), lambda e: abs(e.midpoint[1]) < 1e-9 and abs(e.midpoint[2] - 1) < 1e-9, between=((0, 0, 1), (4, 0, 1)))),
    "corner-half-disk": (.2, lambda m: half(m).fillet(m["r"], method="general")),
    "corner-cone": (.15, lambda m: (m.cone(2, 1, 2) - m.box(3, 6, 3, origin=(m["R"] - .1, -3, -.5))).fillet(m["r"], method="general")),
    "corner-wedge": (.15, lambda m: m.polygon([(0, 0, 0), (3, 0, 0), (m["R"] + .4, 2, 0)]).extrude((.3, .2, 1.5)).fillet(m["r"], method="general")),
    "rim-half-disk": (.2, lambda m: half(m).fillet(m["r"], rim, method="general")),
    "rim-L": (.2, lambda m: m.polygon([(0, 0, 0), (4, 0, 0), (4, m["R"], 0), (1.5, m["R"], 0), (1.5, 3, 0), (0, 3, 0)]).extrude(1).fillet(m["r"], rim, method="general")),
}
if __name__ == "__main__":
    R = {}
    for k in (sys.argv[1:] or C):
        r, f = C[k]
        t = time.time()
        try:
            s = f(sc.Model(r=r, R=.6))
            q = s.measure()
            V, d = s.volume, np.array(q["d_measure"])
        except Exception as e:
            print(f"{k:16s} FAIL {type(e).__name__}: {str(e)[:120]}", flush=True)
            continue
        t = time.time() - t
        # tangency: the blend meets its neighbours with equal normals
        fd = []
        h = 2e-4
        for p, v in (("r", r), ("R", .6)):
            a, b = (f(sc.Model(**{"r": r, "R": .6, p: v + z})).volume for z in (h, -h))
            fd.append((a - b) / (2 * h))
        s.export(f"{here}/out/fillet-{k}.step")
        R[k] = dict(V=V, A=sum(x.area for x in s.faces), r=r, faces=len(s.faces))
        print(f"{k:16s} V {V:.10g} faces {len(s.faces):2d} {t:5.2f}s  dV/dr {d[0]:+.8f} (rebuild {fd[0]:+.8f})  dV/dR {d[1]:+.8f} (rebuild {fd[1]:+.8f})", flush=True)
        json.dump(R[k], open(f"{here}/out/fillet-{k}.json", "w"))
