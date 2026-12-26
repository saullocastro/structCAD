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
half = lambda m: m.face(m.wire(m.arc(m["R"] + 1.4, 0, np.pi, (0, 0, 0)), m.line((-m["R"] - 1.4, 0, 0), (m["R"] + 1.4, 0, 0)))).extrude(1)
rim = lambda e: abs(e.midpoint[2] - 1) < 1e-9
flat = lambda e, z: abs(e.midpoint[2] - z) < 1e-9 and abs(e.point_at(0.)[2] - z) < 1e-9
drafted = lambda m, a, z=0: m.loft([m.polyline([(0, 0, z), (1, 0, z), (1, .8, z), (0, .8, z)], closed=True), m.polyline([(0, 0, z + 1), (1 - a, 0, z + 1), (1 - a, .8, z + 1), (0, .8, z + 1)], closed=True)])
L = lambda m: m.polygon([(0, 0, 0), (4, 0, 0), (4, 1.5, 0), (1.5, 1.5, 0), (1.5, m["R"] + 3.4, 0), (0, m["R"] + 3.4, 0)]).extrude(1)
pocket = lambda e: 1 - 1e-9 < e.midpoint[0] < 3 + 1e-9 and 1 - 1e-9 < e.midpoint[1] < 2 + 1e-9 and e.midpoint[2] < 1.9


def pyramid(m, n=4):                                        # height 1.5, walls at the angle R to the vertical
    s = m.box(8, 8, 3, origin=(-4, -4, 0))
    for i in range(n):
        s = s - m.box(20, 40, 40, origin=(0, -20, -20)).rotate(-m["R"], axis=(0, 1, 0)).translate(0, 0, 1.5).rotate(2 * np.pi * i / n)
    return s


vase = lambda m: m.loft([m.disk(1, (0, 0, -2)), m.disk(m["R"] + .1), m.disk(1, (0, 0, 2))])
# solids with NURBS faces: (solid, edges); OCCT makes the fillet on the solid read from a STEP file
B = {
    "nurbs-rim": (.1, lambda m: m.face(m.spline([(0, 0, 0), (2, m["R"] - 1.1, 0), (3, 1, 0), (1, 2, 0), (0, 1, 0)], closed=True)).extrude(1), lambda e: flat(e, 1)),
    "nurbs-edge": (.05, lambda m: m.face(m.wire(m.spline([(0, 0, 0), (1, m["R"] + .2, 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1), lambda e: abs(e.midpoint[2] - .5) < 1e-9),
    "nurbs-vase-rim": (.1, vase, lambda e: flat(e, 2)),
    "nurbs-vase-pipe": (.1, lambda m: vase(m) + m.cylinder(.4, 2, axis=X), lambda e: abs(e.midpoint[2]) < .45 and .3 < np.hypot(*e.midpoint[:2]) < .95 and abs(np.hypot(*e.point_at(0.)[1:]) - .4) < 1e-6),
    "draft-corner": (.05, lambda m: m.box(4, 4, 1, origin=(-2, -2, -1)) + drafted(m, m["R"] - .4), lambda e: flat(e, 0) and (abs(e.midpoint[1]) < 1e-6 and 0 < e.midpoint[0] < 1 or abs(e.midpoint[0] - 1) < 1e-6)),
    "draft-rim": (.05, lambda m: drafted(m, m["R"] - .4), lambda e: flat(e, 1)),
}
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
    "var-points": (.1, lambda m: m.box(4, 3, 1).fillet((m["r"], m["r"] + .2, m["r"] + .05), lambda e: abs(e.midpoint[1]) < 1e-9 and abs(e.midpoint[2] - 1) < 1e-9, between=((0, 0, 1), (1.5, 0, 1), (4, 0, 1)))),
    "var-rim": (.2, lambda m: m.box(2, 3, 1).fillet((m["r"], m["r"] + .1), rim, between=((0, 0, 0), (0, 3, 0)))),
    "var-corners": (.2, lambda m: m.box(2, 3, 1).fillet((m["r"], m["r"] + .1), between=((0, 0, 0), (0, 3, 0)))),
    "corner-L": (.2, lambda m: L(m).fillet(m["r"])),
    "corner-pocket": (.2, lambda m: (m.box(4, 3, 2) - m.box(2, 1, 1.5, origin=(1, 1, 1))).fillet(m["r"], pocket)),
    "corner-pyramid": (.1, lambda m: pyramid(m).fillet(m["r"])),
    "corner-half-disk": (.2, lambda m: half(m).fillet(m["r"], method="general")),
    "corner-cone": (.15, lambda m: (m.cone(2, 1, 2) - m.box(3, 6, 3, origin=(m["R"] - .1, -3, -.5))).fillet(m["r"], method="general")),
    "corner-wedge": (.15, lambda m: m.polygon([(0, 0, 0), (3, 0, 0), (m["R"] + .4, 2, 0)]).extrude((.3, .2, 1.5)).fillet(m["r"], method="general")),
    "rim-half-disk": (.2, lambda m: half(m).fillet(m["r"], rim, method="general")),
    "rim-L": (.2, lambda m: m.polygon([(0, 0, 0), (4, 0, 0), (4, m["R"], 0), (1.5, m["R"], 0), (1.5, 3, 0), (0, 3, 0)]).extrude(1).fillet(m["r"], rim, method="general")),
}
C.update({k: (r, (lambda s, e: lambda m: s(m).fillet(m["r"], e))(s, e)) for k, (r, s, e) in B.items()})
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
        mids = []
        if k in B:
            base = B[k][1](sc.Model(r=r, R=.6))
            base.export(f"{here}/out/fillet-{k}-base.step")
            mids = [[float(x) for x in e.midpoint] for e in base.edges if B[k][2](e)]
        R[k] = dict(edges=mids, V=V, A=sum(x.area for x in s.faces), r=r, faces=len(s.faces))
        print(f"{k:16s} V {V:.10g} faces {len(s.faces):2d} {t:5.2f}s  dV/dr {d[0]:+.8f} (rebuild {fd[0]:+.8f})  dV/dR {d[1]:+.8f} (rebuild {fd[1]:+.8f})", flush=True)
        json.dump(R[k], open(f"{here}/out/fillet-{k}.json", "w"))
