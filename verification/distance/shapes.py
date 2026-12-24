"""General shapes in random places: written as STEP by structCAD and measured there and in OCCT.

    python shapes.py sc DIR          (structCAD: writes DIR/*.step and DIR/sc.json)
    python shapes.py occ DIR         (OCCT: writes DIR/occ.json)
    python shapes.py compare DIR     (structCAD)

A distance with two points that lie on the shapes is an upper bound, so of two different values the larger one is wrong. The points of each program
are therefore measured against the shapes by the other one.
"""
import json
import math
import os
import sys
import time
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)


def shapes(m):
    top = lambda z: lambda e: abs(e.midpoint[2] - z) < 1e-6
    plate = m.box(4, 3, .3)
    for i in range(4):
        for j in range(3):
            plate = plate - m.cylinder(.3, 1, origin=(.5 + i, .5 + j, -.3))
    foil = lambda c, z, x: m.wire(m.spline([(x + c, .01, z), (x + .6 * c, .07, z), (x + .2 * c, .08, z), (x, 0, z)], tangents=((-.6 * c, .1, 0), (0, -.25, 0))),
                                  m.spline([(x, 0, z), (x + .2 * c, -.06, z), (x + .6 * c, -.04, z), (x + c, -.01, z)], tangents=((0, -.25, 0), (.6 * c, .06, 0))), m.line((x + c, -.01, z), (x + c, .01, z)))
    yield "plate", plate
    yield "wing", m.loft([foil(1, 0, 0), foil(.8, 1, .1), foil(.5, 3, .4)])
    yield "tee", (m.cylinder(1, 4) + m.cylinder(.5, 3, axis=X, origin=(0, 0, 2))).fillet(.15, lambda e: e.type not in ("line", "circle"))
    yield "vase", m.revolve(m.face(m.wire(m.spline([(1, 0, 0), (1.6, 0, 1), (.6, 0, 2), (1, 0, 3)]), m.line((1, 0, 3), (0, 0, 3)), m.line((0, 0, 3), (0, 0, 0)), m.line((0, 0, 0), (1, 0, 0)))))
    yield "bend", m.sweep(m.disk((0, 0, 0), .3, normal=X), m.wire(m.line((0, 0, 0), (2, 0, 0)), m.arc((2, 1, 0), 1, -math.pi / 2, 0), m.line((3, 1, 0), (3, 3, 0))))
    yield "round-box", m.box(2, 1.5, 1).fillet(.3)
    yield "bump", m.nurbs_face([[(x, y, 1.5 * math.sin(2 * x + y)) for y in range(5)] for x in range(5)])
    yield "cup", (m.cone(1, 1.5, 2) - m.cone(.9, 1.4, 1.9, origin=(0, 0, .1))).rotate(.3, X)


def places(n=5):
    rng = np.random.default_rng(3)
    names = [k for k, _ in shapes.names]
    return [(i, j, rng.uniform(0, 2 * math.pi), rng.normal(size=3).tolist(), (rng.normal(size=3) * 2.2).tolist()) for i in range(len(names)) for j in range(i, len(names)) for _ in range(n)]


shapes.names = [(k, None) for k in ("plate", "wing", "tee", "vase", "bend", "round-box", "bump", "cup")]


def sc_main(D):
    sys.path.insert(0, os.path.join(here, "..", "..", "python"))
    import structcad as sc
    m = sc.Model()
    S = [s for _, s in shapes(m)]
    out = []
    for i, j, a, ax, t in places():
        b = S[j].rotate(a, tuple(ax)).translate(*t)
        t0 = time.perf_counter()
        d = S[i].distance(b)
        out.append(dict(d=d.value, t=time.perf_counter() - t0, p=[p.tolist() for p in d.points], bound=d.bound))
    for (n, _), s in zip(shapes.names, S):
        s.export(os.path.join(D, n + ".step"))
    json.dump(out, open(os.path.join(D, "sc.json"), "w"))


def occ_main(D):
    from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeVertex, BRepBuilderAPI_Transform
    from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape
    from OCC.Core.STEPControl import STEPControl_Reader
    from OCC.Core.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec

    def read(f):
        r = STEPControl_Reader()
        r.ReadFile(f)
        r.TransferRoots()
        return r.OneShape()
    S = [read(os.path.join(D, n + ".step")) for n, _ in shapes.names]
    sc = json.load(open(os.path.join(D, "sc.json")))
    out = []
    for k, (i, j, a, ax, t) in enumerate(places()):
        R, T = gp_Trsf(), gp_Trsf()
        R.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(*ax)), a)
        T.SetTranslation(gp_Vec(*t))
        b = BRepBuilderAPI_Transform(S[j], T * R, True).Shape()
        t0 = time.perf_counter()
        e = BRepExtrema_DistShapeShape(S[i], b)
        t0 = time.perf_counter() - t0
        off = [BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Shape(), s).Value() for p, s in zip(sc[k]["p"], (S[i], b))]
        p = [[q.X(), q.Y(), q.Z()] for q in (e.PointOnShape1(1), e.PointOnShape2(1))] if e.IsDone() and e.NbSolution() else None
        out.append(dict(d=e.Value() if e.IsDone() else None, t=t0, p=p, off=max(off)))
    json.dump(out, open(os.path.join(D, "occ.json"), "w"))


def compare(D):
    sys.path.insert(0, os.path.join(here, "..", "..", "python"))
    import structcad as sc
    m = sc.Model()
    S = [s for _, s in shapes(m)]
    A, B = (json.load(open(os.path.join(D, f))) for f in ("sc.json", "occ.json"))
    P, close, n0 = places(), 0.0, 0
    for (i, j, a, ax, t), s, o in zip(P, A, B):
        n0 += s["d"] == 0
        e = abs(s["d"] - o["d"]) if o["d"] is not None else math.inf
        if e < 1e-6:
            close = max(close, e)
            continue
        b = S[j].rotate(a, tuple(ax)).translate(*t)
        off = max(abs(q.distances([p], signed=False).value[0]) for q, p in zip((S[i], b), o["p"])) if o["p"] else math.nan
        print(f"{shapes.names[i][0]:9s} {shapes.names[j][0]:9s} structCAD {s['d']:.10g} (its points are {o['off']:.1e} off the shapes for OCCT), OCCT {o['d']} (points {off:.1e} off for structCAD)")
    print(f"{len(P)} pairs, {n0} intersect; largest difference of the others {close:.1e}; proven bound within {max(s['d'] - s['bound'] for s in A):.1e}")
    for n, q in (("structCAD", A), ("OCCT", B)):
        t = [s["t"] * 1e3 for s in q]
        print(f"{n:10s} median {np.median(t):8.2f} ms, mean {np.mean(t):8.2f} ms, longest {np.max(t):8.1f} ms")


if __name__ == "__main__":
    dict(sc=sc_main, occ=occ_main, compare=compare)[sys.argv[1]](sys.argv[2])
