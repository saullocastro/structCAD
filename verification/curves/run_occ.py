"""The tasks of run_sc.py with OCCT: BRepOffsetAPI_MakeOffset, BRepOffsetAPI_MakeFilling, GeomAPI_PointsToBSpline(Surface)."""
import json
import os
import time
import numpy as np
from OCC.Core.BRep import BRep_Tool
from OCC.Core.BRepAdaptor import BRepAdaptor_Curve
from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCC.Core.BRepMesh import BRepMesh_IncrementalMesh
from OCC.Core.BRepOffsetAPI import BRepOffsetAPI_MakeFilling, BRepOffsetAPI_MakeOffset
from OCC.Core.GeomAbs import GeomAbs_Arc, GeomAbs_C0, GeomAbs_C2, GeomAbs_G1, GeomAbs_G2, GeomAbs_Intersection
from OCC.Core.GeomAPI import GeomAPI_PointsToBSpline, GeomAPI_PointsToBSplineSurface, GeomAPI_ProjectPointOnCurve, GeomAPI_ProjectPointOnSurf
from OCC.Core.GProp import GProp_GProps
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.TColgp import TColgp_Array1OfPnt, TColgp_Array2OfPnt
from OCC.Core.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_WIRE
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopLoc import TopLoc_Location
from OCC.Core.TopoDS import topods
from OCC.Core.TopTools import TopTools_IndexedDataMapOfShapeListOfShape
from OCC.Core.TopExp import topexp
from OCC.Core.gp import gp_Pnt

here = os.path.dirname(os.path.abspath(__file__))
S = json.load(open(os.path.join(here, "out", "sc.json")))


def read(name):
    r = STEPControl_Reader()
    r.ReadFile(os.path.join(here, "out", name + ".step"))
    r.TransferRoots()
    return r.OneShape()


def parts(s, kind):
    e, r = TopExp_Explorer(s, kind), []
    while e.More():
        r.append(e.Current())
        e.Next()
    return r


def best(f, n=5):
    t = []
    for _ in range(n):
        a = time.perf_counter()
        r = f()
        t.append(time.perf_counter() - a)
    return r, min(t)


def length(s):
    g = GProp_GProps()
    brepgprop.LinearProperties(s, g)
    return g.Mass()


def area(s):
    g = GProp_GProps()
    brepgprop.SurfaceProperties(s, g, 1e-9)
    return g.Mass()


print("offset of wires: length and number of parts, structCAD | OCCT")
for r in S["offset"]:
    f = topods.Face(parts(read(r["wire"]), TopAbs_FACE)[0])

    def run():
        o = BRepOffsetAPI_MakeOffset(f, GeomAbs_Arc if r["joint"] == "round" else GeomAbs_Intersection)
        o.Perform(r["d"])
        return o.Shape()
    try:
        o, t = best(run)
        far = 0
        for e in parts(o, TopAbs_EDGE):                           # points of the result: distance to the wire
            c = BRepAdaptor_Curve(topods.Edge(e))
            for u in np.linspace(c.FirstParameter(), c.LastParameter(), 15):
                far = max(far, abs(BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(c.Value(u)).Vertex(), parts(f, TopAbs_WIRE)[0]).Value() - abs(r["d"])))
        occ = f"{length(o):.9f} {len(parts(o, TopAbs_WIRE))} {1e3 * t:7.2f} ms" + (f", distance wrong by up to {far:.0e}" if far > 1e-6 and r["joint"] == "round" else "")
    except Exception as e:
        occ = str(e).splitlines()[0][:60]
    mine = "refused: " + r["refused"][:40] if "refused" in r else f"{r['length']:.9f} {r['loops']} {1e3 * r['time']:7.2f} ms"
    print(f"  {r['wire']:7s} {r['d']:5.2f} {r['joint']:6s} {mine} | {occ}")

print("filling of holes: largest distance to the true surface, error of the area, time, structCAD | OCCT")
exact = {"tube": lambda x: np.hypot(x[0], x[1]) - 1}
for r in S["fill"]:
    s = read(r["hole"])
    M = TopTools_IndexedDataMapOfShapeListOfShape()
    topexp.MapShapesAndAncestors(s, TopAbs_EDGE, TopAbs_FACE, M)
    free = []
    for i in range(1, M.Size() + 1):
        e = topods.Edge(M.FindKey(i))
        if BRep_Tool.Degenerated(e) or M.FindFromIndex(i).Size() != 1:
            continue
        f = topods.Face(M.FindFromIndex(i).First())
        if BRep_Tool.IsClosed(e, f):
            continue
        g = GProp_GProps()
        brepgprop.LinearProperties(e, g)
        if r["hole"] == "tube" and not .5 < g.CentreOfMass().Z() < 3.5:
            continue
        free.append((e, f))

    def run():
        q = BRepOffsetAPI_MakeFilling()
        for e, f in free:
            q.Add(e, f, (GeomAbs_C0, GeomAbs_G1, GeomAbs_G2)[r["continuity"]])
        q.Build()
        return q
    try:
        q, t = best(run, 2)
        f = topods.Face(q.Shape())
        BRepMesh_IncrementalMesh(f, 1e-3, False, .1)
        T = BRep_Tool.Triangulation(f, TopLoc_Location())
        far = max(abs(exact.get(r["hole"], lambda x: np.linalg.norm(x) - 1)(T.Node(i).Coord())) for i in range(1, T.NbNodes() + 1))
        occ = f"{far:.1e} {area(f) - r['exact']:9.1e} {1e3 * t:7.1f} ms, errors it reports: {q.G0Error():.0e} {q.G1Error():.0e} {q.G2Error():.0e}"
    except Exception as e:
        occ = str(e).splitlines()[0][:60]
    print(f"  {r['hole']:12s} G{r['continuity']} {r['far']:.1e} {r['area'] - r['exact']:9.1e} {1e3 * r['time']:7.1f} ms | {occ}")

print("approximation: control points, largest error, time, structCAD | OCCT")
P = TColgp_Array1OfPnt(1, len(S["points"]))
for i, p in enumerate(S["points"]):
    P.SetValue(i + 1, gp_Pnt(*p))
for r in S["curve"]:
    c, t = best(lambda: GeomAPI_PointsToBSpline(P, 3, 3, GeomAbs_C2, r["tol"]).Curve())
    e = max(GeomAPI_ProjectPointOnCurve(gp_Pnt(*p), c).LowerDistance() for p in S["points"][1:-1])
    print(f"  curve   {r['tol']:.0e} {r['n']} {r['error']:.1e} {1e3 * r['time']:7.2f} ms | {c.NbPoles()} {e:.1e} {1e3 * t:7.2f} ms")
G = S["grid"]
Q = TColgp_Array2OfPnt(1, len(G), 1, len(G[0]))
for i, q in enumerate(G):
    for j, p in enumerate(q):
        Q.SetValue(i + 1, j + 1, gp_Pnt(*p))
for r in S["surface"]:
    c, t = best(lambda: GeomAPI_PointsToBSplineSurface(Q, 3, 3, GeomAbs_C2, r["tol"]).Surface())
    e = max(GeomAPI_ProjectPointOnSurf(gp_Pnt(*p), c).LowerDistance() for q in G[1:-1] for p in q[1:-1])
    print(f"  surface {r['tol']:.0e} {r['n']} {r['error']:.1e} {1e3 * r['time']:7.2f} ms | {(c.NbUPoles(), c.NbVPoles())} {e:.1e} {1e3 * t:7.2f} ms")
