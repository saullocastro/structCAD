"""Random parts of parts.py in OCCT: python (with pythonocc) cases_occ.py OUT.json [--large]."""
import json
import os
import sys
import time
from OCC.Core.BRep import BRep_Tool
from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeVertex
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape
from OCC.Core.BRepFilletAPI import BRepFilletAPI_MakeChamfer, BRepFilletAPI_MakeFillet
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism
from OCC.Core.GProp import GProp_GProps
from OCC.Core.TopAbs import TopAbs_EDGE
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopoDS import topods
from OCC.Core.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Vec
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parts import parts  # noqa: E402


def make(p):
    k, s = p["k"], None
    for sign, shape, v in p["solids"]:
        if shape == "box":
            q = BRepPrimAPI_MakeBox(gp_Pnt(*(k * x for x in v[:3])), gp_Pnt(*(k * x for x in v[3:]))).Shape()
        elif shape == "prism":
            w = BRepBuilderAPI_MakePolygon()
            for x, y in v[0]:
                w.Add(gp_Pnt(k * x, k * y, 0))
            w.Close()
            q = BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(w.Wire()).Face(), gp_Vec(0, 0, k * v[1])).Shape()
        else:
            a = gp_Ax2(gp_Pnt(*(k * x for x in v[:3])), gp_Dir(0, 0, 1))
            q = BRepPrimAPI_MakeCylinder(a, k * v[3], k * v[4]).Shape() if shape == "cyl" else BRepPrimAPI_MakeCone(a, k * v[3], k * v[7], k * (v[6] - v[2])).Shape()
        s = q if s is None else (BRepAlgoAPI_Fuse if sign == "+" else BRepAlgoAPI_Cut)(s, q).Shape()
    u = ShapeUpgrade_UnifySameDomain(s)
    u.Build()
    return u.Shape()


def run(p):
    s, E, x = make(p), [], None
    x = TopExp_Explorer(s, TopAbs_EDGE)
    while x.More():
        e = topods.Edge(x.Current())
        if not BRep_Tool.Degenerated(e) and not any(e.IsSame(q) for q in E):
            E.append(e)
        x.Next()
    sel = []
    for c in p["edges"]:
        v = BRepBuilderAPI_MakeVertex(gp_Pnt(*(p["k"] * t for t in c))).Vertex()
        d, i = min((BRepExtrema_DistShapeShape(v, e).Value(), i) for i, e in enumerate(E))
        if d < 1e-2 * p["k"] and i not in sel:
            sel.append(i)
    f, t = (BRepFilletAPI_MakeFillet if p["op"] == "fillet" else BRepFilletAPI_MakeChamfer)(s), time.perf_counter()
    for i in sel:
        f.Add(p["r"] * p["k"], E[i])
    try:
        f.Build()
        if not f.IsDone():
            return dict(refused="not done")
        r = f.Shape()
    except RuntimeError as x:
        return dict(refused=str(x)[:100])
    t, g, h = time.perf_counter() - t, GProp_GProps(), GProp_GProps()
    brepgprop.VolumeProperties(r, g, 1e-12)
    brepgprop.SurfaceProperties(r, h, 1e-12)
    return dict(volume=g.Mass(), area=h.Mass(), time=t, valid=BRepCheck_Analyzer(r).IsValid())


if __name__ == "__main__":
    json.dump({p["name"]: dict(p, result=run(p)) for p in parts()}, open(sys.argv[1], "w"))
