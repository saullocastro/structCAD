"""OCCT reads the free-form shapes of design_sc.py: validity, number of faces, volume, area, and the distances of points from the faces, with their time."""
import json
import os
import sys
import time
from OCC.Core.BRep import BRep_Builder
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.gp import gp_Pnt
from OCC.Core.GProp import GProp_GProps
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.TopAbs import TopAbs_FACE
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopoDS import TopoDS_Compound
here, bad = os.path.dirname(os.path.abspath(__file__)), 0
for k, q in json.load(open(here + "/out/design_sc.json")).items():
    r = STEPControl_Reader()
    r.ReadFile(f"{here}/out/design_{k}.step")
    r.TransferRoots()
    s, v, a = r.OneShape(), GProp_GProps(), GProp_GProps()
    brepgprop.VolumeProperties(s, v, 1e-8)
    brepgprop.SurfaceProperties(s, a, 1e-8)
    ev, ea = abs(v.Mass() / q["v"] - 1) if q["solids"] else 0.0, abs(a.Mass() / q["a"] - 1)
    skin, b, e, n = TopoDS_Compound(), BRep_Builder(), TopExp_Explorer(s, TopAbs_FACE), 0
    b.MakeCompound(skin)                                     # the faces alone: inside a solid OCCT gives the distance 0
    while e.More():
        b.Add(skin, e.Current())
        n += 1
        e.Next()
    m, t, ed = 40, time.time(), 0.0
    for x, d in list(zip(q["X"], q["d"]))[:m]:
        ed = max(ed, abs(BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*x)).Vertex(), skin).Value() - d))
    t = (time.time() - t) / m
    ok = BRepCheck_Analyzer(s).IsValid() and n == q["faces"] and max(ev, ea) < 1e-5 and ed < 1e-6
    bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {k:8s} valid {BRepCheck_Analyzer(s).IsValid()}  faces {n}/{q['faces']}  volume {ev:.1e}  area {ea:.1e}  distances {ed:.1e}, "
          f"for one point {t * 1e3:.2f} ms (structCAD {q['points'] / len(q['d']) * 1e3:.3f} ms)", flush=True)
sys.exit(bad > 0)
