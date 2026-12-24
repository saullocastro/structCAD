"""The same chamfers made by OCCT on the solids of chamfer_sc.py, and structCAD's STEP files read back."""
import glob
import json
import os
import sys
import time
from OCC.Core.BRepAdaptor import BRepAdaptor_Curve
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape
from OCC.Core.BRepFilletAPI import BRepFilletAPI_MakeChamfer
from OCC.Core.TopAbs import TopAbs_EDGE, TopAbs_FACE
from OCC.Core.TopExp import TopExp_Explorer, topexp
from OCC.Core.TopoDS import topods
from OCC.Core.TopTools import TopTools_IndexedDataMapOfShapeListOfShape
from OCC.Core.gp import gp_Pnt
from fillet_occ import here, read, volume

near = lambda p, s: BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex(), s).Value() < 1e-6


def chamfer(s, q):
    f, mp = BRepFilletAPI_MakeChamfer(s), TopTools_IndexedDataMapOfShapeListOfShape()
    topexp.MapShapesAndAncestors(s, TopAbs_EDGE, TopAbs_FACE, mp)
    for i in range(1, mp.Size() + 1):
        e = topods.Edge(mp.FindKey(i))
        if not any(near(p, e) for p in q["edges"]) or f.Contour(e):
            continue
        if not q["on"]:
            f.Add(q["d"], e)
            continue
        face = [topods.Face(x) for x in mp.FindFromIndex(i) if any(near(p[0], x) for p in q["on"])][0]
        if q["angle"]:
            f.AddDA(q["d"], q["angle"], e, face)
        else:
            f.Add(q["d"], q["d2"], e, face)
    f.Build()
    return f.Shape()


bad = 0
for p in sorted(glob.glob(f"{here}/out/chamfer-*.json")):
    k = os.path.basename(p)[8:-5]
    if len(sys.argv) > 1 and not any(a in k for a in sys.argv[1:]):
        continue
    q = json.load(open(p))
    s = read(p.replace(".json", ".step"))
    ok, back = BRepCheck_Analyzer(s).IsValid(), volume(s) / q["V"] - 1
    base = read(p.replace(".json", "-base.step"))
    try:
        t = time.time()
        r = chamfer(base, q)
        t = time.time() - t
        v = f"difference {q['V'] / volume(r) - 1:+.1e} (valid {BRepCheck_Analyzer(r).IsValid()}), time {t:.3f} s, structCAD {q['t']:.3f} s"
    except Exception as e:
        v = "OCCT cannot make it: " + str(e).split("\n")[0][:60]
    bad += not ok or abs(back) > 1e-6
    print(f"{k:18s} STEP read back: valid {ok}, volume {back:+.1e}   OCCT: {v}", flush=True)
print("failures:", bad)
