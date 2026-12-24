"""Offsets and thick solids made by OCCT on the solids of offset_sc.py, and structCAD's STEP files read back. OCCT needs its option
"intersection" (complete intersection) for faces that vanish and for corners that open; without it several cases give no shape."""
import glob
import json
import os
import time
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.BRepOffset import BRepOffset_Skin
from OCC.Core.BRepOffsetAPI import BRepOffsetAPI_MakeOffsetShape, BRepOffsetAPI_MakeThickSolid
from OCC.Core.GProp import GProp_GProps
from OCC.Core.GeomAbs import GeomAbs_Arc, GeomAbs_Intersection
from OCC.Core.TopAbs import TopAbs_FACE
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopTools import TopTools_ListOfShape
from OCC.Core.TopoDS import topods
from fillet_occ import here, read, volume


def top(s, z):
    r, x = TopTools_ListOfShape(), TopExp_Explorer(s, TopAbs_FACE)
    while x.More():
        g = GProp_GProps()
        brepgprop.SurfaceProperties(x.Current(), g)
        if abs(g.CentreOfMass().Z() - z) < 1e-6:
            r.Append(topods.Face(x.Current()))
        x.Next()
    return r


bad = 0
for p in sorted(glob.glob(f"{here}/out/offset-*.json")):
    q = json.load(open(p))
    s = read(p.replace(".json", ".step"))
    ok, back = BRepCheck_Analyzer(s).IsValid(), volume(s) / q["V"] - 1
    base = read(p.replace(".json", "-base.step"))
    try:
        t = time.time()
        if q["joints"] == "open":
            f = BRepOffsetAPI_MakeThickSolid()
            f.MakeThickSolidByJoin(base, top(base, q["top"]), -q["d"], 1e-7, BRepOffset_Skin, True, False, GeomAbs_Intersection)
        else:
            f = BRepOffsetAPI_MakeOffsetShape()
            f.PerformByJoin(base, q["d"], 1e-7, BRepOffset_Skin, True, False, GeomAbs_Arc if q["joints"] == "round" else GeomAbs_Intersection)
        r = f.Shape()
        t = time.time() - t
        if r is None or r.IsNull():
            raise ValueError(f"no shape, error {f.MakeOffset().Error()}")
        v = f"volume {volume(r):.9g}, structCAD {q['V']:.9g} (valid {BRepCheck_Analyzer(r).IsValid()}), time {t:.4f} s, structCAD {q['t']:.4f} s"
    except Exception as e:
        v = "OCCT cannot make it: " + str(e).split("\n")[0][:60]
    bad += not ok or abs(back) > 1e-6
    print(f"{os.path.basename(p)[7:-5]:16s} STEP read back: valid {ok}, volume {back:+.1e}   OCCT: {v}", flush=True)
print("failures:", bad)
