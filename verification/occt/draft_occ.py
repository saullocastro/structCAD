"""Draft angles made by OCCT on the solids of draft_sc.py, and structCAD's STEP files read back."""
import json
import glob
import os
import time
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape
from OCC.Core.BRepOffsetAPI import BRepOffsetAPI_DraftAngle
from OCC.Core.TopAbs import TopAbs_FACE
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopoDS import topods
from OCC.Core.gp import gp_Dir, gp_Pln, gp_Pnt
from fillet_occ import here, read, volume

bad = 0
for p in sorted(glob.glob(f"{here}/out/draft-*.json")):
    q = json.load(open(p))
    s = read(p.replace(".json", ".step"))
    ok, back = BRepCheck_Analyzer(s).IsValid(), volume(s) / q["V"] - 1
    base = read(p.replace(".json", "-base.step"))
    try:
        t = time.time()
        f, x = BRepOffsetAPI_DraftAngle(base), TopExp_Explorer(base, TopAbs_FACE)
        while x.More():
            c = topods.Face(x.Current())
            x.Next()
            if any(BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*z)).Vertex(), c).Value() < 1e-6 for z in q["faces"]):
                f.Add(c, gp_Dir(0, 0, 1), q["a"], gp_Pln(gp_Pnt(0, 0, q["z"]), gp_Dir(*map(float, q["n"]))))
        f.Build()
        r = f.Shape()
        t = time.time() - t
        v = f"difference {q['V'] / volume(r) - 1:+.1e} (valid {BRepCheck_Analyzer(r).IsValid()}), time {t:.4f} s, structCAD {q['t']:.4f} s"
    except Exception as e:
        v = "OCCT cannot make it: " + str(e).split("\n")[0][:60]
    bad += not ok or abs(back) > 1e-6
    print(f"{os.path.basename(p)[6:-5]:16s} STEP read back: valid {ok}, volume {back:+.1e}   OCCT: {v}", flush=True)
print("failures:", bad)
