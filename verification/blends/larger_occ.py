"""The parts of larger.py with OCCT: larger_occ.py FOLDER (written by larger.py)."""
import json
import sys
import time
from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepClass3d import BRepClass3d_SolidClassifier
from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape
from OCC.Core.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.GProp import GProp_GProps
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.TopAbs import TopAbs_EDGE, TopAbs_IN, TopAbs_SOLID
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopoDS import topods
from OCC.Core.gp import gp_Pnt


def volume(s):
    g = GProp_GProps()
    brepgprop.VolumeProperties(s, g, 1e-9)
    return g.Mass()


for i, q in enumerate(json.load(open(sys.argv[1] + "/list.json"))):
    r = STEPControl_Reader()
    r.ReadFile(f"{sys.argv[1]}/{i}.step")
    r.TransferRoots()
    s = topods.Solid(TopExp_Explorer(r.OneShape(), TopAbs_SOLID).Current())
    f, x, seen = BRepFilletAPI_MakeFillet(s), TopExp_Explorer(s, TopAbs_EDGE), []
    while x.More():
        e = topods.Edge(x.Current())
        x.Next()
        if any(e.IsSame(o) for o in seen):
            continue
        seen.append(e)
        if any(all(BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex(), e).Value() < 1e-5 for p in P) for P in q["e"]):
            f.Add(q["r"], e)
    t = time.perf_counter()
    try:
        f.Build()
        t = time.perf_counter() - t
        text = f"{volume(f.Shape()) - volume(s):+.9f} valid {BRepCheck_Analyzer(f.Shape()).IsValid()} {1e3 * t:.1f} ms" if f.IsDone() else "refused"
        if f.IsDone() and q["n"] == "boss at rib":                      # where the ring of the fillet should be and is not
            import math
            C, miss, n = BRepClass3d_SolidClassifier(f.Shape()), [], 0
            for k in range(720):
                a = k * math.pi / 360
                for d in (.1, .3, .6):
                    h = .5 * (3 - math.sqrt(9 - (3 - d)**2))
                    p = (30 + (8 + d) * math.cos(a), 30 + (8 + d) * math.sin(a), 10 + h)
                    C.Perform(gp_Pnt(*p), 1e-7)
                    n += 1
                    if C.State() != TopAbs_IN:
                        miss.append((round(math.degrees(a), 1), d))
            text += f"; of {n} points in the fillet {len(miss)} are missing, at angles {sorted({m[0] if m[0] < 180 else m[0] - 360 for m in miss})[::max(1, len(miss) // 12)]}"
    except Exception as z:
        text = "refused " + str(z)[:60].replace("\n", " ")
    print(f"{i:2d} {q['n']:26s} {text}", flush=True)
