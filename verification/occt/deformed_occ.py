"""OCCT reads the deformed shapes of deformed_sc.py: validity, number of faces, volume and area."""
import json
import os
import sys
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.GProp import GProp_GProps
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.TopAbs import TopAbs_FACE, TopAbs_SOLID
from OCC.Core.TopExp import TopExp_Explorer
here = os.path.dirname(os.path.abspath(__file__))


def count(s, kind):
    e, n = TopExp_Explorer(s, kind), 0
    while e.More():
        n += 1
        e.Next()
    return n


bad = 0
for k, q in json.load(open(here + "/out/deformed_sc.json")).items():
    r = STEPControl_Reader()
    r.ReadFile(f"{here}/out/deformed_{k}.step")
    r.TransferRoots()
    s, v, a = r.OneShape(), GProp_GProps(), GProp_GProps()
    brepgprop.VolumeProperties(s, v, 1e-9)
    brepgprop.SurfaceProperties(s, a, 1e-9)
    ev, ea = abs(v.Mass() / q["v"] - 1) if q["solids"] else 0.0, abs(a.Mass() / q["a"] - 1)
    ok = BRepCheck_Analyzer(s).IsValid() and count(s, TopAbs_FACE) == q["faces"] and count(s, TopAbs_SOLID) == q["solids"] and max(ev, ea) < 1e-5
    bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {k:20s} valid {BRepCheck_Analyzer(s).IsValid()}  faces {count(s, TopAbs_FACE)}/{q['faces']}  volume {ev:.1e}  area {ea:.1e}", flush=True)
sys.exit(bad > 0)
