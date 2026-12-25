"""The same removals by BRepAlgoAPI_Defeaturing (Python of the reference environment): python defeature_occ.py folder [case ...]"""
import json
import sys
import time
from pathlib import Path

from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Defeaturing
from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.GProp import GProp_GProps
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.TopAbs import TopAbs_FACE
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.gp import gp_Pnt


def faces(s):
    x, r = TopExp_Explorer(s, TopAbs_FACE), []
    while x.More():
        r.append(x.Current())
        x.Next()
    return r


def volume(s):
    g = GProp_GProps()
    brepgprop.VolumeProperties(s, g, 1e-10)
    return g.Mass()


def centre(f):
    g = GProp_GProps()
    brepgprop.SurfaceProperties(f, g, 1e-8)
    return g.CentreOfMass()


out = Path(sys.argv[1])
for name, c in json.loads((out / "cases.json").read_text()).items():
    if sys.argv[2:] and name not in sys.argv[2:]:
        continue
    r = STEPControl_Reader()
    r.ReadFile(str(out / c["file"]))
    r.TransferRoots()
    s = r.OneShape()
    F = [(f, centre(f)) for f in faces(s)]
    take = [f for f, x in F if min(x.Distance(gp_Pnt(*p)) for p in c["points"]) < 1e-3]
    best = 1e9
    for _ in range(1 if len(take) > 50 else 3):
        t = time.perf_counter()
        a = BRepAlgoAPI_Defeaturing()
        a.SetShape(s)
        for f in take:
            a.AddFaceToRemove(f)
        a.Build()
        best = min(best, time.perf_counter() - t)
    ok = a.IsDone() and not a.HasErrors()
    print(f"{name:14s} {1e3 * best:8.1f} ms, " + (f"volume / exact - 1 = {volume(a.Shape()) / c['volume'] - 1:.1e}, {len(F)} -> {len(faces(a.Shape()))} faces" if ok else "failed") + f", {len(take)} of {len(c['points'])} faces found", flush=True)
