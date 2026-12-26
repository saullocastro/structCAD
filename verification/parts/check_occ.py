"""The STEP files that check_sc.py wrote, read by OpenCASCADE: validity, one solid, volume and area against structCAD. OpenCASCADE then writes them again, for
back.py. Usage, with an interpreter that has pythonocc: check_occ.py [i/n]"""
import glob
import json
import os
import sys

from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.GProp import GProp_GProps
from OCC.Core.IFSelect import IFSelect_RetDone
from OCC.Core.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer
from OCC.Core.TopAbs import TopAbs_SOLID
from OCC.Core.TopExp import TopExp_Explorer

here = os.path.dirname(os.path.abspath(__file__))
files = sorted(glob.glob(here + "/out/*.json"))
if len(sys.argv) > 1:
    i, n = map(int, sys.argv[1].split("/"))
    files = files[i - 1::n]
bad = 0
for f in files:
    name = os.path.basename(f)[:-5]
    with open(f) as g:
        V, A = json.load(g)
    r = STEPControl_Reader()
    ok = r.ReadFile(f[:-5] + ".step") == IFSelect_RetDone
    r.TransferRoots()
    s = r.OneShape()
    e, n = TopExp_Explorer(s, TopAbs_SOLID), 0
    while e.More():
        n += 1
        e.Next()
    p, q = GProp_GProps(), GProp_GProps()
    brepgprop.VolumeProperties(s, p, 1e-9)
    brepgprop.SurfaceProperties(s, q, 1e-9)
    v, a, valid = p.Mass()/V - 1, q.Mass()/A - 1, BRepCheck_Analyzer(s).IsValid()
    good = ok and n == 1 and valid and max(abs(v), abs(a)) < 1e-6
    bad += not good
    if not good:
        print(f"differs {name}: valid {valid}, solids {n}, volume {v:.1e}, area {a:.1e}", flush=True)
    if "@" not in name:
        w = STEPControl_Writer()
        w.Transfer(s, STEPControl_AsIs)
        w.Write(f"{here}/out/{name}_occ.step")
print(len(files) - bad, "of", len(files), "agree")
