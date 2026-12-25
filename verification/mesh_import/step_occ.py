"""The STEP files of step_sc.py measured by OCCT (Python of the reference environment): python step_occ.py folder"""
import json
import sys
from pathlib import Path

from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.GProp import GProp_GProps
from OCC.Core.STEPControl import STEPControl_Reader

out = Path(sys.argv[1])
for name, c in json.loads((out / "parts.json").read_text()).items():
    r = STEPControl_Reader()
    r.ReadFile(str(out / name) + ".step")
    r.TransferRoots()
    s = r.OneShape()
    v, a = GProp_GProps(), GProp_GProps()
    brepgprop.VolumeProperties(s, v, 1e-10)
    brepgprop.SurfaceProperties(s, a, 1e-10)
    print(f"{name:14s} volume {v.Mass() / c['volume'] - 1:9.1e}, area {a.Mass() / c['area'] - 1:9.1e}, valid {BRepCheck_Analyzer(s).IsValid()}", flush=True)
