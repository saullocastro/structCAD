"""The same sections by OpenCASCADE, from the STEP files.

    python sections_occ.py out           # after sections_sc.py; in the environment with pythonocc; exit code 1 if a value differs
"""
import json
import os
import sys
import time
import numpy as np
from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Common
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.GProp import GProp_GProps
from OCC.Core.gp import gp_Dir, gp_Pln, gp_Pnt
from OCC.Core.Interface import Interface_Static
from OCC.Core.STEPControl import STEPControl_Reader

d, bad = sys.argv[1], 0
for k, q in json.load(open(os.path.join(d, "sc.json"))).items():
    r = STEPControl_Reader()
    Interface_Static.SetCVal("xstep.cascade.unit", "MM")
    r.ReadFile(os.path.join(d, k + ".step"))
    r.TransferRoots()
    s = r.OneShape()
    t = time.perf_counter()
    f = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(*map(float, q["point"])), gp_Dir(*map(float, q["normal"]))), -2e3, 2e3, -2e3, 2e3).Face()
    c = BRepAlgoAPI_Common(f, s).Shape()
    g = GProp_GProps()
    brepgprop.SurfaceProperties(c, g, 1e-10)
    t = time.perf_counter() - t
    A, x = g.Mass(), g.CentreOfMass()
    I = g.MatrixOfInertia()                                            # about the centroid
    x = np.array([x.X(), x.Y(), x.Z()])
    I = np.array([[I.Value(i, j) for j in (1, 2, 3)] for i in (1, 2, 3)])
    S = np.trace(I) / 2 * np.eye(3) - I
    M, C = np.array(q["moments"]), np.array(q["centroid"])
    e = [abs(A / q["area"] - 1), np.abs(x - C).max() / A**.5, np.abs(S - (M - q["area"] * np.outer(C, C))).max() / np.abs(S).max()]
    ok = max(e) < 1e-6
    bad += not ok
    print(f"{'ok  ' if ok else 'DIFF'} {k:18s} area {q['area']:.10g}  differences {e[0]:.1e} {e[1]:.1e} {e[2]:.1e}   time {1e3 * q['time']:.1f} ms, OCCT {1e3 * t:.1f} ms")
sys.exit(bad > 0)
