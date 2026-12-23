"""Reference side: OCCT reads the STEP files (validity, volume, area); Gmsh reads the meshes (volume, positive Jacobians)."""
import json
import os
import sys
import numpy as np
import gmsh
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.GProp import GProp_GProps
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.ShapeUpgrade import ShapeUpgrade_ShapeDivideArea
from OCC.Core.StlAPI import StlAPI_Reader
from OCC.Core.TopoDS import TopoDS_Shape
from OCC.Core.TopAbs import TopAbs_SOLID
from OCC.Core.TopExp import TopExp_Explorer
out = os.path.join(os.path.dirname(__file__), "out")
ref, bad = json.load(open(f"{out}/ref.json")), 0
for k, r in ref["shapes"].items():
    R = STEPControl_Reader()
    R.ReadFile(f"{out}/{k}.step")
    R.TransferRoots()
    s = R.OneShape()
    if s is None or s.IsNull():
        print(f"{k:12s} BAD: OCCT reads no shape")
        bad += 1
        continue
    g, a = GProp_GProps(), GProp_GProps()
    brepgprop.VolumeProperties(s, g, 1e-9)
    brepgprop.SurfaceProperties(s, a, 1e-9)
    note = ""
    if abs(a.Mass() - r["a"]) > 1e-6 * r["a"]:               # OCCT's quadrature can miss its tolerance on long spline faces: integrate over pieces
        d = ShapeUpgrade_ShapeDivideArea(s)
        d.SetMaxArea(r["a"] / 100)
        d.Perform()
        g, a, note = GProp_GProps(), GProp_GProps(), " (faces divided)"
        brepgprop.VolumeProperties(d.Result(), g, 1e-9)
        brepgprop.SurfaceProperties(d.Result(), a, 1e-9)
    n, e = 0, TopExp_Explorer(s, TopAbs_SOLID)
    while e.More():
        n += 1
        e.Next()
    ok = BRepCheck_Analyzer(s).IsValid()
    ev = abs(g.Mass() - r["v"]) / r["v"] if r["v"] else 0
    ea = abs(a.Mass() - r["a"]) / r["a"]
    good = ok and ev < 1e-5 and ea < 1e-5 and n == r["solids"]
    bad += not good
    print(f"{k:12s} {'ok ' if good else 'BAD'} valid {ok} dV {ev:.1e} dA {ea:.1e} solids {n}/{r['solids']}{note}")
gmsh.initialize()
gmsh.option.setNumber("General.Verbosity", 1)
for k, r in ref["meshes"].items():
    gmsh.open(f"{out}/{k}.msh")
    d = 2 if k[:3] in ("tri", "qua") else 3
    v, n, jm = 0, 0, 1e9
    for t in gmsh.model.mesh.getElementTypes(d):
        p, w = gmsh.model.mesh.getIntegrationPoints(t, "Gauss6")
        _, det, _ = gmsh.model.mesh.getJacobians(t, p)
        det = det.reshape(-1, len(w))
        v, n, jm = v + float((det * w).sum()), n + len(det), min(jm, det.min())
    good = abs(v - r["v"]) < 1e-6 * r["v"] and n == r["n"] and jm > 0
    bad += not good
    print(f"mesh {k:8s} {'ok ' if good else 'BAD'} Gmsh volume {v:.8f} structCAD {r['v']:.8f} elements {n}/{r['n']} min det {jm:.2e}")
    gmsh.clear()
gmsh.finalize()
print("failures:", bad)
sys.exit(bad > 0)
