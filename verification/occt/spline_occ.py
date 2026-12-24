"""OCCT reads the models and patches of spline_sc.py: distance of points of the patches, evaluated by OCCT, from the faces in the STEP file; area; time of BRepBuilderAPI_NurbsConvert."""
import json
import os
import sys
import time
import numpy as np
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeVertex, BRepBuilderAPI_NurbsConvert
from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.Geom import Geom_BSplineSurface
from OCC.Core.GProp import GProp_GProps
from OCC.Core.gp import gp_Pnt
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.TColgp import TColgp_Array2OfPnt
from OCC.Core.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal, TColStd_Array2OfReal
here = os.path.dirname(os.path.abspath(__file__))


def surface(q):
    P, W = np.array(q["points"]), np.array(q["weights"])
    p, w = TColgp_Array2OfPnt(1, len(P), 1, len(P[0])), TColStd_Array2OfReal(1, len(P), 1, len(P[0]))
    for i, j in np.ndindex(*W.shape):
        p.SetValue(i + 1, j + 1, gp_Pnt(*map(float, P[i, j])))
        w.SetValue(i + 1, j + 1, float(W[i, j]))
    K, M = [], []
    for k in q["knots"]:
        x, n = np.unique(k, return_counts=True)
        a, b = TColStd_Array1OfReal(1, len(x)), TColStd_Array1OfInteger(1, len(x))
        for i in range(len(x)):
            a.SetValue(i + 1, float(x[i]))
            b.SetValue(i + 1, int(n[i]))
        K.append(a)
        M.append(b)
    return Geom_BSplineSurface(p, w, *K, *M, *q["degrees"])


bad = 0
for k, q in json.load(open(here + "/out/spline_sc.json")).items():
    r = STEPControl_Reader()
    r.ReadFile(f"{here}/out/spline_{k}.step")
    r.TransferRoots()
    s, a = r.OneShape(), GProp_GProps()
    brepgprop.SurfaceProperties(s, a, 1e-10)
    t = time.perf_counter()
    BRepBuilderAPI_NurbsConvert(s, True).Shape()
    t = time.perf_counter() - t
    far = 0.0
    size = np.ptp(np.concatenate([np.reshape(f["points"], (-1, 3)) for f in q["faces"]]), axis=0).max()
    for f in q["faces"]:
        S = surface(f)
        for u, v in f["uv"]:
            far = max(far, BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(S.Value(u, v)).Vertex(), s).Value() / size)
    ea = abs(a.Mass() / q["area"] - 1)
    ok = far < 1e-7 and ea < 1e-6
    bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {k:18s} distance/size {far:.1e}  area {ea:.1e}  conversion: OCCT {t * 1e3:6.1f} ms, structCAD with derivatives and outlines {q['time'] * 1e3:6.1f} ms", flush=True)
sys.exit(bad > 0)
