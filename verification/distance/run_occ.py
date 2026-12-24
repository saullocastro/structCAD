"""Distances of the pairs with BRepExtrema_DistShapeShape of OCCT: python run_occ.py out.json [n]"""
import json
import os
import sys
import time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape  # noqa: E402
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeSphere, BRepPrimAPI_MakeTorus  # noqa: E402
from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pnt  # noqa: E402
from pairs import pairs  # noqa: E402


def solid(S):
    kind, s, R, o = S
    x, y, z = R.T
    A = gp_Ax2(gp_Pnt(*map(float, o)), gp_Dir(*map(float, z)), gp_Dir(*map(float, x)))
    make = dict(box=BRepPrimAPI_MakeBox, sphere=BRepPrimAPI_MakeSphere, cylinder=BRepPrimAPI_MakeCylinder, cone=BRepPrimAPI_MakeCone, torus=BRepPrimAPI_MakeTorus)[kind]
    return make(A, *map(float, s)).Shape()


out = []
for A, B in pairs(int(sys.argv[2]) if len(sys.argv) > 2 else 200):
    a, b = solid(A), solid(B)
    t = time.perf_counter()
    e = BRepExtrema_DistShapeShape(a, b)
    d = e.Value() if e.IsDone() else None
    out.append(dict(d=d, t=time.perf_counter() - t, inner=bool(e.InnerSolution())))
json.dump(out, open(sys.argv[1], "w"))
