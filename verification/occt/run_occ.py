import json
import os
import sys
import time
sys.path[:0] = [os.path.dirname(__file__)]
from cases import cases
from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_Transform
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeSphere, BRepPrimAPI_MakeTorus
from OCC.Core.GProp import GProp_GProps
from OCC.Core.TopAbs import TopAbs_FACE, TopAbs_SOLID
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf


def P(o): return gp_Pnt(*map(float, o))
def A2(o, a): return gp_Ax2(P(o), gp_Dir(*map(float, a)))


class K:
    def box(self, o, d): return BRepPrimAPI_MakeBox(P(o), *map(float, d)).Shape()
    def cyl(self, o, a, r, h): return BRepPrimAPI_MakeCylinder(A2(o, a), r, h).Shape()
    def cone(self, o, a, r1, r2, h): return BRepPrimAPI_MakeCone(A2(o, a), r1, r2, h).Shape()
    def sphere(self, c, r): return BRepPrimAPI_MakeSphere(P(c), r).Shape()
    def torus(self, c, a, R, r): return BRepPrimAPI_MakeTorus(A2(c, a), R, r).Shape()

    def rot(self, s, o, a, t):
        T = gp_Trsf()
        T.SetRotation(gp_Ax1(P(o), gp_Dir(*map(float, a))), t)
        return BRepBuilderAPI_Transform(s, T, True).Shape()
    def fuse(self, a, b): return BRepAlgoAPI_Fuse(a, b).Shape()
    def cut(self, a, b): return BRepAlgoAPI_Cut(a, b).Shape()
    def common(self, a, b): return BRepAlgoAPI_Common(a, b).Shape()


def count(s, k):
    e, n = TopExp_Explorer(s, k), 0
    while e.More():
        n += 1
        e.Next()
    return n


out = {}
for name, f in cases(K()):
    t = time.time()
    s = f()
    t = time.time() - t
    g, a = GProp_GProps(), GProp_GProps()
    brepgprop.VolumeProperties(s, g, 1e-10)
    brepgprop.SurfaceProperties(s, a, 1e-10)
    c = g.CentreOfMass()
    out[name] = dict(v=g.Mass(), a=a.Mass(), c=[c.X(), c.Y(), c.Z()], n=count(s, TopAbs_SOLID), f=count(s, TopAbs_FACE), t=t)
json.dump(out, open(sys.argv[1], "w"))
