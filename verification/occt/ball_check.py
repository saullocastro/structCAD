"""Referee for T-pipe fillets: one radius along the normal from any blend point lies the ball centre, r away from both cylinders."""
import os
import sys
import numpy as np
import fillet_occ as o
from OCC.Core.BRepAdaptor import BRepAdaptor_Surface
from OCC.Core.BRepLProp import BRepLProp_SLProps
from OCC.Core.BRepTools import breptools
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.TopAbs import TopAbs_FACE
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopoDS import topods


def residual(shape, r, q=1):                              # q = -1: hole instead of branch, the ball rolls inside the shaft
    x, worst, n = TopExp_Explorer(shape, TopAbs_FACE), 0, 0
    while x.More():
        f = topods.Face(x.Current())
        x.Next()
        a = BRepAdaptor_Surface(f)
        if a.GetType() < 6:                              # planes, cylinders, cones, spheres, tori; blends are splines or other types
            continue
        u0, u1, v0, v1 = breptools.UVBounds(f)
        for u in np.linspace(u0, u1, 23)[1:-1]:
            for v in np.linspace(v0, v1, 13)[1:-1]:
                p = BRepLProp_SLProps(a, float(u), float(v), 1, 1e-9)
                P = np.array([p.Value().X(), p.Value().Y(), p.Value().Z()])
                N = np.array([p.Normal().X(), p.Normal().Y(), p.Normal().Z()])
                e = min(max(abs(np.hypot(c[0], c[1]) - 1 - q * r), abs(np.hypot(c[1], c[2]) - o.R - r)) for c in (P + r * N, P - r * N))
                worst, n = max(worst, e), n + 1
    return worst, n


for k, r, q in (("T-pipe", .2, 1), ("T-pipe-large", .8, 1), ("drilled-shaft", .1, -1)):
    rd = STEPControl_Reader()
    rd.ReadFile(f"{o.here}/out/fillet-{k}.step")
    rd.TransferRoots()
    print(f"{k:14s} distance of the ball centre from its exact place: structCAD %.1e (%d points), OCCT %.1e (%d points)" % (residual(rd.OneShape(), r, q) + residual(o.C[k](r), r, q)))
