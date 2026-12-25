"""OCCT builds or reads the cases of ends_sc.py and compares lengths, areas and times. Closed formulas where they exist."""
import json
import math
import os
import time
import numpy as np
from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Common
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.GProp import GProp_GProps
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Elips, gp_Pln, gp_Pnt
here = os.path.dirname(os.path.abspath(__file__))


def best(f, n):
    t = []
    for _ in range(n):
        a = time.perf_counter()
        r = f()
        t.append(time.perf_counter() - a)
    return r, min(t) * 1e3


def measure(s, dim):
    g = GProp_GProps()
    (brepgprop.LinearProperties(s, g) if dim == 1 else brepgprop.SurfaceProperties(s, g, 1e-10) if dim == 2 else brepgprop.VolumeProperties(s, g, 1e-10))
    return abs(g.Mass())


def integral(a, b, s, t, n=400):
    """Length by Gauss points on many panels, without a CAD kernel."""
    x, w = np.polynomial.legendre.leggauss(12)
    e = np.linspace(s, t, n + 1)
    u, h = (e[:-1, None] + e[1:, None]) / 2 + (e[1:, None] - e[:-1, None]) / 2 * x, (t - s) / n / 2
    return float((np.hypot(a * np.sin(u), b * np.cos(u)) * w).sum() * h)


def arc(a, b, s, t):
    """OCCT wants the larger axis first."""
    big = a >= b
    ax = gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0) if big else gp_Dir(0, 1, 0))
    k = 0 if big else -math.pi / 2
    return BRepBuilderAPI_MakeEdge(gp_Elips(ax, max(a, b), min(a, b)), s + k, t + k).Edge()


r = json.load(open(f"{here}/out/ends.json"))
print("elliptical arcs                  length     structCAD - integral   OCCT - integral     ms structCAD   OCCT")
for q in r["arcs"]:
    e, ms = best(lambda: arc(q["a"], q["b"], q["s"], q["t"]), 20)
    x = integral(q["a"], q["b"], q["s"], q["t"])
    print(f"{q['a']:8g} {q['b']:8g} {x:16.9g} {q['length'] / x - 1:16.1e} {measure(e, 1) / x - 1:18.1e} {q['ms']:16.4f} {ms:8.4f}")
x = integral(2, 1, 0, math.pi / 2)
print(f"trimmed ellipse   {x:16.9g} {r['trim']['length'] / x - 1:16.1e} {'':18s} {r['trim']['ms']:16.4f}")
print("sections                      depth    area structCAD        area OCCT      exact        ms structCAD   OCCT")
for i, q in enumerate(r["sections"]):
    f = STEPControl_Reader()
    f.ReadFile(f"{here}/out/ends_{i}.step")
    f.TransferRoots()
    s = f.OneShape()
    for c in q["cuts"]:
        (p, n), d = c["plane"], c["d"]

        def cut():
            face = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(*p), gp_Dir(*n)), -300, 300, -300, 300).Face()
            return BRepAlgoAPI_Common(s, face).Shape()
        o, ms = best(cut, 3)
        x = {"cylinder, end": 25 * math.pi, "cylinder, side": 2 * math.sqrt(10 * d - d * d) * 110, "sphere": math.pi * (100 * d - d * d)}.get(q["name"])
        print(f"{q['name']:24s} {d:8.0e} {c['area']:17.9g} {measure(o, 2):17.9g} {'' if x is None else format(x, '.9g'):>14s} {c['ms']:12.3f} {ms:8.3f}")
