"""The sweeps, lofts and features of sweeps_sc.py made by OCCT: volume, seconds, validity.

    python sweeps_occ.py out/sweeps_occ.json        # python with pythonocc
"""
import json
import math
import sys
import time
import warnings
warnings.simplefilter("ignore")
from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeVertex, BRepBuilderAPI_MakeWire, BRepBuilderAPI_RoundCorner, BRepBuilderAPI_RightCorner
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepFeat import BRepFeat_MakeCylindricalHole, BRepFeat_MakeLinearForm, BRepFeat_MakePrism
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.BRepOffsetAPI import BRepOffsetAPI_MakePipeShell, BRepOffsetAPI_ThruSections
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism, BRepPrimAPI_MakeSphere, BRepPrimAPI_MakeWedge
from OCC.Core.GProp import GProp_GProps
from OCC.Core.Geom import Geom_BezierCurve, Geom_Plane
from OCC.Core.Law import Law_Linear
from OCC.Core.TColgp import TColgp_Array1OfPnt
from OCC.Core.TopAbs import TopAbs_FACE
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopoDS import topods
from OCC.Core.gp import gp_Ax1, gp_Ax2, gp_Circ, gp_Dir, gp_Pln, gp_Pnt, gp_Vec

P = lambda p: gp_Pnt(*map(float, p))
D = lambda p: gp_Dir(*map(float, p))
X, Z = (1, 0, 0), (0, 0, 1)


def poly(p, closed=False):
    w = BRepBuilderAPI_MakePolygon()
    for q in p:
        w.Add(P(q))
    if closed:
        w.Close()
    return w.Wire()


def wire(*e):
    w = BRepBuilderAPI_MakeWire()
    for q in e:
        w.Add(q)
    return w.Wire()


def bez(p):
    a = TColgp_Array1OfPnt(1, len(p))
    for i, q in enumerate(p):
        a.SetValue(i + 1, P(q))
    return BRepBuilderAPI_MakeEdge(Geom_BezierCurve(a)).Edge()


seg = lambda a, b: BRepBuilderAPI_MakeEdge(P(a), P(b)).Edge()
circle = lambda o, r, n=Z, x=None: wire(BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(P(o), D(n), D(x)) if x else gp_Ax2(P(o), D(n)), r)).Edge())
square = lambda r: poly([(0, -r, -r), (0, r, -r), (0, r, r), (0, -r, r)], True)
face = lambda w: BRepBuilderAPI_MakeFace(w).Face()
B = [(0, 0, 0), (2, 0, 0), (3, 2, 1), (3, 4, 3)]


def pipe(path, *sections, mode=None, corner=None, law=None, guide=None, contact=False, tol=1e-10):
    b = BRepOffsetAPI_MakePipeShell(path)
    if guide is not None:
        b.SetMode(guide, False)
    elif mode is not None:
        b.SetMode(mode)
    else:
        b.SetMode(False)
    if corner:
        b.SetTransitionMode(corner)
    b.SetTolerance(tol, tol, 1e-4)
    if law:
        b.SetLaw(sections[0], law)
    else:
        for s in sections:
            b.Add(s)
    b.Build()
    b.MakeSolid()
    return b.Shape()


def loft(*sections, ruled=False):
    b = BRepOffsetAPI_ThruSections(True, ruled, 1e-7)
    for s in sections:
        b.AddVertex(BRepBuilderAPI_MakeVertex(P(s)).Vertex()) if isinstance(s, tuple) else b.AddWire(s)
    b.CheckCompatibility(True)
    b.Build()
    return b.Shape()


def linear(a, b):
    q = Law_Linear()
    q.Set(0, a, 1, b)
    return q


def pick(s, ok):
    x = TopExp_Explorer(s, TopAbs_FACE)
    while x.More():
        f = topods.Face(x.Current())
        g = GProp_GProps()
        brepgprop.SurfaceProperties(f, g)
        c = g.CentreOfMass()
        if ok((c.X(), c.Y(), c.Z())):
            return f
        x.Next()


def rib():
    s = BRepAlgoAPI_Fuse(BRepPrimAPI_MakeBox(3., 1., .2).Shape(), BRepPrimAPI_MakeBox(.2, 1., 2.).Shape()).Shape()
    # the normal of the plane and the direction of the wire choose the side that is filled
    f = BRepFeat_MakeLinearForm(s, wire(seg((.2, .5, 1.2), (1.7, .5, .2))), Geom_Plane(gp_Pln(gp_Pnt(0, .5, 0), gp_Dir(0, 1, 0))), gp_Vec(0, .1, 0), gp_Vec(0, -.1, 0), 1, True)
    f.Perform()
    return f.Shape()


def hole():
    h = BRepFeat_MakeCylindricalHole()
    h.Init(BRepPrimAPI_MakeBox(2., 2., 1.).Shape(), gp_Ax1(gp_Pnt(1, 1, 2), gp_Dir(0, 0, -1)))
    h.Perform(.35)
    h.Build()
    return h.Shape()


def prism_to():
    s, ball = BRepPrimAPI_MakeBox(P((-2, -2, -1)), 4., 4., 1.).Shape(), BRepPrimAPI_MakeSphere(gp_Pnt(0, 0, 3), 1.).Shape()
    base = pick(s, lambda c: abs(c[2]) < 1e-9)
    f = BRepFeat_MakePrism(s, face(circle((0, 0, 0), .7)), base, gp_Dir(0, 0, 1), 1, True)
    f.Perform(pick(ball, lambda c: True))
    return f.Shape()


C = {
    "square, minimal": lambda: pipe(wire(bez(B)), square(.1)),
    "disc, minimal": lambda: pipe(wire(bez(B)), circle((0, 0, 0), .1, X)),
    "square, Frenet": lambda: pipe(wire(bez(B)), square(.1), mode=True),
    "square, binormal z": lambda: pipe(wire(bez(B)), square(.1), mode=D(Z)),
    "square, fixed": lambda: pipe(wire(bez(B[:3] + [(4, 4, 3)])), square(.1), mode=gp_Ax2(P((0, 0, 0)), D(X), D((0, 1, 0)))),
    "square, guide": lambda: pipe(wire(bez(B)), square(.1), guide=wire(bez([(0, 1, 0), (2, 1, 0), (3, 3, 2), (3, 4, 4)]))),
    # OCCT scales with the parameter of the path, structCAD with its length
    "square, scale to 2": lambda: pipe(wire(bez(B)), square(.1), law=linear(1., 2.)),
    "line, scale to 2": lambda: pipe(wire(seg((0, 0, 0), (3, 0, 0))), square(.1), law=linear(1., 2.)),
    "three sections": lambda: pipe(wire(seg((0, 0, 0), (3, 0, 0))), circle((0, 0, 0), .1, X), circle((1.5, 0, 0), .2, X), circle((3, 0, 0), .15, X)),
    "mitre, polyline": lambda: pipe(poly([(0, 0, 0), (1, 0, 0), (1, 1, 0), (2, 1, 1)]), square(.1), corner=1),
    "round, polyline": lambda: pipe(poly([(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)]), circle((0, 0, 0), .1, X), corner=2),
    "mitre, line and curve": lambda: pipe(wire(seg((-1, 0, 0), (0, 0, 0)), bez([(0, 0, 0), (1, 1, 0), (2, 1, 0), (3, 0, 0)])), wire(BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(P((-1, 0, 0)), D(X)), .1)).Edge()), corner=1),
    "loft square-hexagon": lambda: loft(poly([(-.5, -.5, 0), (.5, -.5, 0), (.5, .5, 0), (-.5, .5, 0)], True), poly([(math.cos(math.pi * k / 3), math.sin(math.pi * k / 3), 2) for k in range(6)], True), ruled=True),
    "loft square-disc": lambda: loft(poly([(-.5, -.5, 0), (.5, -.5, 0), (.5, .5, 0), (-.5, .5, 0)], True), circle((0, 0, 2), .6), ruled=True),
    "loft disc-point": lambda: loft(circle((0, 0, 0), .7), (.5, 0., 3.)),
    "loft tilted discs": lambda: loft(circle((0, 0, 0), 1.), circle((3, 0, 3), 1., (1, 0, 1), (0, 1, 0)), ruled=True),
    "loft three discs": lambda: loft(circle((0, 0, 0), 1.), circle((.5, 0, 1), .6), circle((0, 0, 3), 1.)),
    "wedge": lambda: BRepPrimAPI_MakeWedge(1., 3., 2., .1, .5, .4, 1.5).Shape(),
    "wedge to an edge": lambda: BRepPrimAPI_MakeWedge(1., 2., 3., 0.).Shape(),
    "hole": hole,
    "prism to a sphere": prism_to,
    "rib": rib,
}


def volume(s):
    g = GProp_GProps()
    brepgprop.VolumeProperties(s, g, 1e-10)
    return abs(g.Mass())


if __name__ == "__main__":
    out = {}
    for k, f in C.items():
        try:
            f()
            t, n = time.perf_counter(), 0
            while n < 3 or time.perf_counter() - t < .2:
                s = f()
                n += 1
            t = (time.perf_counter() - t) / n
            out[k] = dict(volume=volume(s), seconds=t, valid=bool(BRepCheck_Analyzer(s).IsValid()))
        except Exception as e:
            out[k] = dict(error=f"{type(e).__name__}: {str(e).strip().splitlines()[0][:90] if str(e).strip() else ''}")
        print(k, out[k], flush=True)
    json.dump(out, open(sys.argv[1], "w"), indent=1)
