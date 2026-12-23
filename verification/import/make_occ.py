"""STEP files written by OCCT, with reference volumes and areas: Boolean results, shapes with seams and poles, closed splines,
copies converted to splines, assemblies. Read by structCAD in check.py."""
import json
import math
import os
import runpy
import sys
from OCC.Core.BRep import BRep_Builder
from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCC.Core.BRepBuilderAPI import (BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire, BRepBuilderAPI_NurbsConvert,
                                     BRepBuilderAPI_Transform)
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.BRepOffsetAPI import BRepOffsetAPI_MakePipe, BRepOffsetAPI_MakeThickSolid, BRepOffsetAPI_ThruSections
from OCC.Core.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism, BRepPrimAPI_MakeRevol,
                                  BRepPrimAPI_MakeSphere, BRepPrimAPI_MakeTorus)
from OCC.Core.GeomAPI import GeomAPI_Interpolate, GeomAPI_PointsToBSpline
from OCC.Core.GProp import GProp_GProps
from OCC.Core.Interface import Interface_Static
from OCC.Core.ShapeUpgrade import ShapeUpgrade_ShapeDivideArea
from OCC.Core.STEPControl import STEPControl_AsIs, STEPControl_Writer
from OCC.Core.TColgp import TColgp_Array1OfPnt, TColgp_HArray1OfPnt
from OCC.Core.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SOLID
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopLoc import TopLoc_Location
from OCC.Core.TopoDS import TopoDS_Compound, topods
from OCC.Core.TopTools import TopTools_ListOfShape
from OCC.Core.gp import gp_Ax1, gp_Ax2, gp_Circ, gp_Dir, gp_Elips, gp_Pln, gp_Pnt, gp_Trsf, gp_Vec
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "occt"))
sys.argv = [sys.argv[0], os.devnull] + sys.argv[1:]
K = runpy.run_path(os.path.join(here, "..", "occt", "run_occ.py"))["K"]
from cases import cases  # noqa: E402
P = lambda *c: gp_Pnt(*map(float, c))
D = lambda *c: gp_Dir(*map(float, c))
A2 = lambda o=(0, 0, 0), z=(0, 0, 1): gp_Ax2(P(*o), D(*z))
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
box = lambda o, d: BRepPrimAPI_MakeBox(P(*o), *map(float, d)).Shape()
cyl = lambda o, a, r, h: BRepPrimAPI_MakeCylinder(A2(o, a), r, h).Shape()
cone = lambda o, a, r, q, h: BRepPrimAPI_MakeCone(A2(o, a), r, q, h).Shape()
sph = lambda o, r: BRepPrimAPI_MakeSphere(P(*o), r).Shape()
tor = lambda R, r: BRepPrimAPI_MakeTorus(A2(), R, r).Shape()
cut = lambda a, b: BRepAlgoAPI_Cut(a, b).Shape()
fuse = lambda a, b: BRepAlgoAPI_Fuse(a, b).Shape()
common = lambda a, b: BRepAlgoAPI_Common(a, b).Shape()
edge = lambda c: BRepBuilderAPI_MakeEdge(c).Edge()
nurbs = lambda s: BRepBuilderAPI_NurbsConvert(s, True).Shape()


def wire(*e):
    w = BRepBuilderAPI_MakeWire()
    for q in e:
        w.Add(q)
    return w.Wire()


def spline(pts, closed=False):
    a = TColgp_HArray1OfPnt(1, len(pts))
    for i, p in enumerate(pts):
        a.SetValue(i + 1, P(*p))
    g = GeomAPI_Interpolate(a, closed, 1e-9)
    g.Perform()
    return edge(g.Curve())


face = lambda w: BRepBuilderAPI_MakeFace(w, True).Face()
line = lambda a, b: BRepBuilderAPI_MakeEdge(P(*a), P(*b)).Edge()
prism = lambda s, v: BRepPrimAPI_MakePrism(s, gp_Vec(*map(float, v))).Shape()
rev = lambda s, a=2 * math.pi, o=(0, 0, 0), z=Z: BRepPrimAPI_MakeRevol(s, gp_Ax1(P(*o), D(*z)), a).Shape()
circle = lambda o, z, r: edge(gp_Circ(A2(o, z), r))
LOOP = [(0, 0, 0), (2, -.5, 0), (3, 1, 0), (1, 2, 0), (0, 1, 0)]


def fillet(s, r):
    f, x = BRepFilletAPI_MakeFillet(s), TopExp_Explorer(s, TopAbs_EDGE)
    while x.More():
        f.Add(r, topods.Edge(x.Current()))
        x.Next()
    return f.Shape()


def loft(ws, ruled=False):
    t = BRepOffsetAPI_ThruSections(True, ruled)
    for w in ws:
        t.AddWire(w)
    t.Build()
    return t.Shape()


def hollow(s, t, at):
    """Thick solid open at the face whose centre is nearest to `at`."""
    x, best = TopExp_Explorer(s, TopAbs_FACE), None
    while x.More():
        g = GProp_GProps()
        brepgprop.SurfaceProperties(x.Current(), g)
        d = g.CentreOfMass().Distance(P(*at))
        if best is None or d < best[0]:
            best = d, x.Current()
        x.Next()
    l = TopTools_ListOfShape()
    l.Append(best[1])
    k = BRepOffsetAPI_MakeThickSolid()
    k.MakeThickSolidByJoin(s, l, t, 1e-6)
    return k.Shape()


def assembly():
    B, c = BRep_Builder(), TopoDS_Compound()
    B.MakeCompound(c)
    inner = TopoDS_Compound()
    B.MakeCompound(inner)
    b = cut(box((0, 0, 0), (2, 1, 1)), cyl((.5, .5, 0), Z, .2, 1))
    for i in range(3):
        T = gp_Trsf()
        T.SetRotation(gp_Ax1(P(0, 0, 0), D(1, 1, i)), .4 * i)
        U = gp_Trsf()
        U.SetTranslation(gp_Vec(4. * i, 0, 0))
        B.Add(inner, b.Moved(TopLoc_Location(U.Multiplied(T))))
    for i in range(2):
        T = gp_Trsf()
        T.SetRotation(gp_Ax1(P(0, 0, 5), D(0, 1, 0)), math.pi / 3 * i)
        B.Add(c, inner.Moved(TopLoc_Location(T)))
    B.Add(c, sph((0, 20, 0), 1))
    return c


meridian = lambda: wire(spline([(0, 0, 0), (1, 0, .5), (.6, 0, 2), (0, 0, 3)]), line((0, 0, 3), (0, 0, 0)))
bump = lambda: wire(spline([(1, 0, 0), (2, 0, 1), (1.2, 0, 2)]), line((1.2, 0, 2), (1, 0, 0)))
H = {
    "cylinder": lambda: cyl((0, 0, 0), Z, 1, 2), "cone-tip": lambda: cone((0, 0, 0), Z, 1, 0, 2), "cone-tip-down": lambda: cone((0, 0, 0), Z, 0, 1, 2),
    "frustum": lambda: cone((0, 0, 0), Z, 1, .4, 2), "sphere": lambda: sph((1, 2, 3), 1.5), "torus": lambda: tor(2, .5),
    "torus-hole": lambda: cut(tor(2, .5), cyl((1.5, 0, 1), (1, 0, 0), .1, 2)), "torus-drilled": lambda: cut(tor(2, .5), cyl((2, 0, -1), Z, .2, 2)),
    "torus-half": lambda: common(tor(2, .5), box((-3, 0, -1), (6, 3, 2))), "torus-top": lambda: common(tor(2, .5), box((-3, -3, .1), (6, 6, 2))),
    "torus-wedge": lambda: BRepPrimAPI_MakeTorus(A2(), 2., .5, 1.3).Shape(), "torus-inner": lambda: common(tor(2, .5), cyl((0, 0, -1), Z, 1.9, 2)),
    "sphere-drilled": lambda: cut(sph((0, 0, 0), 1), cyl((0, 0, -2), Z, .3, 4)), "sphere-drilled-x": lambda: cut(sph((0, 0, 0), 1), cyl((-2, 0, 0), X, .3, 4)),
    "sphere-3-holes": lambda: cut(cut(cut(sph((0, 0, 0), 1), cyl((-2, 0, 0), X, .3, 4)), cyl((0, 0, -2), Z, .2, 4)), cyl((0, -2, 0), Y, .25, 4)),
    "sphere-octant": lambda: common(sph((0, 0, 0), 1), box((0, 0, 0), (2, 2, 2))), "sphere-minus-octant": lambda: cut(sph((0, 0, 0), 1), box((0, 0, 0), (2, 2, 2))),
    "sphere-cap": lambda: common(sph((0, 0, 0), 1), box((-2, -2, .9), (4, 4, 2))), "sphere-no-cap": lambda: cut(sph((0, 0, 0), 1), box((-2, -2, .95), (4, 4, 2))),
    "sphere-hollow": lambda: cut(sph((0, 0, 0), 1), sph((0, 0, 0), .8)),
    "cone-hole": lambda: cut(cone((0, 0, 0), Z, 1, 0, 2), cyl((-2, .1, .5), X, .2, 4)), "cone-sector": lambda: common(cone((0, 0, 0), Z, 1, 0, 2), box((0, 0, 0), (2, 2, 3))),
    "cone-no-sector": lambda: cut(cone((0, 0, 0), Z, 1, 0, 2), box((0, 0, -1), (2, 2, 4))), "cone-slit": lambda: cut(cone((0, 0, 0), Z, 1, 0, 2), box((0, -.05, -1), (2, .1, 4))),
    "cylinder-hole-at-seam": lambda: cut(cyl((0, 0, 0), Z, 1, 2), cyl((0, 0, 1), X, .3, 2)), "cylinder-holes": lambda: cut(cut(cyl((0, 0, 0), Z, 1, 2), cyl((-2, 0, 1), X, .3, 4)), cyl((0, -2, .7), Y, .2, 4)),
    "cylinder-sliced": lambda: cut(cyl((0, 0, 0), Z, 1, 2), box((.5, -2, -1), (2, 4, 4))), "cylinder-slot": lambda: cut(cyl((0, 0, 0), Z, 1, 2), box((.5, -.2, .5), (2, .4, 1))),
    "pipe": lambda: cut(cyl((0, 0, 0), Z, 1, 2), cyl((0, 0, 0), Z, .9, 2)),
    "spline-prism": lambda: prism(face(wire(spline(LOOP, True))), (0, 0, 1)), "spline-prism-oblique": lambda: prism(face(wire(spline(LOOP, True))), (.3, .2, 1)),
    "ellipse-prism": lambda: prism(face(wire(edge(gp_Elips(A2(), 2., 1.)))), (0, 0, 1)), "oblique-cylinder": lambda: prism(face(wire(circle((0, 0, 0), Z, 1))), (.5, 0, 1)),
    "spline-prism-hole": lambda: cut(prism(face(wire(spline(LOOP, True))), (0, 0, 1)), cyl((-1, .5, .5), X, .2, 6)),
    "revolved-spline": lambda: rev(face(bump())), "revolved-spline-part": lambda: rev(face(bump()), 2.), "revolved-to-axis": lambda: rev(face(meridian())),
    "revolved-to-axis-part": lambda: rev(face(meridian()), 4.), "revolved-to-axis-hole": lambda: cut(rev(face(meridian())), cyl((-2, 0, 1), X, .2, 4)),
    "revolved-ellipse": lambda: rev(face(wire(edge(gp_Elips(A2((3, 0, 0), Y), 1., .5))))), "hyperboloid": lambda: rev(face(wire(line((1, 0, 0), (1, 0, 2)), line((1, 0, 2), (2, 0, 2)), line((2, 0, 2), (2, 0, 0)), line((2, 0, 0), (1, 0, 0))))),
    "fillet-box": lambda: fillet(box((0, 0, 0), (3, 2, 1)), .2), "fillet-cylinder": lambda: fillet(cyl((0, 0, 0), Z, 1, 2), .3),
    "fillet-T": lambda: fillet(cut(box((0, 0, 0), (3, 2, 1)), cyl((1, 1, 0), Z, .4, 1)), .1),
    "loft-circles": lambda: loft([wire(circle((0, 0, 0), Z, 1)), wire(circle((.5, 0, 1), Z, .6)), wire(circle((0, 0, 3), Z, 1))]),
    "loft-ruled": lambda: loft([wire(circle((0, 0, 0), Z, 1)), wire(circle((.5, 0, 1), Z, .6)), wire(circle((0, 0, 3), Z, 1))], True),
    "loft-hole": lambda: cut(loft([wire(circle((0, 0, 0), Z, 1)), wire(circle((.5, 0, 1), Z, .6)), wire(circle((0, 0, 3), Z, 1))]), cyl((-3, 0, 1.5), X, .3, 6)),
    "sweep": lambda: BRepOffsetAPI_MakePipe(wire(spline([(0, 0, 0), (1, 1, 0), (3, 0, 1), (4, 1, 1)])), face(wire(circle((0, 0, 0), (1, 1.5, 0), .2)))).Shape(),
    "hollow-cylinder": lambda: hollow(cyl((0, 0, 0), Z, 1, 2), -.1, (0, 0, 2)), "hollow-loft": lambda: hollow(loft([wire(circle((0, 0, 0), Z, 1)), wire(circle((0, 0, 1), Z, .7)), wire(circle((0, 0, 3), Z, 1))]), -.05, (0, 0, 3)),
    "assembly": assembly,
}
for k in ("cylinder", "cone-tip", "frustum", "sphere", "torus", "torus-drilled", "sphere-drilled-x", "sphere-octant", "cylinder-holes", "cone-hole", "fillet-box", "revolved-to-axis"):
    H["nurbs-" + k] = (lambda f: lambda: nurbs(f()))(H[k])
for k, f in cases(K()):
    H["bool-" + k] = f


def count(s, k):
    x, n = TopExp_Explorer(s, k), 0
    while x.More():
        n += 1
        x.Next()
    return n


if __name__ == "__main__":
    ref = {}
    for i, (k, f) in enumerate(H.items()):
        try:
            s = f()
        except Exception as e:
            print(k, "OCCT failed", str(e)[:80])
            continue
        v, a, v1, a1 = (GProp_GProps() for _ in range(4))
        brepgprop.VolumeProperties(s, v, 1e-10)
        brepgprop.SurfaceProperties(s, a, 1e-10)
        d = ShapeUpgrade_ShapeDivideArea(s)                 # OCCT's quadrature can miss its tolerance on curved faces: once more over pieces
        d.SetMaxArea(a.Mass() / 100)
        d.Perform()
        brepgprop.VolumeProperties(d.Result(), v1, 1e-10)
        brepgprop.SurfaceProperties(d.Result(), a1, 1e-10)
        alt = None                                          # two integrals that differ: independent.py decides which one is right, if any
        if abs(v1.Mass() / v.Mass() - 1) > 1e-7 or abs(a1.Mass() / a.Mass() - 1) > 1e-7:
            print(f"{k}: OCCT gives volume {v.Mass():.8g}, area {a.Mass():.8g}; over pieces {v1.Mass():.8g}, {a1.Mass():.8g}")
            alt = [v1.Mass(), a1.Mass()]
        u = ("MM", "INCH", "M")[i % 3]                      # structCAD converts all of them to mm
        Interface_Static.SetCVal("write.step.unit", u)
        Interface_Static.SetIVal("write.precision.mode", 0)
        w = STEPControl_Writer()
        w.Transfer(s, STEPControl_AsIs)
        n = k.replace("&", "and").replace("=", "eq")
        w.Write(f"{here}/out/{n}.step")
        ref[n] = dict(v=v.Mass(), a=a.Mass(), n=count(s, TopAbs_SOLID), f=count(s, TopAbs_FACE), unit=u, alt=alt, valid=bool(BRepCheck_Analyzer(s).IsValid()))
    json.dump(ref, open(f"{here}/out/ref.json", "w"), indent=1)
    print(len(ref), "files")
