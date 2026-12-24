"""The same fillets made by OCCT, and structCAD's STEP files read back by OCCT."""
import glob
import json
import os
import math
from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCC.Core.BRepAdaptor import BRepAdaptor_Curve
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.BRepOffsetAPI import BRepOffsetAPI_ThruSections
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism, BRepPrimAPI_MakeSphere
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeVertex
from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape
from OCC.Core.GProp import GProp_GProps
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.TopAbs import TopAbs_EDGE
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopoDS import topods
from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Vec
here = os.path.dirname(os.path.abspath(__file__))
A = lambda o, d=(0, 0, 1): gp_Ax2(gp_Pnt(*map(float, o)), gp_Dir(*map(float, d)))
box = lambda o, d: BRepPrimAPI_MakeBox(gp_Pnt(*map(float, o)), *map(float, d)).Shape()
cyl = lambda o, a, r, h: BRepPrimAPI_MakeCylinder(A(o, a), float(r), float(h)).Shape()
fuse = lambda a, b: BRepAlgoAPI_Fuse(a, b).Shape()
cut = lambda a, b: BRepAlgoAPI_Cut(a, b).Shape()


def prism(p, d):
    w = BRepBuilderAPI_MakePolygon()
    for q in p:
        w.Add(gp_Pnt(*map(float, q)))
    w.Close()
    return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(w.Wire()).Face(), gp_Vec(*map(float, d))).Shape()


def half():
    return cut(cyl((0, 0, 0), (0, 0, 1), 2, 1), box((-3, -5, -1), (6, 5, 3)))


rim = lambda p: abs(p[2] - 1) < 1e-9


def volume(s):
    p = GProp_GProps()
    brepgprop.VolumeProperties(s, p, 1e-9)
    return p.Mass()


def fillet(s, r, sel, r2=None):
    f = BRepFilletAPI_MakeFillet(s)
    x = TopExp_Explorer(s, TopAbs_EDGE)
    seen = []
    while x.More():
        e = topods.Edge(x.Current())
        x.Next()
        c = BRepAdaptor_Curve(e)
        p = c.Value(.37 * c.FirstParameter() + .63 * c.LastParameter())
        if any(e.IsSame(q) for q in seen) or not sel((p.X(), p.Y(), p.Z())):
            continue
        seen.append(e)
        if r2 is None:
            f.Add(r, e)
        else:
            a = c.Value(c.FirstParameter()).X() < c.Value(c.LastParameter()).X()
            f.Add(*((r, r2) if a else (r2, r)), e)
    f.Build()
    return f.Shape()


def pyramid():
    h, s = 1.5, 1.5 * math.tan(.6)
    P = [(s, s, 0), (-s, s, 0), (-s, -s, 0), (s, -s, 0)]
    w = BRepOffsetAPI_ThruSections(True, True)
    q = BRepBuilderAPI_MakePolygon()
    for p in P:
        q.Add(gp_Pnt(*p))
    q.Close()
    w.AddWire(q.Wire())
    w.AddVertex(BRepBuilderAPI_MakeVertex(gp_Pnt(0, 0, h)).Vertex())
    w.Build()
    return w.Shape()


main, plate, X, R = cyl((0, 0, -3), (0, 0, 1), 1, 6), box((-2, -2, 0), (4, 4, 1)), (1, 0, 0), .6
on = lambda p, r=1: abs(math.hypot(p[0], p[1]) - r) < 1e-4                      # on the main cylinder
def branch(o, a, r=R):
    n = math.sqrt(sum(x * x for x in a))
    return lambda p: abs(math.sqrt(max(0, sum((x - y)**2 for x, y in zip(p, o)) - (sum((x - y) * z / n for x, y, z in zip(p, o, a)))**2)) - r) < 1e-4
both = lambda o, a: lambda p: on(p) and branch(o, a)(p) and abs(p[2]) < 2.9
root = lambda p: abs(p[2] - 1) < 1e-6 and max(abs(p[0]), abs(p[1])) < 1.5
edge = lambda p: abs(p[1]) < 1e-9 and abs(p[2] - 1) < 1e-9
C = {
    "box-edge": lambda r: fillet(box((0, 0, 0), (4, 3, 1)), r, edge),
    "boss-root": lambda r: fillet(fuse(plate, cyl((0, 0, 1), (0, 0, 1), 1, 2)), r, root),
    "T-pipe": lambda r: fillet(fuse(main, cyl((0, 0, 0), X, R, 3)), r, both((0, 0, 0), X)),
    "T-pipe-large": lambda r: fillet(fuse(main, cyl((0, 0, 0), X, R, 3)), r, both((0, 0, 0), X)),
    "drilled-shaft": lambda r: fillet(cut(main, cyl((-2, 0, 0), X, R, 4)), r, both((0, 0, 0), X)),
    "oblique-branch": lambda r: fillet(fuse(main, cyl((0, 0, 0), (1, 0, .6), R, 3)), r, both((0, 0, 0), (1, 0, .6))),
    "offset-branch": lambda r: fillet(fuse(main, cyl((0, .2, 0), X, R, 3)), r, both((0, .2, 0), X)),
    "groove": lambda r: fillet(cut(plate, cyl((-4, 0, 1.5), X, 1, 8)), r, lambda p: abs(p[2] - 1) < 1e-6 and abs(abs(p[1]) - .75**.5) < 1e-6 and abs(p[0]) < 1.9),
    "sphere-on-plate": lambda r: fillet(fuse(plate, BRepPrimAPI_MakeSphere(gp_Pnt(0, 0, 1.3), 1.).Shape()), r, root),
    "cone-on-plate": lambda r: fillet(fuse(plate, BRepPrimAPI_MakeCone(A((0, 0, 1)), 1., R, 2.).Shape()), r, root),
    "pipe-on-sphere": lambda r: fillet(fuse(BRepPrimAPI_MakeSphere(gp_Pnt(0, 0, 0), 1.5).Shape(), cyl((.3, 0, 0), (0, 0, 1), R, 3)), r, lambda p: 1 < p[2] < 2 and abs(math.hypot(p[0] - .3, p[1]) - R) < 1e-4 and abs(math.sqrt(sum(x * x for x in p)) - 1.5) < 1e-4),
    "var-box-edge": lambda r: fillet(box((0, 0, 0), (4, 3, 1)), r, edge, r + .2),
    "corner-half-disk": lambda r: fillet(half(), r, lambda p: True),
    "corner-cone": lambda r: fillet(cut(BRepPrimAPI_MakeCone(A((0, 0, 0)), 2., 1., 2.).Shape(), box((.5, -3, -.5), (3, 6, 3))), r, lambda p: math.hypot(p[0], p[1]) > 2 - p[2] / 2 - 1e-4 and min(abs(p[2]), abs(p[2] - 2)) < 1e-6 or abs(p[0] - .5) < 1e-6),
    "corner-wedge": lambda r: fillet(prism([(0, 0, 0), (3, 0, 0), (1, 2, 0)], (.3, .2, 1.5)), r, lambda p: True),
    "rim-half-disk": lambda r: fillet(half(), r, rim),
    "rim-L": lambda r: fillet(prism([(0, 0, 0), (4, 0, 0), (4, .6, 0), (1.5, .6, 0), (1.5, 3, 0), (0, 3, 0)], (0, 0, 1)), r, rim),
}
C.update({
    "corner-L": lambda r: fillet(prism([(0, 0, 0), (4, 0, 0), (4, 1.5, 0), (1.5, 1.5, 0), (1.5, 4, 0), (0, 4, 0)], (0, 0, 1)), r, lambda p: True),
    "corner-pocket": lambda r: fillet(cut(box((0, 0, 0), (4, 3, 2)), box((1, 1, 1), (2, 1, 1.5))), r, lambda p: 1 - 1e-9 < p[0] < 3 + 1e-9 and 1 - 1e-9 < p[1] < 2 + 1e-9 and 0 < p[2] < 1.9),
    "corner-pyramid": lambda r: fillet(pyramid(), r, lambda p: True),
    # radius as a function of the ball centre: OCCT defines its laws along the edge instead
    "var-points": None, "var-rim": None, "var-corners": None,
})
from_step = ["nurbs-rim", "nurbs-edge", "nurbs-vase-rim", "nurbs-vase-pipe", "draft-corner", "draft-rim"]


def read(p):
    rd = STEPControl_Reader()
    rd.ReadFile(p)
    rd.TransferRoots()
    return rd.OneShape()


def on_step(k, q):
    """OCCT's fillet on the edges of the solid in the STEP file that pass through the given points."""
    def near(e):
        for x in q["edges"]:
            d = BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*x)).Vertex(), e)
            if d.Value() < 1e-6:
                return True
        return False
    s = read(f"{here}/out/fillet-{k}-base.step")
    f, x, seen = BRepFilletAPI_MakeFillet(s), TopExp_Explorer(s, TopAbs_EDGE), []
    while x.More():
        e = topods.Edge(x.Current())
        x.Next()
        if not any(e.IsSame(z) for z in seen) and near(e):
            seen.append(e)
            f.Add(q["r"], e)
    f.Build()
    return f.Shape()


C.update({k: None for k in from_step})
if __name__ == "__main__":
    bad, occ = 0, {}
    for k, f in C.items():
        p = f"{here}/out/fillet-{k}.json"
        if not os.path.exists(p):
            print(f"{k:16s} no structCAD result")
            bad += 1
            continue
        q = json.load(open(p))
        s = read(p.replace(".json", ".step"))
        ok, back = BRepCheck_Analyzer(s).IsValid(), volume(s) / q["V"] - 1
        if f is None and k not in from_step:
            print(f"{k:16s} STEP read back: valid {ok}, volume {back:+.1e}")
            bad += not ok or abs(back) > 1e-6
            continue
        try:
            t = f(q["r"]) if f else on_step(k, q)
            occ[k] = volume(t)
            v = f"{volume(t):.10g} (valid {BRepCheck_Analyzer(t).IsValid()}), difference {q['V'] / volume(t) - 1:+.1e}"
        except Exception as e:
            v = "OCCT cannot make this fillet: " + str(e).split("\n")[0][:60]
        bad += not ok or abs(back) > 1e-6
        print(f"{k:16s} STEP read back: valid {ok}, volume {back:+.1e}   OCCT fillet: {v}")
    json.dump(occ, open(f"{here}/out/fillet-occ.json", "w"))
    print("failures:", bad)
