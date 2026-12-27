"""Speed and accuracy next to OpenCASCADE (OCCT), one thread. Every result is compared with an independent value (exact.py).

    python exact.py                       # independent values, python with numpy and scipy
    python bench.py run occ [words]       # python with pythonocc; first, because it writes the files that both kernels read
    python bench.py run sc [words]        # python for structCAD
    python bench.py join FILE.json        # one file with the hardware, compilers, versions, date and commit
    python bench.py compare [FILE.json]   # table in the terminal

Options of run: --limit S (a size is left out if it is expected to take longer, default 60), --spend S (repetitions of a case stop after this time,
default 2). words: only cases whose topic or name contains one of them; other results are kept.
Every case has a preparation, which is not counted, and a step that is timed; each repetition starts from nothing, in a new structCAD model.
"run" starts one process for the cases of a topic, so a crash or an endless loop costs one case only."""
import datetime
import gc
import glob
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "blends"))
import typical                                              # noqa: E402
out = os.path.join(here, "out")
tmp = tempfile.mkdtemp() if "work" in sys.argv[1:2] else None              # files are timed on the local disk, not on the network
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
O = (0, 0, 0)
SIZES = (10, 100, 400, 1000)
GRID = {10: (5, 2), 100: (10, 10), 400: (20, 20), 1000: (40, 25), 3000: (60, 50)}
LARGE = (1000, 3000)
WRONG = 1e-4                                                # relative error of a volume, area or value above which a result does not count


class Case:
    """prep(k) -> state (not timed), run(k, state) -> shape or numbers (timed). kind "solid": volume and area are checked, and integrating the volume is
    timed by itself. inner: how often run() repeats the operation. alt: name of a second way in OCCT, timed as well."""

    def __init__(self, topic, name, run, prep=lambda k: None, n=None, kind="solid", inner=1, tol=WRONG, only=None, alt=None, after=None):
        self.topic, self.name, self.run, self.prep, self.n, self.kind, self.inner, self.tol, self.only, self.alt, self.after = topic, name, run, prep, n, kind, inner, tol, only, alt, after
        self.key = name if n is None else f"{name} | {n:g}"


def cases():
    from exact import PATH, PATH_KNOTS, TYPICAL, in_plate, outside_torus, r_of, star
    C = []

    def add(*a, **k):
        C.append(Case(*a, **k))

    def plate_body(k, n):
        return k.box(O, (*GRID[n], .3))

    def holes(k, n, r=.3):
        a, b = GRID[n]
        return [k.cyl((i + .5, j + .5, -.1), Z, r, 1) for i in range(a) for j in range(b)]

    plate = lambda k, n: k.cut_all(plate_body(k, n), holes(k, n))
    # primitives
    T = "Primitives"
    for name, f in (("box", lambda k: k.box(O, (1, 2, 3))), ("cylinder", lambda k: k.cyl(O, Z, 1, 2)), ("cone", lambda k: k.cone(O, Z, 1, .5, 2)),
                    ("sphere", lambda k: k.sphere(O, 1)), ("torus", lambda k: k.torus(O, Z, 2, .5))):
        add(T, name, lambda k, s, f=f: [f(k) for _ in range(20)][-1], inner=20)
    # Booleans of two bodies
    skew = lambda k: (k.cyl((0, 0, -3), Z, 1, 6), k.cyl((-3, .35, .1), X, .8, 6))
    torus = lambda k: (k.torus(O, Z, 3, 1), k.cyl((-5, .2, .1), (1, .1, .05), .5, 10))
    cut, fuse, common = (lambda k, s: k.cut(*s)), (lambda k, s: k.fuse(*s)), (lambda k, s: k.common(*s))
    pairs = {
        "Booleans of two bodies: simple": {
            "block - cylinder": (cut, lambda k: (k.box(O, (4, 3, 1)), k.cyl((2, 1.5, -1), Z, .5, 3))),
            "box + box, one corner inside": (fuse, lambda k: (k.box(O, (2, 2, 2)), k.box((1, 1, 1), (2, 2, 2)))),
            "box & sphere": (common, lambda k: (k.box(O, (2, 2, 2)), k.sphere((1, 1, 1), 1.2)))},
        "Booleans of two bodies: skew": {
            "cylinder + skew cylinder": (fuse, skew), "torus - skew cylinder": (cut, torus),
            "cone - skew cylinder": (cut, lambda k: (k.cone(O, Z, 2, 1, 3), k.cyl((-3, .2, 1.2), (1, .1, .05), .5, 7))),
            "sphere - cylinder off the centre": (cut, lambda k: (k.sphere(O, 2), k.cyl((.4, .3, -3), Z, .7, 6)))},
        "Booleans of two bodies: tangent": {
            "equal cylinders, crossing": (fuse, lambda k: (k.cyl((0, 0, -3), Z, 1, 6), k.cyl((-3, 0, 0), X, 1, 6))),
            "block + boss tangent to its sides": (fuse, lambda k: (k.box(O, (2, 2, 2)), k.cyl((1, 1, 2), Z, 1, 1))),
            "cylinder + sphere as its cap": (fuse, lambda k: (k.cyl(O, Z, 1, 3), k.sphere((0, 0, 3), 1)))},
        "Booleans of two bodies: coplanar faces": {
            "box + box, faces touching": (fuse, lambda k: (k.box(O, (2, 2, 2)), k.box((2, .5, .5), (1, 1, 1)))),
            "box + box, three common planes": (fuse, lambda k: (k.box(O, (2, 2, 2)), k.box((1, 0, 0), (3, 1, 1)))),
            "identical boxes": (fuse, lambda k: (k.box(O, (2, 2, 2)), k.box(O, (2, 2, 2)))),
            "cylinder + cylinder, stacked": (fuse, lambda k: (k.cyl(O, Z, 1, 2), k.cyl((0, 0, 2), Z, 1, 2)))}}
    for t, q in pairs.items():
        for name, (f, p) in q.items():
            add(t, name, f, p)
    # many bodies
    T = "Booleans of many bodies"

    def one_by_one(k, s):
        b = s[0]
        for q in s[1]:
            b = k.cut(b, q)
        return b
    for n in SIZES:
        add(T, "plate, holes one by one", one_by_one, lambda k, n=n: (plate_body(k, n), holes(k, n)), n)
    for n in (*SIZES, 3000):
        add(T, "plate, holes together", lambda k, s: k.cut_all(*s), lambda k, n=n: (plate_body(k, n), holes(k, n)), n)
    ribs = lambda k, n, t=.04: [k.box(O, (n, 4, .05))] + [k.box((i + .5, 0, .05), (t, 4, .3)) for i in range(n)]
    for n in (*SIZES, 3000):
        add(T, "panel, stiffeners together", lambda k, s: k.fuse_all(s), lambda k, n=n: ribs(k, n), n)
    for n in SIZES:
        add(T, "pipe with branches, together", lambda k, s: k.fuse_all(s), lambda k, n=n: [k.cyl(O, X, 1, n / 2 + 1)] + [
            k.cyl((i // 2 + 1, 0, (.5, -.5)[i % 2]), (0, 0, (1, -1)[i % 2]), .4, 1.5) for i in range(n)], n)
    for n in SIZES:
        add(T, "row of cubes, general fuse", lambda k, s: k.fragment(s), lambda k, n=n: [k.box((i, 0, 0), (1, 1, 1)) for i in range(n)], n)
    add(T, "wing - 3 holes", lambda k, s: k.cut_all(*s), lambda k: (k.wing(5), [k.cyl((.35, y, -1), Z, .05, 2) for y in (.7, 1.6, 2.8)]))
    # local operations
    T = "Fillets and chamfers"
    add(T, "block, 12 edges rounded", lambda k, s: k.fillet(*s, .2), lambda k: (lambda b: (b, k.edges(b)))(k.box(O, (3, 2, 1))))
    tee = lambda k: k.fuse(k.cyl((0, 0, -3), Z, 1, 6), k.cyl(O, X, .6, 3))
    add(T, "crossing cylinders, joint rounded", lambda k, s: k.fillet(*s, .15), lambda k: (lambda b: (b, k.edges(b, "intersection")))(tee(k)))
    for n in SIZES:
        add(T, "hole rims rounded", lambda k, s: k.fillet(*s, .05), lambda k, n=n: (lambda b: (b, k.edges(b, "curve", .3)))(plate(k, n)), n)
    add(T, "block, 4 edges chamfered", lambda k, s: k.chamfer(*s, .2), lambda k: (lambda b: (b, k.edges(b, "line", 1.)))(k.box(O, (3, 2, 1))))
    for n in SIZES:
        add(T, "hole rims chamfered", lambda k, s: k.chamfer(*s, .05), lambda k, n=n: (lambda b: (b, k.edges(b, "curve", .3)))(plate(k, n)), n)
    T = "Drafts, offsets and shells"
    add(T, "box, 4 walls drafted", lambda k, s: k.draft(*s, .1, 1.), lambda k: (lambda b: (b, k.walls(b)))(k.box(O, (2, 3, 4))))
    add(T, "cylinder, wall drafted", lambda k, s: k.draft(*s, .1, .5), lambda k: (lambda b: (b, k.walls(b)))(k.cyl(O, Z, 1, 2)))
    add(T, "block with a hole, offset", lambda k, s: k.offset(s, .1), lambda k: k.cut(k.box(O, (4, 3, 1)), k.cyl((2, 1.5, -1), Z, .5, 3)))
    add(T, "wing, offset inwards", lambda k, s: k.offset(s, -.001), lambda k: k.wing(3))
    add(T, "box, open at the top", lambda k, s: k.shell(*s, .1), lambda k: (lambda b: (b, k.face_at(b, 2, 1.)))(k.box(O, (4, 3, 1))))
    add(T, "cylinder, open at the top", lambda k, s: k.shell(*s, .1), lambda k: (lambda b: (b, k.face_at(b, 2, 2.)))(k.cyl(O, Z, 1, 2)))
    add(T, "wing, hollow, open at the tip", lambda k, s: k.shell(*s, .001), lambda k: (lambda b: (b, k.face_at(b, 1, 4.)))(k.wing(3)))
    # spline sheets much thinner than their triangles are exact; the kernel proves that both sides do not meet
    for what in ("wing skin", "twisted blade", "fuselage"):
        add(T, f"{what}, thickened", lambda k, s: k.thicken(s, .003), lambda k, what=what: k.sheet_of(what), only="sc")
    T = "Typical blends, shells and offsets"                # the part and the edges chosen by points are not timed

    def request(k, name):
        q = typical.CASES[name]
        t = k.typical(q["p"])
        r = q["make"](t, **{p: t.m[p] if hasattr(t, "m") else x for p, x in q["p"].items()})
        own.append(t.blend)
        return r
    for name in TYPICAL:
        add(T, name.replace("_", " "), lambda k, s, name=name: request(k, name))
    # sweeps
    T = "Lofts, sweeps and curves"
    for n in (5, 20, 80, 320):
        add(T, "wing, loft of n sections", lambda k, s: k.loft(s), lambda k, n=n: k.wing_wires(n), n)
    add(T, "frustum, ruled loft", lambda k, s: k.loft(s, True), lambda k: [k.circle(Z, O, 1), k.circle(Z, (0, 0, 2), .6)])
    add(T, "pipe with a bend", lambda k, s: k.pipe(*s), lambda k: (k.circle(X, O, .2), k.bend_path()))
    add(T, "tube along a spline", lambda k, s: k.pipe(*s), lambda k: (k.circle((1, 1, 0), O, .2), k.curve(PATH, PATH_KNOTS)))
    add(T, "spring, 5 turns", lambda k, s: k.spring(1., .5, 5, .1))
    for n in SIZES:
        add(T, "star with n corners, extruded", lambda k, s: k.extrude(s, 2.), lambda k, n=n: k.polygon([(x, y, 0) for x, y in star(n)]), n)
    for n in SIZES:
        add(T, "star with n corners, revolved", lambda k, s: k.revolve(s), lambda k, n=n: k.polygon([(3 + x, 0, y) for x, y in star(n)]), n)
    for n in SIZES:
        q = [(math.cos(t), math.sin(t), t / 9) for t in (12 * i / (n - 1) for i in range(n))]
        add(T, "spline through n points", lambda k, s, q=q: k.interpolate(q), n=n, kind="value", after=lambda k, c, q=q: [k.off_curve(c, q[::max(1, len(q) // 20)])], tol=1e-7)
    # measures
    T = "Mass properties"
    shapes = {"torus with a skew hole": lambda k: k.cut(*torus(k)), "joint rounded": lambda k: (lambda b: k.fillet(b, k.edges(b, "intersection"), .15))(tee(k)),
              "block rounded": lambda k: (lambda b: k.fillet(b, k.edges(b), .2))(k.box(O, (3, 2, 1))), "wing": lambda k: k.wing(5),
              "wing with 3 holes": lambda k: k.cut_all(k.wing(5), [k.cyl((.35, y, -1), Z, .05, 2) for y in (.7, 1.6, 2.8)])}
    for name, f in shapes.items():
        add(T, "mass properties, " + name, lambda k, s: k.measures(s), f, kind="measures", alt="default rule")
    for n in (*SIZES, 3000):
        add(T, "mass properties, plate", lambda k, s: k.measures(s), lambda k, n=n: plate(k, n), n, kind="measures", alt="default rule")
    T = "Distances and points"
    add(T, "skew cylinders, distance", lambda k, s: [k.distance(*s)], lambda k: (k.cyl((0, 0, -3), Z, .5, 6), k.cyl((3, -4, -1.2), (0, 1, .3), .7, 8)), kind="value")
    add(T, "torus and sphere, distance", lambda k, s: [k.distance(*s)], lambda k: (k.torus(O, Z, 3, 1), k.sphere((4, 1, 3), .5)), kind="value")
    add(T, "wing and sphere, distance", lambda k, s: [k.distance(*s)], lambda k: (k.wing(5), k.sphere((.5, 2, 1), .3)), kind="value")
    add(T, "plate with 100 holes and sphere, distance", lambda k, s: [k.distance(*s)], lambda k: (plate(k, 100), k.sphere((5., 5., 1.8), .5)), kind="value")
    for n in SIZES:
        p = outside_torus(n)[0].tolist()
        add(T, "points to a torus, distances", lambda k, s, p=p: k.distances(s, p), lambda k: k.torus(O, Z, 3, 1), n, kind="value")
    for n in SIZES:
        p = in_plate(n)[0].tolist()
        add(T, "points in a plate with 100 holes", lambda k, s, p=p: k.classify(s, p), lambda k: plate(k, 100), n, kind="value")
    T = "Sections by a plane"
    for n in SIZES:
        add(T, "plate cut by a plane", lambda k, s: k.common(*s), lambda k, n=n: (k.sheet((-1, -1, .15), *(q + 2 for q in GRID[n]), Z), plate(k, n)), n, kind="area", alt="outline only")
    add(T, "torus cut by a plane", lambda k, s: k.common(*s), lambda k: (k.sheet((-5, -5, .3), 10, 10, Z), k.torus(O, Z, 3, 1)), kind="area", alt="outline only")
    add(T, "wing cut by a plane", lambda k, s: k.common(*s), lambda k: (k.sheet((-1, 2, -1), 2, 3, Y), k.wing(5)), kind="area", alt="outline only")
    # files: both kernels read the files written by OCCT; written files are read back by the kernel that wrote them
    T = "Files"
    for fmt, ext in (("STEP", "step"), ("IGES", "igs")):
        for n in (*SIZES, *((3000,) if fmt == "STEP" else ()), None):
            tail, f = ("", lambda k, n=n: plate(k, n)) if n else (", wing with 3 holes", shapes["wing with 3 holes"])
            stem = f"{'plate' if n else 'wing'}{n or ''}.{ext}"
            add(T, f"{fmt}, write{tail}", lambda k, s, stem=stem: k.write(s, stem), f, n, kind="file")
        for n in (*SIZES, *((3000,) if fmt == "STEP" else ()), None):
            tail, stem = ("" if n else ", wing with 3 holes"), f"{'plate' if n else 'wing'}{n or ''}.{ext}"
            add(T, f"{fmt}, read{tail}", lambda k, s: k.read(s), lambda k, stem=stem: shutil.copy(os.path.join(out, "occ_" + stem), tmp), n)
    # the same shape with another dimension: structCAD repeats its recipe, OCCT makes the tools and the Boolean again
    T = "Large models"
    for n in LARGE:
        add(T, "plate with n holes, other radius", lambda k, s: k.again(s, .25), lambda k, n=n: k.varied(lambda r: k.cut_all(plate_body(k, n), holes(k, n, r)), .3), n)
    for n in LARGE:
        add(T, "panel with n stiffeners, other thickness", lambda k, s: k.again(s, .03), lambda k, n=n: k.varied(lambda t: k.fuse_all(ribs(k, n, t)), .04), n)
    for n in LARGE:
        add(T, "mass properties, panel", lambda k, s: k.measures(s), lambda k, n=n: k.fuse_all(ribs(k, n)), n, kind="measures", alt="default rule")
    for n in LARGE:
        add(T, "plate with n holes, checked", lambda k, s: [k.defects(s)], lambda k, n=n: plate(k, n), n, kind="value")
    for n in LARGE:
        add(T, "panel with n stiffeners, checked", lambda k, s: [k.defects(s)], lambda k, n=n: k.fuse_all(ribs(k, n)), n, kind="value")
    T = "Triangles for display"
    for d in (.05, .01, .002, .0005):
        add(T, "triangles, torus", lambda k, s, d=d: k.triangles(s, d), shapes["torus with a skew hole"], d, kind="triangles")
    for n in SIZES:
        add(T, "triangles, plate", lambda k, s: k.triangles(s, .005), lambda k, n=n: plate(k, n), n, kind="triangles")
    add(T, "triangles, wing with 3 holes", lambda k, s: k.triangles(s, .001), shapes["wing with 3 holes"], kind="triangles")
    add(T, "triangles, block rounded", lambda k, s: k.triangles(s, .005), shapes["block rounded"], kind="triangles")
    # what OCCT does not have
    T = "Derivatives of a volume"
    for p in (1, 4, 16, 64):
        add(T, "derivatives of a volume, n parameters", lambda k, s, p=p: k.gradient(p, r_of), n=p, kind="value", tol=1e-4)
    T = "Moving a mesh"
    for h in (.5, .35, .25, .18):
        for what in ("mesh", "morph", "one derivative of the nodes", "adjoint product", "rebuild and mesh"):
            add(T, what, lambda k, s, what=what: k.moved(s, what), lambda k, h=h, what=what: k.hole_mesh(h, what), h, kind="mesh", only="sc", tol=1e-3)
    return C


# ---- OCCT
def occ():
    import numpy as np
    from OCC.Core import BRepAlgoAPI, BRepBuilderAPI, BRepFilletAPI, BRepOffsetAPI, BRepPrimAPI, TopExp
    from OCC.Core.Bnd import Bnd_Box
    from OCC.Core.BOPAlgo import BOPAlgo_GlueOff, BOPAlgo_Options
    from OCC.Core.BRep import BRep_Tool
    from OCC.Core.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
    from OCC.Core.BRepBndLib import brepbndlib
    from OCC.Core.BRepCheck import BRepCheck_Analyzer
    from OCC.Core.BRepClass3d import BRepClass3d_SolidClassifier
    from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape
    from OCC.Core.BRepGProp import brepgprop
    from OCC.Core.BRepLib import breplib
    from OCC.Core.BRepMesh import BRepMesh_IncrementalMesh
    from OCC.Core.BRepOffset import BRepOffset_Skin
    from OCC.Core.Geom import Geom_BSplineCurve, Geom_CylindricalSurface
    from OCC.Core.Geom2d import Geom2d_Line, Geom2d_TrimmedCurve
    from OCC.Core.GeomAbs import GeomAbs_Circle, GeomAbs_Intersection, GeomAbs_Line
    from OCC.Core.GeomAPI import GeomAPI_Interpolate
    from OCC.Core.GProp import GProp_GProps
    from OCC.Core.IGESControl import IGESControl_Reader, IGESControl_Writer
    from OCC.Core.Message import message
    from OCC.Core.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer
    from OCC.Core.TColgp import TColgp_Array1OfPnt, TColgp_HArray1OfPnt
    from OCC.Core.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
    from OCC.Core.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_IN, TopAbs_ON, TopAbs_REVERSED
    from OCC.Core.TopLoc import TopLoc_Location
    from OCC.Core.TopoDS import topods
    from OCC.Core.TopTools import TopTools_IndexedMapOfShape, TopTools_ListOfShape
    from OCC.Core.gp import gp_Ax1, gp_Ax2, gp_Ax3, gp_Circ, gp_Dir, gp_Dir2d, gp_Pln, gp_Pnt, gp_Pnt2d, gp_Vec
    import typical_occ
    from exact import table
    BOPAlgo_Options.SetParallelMode(False)
    message.DefaultMessenger().ChangePrinters().Clear()     # the file writers would print a report every time
    P, D = (lambda c: gp_Pnt(*map(float, c))), (lambda c: gp_Dir(*map(float, c)))
    A2 = lambda o, z: gp_Ax2(P(o), D(z))
    SEC = table()[1]["section"]

    def items(s, kind):
        m = TopTools_IndexedMapOfShape()
        TopExp.topexp.MapShapes(s, kind, m)
        return [(topods.Edge if kind == TopAbs_EDGE else topods.Face)(m.FindKey(i + 1)) for i in range(m.Size())]

    def array(kind, v, f=lambda x: x):
        a = kind(1, len(v))
        for i, x in enumerate(v):
            a.SetValue(i + 1, f(x))
        return a

    class K:
        def fresh(self): pass
        def typical(self, p): return typical_occ.K()
        def box(self, o, d): return BRepPrimAPI.BRepPrimAPI_MakeBox(P(o), *map(float, d)).Shape()
        def cyl(self, o, a, r, h): return BRepPrimAPI.BRepPrimAPI_MakeCylinder(A2(o, a), r, h).Shape()
        def cone(self, o, a, r1, r2, h): return BRepPrimAPI.BRepPrimAPI_MakeCone(A2(o, a), r1, r2, h).Shape()
        def sphere(self, c, r): return BRepPrimAPI.BRepPrimAPI_MakeSphere(P(c), r).Shape()
        def torus(self, c, a, R, r): return BRepPrimAPI.BRepPrimAPI_MakeTorus(A2(c, a), R, r).Shape()

        def boolean(self, kind, args, tools=None):          # all tools in one operation, one thread; the other options at their defaults, written out
            f = kind()
            for put, q in (("SetArguments", args), ("SetTools", tools)):
                if q is not None:
                    l = TopTools_ListOfShape()
                    for s in q:
                        l.Append(s)
                    getattr(f, put)(l)
            f.SetRunParallel(False)
            f.SetFuzzyValue(0.)
            f.SetNonDestructive(False)
            f.SetGlue(BOPAlgo_GlueOff)
            f.SetUseOBB(False)
            f.SetCheckInverted(True)
            f.Build()
            if f.HasErrors():
                raise RuntimeError("the Boolean operation reports an error")
            return f.Shape()

        def varied(self, make, x): return make
        def again(self, make, x): return make(x)
        def defects(self, s): return 0. if BRepCheck_Analyzer(s).IsValid() else 1.

        def cut(self, a, b): return self.boolean(BRepAlgoAPI.BRepAlgoAPI_Cut, [a], [b])
        def fuse(self, a, b): return self.boolean(BRepAlgoAPI.BRepAlgoAPI_Fuse, [a], [b])
        def common(self, a, b): return self.boolean(BRepAlgoAPI.BRepAlgoAPI_Common, [a], [b])
        def cut_all(self, a, t): return self.boolean(BRepAlgoAPI.BRepAlgoAPI_Cut, [a], t)
        def fuse_all(self, s): return self.boolean(BRepAlgoAPI.BRepAlgoAPI_Fuse, s[:1], s[1:])
        def fragment(self, s): return self.boolean(BRepAlgoAPI.BRepAlgoAPI_BuilderAlgo, s)

        def edges(self, s, kind=None, z=None):
            r = []
            for e in items(s, TopAbs_EDGE):
                c = BRepAdaptor_Curve(e)
                t = {GeomAbs_Line: "line", GeomAbs_Circle: "circle"}.get(c.GetType(), "intersection")
                m = c.Value(.4 * c.FirstParameter() + .6 * c.LastParameter())
                if (kind is None or t == kind or kind == "curve" and t != "line") and (z is None or abs(m.Z() - z) < 1e-9):
                    r.append(e)
            return r

        def walls(self, s):
            q = [(f, BRepAdaptor_Surface(f)) for f in items(s, TopAbs_FACE)]
            return [f for f, a in q if a.GetType() or abs(a.Plane().Axis().Direction().Z()) < .5]

        def face_at(self, s, i, x):
            for f in items(s, TopAbs_FACE):
                b = Bnd_Box()
                brepbndlib.AddOptimal(f, b, False, False)
                if abs(b.Get()[i] - x) < 1e-5 and abs(b.Get()[i + 3] - x) < 1e-5:
                    return f

        def fillet(self, s, edges, r):
            f = BRepFilletAPI.BRepFilletAPI_MakeFillet(s)
            for e in edges:
                f.Add(r, e)
            return f.Shape()

        def chamfer(self, s, edges, d):
            f = BRepFilletAPI.BRepFilletAPI_MakeChamfer(s)
            for e in edges:
                f.Add(d, e)
            return f.Shape()

        def draft(self, s, faces, a, z):
            f = BRepOffsetAPI.BRepOffsetAPI_DraftAngle(s)
            for q in faces:
                f.Add(q, gp_Dir(0, 0, 1), a, gp_Pln(gp_Pnt(0, 0, z), gp_Dir(0, 0, 1)))
            f.Build()
            return f.Shape()

        def offset(self, s, d):
            f = BRepOffsetAPI.BRepOffsetAPI_MakeOffsetShape()
            f.PerformByJoin(s, d, 1e-6, BRepOffset_Skin, False, False, GeomAbs_Intersection)
            return f.Shape()

        def shell(self, s, face, t):
            l = TopTools_ListOfShape()
            l.Append(face)
            f = BRepOffsetAPI.BRepOffsetAPI_MakeThickSolid()
            f.MakeThickSolidByJoin(s, l, -t, 1e-6)
            return f.Shape()

        def wire(self, *e):
            w = BRepBuilderAPI.BRepBuilderAPI_MakeWire()
            for q in e:
                w.Add(q)
            return w.Wire()

        def circle(self, a, c, r): return self.wire(BRepBuilderAPI.BRepBuilderAPI_MakeEdge(gp_Circ(A2(c, a), r)).Edge())

        def curve(self, ctrl, knots):
            k = sorted(set(knots))
            c = Geom_BSplineCurve(array(TColgp_Array1OfPnt, ctrl, P), array(TColStd_Array1OfReal, k), array(TColStd_Array1OfInteger, [knots.count(x) for x in k]), 3)
            return self.wire(BRepBuilderAPI.BRepBuilderAPI_MakeEdge(c).Edge())

        def line(self, a, b): return BRepBuilderAPI.BRepBuilderAPI_MakeEdge(P(a), P(b)).Edge()

        def wing_wires(self, n):
            r = []
            for i in range(n):
                y = 4. * i / (n - 1)
                p = [(.1 * y + (1 - y / 8) * a, y, (1 - y / 8) * b) for a, b in SEC["ctrl"]]
                r.append(self.wire(items(self.curve(p, SEC["knots"]), TopAbs_EDGE)[0], self.line(p[-1], p[0])))
            return r

        def loft(self, w, ruled=False):
            f = BRepOffsetAPI.BRepOffsetAPI_ThruSections(True, ruled)
            for q in w:
                f.AddWire(q)
            f.Build()
            return f.Shape()

        def wing(self, n): return self.loft(self.wing_wires(n))

        def bend_path(self):
            a = BRepBuilderAPI.BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(2, 2, 0), gp_Dir(0, 0, 1), gp_Dir(0, -1, 0)), 2.), 0., math.pi / 2).Edge()
            return self.wire(self.line(O, (2, 0, 0)), a, self.line((4, 2, 0), (4, 4, 0)))

        def pipe(self, w, path): return BRepOffsetAPI.BRepOffsetAPI_MakePipe(path, BRepBuilderAPI.BRepBuilderAPI_MakeFace(w, True).Face()).Shape()

        def spring(self, R, pitch, turns, r):               # a straight line in the chart of a cylinder, Frenet frame
            q = math.hypot(2 * math.pi, pitch)
            l = Geom2d_TrimmedCurve(Geom2d_Line(gp_Pnt2d(0, 0), gp_Dir2d(2 * math.pi, pitch)), 0., q * turns)
            w = self.wire(BRepBuilderAPI.BRepBuilderAPI_MakeEdge(l, Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), R)).Edge())
            breplib.BuildCurves3d(w)
            f = BRepOffsetAPI.BRepOffsetAPI_MakePipeShell(w)
            f.SetMode(True)
            f.Add(self.circle((0, 2 * math.pi * R, pitch), (R, 0, 0), r))
            f.Build()
            f.MakeSolid()
            return f.Shape()

        def polygon(self, p):
            w = BRepBuilderAPI.BRepBuilderAPI_MakePolygon()
            for q in p:
                w.Add(P(q))
            w.Close()
            return w.Wire()

        def extrude(self, w, h): return BRepPrimAPI.BRepPrimAPI_MakePrism(BRepBuilderAPI.BRepBuilderAPI_MakeFace(w, True).Face(), gp_Vec(0, 0, h)).Shape()
        def revolve(self, w): return BRepPrimAPI.BRepPrimAPI_MakeRevol(BRepBuilderAPI.BRepBuilderAPI_MakeFace(w, True).Face(), gp_Ax1(P(O), D(Z))).Shape()

        def interpolate(self, p):
            f = GeomAPI_Interpolate(array(TColgp_HArray1OfPnt, p, P), False, 1e-9)
            f.Perform()
            return BRepBuilderAPI.BRepBuilderAPI_MakeEdge(f.Curve()).Edge()

        def off_curve(self, c, p): return max(self.distances(c, p))

        def sheet(self, o, a, b, n):
            return BRepBuilderAPI.BRepBuilderAPI_MakeFace(gp_Pln(gp_Ax3(P(o), D(n), D(X if n == Z else Z))), 0., float(a), 0., float(b)).Face()

        def measures(self, s, eps=1e-9):
            g = GProp_GProps()
            brepgprop.VolumeProperties(s, g, eps) if eps else brepgprop.VolumeProperties(s, g)
            g.CentreOfMass(), g.MatrixOfInertia()
            return g

        def volume(self, s): return self.measures(s).Mass()

        def area(self, s):
            g = GProp_GProps()
            brepgprop.SurfaceProperties(s, g, 1e-9)
            return g.Mass()

        def second(self, c, s):                             # the other way in OCCT to do a case
            if c.kind == "measures":
                return self.measures(s, None), lambda g: abs(g.Mass())
            a = BRepAlgoAPI.BRepAlgoAPI_Section(s[0], s[1], False)
            a.SetRunParallel(False)
            a.Build()
            return a.Shape(), lambda q: None

        def distance(self, a, b): return BRepExtrema_DistShapeShape(a, b).Value()

        def distances(self, s, p):
            f, r = BRepExtrema_DistShapeShape(), []
            f.LoadS1(s)
            for q in p:
                f.LoadS2(BRepBuilderAPI.BRepBuilderAPI_MakeVertex(gp_Pnt(*q)).Vertex())
                f.Perform()
                r.append(f.Value())
            return r

        def classify(self, s, p):
            f, r = BRepClass3d_SolidClassifier(s), []
            for q in p:
                f.Perform(gp_Pnt(*q), 1e-7)
                r.append({TopAbs_IN: 1, TopAbs_ON: 0}.get(f.State(), -1))
            return r

        def write(self, s, stem):
            path = os.path.join(tmp, "occ_" + stem)
            if stem.endswith("step"):
                w = STEPControl_Writer()
                w.Transfer(s, STEPControl_AsIs)
                w.Write(path)
            else:
                w = IGESControl_Writer("MM", 1)             # solids and shells (186), not single trimmed surfaces
                w.AddShape(s)
                w.ComputeModel()
                w.Write(path)
            return path

        def read(self, path):
            r = (STEPControl_Reader if path.endswith("step") else IGESControl_Reader)()
            r.ReadFile(path)
            r.TransferRoots()
            return r.OneShape()

        def triangles(self, s, d): return BRepMesh_IncrementalMesh(s, d, False, .35, False), s

        def facet_volume(self, q):
            v, n = 0., 0
            for f in items(q[1], TopAbs_FACE):
                l = TopLoc_Location()
                t = BRep_Tool.Triangulation(f, l)
                p = np.array([(a.X(), a.Y(), a.Z()) for a in (t.Node(i + 1) for i in range(t.NbNodes()))])
                c = p[np.array([t.Triangle(i + 1).Get() for i in range(t.NbTriangles())]) - 1]
                v += (-1 if f.Orientation() == TopAbs_REVERSED else 1) * np.einsum("ij,ij->", c[:, 0], np.cross(c[:, 1], c[:, 2])) / 6
                n += len(c)
            return v, n

        def gradient(self, p, r_of, h=1e-3):                # central differences: two new shapes for every parameter
            def V(r):
                return self.volume(self.cut_all(self.box(O, (8, 8, .3)), [self.cyl((i % 8 + .5, i // 8 + .5, -.1), Z, q, 1) for i, q in enumerate(r)]))
            g, r = [], [r_of(i) for i in range(p)]
            for i in range(p):
                a, b = ([q + s * h * (i == j) for j, q in enumerate(r)] for s in (1, -1))
                g.append((V(a) - V(b)) / (2 * h))
            return g
    return K()


# ---- structCAD
def sc():
    import numpy as np
    sys.path.insert(0, os.path.join(here, "..", "..", "python"))
    import structcad as S
    import structcad.gltf
    import structcad.near                                   # noqa: F401  loaded before the clock starts
    import typical_sc
    from exact import table
    SEC = table()[1]["section"]

    class K:
        def fresh(self): self.m = S.Model()
        def typical(self, p): return typical_sc.K(S.Model(**p))
        def box(self, o, d): return self.m.box(*d, origin=o)
        def cyl(self, o, a, r, h): return self.m.cylinder(r, h, o, a)
        def cone(self, o, a, r1, r2, h): return self.m.cone(r1, r2, h, o, a)
        def sphere(self, c, r): return self.m.sphere(r, c)
        def torus(self, c, a, R, r): return self.m.torus(R, r, c, a)
        def varied(self, make, x): return make(self.m.param("x", x))
        def again(self, s, x): return s.rebuild(x=x)
        def defects(self, s): return float(len(s.check()))
        def fuse(self, a, b): return a + b
        def cut(self, a, b): return a - b
        def common(self, a, b): return a & b
        def cut_all(self, a, t): return a.cut(*t)
        def fuse_all(self, s): return self.m.fuse(s)
        def fragment(self, s): return self.m.fragment(s)

        def edges(self, s, kind=None, z=None):
            return [e for e in s.edges if (kind is None or e.type == kind or kind == "curve" and e.type != "line") and (z is None or abs(e.midpoint[2] - z) < 1e-9)]

        def walls(self, s): return [f for f in s.faces if abs(f.normal[2]) < .5]
        def face_at(self, s, i, x): return next(f for f in s.faces if f.type == "plane" and abs(f.normal[i]) > .99 and abs(f.point[i] - x) < 1e-6)
        def fillet(self, s, edges, r): return s.fillet(r, edges)
        def chamfer(self, s, edges, d): return s.chamfer(d, edges)
        def draft(self, s, faces, a, z): return s.draft(a, faces, ((0, 0, z), Z))
        def offset(self, s, d): return s.offset(d)
        def shell(self, s, face, t): return s.shell(t, [face])
        def thicken(self, s, t): return s.thicken(t)

        def sheet_of(self, what):
            m = self.m
            if what == "fuselage":
                rows = [[(r * math.cos(a), r * math.sin(a), z) for a in np.arange(13) * math.pi / 6] for r, z in ((.3, 0), (.8, 1), (1, 2), (1, 5), (1, 8), (.8, 10), (.4, 12))]
                return m.loft([m.wire(m.spline(p[:7]), m.spline(p[6:12] + p[:1])) for p in rows], solid=False)

            def section(c, x, z, turn):                     # a blunt trailing edge that stays open
                e, f = math.cos(turn), math.sin(turn)
                at, to = lambda a, b: (x + a * e - b * f, a * f + b * e, z), lambda a, b: (a * e - b * f, a * f + b * e, 0)
                return m.wire(m.spline([at(c, .01), at(.6 * c, .07), at(.2 * c, .08), at(0, 0)], tangents=(to(-.6 * c, .1), to(0, -.25))),
                              m.spline([at(0, 0), at(.2 * c, -.06), at(.6 * c, -.04), at(c, -.01)], tangents=(to(0, -.25), to(.6 * c, .06))))
            turn = .7 if what == "twisted blade" else 0.
            return m.loft([section(c, x, z, turn * z / 3) for c, x, z in ((1, 0, 0), (.9, .1, 1), (.6, .4, 3))], solid=False)

        def circle(self, a, c, r): return self.m.circle(r, c, normal=a)
        def curve(self, ctrl, knots): return self.m.bspline(ctrl, 3, knots)

        def wing_wires(self, n):
            r = []
            for i in range(n):
                y = 4. * i / (n - 1)
                p = [(.1 * y + (1 - y / 8) * a, y, (1 - y / 8) * b) for a, b in SEC["ctrl"]]
                r.append(self.m.wire(self.curve(p, SEC["knots"]), self.m.line(p[-1], p[0])))
            return r

        def loft(self, w, ruled=False): return self.m.loft(w, ruled=ruled)
        def wing(self, n): return self.loft(self.wing_wires(n))
        def bend_path(self): return self.m.wire(self.m.line(O, (2, 0, 0)), self.m.arc(2., -math.pi / 2, 0., (2, 2, 0)), self.m.line((4, 2, 0), (4, 4, 0)))
        def pipe(self, w, path): return self.m.sweep(self.m.face(w), path)
        def spring(self, R, pitch, turns, r): return self.m.sweep(self.m.disk(r, (R, 0, 0), normal=(0, 2 * math.pi * R, pitch)), self.m.helix(R, pitch=pitch, turns=turns))
        def polygon(self, p): return self.m.polyline(p, closed=True)
        def extrude(self, w, h): return self.m.face(w).extrude(h)
        def revolve(self, w): return self.m.face(w).revolve()
        def interpolate(self, p): return self.m.spline(p)
        def off_curve(self, c, p): return max(self.distances(c, p))
        def sheet(self, o, a, b, n): return self.m.rect(a, b, o, normal=n, xdir=X if n == Z else Z)
        def measures(self, s): return s._props(3)[0]        # volume, centroid and second moments in one integration
        def volume(self, s): return s.volume
        def area(self, s): return s.area
        def distance(self, a, b): return a.distance(b).value
        def distances(self, s, p): return s.distances(p, signed=False).value
        def classify(self, s, p): return [s.contains(q) for q in p]

        def write(self, s, stem):
            path = os.path.join(tmp, "sc_" + stem)
            s.export(path)
            return path

        def read(self, path): return (self.m.read_step if path.endswith("step") else self.m.read_iges)(path)
        def triangles(self, s, d): return S.gltf.tessellate(s, d, .35), s

        def facet_volume(self, q):
            v, n = 0., 0
            for _, t, nodes, _ in q[0].faces:               # counterclockwise seen from outside
                c = q[0].nodes[nodes[t]]
                v += np.einsum("ij,ij->", c[:, 0], np.cross(c[:, 1], c[:, 2])) / 6
                n += len(c)
            return v, n

        def gradient(self, p, r_of):
            m = S.Model(**{f"r{i}": r_of(i) for i in range(p)})
            s = m.box(8, 8, .3).cut(*[m.cylinder(m[f"r{i}"], 1, (i % 8 + .5, i // 8 + .5, -.1)) for i in range(p)])
            return s.measure()["d_measure"]

        def hole_mesh(self, h, what):
            m = S.Model(L=4., W=3., t=1., r=.5)
            s = m.box(m["L"], m["W"], m["t"]) - m.cylinder(m["r"], m["t"], (m["L"] / 2, m["W"] / 2, 0))
            return s, h, None if what == "mesh" else s.mesh(h, order=2)

        def moved(self, q, what):                           # returns a mesh volume, or its derivative with respect to the radius, to check
            s, h, M = q
            if what == "mesh":
                return s.mesh(h, order=2), None, .5
            if what == "morph":
                return M, M.morph(r=.55), .55
            if what == "rebuild and mesh":
                return s.rebuild(r=.55).mesh(h, order=2), None, .55
            if what == "adjoint product":
                return M, M.vjp(np.ones_like(M.nodes)), "vjp"
            return M, M.sensitivity("r"), "d"

        def mesh_error(self, q):
            M, a, r = q
            if r == "vjp":                                  # equal to the same product by the forward derivatives
                f = np.array([M.sensitivity(p).sum() for p in ("L", "W", "t", "r")])
                a = np.array([a[p] for p in ("L", "W", "t", "r")]) if isinstance(a, dict) else np.asarray(a)
                return float(abs(a - f).max() / abs(f).max()), len(M.nodes)
            if r == "d":                                    # derivative of the volume of the mesh along these velocities
                return abs((M.measure(M.nodes + 1e-4 * a) - M.measure(M.nodes - 1e-4 * a)) / 2e-4 / -math.pi - 1), len(M.nodes)
            return abs(M.measure(a) / (12 - math.pi * r * r) - 1), len(M.nodes)
    return K()


# ---- timing and checking
own = []                                                    # a run that prepares its part itself puts here the seconds that count


def clock(f):
    own.clear()
    gc.collect()                                            # quick, as the modules are frozen: see work()
    gc.disable()
    a, p = time.perf_counter(), time.process_time()
    r = f()
    b, q = time.perf_counter(), time.process_time()
    gc.enable()
    return (r, own[0], own[0]) if own else (r, b - a, q - p)


def stats(t, inner=1):
    s = sorted(t)
    m = len(s) // 2
    return dict(best=s[0] / inner, median=(s[m] if len(s) % 2 else (s[m - 1] + s[m]) / 2) / inner, runs=len(s))


def error(v, x):
    """Relative error, or the absolute one where the value is zero."""
    return None if x is None or v is None else abs(v - x) / (abs(x) or 1.)


def measure(k, c, exact, spend):
    T, V, U, W, s = [], [], [], [], None
    t0 = time.perf_counter()
    while len(T) < (25 if sum(T) > .025 else 400) and (len(T) < 3 or time.perf_counter() - t0 < spend) and (len(T) < 1 or time.perf_counter() - t0 < 5 * spend):
        k.fresh()
        a = c.prep(k)
        s, t, u = clock(lambda: c.run(k, a))
        if s is None or hasattr(s, "IsNull") and s.IsNull():
            raise RuntimeError("the result is an empty shape")
        T.append(t)
        U.append(u)
        if c.kind == "solid":
            V.append(clock(lambda: k.volume(s))[1])
        if c.alt and hasattr(k, "second"):
            (q, value), t, _ = clock(lambda: k.second(c, a))
            W.append(t)
    r = dict(stats(T, c.inner), cpu=min(U) / c.inner)
    if V:
        r["volume"] = stats(V)
    if W:
        r["alt"] = dict(stats(W), label=c.alt, error=error(value(q), exact[0]))
    if c.kind == "file":                                    # read back
        r["bytes"] = os.path.getsize(s)
        shutil.copy(s, out)
        k.fresh()
        s = k.read(s)
    if c.kind in ("solid", "file"):
        r["value"], r["error"] = k.volume(s), dict(volume=error(k.volume(s), exact[0]))
        if len(exact) > 1 and exact[1] is not None:
            r["error"]["area"] = error(k.area(s), exact[1])
    elif c.kind == "measures":
        v = float(s[0]) if not hasattr(s, "Mass") else s.Mass()
        r["value"], r["error"] = v, dict(volume=error(v, exact[0]))
    elif c.kind == "area":
        r["value"] = k.area(s)
        r["error"] = dict(area=error(r["value"], exact[0]))
    elif c.kind == "triangles":                             # facets may lie the deflection off the surface: the volume may differ by area times deflection
        v, r["triangles"] = k.facet_volume(s)
        r["value"], r["error"] = v, dict(volume=error(v, exact[0]))
        c.tol = 1.5 * (c.n if c.name.endswith("torus") else .001 if "wing" in c.name else .005) * exact[1] / exact[0]
    elif c.kind == "mesh":
        e, r["nodes"] = k.mesh_error(s)
        r["error"] = dict(volume=float(e))
    else:
        v = c.after(k, s) if c.after else s
        if len(v) != len(exact):
            raise RuntimeError(f"{len(v)} values instead of {len(exact)}")
        r["error"] = dict(value=max(float(error(float(a), float(b))) for a, b in zip(v, exact)))
    r["ok"] = all(e <= c.tol for e in r["error"].values() if e is not None)
    return r


def store(path, q):
    with open(path + ".new", "w") as f:
        json.dump(q, f, indent=1)
    os.replace(path + ".new", path)


def work(which, topic, words, limit, spend):
    """The cases of one topic in this process. The file says which case is running, for run() to see where a process died."""
    from exact import table
    path = part(which, topic)
    k, exact, res, slow = {"occ": occ, "sc": sc}[which](), table()[0], json.load(open(path)) if os.path.exists(path) else {}, {}
    gc.collect()
    gc.freeze()
    for c in chosen(topic, words, which):
        if res.get(c.key, {}).get("state") == "done":
            slow.setdefault(c.name, []).append((c.n, res[c.key].get("prep", 0) + res[c.key].get("best", 0)))
            continue
        head = dict(topic=c.topic, name=c.name, n=c.n, state="running")
        q, t = slow.get(c.name, []), 0
        if c.n and q and c.topic != "Moving a mesh":        # time of the next size, from the last two or as n^2
            (n1, t1) = q[-1]
            e = max(1., math.log(t1 / q[-2][1]) / math.log(n1 / q[-2][0])) if len(q) > 1 and t1 > q[-2][1] and n1 > q[-2][0] else 2.
            t = t1 * (c.n / n1)**e if c.n > n1 else 0
        if t > limit:
            res[c.key] = dict(head, state="done", skipped=f"about {t:.0f} s expected")
            store(path, res)
            slow[c.name].append((c.n, t))
            continue
        res[c.key] = head
        store(path, res)
        try:
            r = measure(k, c, exact.get(c.key, [None]), spend)
            slow.setdefault(c.name, []).append((c.n, r["best"]))
        except Exception as x:
            r = dict(refused=f"{type(x).__name__}: {str(x).strip().splitlines()[0][:200] if str(x).strip() else ''}")
        res[c.key] = dict(head, **dict(r, state="done"))
        store(path, res)
        e = r.get("error", {})
        print(f"{which:3s} {c.key:52s}", r.get("refused") or f"{r['best'] * 1e3:10.3f} ms  median {r['median'] * 1e3:10.3f}  runs {r['runs']:2d}  error " + " ".join(f"{a} {b:.1e}" for a, b in e.items() if b is not None) + ("" if r["ok"] else "  WRONG"), flush=True)


part = lambda which, topic: os.path.join(out, "part_" + which + "_" + re.sub(r"\W+", "_", topic) + ".json")
chosen = lambda topic, words, which: [c for c in cases() if c.topic == topic and c.only in (None, which) and (not words or any(w in c.key or w in c.topic for w in words))]


def run(which, words, limit, spend):
    os.makedirs(out, exist_ok=True)
    for topic in dict.fromkeys(c.topic for c in cases()):
        todo = [c.key for c in chosen(topic, words, which)]
        if not todo:
            continue
        path = part(which, topic)
        old = json.load(open(path)) if os.path.exists(path) else {}
        store(path, {k: v for k, v in old.items() if k not in todo})
        for _ in todo:                                      # again after a crash, without the cases already done
            try:
                p = subprocess.run([sys.executable, os.path.abspath(__file__), "work", which, topic, *words, "--limit", str(limit), "--spend", str(spend)], timeout=60 + 6 * limit)
                why = f"the program crashed (exit code {p.returncode})"
            except subprocess.TimeoutExpired:
                p, why = None, "stopped after a long time"
            res, stuck = json.load(open(path)), False
            for q in res.values():
                if q["state"] == "running":
                    q.update(state="done", refused=why)
                    stuck = True
            store(path, res)
            if p and p.returncode == 0:
                break
            print(which, topic, why, flush=True)
            if not stuck and p:
                sys.exit(f"{which}: {topic} failed outside of a case")


# ---- one file for the page
def text(*cmd):
    try:
        return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True, cwd=here).stdout.strip()
    except OSError:
        return ""


def built_by(lib):
    """Compiler that a library names in its .comment section."""
    return "; ".join(sorted(set(re.findall(r"GCC: \([^)]*\) [\d.]+", text("readelf", "-p", ".comment", lib)))))


def join(path, label, shared, flags, ref):
    res = {w: {} for w in ("occ", "sc")}
    order = [c.key for c in cases()]
    for w in res:
        for f in glob.glob(f"{out}/part_{w}_*.json"):
            res[w].update(json.load(open(f)))
        res[w] = {k: res[w][k] for k in order if k in res[w]}
    if flags is None:
        flags = " ".join(re.search(r"-std=\S+ -O\S+", open(f"{here}/../../jobs/dev_build.sh").read()).group().split())
    core = glob.glob(f"{here}/../../python/structcad/_core*.so")[0]
    meta = {q["name"]: q for q in (json.load(open(f)) for f in glob.glob(f"{ref}/conda-meta/*.json") if re.match(r"(occt|pythonocc-core)-", os.path.basename(f)))}
    cpu = dict(re.findall(r"^(.+?):\s+(.+)$", text("lscpu"), re.M))
    over = f"{out}/overhead.json"
    store(path, dict(
        label=label, shared=shared, date=datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), commit=text("git", "rev-parse", "HEAD") or os.environ.get("SHA", ""),
        changed=text("git", "status", "--porcelain", "--", "../../src", "../../python").splitlines(),
        hardware=dict(cpu=cpu.get("Model name"), max_mhz=cpu.get("CPU max MHz"), cache={k: v for k, v in cpu.items() if "cache" in k}, load=os.getloadavg(),
                      memory_gb=round(os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2**30), system=platform.platform()),
        structcad=dict(compiler=built_by(core), flags=flags),
        occt={n: dict(version=q["version"], build=q["build"], channel=q.get("channel", "").rstrip("/").split("/")[-2:]) for n, q in meta.items()},
        occt_compiler=built_by(f"{ref}/lib/libTKBO.so"), python=dict(sc=text(os.path.expanduser("~/miniconda3/envs/structcad/bin/python"), "-V"), occ=text(f"{ref}/bin/python", "-V")),
        wrong=WRONG, overhead=json.load(open(over)) if os.path.exists(over) else None, grids=json.load(open(f"{out}/exact.json"))["grids"], results=res))
    print(path, {w: len(q) for w, q in res.items()})


def compare(path=None):
    if path:
        a, b = (json.load(open(path))["results"][w] for w in ("occ", "sc"))
    else:
        a, b = ({k: v for f in glob.glob(f"{out}/part_{w}_*.json") for k, v in json.load(open(f)).items()} for w in ("occ", "sc"))
    num = lambda q: "" if not q or q.get("state") == "running" else "refused" if "refused" in q else "too long" if "skipped" in q else f"{q['best'] * 1e3:.3f}" + ("" if q["ok"] else " WRONG")
    err = lambda q: " ".join(f"{e:.0e}" for e in q.get("error", {}).values() if e is not None)
    print(f"{'ms':52s}{'OCCT':>16s}{'structCAD':>16s}{'ratio':>8s}   errors of OCCT | structCAD")
    for k in list(a) + [k for k in b if k not in a]:
        p, q = a.get(k, {}), b.get(k, {})
        ratio = f"{q['best'] / p['best']:8.2f}" if p.get("ok") and q.get("ok") else " " * 8
        print(f"{k:52s}{num(p):>16s}{num(q):>16s}{ratio}   {err(p)} | {err(q)}")


if __name__ == "__main__":
    sys.path.insert(0, here)
    mode, a, opt = sys.argv[1], sys.argv[2:], {"--limit": "60", "--spend": "2", "--label": "", "--flags": None, "--ref": os.path.expanduser("~/miniconda3/envs/structcad_ref")}
    shared = "--shared" in a
    a = [x for x in a if x != "--shared"]
    for o in opt:
        if o in a:
            i = a.index(o)
            opt[o] = a[i + 1]
            del a[i:i + 2]
    if mode == "run":
        run(a[0], a[1:], float(opt["--limit"]), float(opt["--spend"]))
    elif mode == "work":
        try:
            work(a[0], a[1], a[2:], float(opt["--limit"]), float(opt["--spend"]))
        finally:
            shutil.rmtree(tmp)
    elif mode == "join":
        join(a[0], opt["--label"], shared, opt["--flags"], opt["--ref"])
    elif mode == "compare":
        compare(*a)
    else:
        sys.exit(__doc__)
