"""The requests of typical.py in OCCT: python (with pythonocc) typical_occ.py OUT.json [words] [--part=1/3] [--step=folder of typical_sc.py]. Coplanar faces are united before
every operation, because OCCT blends rarely run over their seams. The STEP files of structCAD are read back: validity and volume there. Points with normals
are sampled on the faces of both results in the same way, for typical_table.py."""
import json
import math
import os
import sys
import time
from OCC.Core.BRepAdaptor import BRepAdaptor_Surface
from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeSolid, BRepBuilderAPI_MakeVertex, BRepBuilderAPI_MakeWire, BRepBuilderAPI_Sewing
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepClass3d import BRepClass3d_SolidClassifier
from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape
from OCC.Core.BRepFilletAPI import BRepFilletAPI_MakeChamfer, BRepFilletAPI_MakeFillet
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.BRepLProp import BRepLProp_SLProps
from OCC.Core.BRepLib import breplib
from OCC.Core.BRepMesh import BRepMesh_IncrementalMesh
from OCC.Core.BRepOffset import BRepOffset_MakeOffset, BRepOffset_Skin
from OCC.Core.BRepOffsetAPI import BRepOffsetAPI_DraftAngle, BRepOffsetAPI_MakeOffsetShape, BRepOffsetAPI_MakeThickSolid
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism, BRepPrimAPI_MakeSphere
from OCC.Core.BRep import BRep_Tool
from OCC.Core.GC import GC_MakeArcOfCircle
from OCC.Core.GProp import GProp_GProps
from OCC.Core.GeomAbs import GeomAbs_Arc, GeomAbs_Intersection
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
from OCC.Core.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_IN, TopAbs_REVERSED, TopAbs_SOLID
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopLoc import TopLoc_Location
from OCC.Core.TopTools import TopTools_ListOfShape
from OCC.Core.TopoDS import topods
from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pln, gp_Pnt, gp_Vec
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import typical  # noqa: E402

P = lambda p: gp_Pnt(*map(float, p))


def explore(s, kind):
    r, x = [], TopExp_Explorer(s, kind)
    while x.More():
        c = topods.Edge(x.Current()) if kind == TopAbs_EDGE else topods.Face(x.Current()) if kind == TopAbs_FACE else x.Current()
        if not any(c.IsSame(q) for q in r) and not (kind == TopAbs_EDGE and BRep_Tool.Degenerated(c)):
            r.append(c)
        x.Next()
    return r


def distance(p, s):
    return BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(P(p)).Vertex(), s).Value()


class K:
    num, sin, cos = staticmethod(float), staticmethod(math.sin), staticmethod(math.cos)

    def __init__(self):
        self.blend = 0.

    def box(self, *v):
        return BRepPrimAPI_MakeBox(P(v[:3]), P(v[3:])).Shape()

    def cylinder(self, o, r, h, axis=(0, 0, 1)):
        return BRepPrimAPI_MakeCylinder(gp_Ax2(P(o), gp_Dir(*map(float, axis))), r, h).Shape()

    def sphere(self, c, r):
        return BRepPrimAPI_MakeSphere(P(c), r).Shape()

    def polyhedron(self, p, f):
        s = BRepBuilderAPI_Sewing()
        for q in f:
            w = BRepBuilderAPI_MakePolygon()
            for i in q:
                w.Add(P(p[i]))
            w.Close()
            s.Add(BRepBuilderAPI_MakeFace(w.Wire(), True).Face())
        s.Perform()
        return BRepBuilderAPI_MakeSolid(topods.Shell(s.SewedShape())).Shape()

    def wire(self, p, at):
        w, a = BRepBuilderAPI_MakeWire(), P(at(p[0]))
        for q in p[1:]:
            q = q if isinstance(q[0], str) else ("line", q)
            b = P(at(q[-1]))
            w.Add((BRepBuilderAPI_MakeEdge(a, b) if q[0] == "line" else BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(a, P(at(q[1])), b).Value())).Edge())
            a = b
        return w.Wire()

    def solid(self, p, at, d):
        p = p if any(isinstance(q[0], str) for q in p) else p + p[:1]
        return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(self.wire(p, at)).Face(), gp_Vec(*map(float, d))).Shape()

    def prism(self, p, z, h):
        return self.solid(p, lambda q: (q[0], q[1], z), (0, 0, h))

    def prism_y(self, p, y, t):
        return self.solid(p, lambda q: (q[0], y, q[1]), (0, t, 0))

    def sheet(self, p, d):
        return BRepPrimAPI_MakePrism(self.wire(p, tuple), gp_Vec(*map(float, d))).Shape()

    def sheets(self, p, d, p2, d2):
        return BRepAlgoAPI_Fuse(self.sheet(p, d), self.sheet(p2, d2)).Shape()

    def united(self, s):
        u = ShapeUpgrade_UnifySameDomain(s)
        u.Build()
        return u.Shape()

    def fuse(self, a, b):
        return self.united(BRepAlgoAPI_Fuse(a, b).Shape())

    def join(self, a, b):
        from OCC.Core.BOPAlgo import BOPAlgo_Builder
        f = BOPAlgo_Builder()
        f.AddArgument(a)
        f.AddArgument(b)
        f.Perform()
        return f.Shape()

    def cut(self, a, b):
        return self.united(BRepAlgoAPI_Cut(a, b).Shape())

    def at(self, s, points, kind):
        E, r = explore(s, kind), []
        for p in points:
            d, i = min((distance(p, e), i) for i, e in enumerate(E))
            if d > (.5 if kind == TopAbs_EDGE else 1e-6):
                raise KeyError(f"nothing at {p}")
            r += [] if i in r else [i]
        return [E[i] for i in r]

    def timed(self, make, s, build=True):
        t = time.perf_counter()
        f = make()
        if build:
            f.Build()
        if not f.IsDone():
            raise RuntimeError("not done")
        r = f.Shape()
        self.blend += time.perf_counter() - t
        if r is None or r.IsNull():
            raise RuntimeError("no shape")
        return r

    def rounded(self, kind, s, sets):
        E = [(r, self.at(s, p, TopAbs_EDGE)) for r, p in sets]

        def make():
            f = kind(s)
            for r, e in E:
                for x in e:
                    f.Add(float(r), x)
            return f
        return self.timed(make, s)

    def fillet(self, s, *sets):
        try:
            return self.rounded(BRepFilletAPI_MakeFillet, s, sets)
        except RuntimeError:
            if len(sets) == 1:
                raise
        for q in sets:                                      # one step for each radius, as somebody would try next
            s = self.rounded(BRepFilletAPI_MakeFillet, s, [q])
        return s

    def chamfer(self, s, *sets):
        return self.rounded(BRepFilletAPI_MakeChamfer, s, sets)

    def draft(self, s, a, faces, plane, d, other=None):
        if other is not None or not isinstance(plane, tuple):
            raise RuntimeError("no parting line or surface with an angle on each side in one call")
        F = self.at(s, faces, TopAbs_FACE)

        def make():
            f = BRepOffsetAPI_DraftAngle(s)
            for x in F:
                f.Add(x, gp_Dir(*map(float, d)), a, gp_Pln(P(plane), gp_Dir(*map(float, d))))
                if not f.AddDone():
                    raise RuntimeError("wall refused")
            return f
        return self.timed(make, s)

    def shell(self, s, t, open):
        q = TopTools_ListOfShape()
        for f in self.at(s, open, TopAbs_FACE):
            q.Append(f)

        def make():
            f = BRepOffsetAPI_MakeThickSolid()
            f.MakeThickSolidByJoin(s, q, -t, 1e-7, BRepOffset_Skin, True, False, GeomAbs_Intersection)
            return f
        return self.timed(make, s, False)

    def offset(self, s, d, round=False):
        def make():
            f = BRepOffsetAPI_MakeOffsetShape()
            f.PerformByJoin(s, d, 1e-7, BRepOffset_Skin, True, False, GeomAbs_Arc if round else GeomAbs_Intersection)
            return f
        return self.timed(make, s, False)

    def thicken(self, s, t, inside):
        """The variant that joins the moved faces; the simple one leaves the corners of folded sheets with a wrong thickness."""
        def make(z):
            f = BRepOffset_MakeOffset()
            f.Initialize(s, z * t, 1e-6, BRepOffset_Skin, True, False, GeomAbs_Intersection, True)
            f.MakeOffsetShape()
            if not f.IsDone():
                raise RuntimeError("not done")
            return f.Shape()
        for z in (1, -1):
            t0 = time.perf_counter()
            r = make(z)
            self.blend += time.perf_counter() - t0
            if r.ShapeType() == TopAbs_SOLID:               # some come inside out
                breplib.OrientClosedSolid(topods.Solid(r))
            if BRepClass3d_SolidClassifier(r, P(inside), 1e-7).State() == TopAbs_IN:
                return r
        raise RuntimeError("the solid is on neither side")


def points(s, n=7):
    """Points with outward normals on all faces: the corners of a coarse triangulation, moved onto the surface."""
    r = []
    BRepMesh_IncrementalMesh(s, .2, False, .2)
    for j, f in enumerate(explore(s, TopAbs_FACE)):
        t, a = BRep_Tool.Triangulation(f, TopLoc_Location()), BRepAdaptor_Surface(f)
        if t is None:
            continue
        q = []
        for i in range(1, t.NbTriangles() + 1):
            uv = [t.UVNode(k) for k in t.Triangle(i).Get()]
            q.append((sum(c.X() for c in uv) / 3, sum(c.Y() for c in uv) / 3))
        for u, v in q[::max(1, len(q) // 40)]:
            x = BRepLProp_SLProps(a, u, v, 1, 1e-9)
            if x.IsNormalDefined():
                p, w, z = x.Value(), x.Normal(), -1 if f.Orientation() == TopAbs_REVERSED else 1
                r.append([p.X(), p.Y(), p.Z(), z * w.X(), z * w.Y(), z * w.Z(), j])
    return r


def measured(s):
    r = {}
    g, h = GProp_GProps(), GProp_GProps()
    brepgprop.VolumeProperties(s, g, 1e-12)
    brepgprop.SurfaceProperties(s, h, 1e-12)
    # a solid inside out, as OCCT makes it from some sheets, is counted as it was meant
    return dict(r, volume=abs(g.Mass()), area=h.Mass(), valid=BRepCheck_Analyzer(s).IsValid(), solids=len(explore(s, TopAbs_SOLID)), faces=len(explore(s, TopAbs_FACE)), points=points(s))


if __name__ == "__main__":
    opt = {a[2:].split("=")[0]: a.split("=")[-1] for a in sys.argv if a.startswith("--")}
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    i, n = map(int, opt.get("part", "1/1").split("/"))
    names = [c for c in typical.CASES if len(args) < 2 or any(w in c for w in args[1:])]
    R = {}
    for c in names[i - 1::n]:
        k, q = K(), {}
        try:
            s = typical.CASES[c]["make"](k, **typical.CASES[c]["p"])
            q = dict(measured(s), time=k.blend)
        except (RuntimeError, KeyError, TypeError) as x:
            q["refused"] = f"{type(x).__name__}: {str(x)[:120]}".split("\n")[0]
        f = os.path.join(opt.get("step", ""), c + ".step")
        if "step" in opt and os.path.exists(f):
            x = STEPControl_Reader()
            x.ReadFile(f)
            x.TransferRoots()
            q["structcad"] = measured(x.OneShape())
        R[c] = q
        print(f"{c:28s}", q.get("refused") or f"{q['volume']:.8f} valid {q['valid']} solids {q['solids']} time {q['time']:.3f}", "| STEP of structCAD: valid %s %.8f" % (q["structcad"]["valid"], q["structcad"]["volume"]) if "structcad" in q else "", flush=True)
    json.dump(R, open(args[0] + (f".{i}" if n > 1 else ""), "w"))
