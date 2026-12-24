"""Reference side: OCCT reads the STEP files of write.py. Number and kind of the faces and edges against structCAD, and the largest distance of every edge from the
surfaces of its faces, relative to the size of the part (the surfaces are the untrimmed ones, the points are projected by OCCT).
edges.py i n: only the shapes i, i + n, i + 2n, ..."""
import collections
import json
import os
import sys
import time
from OCC.Core.Bnd import Bnd_Box
from OCC.Core.BRep import BRep_Tool
from OCC.Core.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCC.Core.BRepBndLib import brepbndlib
from OCC.Core.GeomAbs import GeomAbs_Circle, GeomAbs_Cone, GeomAbs_Cylinder, GeomAbs_Ellipse, GeomAbs_Line, GeomAbs_Plane, GeomAbs_Sphere, GeomAbs_Torus
from OCC.Core.GeomAPI import GeomAPI_ProjectPointOnSurf
from OCC.Core.ShapeAnalysis import ShapeAnalysis_Surface
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.TopAbs import TopAbs_EDGE, TopAbs_FACE
from OCC.Core.TopExp import topexp
from OCC.Core.TopoDS import topods
from OCC.Core.TopTools import TopTools_IndexedDataMapOfShapeListOfShape, TopTools_IndexedMapOfShape
FACES = {GeomAbs_Plane: "plane", GeomAbs_Cylinder: "cylinder", GeomAbs_Cone: "cone", GeomAbs_Sphere: "sphere", GeomAbs_Torus: "torus"}
EDGES = {GeomAbs_Line: "line", GeomAbs_Circle: "circle", GeomAbs_Ellipse: "ellipse"}
out = os.path.join(os.path.dirname(__file__), "out")
ref, bad, worst = json.load(open(f"{out}/ref.json"))["shapes"], 0, 0.0
part, parts = map(int, sys.argv[1:]) if len(sys.argv) > 1 else (0, 1)
for k, r in list(ref.items())[part::parts]:
    t, R = time.time(), STEPControl_Reader()
    R.ReadFile(f"{out}/{k}.step")
    R.TransferRoots()
    s, M, B = R.OneShape(), TopTools_IndexedDataMapOfShapeListOfShape(), Bnd_Box()
    F = TopTools_IndexedMapOfShape()
    topexp.MapShapes(s, TopAbs_FACE, F)
    topexp.MapShapesAndAncestors(s, TopAbs_EDGE, TopAbs_FACE, M)
    brepbndlib.Add(s, B)
    L = B.SquareExtent()**.5
    faces = collections.Counter(FACES.get(BRepAdaptor_Surface(topods.Face(F.FindKey(i + 1))).GetType(), "spline") for i in range(F.Size()))
    edges, far = collections.Counter(), 0.0
    for i in range(M.Size()):
        e = topods.Edge(M.FindKey(i + 1))
        near = [topods.Face(f) for f in M.FindFromIndex(i + 1)]
        if BRep_Tool.Degenerated(e) or any(BRep_Tool.IsClosed(e, f) for f in near):     # added by OCCT: marks at poles and tips, seams to a pole inside a face
            continue
        c = BRepAdaptor_Curve(e)
        edges[EDGES.get(c.GetType(), "spline")] += 1
        a, b = c.FirstParameter(), c.LastParameter()
        for f in near:
            S = BRep_Tool.Surface(f)
            w = ShapeAnalysis_Surface(S)
            for j in range(18):
                p = c.Value(a + (b - a) * (j + .37) / 18)
                d = w.Value(w.ValueOfUV(p, 1e-12)).Distance(p)
                if d > 1e-8 * L:                            # each projection can miss the nearest place of a spline surface: second, slow way
                    q = GeomAPI_ProjectPointOnSurf(p, S)
                    d = min(d, q.LowerDistance()) if q.NbPoints() else d
                far = max(far, d / L)
    good = far < 1e-8 and faces == r["faces"] and edges == r["edges"]
    bad, worst = bad + (not good), max(worst, far)
    print(f"{k:18s} {'ok ' if good else 'BAD'} distance {far:.1e} faces {dict(faces)} edges {dict(edges)} {time.time() - t:.1f} s" + ("" if good else f" structCAD {r['faces']} {r['edges']}"), flush=True)
print("failures:", bad, "largest distance: %.1e" % worst)
sys.exit(bad > 0)
