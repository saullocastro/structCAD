"""What are the lines that only OpenCASCADE draws? For the views that differ: the class it gives them, their distance to the edges of the STEP file,
and the angle between the normals of the faces along the nearest edge. extra.py [part/parts], after compare.py,
with the Python of OpenCASCADE."""
import json
import os
import sys
import numpy as np
from OCC.Core.BRep import BRep_Tool
from OCC.Core.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCC.Core.GeomAPI import GeomAPI_ProjectPointOnSurf
from OCC.Core.GeomLProp import GeomLProp_SLProps
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.TopAbs import TopAbs_EDGE, TopAbs_FACE
from OCC.Core.TopExp import topexp
from OCC.Core.TopTools import TopTools_IndexedDataMapOfShapeListOfShape
from OCC.Core.TopoDS import topods
from OCC.Core.gp import gp_Pnt
from run_occ import VIEWS
here = os.path.dirname(os.path.abspath(__file__))
part, parts = map(int, (sys.argv[1] if len(sys.argv) > 1 else "1/1").split("/"))


def edges(path):
    """Points of every edge and the largest angle between the normals of its two faces (nan: free)."""
    r = STEPControl_Reader()
    r.ReadFile(path)
    r.TransferRoots()
    M = TopTools_IndexedDataMapOfShapeListOfShape()
    topexp.MapShapesAndAncestors(r.OneShape(), TopAbs_EDGE, TopAbs_FACE, M)
    out = []
    for i in range(1, M.Size() + 1):
        e = topods.Edge(M.FindKey(i))
        if BRep_Tool.Degenerated(e):
            continue
        c = BRepAdaptor_Curve(e)
        t = np.linspace(c.FirstParameter(), c.LastParameter(), 201)
        P = np.array([[f(c.Value(x)) for f in (gp_Pnt.X, gp_Pnt.Y, gp_Pnt.Z)] for x in t])
        F = [topods.Face(f) for f in M.FindFromIndex(i)]
        ang = 0.0
        for x in t[30:-1:50]:
            N = []
            for f in F:
                S = BRep_Tool.Surface(f)
                q = GeomAPI_ProjectPointOnSurf(c.Value(x), S)
                g = GeomLProp_SLProps(S, *q.LowerDistanceParameters(), 1, 1e-9)
                N.append(g.Normal())
            if len(N) == 2:
                a = N[0].Angle(N[1])
                ang = max(ang, min(a, np.pi - a))
        out.append((P, ang if len(F) == 2 else np.nan))
    return out


differ, files = json.load(open(f"{here}/out/differ.json")), {}
for k, v, far in differ:
    files.setdefault(k, []).append((v, np.array(far)))
for j, (k, views) in enumerate(files.items()):
    if j % parts != part - 1:
        continue
    E = edges(f"{here}/out/{k}.step")
    z = np.linalg.norm(np.ptp(np.concatenate([P for P, _ in E]), axis=0))
    for v, far in views:
        if not len(far):
            print(f"{k:26s} {v:6s} no line of its own")
            continue
        d, up = (np.array(q, float) for q in VIEWS[v])
        w = -d / np.linalg.norm(d)
        X = np.cross(up, w)
        X /= np.linalg.norm(X)
        Y = np.cross(w, X)
        far = far[:: 1 + len(far) // 400]
        D = np.array([np.linalg.norm(far[:, None] - np.stack([P @ X, P @ Y], 1)[None], axis=2).min(1) for P, _ in E])
        i, on = D.argmin(0), D.min(0) < 5e-3 * z
        print(f"{k:26s} {v:6s} {on.mean():6.1%} on edges of the file; largest angle between the faces there {max((E[q][1] for q in set(i[on])), default=0):.1e}")
