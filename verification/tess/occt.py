"""OCCT's BRepMesh on STEP files: time, number of triangles and measured deflection. occt.py deflection/size angle file ... -> json lines"""
import json
import os
import sys
import time
import numpy as np
from OCC.Core.BRep import BRep_Tool
from OCC.Core.BRepAdaptor import BRepAdaptor_Surface
from OCC.Core.BRepMesh import BRepMesh_IncrementalMesh
from OCC.Core.BRepTools import breptools
from OCC.Core.Bnd import Bnd_Box
from OCC.Core.BRepBndLib import brepbndlib
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.TopAbs import TopAbs_FACE
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopLoc import TopLoc_Location
from OCC.Core.TopoDS import topods
rel, angle = float(sys.argv[1]), float(sys.argv[2])
for path in sys.argv[3:]:
    r = STEPControl_Reader()
    r.ReadFile(path)
    r.TransferRoots()
    s, b = r.OneShape(), Bnd_Box()
    brepbndlib.AddOptimal(s, b, False, False)
    size = b.SquareExtent()**.5
    best = 1e9
    for _ in range(5):
        breptools.Clean(s)
        t = time.perf_counter()
        BRepMesh_IncrementalMesh(s, rel * size, False, angle, False)
        best = min(best, time.perf_counter() - t)
        if best > 1:
            break
    n, dev, ex = 0, 0, TopExp_Explorer(s, TopAbs_FACE)
    while ex.More():
        f = topods.Face(ex.Current())
        ex.Next()
        L = TopLoc_Location()
        T = BRep_Tool.Triangulation(f, L)
        if T is None:
            continue
        S = BRepAdaptor_Surface(f)
        n += T.NbTriangles()
        if S.GetType() == 0 or not T.HasUVNodes():
            continue
        if S.GetType() == 2:
            apex, axis = np.array(S.Cone().Apex().Coord()), np.array(S.Cone().Axis().Direction().Coord())
        step = max(1, T.NbTriangles() // 300)               # distance of the surface points at the middles and sides from the plane of the triangle
        for i in range(1, T.NbTriangles() + 1, step):
            v = T.Triangle(i).Get()
            P, U = [np.array(T.Node(j).Transformed(L.Transformation()).Coord()) for j in v], [T.UVNode(j) for j in v]
            N = np.cross(P[1] - P[0], P[2] - P[0])
            if np.linalg.norm(N) < 1e-14 * size**2:
                continue
            N /= np.linalg.norm(N)
            for w in ((1 / 3, 1 / 3, 1 / 3), (.5, .5, 0), (0, .5, .5), (.5, 0, .5), (.6, .2, .2), (.2, .6, .2), (.2, .2, .6)):
                if S.GetType() == 2:                         # the tip of a cone has no place of its own in (u, v): distance from the cone itself
                    a, c = (np.array(w) @ P) - apex, S.Cone().SemiAngle()
                    h = abs(a @ axis)
                    dev = max(dev, abs(h * np.sin(abs(c)) - np.linalg.norm(a - (a @ axis) * axis) * np.cos(c)))
                    continue
                if S.GetType() == 3:                         # nor has the pole of a sphere
                    dev = max(dev, abs(np.linalg.norm(np.array(w) @ P - np.array(S.Sphere().Location().Coord())) - S.Sphere().Radius()))
                    continue
                q = S.Value(sum(a * z.X() for a, z in zip(w, U)), sum(a * z.Y() for a, z in zip(w, U)))
                dev = max(dev, abs((np.array(q.Coord()) - P[0]) @ N))
    print(json.dumps(dict(name=os.path.basename(path)[:-5], size=size, ms=1e3 * best, n=n, dev=dev / (rel * size))), flush=True)
