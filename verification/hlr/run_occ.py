"""OpenCASCADE side: HLRBRep_Algo and HLRBRep_PolyAlgo on the STEP files of run_sc.py. run_occ.py [part/parts]"""
import glob
import json
import os
import sys
import time
from multiprocessing import Process, Queue
from OCC.Core.BRepAdaptor import BRepAdaptor_Curve
from OCC.Core.BRepLib import breplib
from OCC.Core.BRepMesh import BRepMesh_IncrementalMesh
from OCC.Core.GCPnts import GCPnts_AbscissaPoint
from OCC.Core.HLRAlgo import HLRAlgo_Projector
from OCC.Core.HLRBRep import HLRBRep_Algo, HLRBRep_HLRToShape, HLRBRep_PolyAlgo, HLRBRep_PolyHLRToShape
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.TopAbs import TopAbs_EDGE
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopoDS import topods
from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pnt
here = os.path.dirname(os.path.abspath(__file__))
VIEWS = {"front": ((0, 1, 0), (0, 0, 1)), "top": ((0, 0, -1), (0, 1, 0)), "iso": ((-1, 1, -1), (0, 0, 1)), "low": ((.3, 1, -.1), (0, 0, 1)), "odd": ((-.62, .41, .37), (0, 0, 1))}
KINDS = {"vs": "VCompound", "vg": "Rg1LineVCompound", "vn": "RgNLineVCompound", "vo": "OutLineVCompound", "hs": "HCompound", "hg": "Rg1LineHCompound", "hn": "RgNLineHCompound", "ho": "OutLineHCompound"}


def length(c):
    if c is None or c.IsNull():
        return 0.0
    breplib.BuildCurves3d(c)
    e, L = TopExp_Explorer(c, TopAbs_EDGE), 0.0
    while e.More():
        L += GCPnts_AbscissaPoint.Length(BRepAdaptor_Curve(topods.Edge(e.Current())))
        e.Next()
    return L


def lines(c):
    out = []
    if c is None or c.IsNull():
        return out
    e = TopExp_Explorer(c, TopAbs_EDGE)
    while e.More():
        a = BRepAdaptor_Curve(topods.Edge(e.Current()))
        t0, t1 = a.FirstParameter(), a.LastParameter()
        out.append([(p.X(), p.Y()) for p in (a.Value(t0 + (t1 - t0) * i / 100) for i in range(101))])
        e.Next()
    return out


def one(path, v, q):
    r = STEPControl_Reader()
    r.ReadFile(path)
    r.TransferRoots()
    s = r.OneShape()
    breplib.EncodeRegularity(s, 1e-4)                       # STEP does not say which edges are smooth
    d, up = VIEWS[v]
    x = (up[1] * -d[2] - up[2] * -d[1], up[2] * -d[0] - up[0] * -d[2], up[0] * -d[1] - up[1] * -d[0])
    P = HLRAlgo_Projector(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(-d[0], -d[1], -d[2]), gp_Dir(*x)))
    t = time.perf_counter()
    A = HLRBRep_Algo()
    A.Add(s)
    A.Projector(P)
    A.Update()
    A.Hide()
    t = time.perf_counter() - t
    H = HLRBRep_HLRToShape(A)
    out = {k: length(getattr(H, f)()) for k, f in KINDS.items()}
    out["time"], out["lines"] = t, [q for k in ("vs", "vg", "vn", "vo") for q in lines(getattr(H, KINDS[k])())]
    t = time.perf_counter()                                 # the variant on triangles
    BRepMesh_IncrementalMesh(s, 1e-3, True, 0.2)
    B = HLRBRep_PolyAlgo()
    B.Load(s)
    B.Projector(P)
    B.Update()
    out["poly time"] = time.perf_counter() - t
    T = HLRBRep_PolyHLRToShape()
    T.Update(B)
    out["poly v"] = length(T.VCompound()) + length(T.OutLineVCompound())
    q.put(out)


if __name__ == "__main__":
    part, parts = map(int, (sys.argv[1] if len(sys.argv) > 1 else "1/1").split("/"))
    res = {}
    for j, p in enumerate(sorted(glob.glob(os.path.join(here, "out", "*.step")))):
        if j % parts != part - 1:
            continue
        name = os.path.basename(p)[:-5]
        res[name] = {}
        for v in VIEWS:                                     # each in a process of its own: OpenCASCADE can crash or not end
            q = Queue()
            w = Process(target=one, args=(p, v, q))
            w.start()
            try:
                res[name][v] = q.get(timeout=20)
            except Exception:
                res[name][v] = {"error": "no result within 20 s" if w.is_alive() else "crash"}
                w.terminate()
            w.join()
    json.dump(res, open(os.path.join(here, "out", f"occ{part}.json"), "w"))
