"""Time of a plate with n x n holes seen from the top, obliquely and from the front, structCAD or OpenCASCADE, whichever this Python has. speed.py [n ..]"""
import os
import sys
import time
here = os.path.dirname(os.path.abspath(__file__))
N = [int(a) for a in sys.argv[1:]] or [5, 10, 20]
os.makedirs(os.path.join(here, "out"), exist_ok=True)
try:
    from run_occ import VIEWS, HLRAlgo_Projector, HLRBRep_Algo, STEPControl_Reader, gp_Ax2, gp_Dir, gp_Pnt

    def load(n):
        r = STEPControl_Reader()
        r.ReadFile(f"{here}/out/holes{n}.stp")
        r.TransferRoots()
        return r.OneShape()

    def draw(s, d, up):
        x = (up[1] * -d[2] - up[2] * -d[1], up[2] * -d[0] - up[0] * -d[2], up[0] * -d[1] - up[1] * -d[0])
        A = HLRBRep_Algo()
        A.Add(s)
        A.Projector(HLRAlgo_Projector(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(-d[0], -d[1], -d[2]), gp_Dir(*x))))
        A.Update()
        A.Hide()
        return ""
    who = "OCCT"
except ImportError:
    from shapes import VIEWS, sc
    from structcad import _core
    who = "structCAD"

    def load(n):
        m = sc.Model()
        s = m.box(n, n, .5) - m.fuse([m.cylinder(.3, .5, origin=(i + .5, j + .5, 0)) for i in range(n) for j in range(n)])
        s.export(f"{here}/out/holes{n}.stp")
        return s

    def draw(s, d, up):
        D = _core.Drawn([(s.model._m, s._b, [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])], d, up, (0, 0, 0), None, 1e-4, False)
        return f"{len(D.pieces())} pieces, {D.rays} rays"
for n in N:
    t = time.perf_counter()
    s = load(n)
    print(f"{who} {n * n} holes: made or read in {time.perf_counter() - t:.2f} s", flush=True)
    for v in ("top", "iso", "front"):
        t = time.perf_counter()
        r = draw(s, *VIEWS[v])
        print(f"   {v:6s} {1e3 * (time.perf_counter() - t):8.0f} ms  {r}", flush=True)
