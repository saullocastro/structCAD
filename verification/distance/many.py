"""Many points and many parts: structCAD and OCCT against closed formulas.

    python many.py sc DIR          (structCAD: writes DIR/plate.step)
    python many.py occ DIR         (OCCT: the same tasks)

1. Distances of 2000 random points from a plate with 12 holes.
2. Clearance of an assembly: n x n x n balls and upright rods, slightly out of place.
"""
import os
import sys
import time
import numpy as np


def parts(n):
    """Centres, radii and lengths (0: ball) of the parts."""
    rng = np.random.default_rng(4)
    X = np.array([(i, j, k) for i in range(n) for j in range(n) for k in range(n)], float)
    X += rng.uniform(-.03, .03, X.shape)
    return X, rng.uniform(.38, .47, len(X)), np.where(rng.random(len(X)) < .5, 0, .8)


def points():
    return np.random.default_rng(0).uniform((-1, -1, -1), (5, 4, 1.3), (2000, 3))


def exact_pair(x, r, h, y, s, k):
    """Distance of two parts."""
    q, z = np.hypot(*(x - y)[:2]), abs(x[2] - y[2])
    if not h and not k:
        return max(np.hypot(q, z) - r - s, 0)
    if h and k:
        return np.hypot(max(q - r - s, 0), max(z - (h + k) / 2, 0))
    return max(np.hypot(max(q - (r if h else s), 0), max(z - max(h, k) / 2, 0)) - (s if h else r), 0)


def exact_point(p):
    """Distance of a point from the boundary of the plate."""
    c = np.array([(.5 + i, .5 + j) for i in range(4) for j in range(3)])
    h, z = np.hypot(*(p[:2] - c).T).min(), max(0, p[2] - .3, -p[2])
    if h < .3:
        return np.hypot(.3 - h, z)
    out = np.maximum(0, np.maximum(-p[:2], p[:2] - (4, 3)))
    if out.any() or z:
        return np.sqrt(out @ out + z * z)
    return min(p[2], .3 - p[2], p[0], 4 - p[0], p[1], 3 - p[1], h - .3)


def errors(d):
    return f"largest error {max(abs(v - exact_point(p)) for p, v in zip(points(), d)):.1e}"


def judge(n, got):
    """Compares {(i, j): distance} of the pairs closer than 0.1 with the closed formulas."""
    P = list(zip(*parts(n)))
    want = {(i, j): v for i in range(len(P)) for j in range(i + 1, len(P)) if np.linalg.norm(P[i][0] - P[j][0]) < 2 and (v := exact_pair(*P[i], *P[j])) <= .1}
    return f"{len(got)} pairs closer than 0.1, right pairs: {set(got) == set(want)}, largest error {max(abs(got[k] - want[k]) for k in got if k in want):.1e}"


def sc_main(D):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
    import structcad as sc
    m = sc.Model()
    s = m.box(4, 3, .3)
    for i in range(4):
        for j in range(3):
            s = s - m.cylinder(.3, 1, origin=(.5 + i, .5 + j, -.3))
    s.export(os.path.join(D, "plate.step"))
    t = time.perf_counter()
    d = s.distances(points(), signed=False).value
    print(f"2000 points: {(time.perf_counter() - t) * 1e3:.1f} ms, {errors(d)}")
    for n in (5, 10):
        P = [m.cylinder(r, h, origin=x - (0, 0, h / 2)) if h else m.sphere(r, x) for x, r, h in zip(*parts(n))]
        t = time.perf_counter()
        c = m.clearance(P, .1)
        t = time.perf_counter() - t
        print(f"{len(P)} parts: {t * 1e3:.1f} ms, {judge(n, {(q.i, q.j): q.distance.value for q in c})}")


def occ_main(D):
    from OCC.Core.BRepBndLib import brepbndlib
    from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
    from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape
    from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeSphere
    from OCC.Core.Bnd import Bnd_Box
    from OCC.Core.STEPControl import STEPControl_Reader
    from OCC.Core.TopAbs import TopAbs_SHELL
    from OCC.Core.TopExp import TopExp_Explorer
    from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pnt
    r = STEPControl_Reader()
    r.ReadFile(os.path.join(D, "plate.step"))
    r.TransferRoots()
    s = TopExp_Explorer(r.OneShape(), TopAbs_SHELL).Current()       # the shell: points inside the solid would have the distance 0
    q = BRepExtrema_DistShapeShape()
    q.LoadS1(s)
    t, d = time.perf_counter(), []
    for x in points():
        q.LoadS2(BRepBuilderAPI_MakeVertex(gp_Pnt(*map(float, x))).Vertex())
        q.Perform()
        d.append(q.Value())
    print(f"2000 points: {(time.perf_counter() - t) * 1e3:.1f} ms, {errors(d)}")
    S, B = [], []
    for x, a, h in zip(*parts(5)):
        x, a, h = [float(y) for y in x], float(a), float(h)
        S.append(BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(x[0], x[1], x[2] - h / 2), gp_Dir(0, 0, 1)), a, h).Solid() if h else BRepPrimAPI_MakeSphere(gp_Pnt(*x), a).Solid())
        B.append(Bnd_Box())
        brepbndlib.AddOptimal(S[-1], B[-1])
        B[-1].Enlarge(.05)
    t, got = time.perf_counter(), {}
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            if not B[i].IsOut(B[j]):
                v = BRepExtrema_DistShapeShape(S[i], S[j]).Value()
                if v <= .1:
                    got[i, j] = v
    t = time.perf_counter() - t
    print(f"{len(S)} parts: {t * 1e3:.1f} ms, {judge(5, got)}")


if __name__ == "__main__":
    dict(sc=sc_main, occ=occ_main)[sys.argv[1]](sys.argv[2])
