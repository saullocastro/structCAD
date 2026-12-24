"""Areas of plane sections, two planes for each shape. With the Python of structCAD: areas, and the volumes of both halves against the whole;
with that of OpenCASCADE: BRepAlgoAPI_Common with a large face, on the STEP files of run_sc.py; then compared. sections.py [part/parts]"""
import json
import os
import sys
import time
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
part, parts = map(int, sys.argv[1].split("/")) if len(sys.argv) > 1 else (1, 1)
NORMALS = ((0.31, -0.47, 0.83), (0.0, 0.0, 1.0))
file = lambda who: os.path.join(here, "out", f"sections_{who}_{part}.json")


def plane(lo, hi, k):
    lo, hi = np.array(lo), np.array(hi)
    return (lo + (hi - lo) * (0.47, 0.53, 0.37)).tolist(), (np.array(NORMALS[k]) / np.linalg.norm(NORMALS[k])).tolist()


def structcad():
    from shapes import shapes
    out, bad = {}, 0
    for j, (name, f) in enumerate(shapes()):
        if j % parts != part - 1:
            continue
        s = f()
        if s.dim != 3:
            continue
        for k in (0, 1):
            p, n = plane(*s.bbox, k)
            t = time.perf_counter()
            try:
                a = s.section((p, n)).area
                t = time.perf_counter() - t
                v = [s.model._new("_half", s, tuple(p), tuple(q * c for c in n)).volume for q in (1, -1)]
                err = abs(sum(v) / s.volume - 1)
                if err > 1e-8:
                    bad += 1
                    print(f"HALVES {name} {k}: {err:.1e}")
            except Exception as e:
                bad, a = bad + 1, None
                print("ERROR", name, k, f"{type(e).__name__}: {str(e)[:150]}")
            out[f"{name}/{k}"] = (p, n, a, t)
    json.dump(out, open(file("sc"), "w"))
    print(f"{len(out)} sections, {bad} faults")


def occ():
    from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Common
    from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeFace
    from OCC.Core.BRepGProp import brepgprop
    from OCC.Core.GProp import GProp_GProps
    from OCC.Core.STEPControl import STEPControl_Reader
    from OCC.Core.gp import gp_Dir, gp_Pln, gp_Pnt
    mine, ratio, bad = json.load(open(file("sc"))), [], 0
    for key, (p, n, a, t) in mine.items():
        r = STEPControl_Reader()
        r.ReadFile(os.path.join(here, "out", key.rsplit("/", 1)[0] + ".step"))
        r.TransferRoots()
        s, L = r.OneShape(), 1e5
        t0 = time.perf_counter()
        c = BRepAlgoAPI_Common(s, BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(*p), gp_Dir(*n)), -L, L, -L, L).Face())
        t0 = time.perf_counter() - t0
        g = GProp_GProps()
        brepgprop.SurfaceProperties(c.Shape(), g, 1e-9)
        ratio.append((t, t0))
        if a is None or abs(g.Mass() - a) > 1e-6 * abs(a):
            bad += 1
            print(f"DIFFERS {key}: structCAD {a}, OCCT {g.Mass():.12g}")
    q = np.array(ratio) * 1e3
    print(f"{len(mine) - bad} of {len(mine)} areas agree to 1e-6; median time structCAD {np.median(q[:, 0]):.2f} ms, OCCT {np.median(q[:, 1]):.2f} ms")


try:
    import OCC  # noqa: F401
except ImportError:
    structcad()
else:
    occ()
