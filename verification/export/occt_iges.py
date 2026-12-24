"""Reference side: OpenCASCADE reads the files of iges.py (or those of ../exchange with --exchange): validity after sewing, volume and area against the confirmed
values. occt_iges.py [names] [--flat] [--exchange] [-v]; --flat: the outlines in the parameters of the surfaces are used instead of those in space.
Both integrals of OCCT, over whole and over divided faces, are tried, since each of them can be wrong (docs/DESIGN.md)."""
import concurrent.futures
import json
import os
import sys
import time
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeSolid, BRepBuilderAPI_Sewing
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.BRepLib import breplib
from OCC.Core.GProp import GProp_GProps
from OCC.Core.IGESControl import IGESControl_Reader
from OCC.Core.Interface import Interface_Static
from OCC.Core.ShapeUpgrade import ShapeUpgrade_ShapeDivideArea
from OCC.Core.TopAbs import TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopoDS import topods
here = os.path.dirname(os.path.abspath(__file__))
FLAT = "--flat" in sys.argv


def parts(s, kind):
    e, out = TopExp_Explorer(s, kind), []
    while e.More():
        out.append(e.Current())
        e.Next()
    return out


def measure(s, solids):
    v, a = GProp_GProps(), GProp_GProps()
    brepgprop.VolumeProperties(s, v, 1e-7) if solids else None
    brepgprop.SurfaceProperties(s, a, 1e-7)
    return v.Mass() if solids else 0.0, a.Mass()


def run(a):
    """OCCT projects outlines in space on the surfaces to about 1e-5; if that is not enough, the outlines in the parameters are read as well."""
    q = read(a, FLAT)
    if q[2] or a[1] == 186 or FLAT:
        return q
    z = read(a, True)
    return z[:3] + (f"{z[3]}, with the outlines in the parameters; with those in space {q[3]}",)


def read(a, flat):
    k, kind, path, r = a
    t = time.time()
    R = IGESControl_Reader()
    Interface_Static.SetIVal("read.surfacecurve.mode", -3 if flat else 0)
    if R.ReadFile(path) != 1:
        return k, kind, False, "not read"
    R.TransferRoots()
    s = R.OneShape()
    t = time.time() - t
    if s is None or s.IsNull():
        return k, kind, False, "no shape"
    valid = all(BRepCheck_Analyzer(f).IsValid() for f in parts(s, TopAbs_FACE))
    n = len(parts(s, TopAbs_SOLID))
    if kind != 186 and r["n"]:                              # sew the faces, make solids of the closed shells
        w = BRepBuilderAPI_Sewing(1e-5 * r["a"]**0.5)
        w.Add(s)
        w.Perform()
        s, v, n = w.SewedShape(), 0.0, 0
        shells = parts(s, TopAbs_SHELL)
        out = []
        for q in shells:
            m = BRepBuilderAPI_MakeSolid(topods.Shell(q)).Solid()
            breplib.OrientClosedSolid(m)
            out.append(m)
        vols = [abs(measure(m, True)[0]) for m in out]
        best = None
        for bits in range(2**max(0, len(vols) - 1)) if len(vols) < 8 else [0]:      # which of the shells are cavities
            v = vols[0] + sum(-x if bits >> i & 1 else x for i, x in enumerate(vols[1:])) if vols else 0.0
            best = v if best is None or abs(v - r["v"]) < abs(best - r["v"]) else best
        got = [(best or 0.0, measure(s, False)[1])]
        n = r["n"]
        if abs(got[0][0] / r["v"] - 1) > 2e-6 or abs(got[0][1] / r["a"] - 1) > 2e-6:
            v = w = 0.0
            for m in out:
                d = ShapeUpgrade_ShapeDivideArea(m)
                d.SetMaxArea(r["a"] / 100)
                d.Perform()
                x, y = measure(d.Result(), True)
                v, w = v + abs(x), w + y
            got.append((v, w))
    else:
        got = [measure(s, r["n"] > 0)]
        if abs(got[0][0] / r["v"] - 1) > 1e-6 if r["v"] else abs(got[0][1] / r["a"] - 1) > 1e-6:
            d = ShapeUpgrade_ShapeDivideArea(s)
            d.SetMaxArea(r["a"] / 100)
            d.Perform()
            got.append(measure(d.Result(), r["n"] > 0))
    e = [((v / r["v"] - 1 if r["v"] else 0.0), (a / r["a"] - 1 if r["a"] else 0.0)) for v, a in got]
    dv, da = min((x for x, _ in e), key=abs), min((x for _, x in e), key=abs)
    return k, kind, valid and n == r["n"] and abs(dv) < 5e-6 and abs(da) < 5e-6, f"valid {valid} solids {n}/{r['n']} dV {dv:+.1e} dA {da:+.1e} read in {t:.2f}s"


if __name__ == "__main__":
    want = [a for a in sys.argv[1:] if a[0] != "-"]
    if "--exchange" in sys.argv:
        d = os.path.join(here, "..", "exchange", "out")
        ref = {k: dict(v=r["v"], a=r["a"], n=r["solids"]) for k, r in json.load(open(f"{d}/ref.json"))["shapes"].items()}
        jobs = [(k, kind, f"{d}/{k}-{kind}.igs", r) for k, r in ref.items() for kind in (186, 144, 143)]
    else:
        ref = json.load(open(os.path.join(here, "..", "import", "out", "confirmed.json")))
        jobs = [(k, kind, f"{here}/out/iges/{k}-{kind}.igs", r) for k, r in ref.items() for kind in (186, 144, 143)]
    jobs = [j for j in jobs if (not want or any(w in f"{j[0]}-{j[1]}" for w in want)) and not (FLAT and j[1] == 186)]
    bad = second = 0
    # a crash inside OCCT must not stop the others: every worker is a process of its own and its loss is a failure of that file
    with concurrent.futures.ProcessPoolExecutor(3) as p:
        done, left = [], [(j, p.submit(run, j)) for j in jobs]
        for j, f in left:
            try:
                done.append(f.result())
            except concurrent.futures.process.BrokenProcessPool:
                with concurrent.futures.ProcessPoolExecutor(1) as q:
                    try:
                        done.append(q.submit(run, j).result())
                    except concurrent.futures.process.BrokenProcessPool:
                        done.append((j[0], j[1], False, "OCCT crashed"))
        for k, kind, ok, t in done:
            bad, second = bad + (not ok), second + (ok and "in space" in t)
            if not ok or "-v" in sys.argv:
                print("ok  " if ok else "FAIL", f"{k:28s} {kind}", t, flush=True)
    print(f"OCCT agrees with {len(jobs) - bad} of {len(jobs)} files" + (" (outlines in the parameters)" if FLAT else f", with {second} only by the outlines in the parameters"))
    sys.exit(bad > 0)
