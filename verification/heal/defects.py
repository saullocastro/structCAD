"""Shapes with known defects: found and healed by structCAD and by OCCT (BRepCheck, BOPAlgo, ShapeFix, sewing).

    python defects.py sc DIR         (structCAD: writes DIR/*.step and DIR/sc.json)
    python defects.py occ DIR        (OCCT: writes DIR/occ.json)
    python defects.py compare DIR

The expected kind of defect and the volume after healing are known in closed form.
"""
import json
import math
import os
import sys
import time

G = 1e-4                                                    # gap between the parts


def lids(m, g):
    """Faces of a 2 x 1 x 1 box, each by itself, with the lid g too high."""
    P = lambda *p: m.polygon(list(p))
    return [P((0, 0, 0), (2, 0, 0), (2, 1, 0), (0, 1, 0)), P((0, 0, 1 + g), (2, 0, 1 + g), (2, 1, 1 + g), (0, 1, 1 + g)), P((0, 0, 0), (2, 0, 0), (2, 0, 1), (0, 0, 1)),
            P((0, 1, 0), (2, 1, 0), (2, 1, 1), (0, 1, 1)), P((0, 0, 0), (0, 1, 0), (0, 1, 1), (0, 0, 1)), P((2, 0, 0), (2, 1, 0), (2, 1, 1), (2, 0, 1))]


def can(m, g):
    """Mantle and two disks of a cylinder with radius 1 and height 2, the upper disk g too high."""
    return [m.circle((0, 0, 0), 1).extrude(2), m.disk((0, 0, 0), 1), m.disk((0, 0, 2 + g), 1)]


def cases(m):
    """name, shape, kinds of defects at the tolerance 1e-6, tolerance of heal, volume after healing (None: stays a sheet or is not repaired)"""
    c = m.collect
    yield "box", m.box(2, 1, 1), set(), None, 2
    yield "box-faces", c(lids(m, 0)), {"unsewn edge"}, None, 2
    yield "box-gap", c(lids(m, G)), {"unsewn edge"}, 5 * G, 2 * (1 + G)
    yield "box-open", c(lids(m, 0)[1:]), {"unsewn edge"}, None, None
    yield "can", c(can(m, 0)), {"unsewn edge"}, None, 2 * math.pi
    yield "can-gap", c(can(m, G)), {"unsewn edge"}, 5 * G, (2 + G) * math.pi
    yield "T-edge", c([*lids(m, 0)[:1], *lids(m, 0)[2:], m.rect(.7, 1, origin=(0, 0, 1), xdir=(1, 0, 0)), m.rect(1.3, 1, origin=(.7, 0, 1), xdir=(1, 0, 0))]), {"unsewn edge"}, None, 2
    yield "tiny-edge", m.polygon([(0, 0, 0), (2, 0, 0), (2, 1, 0), (1e-7, 1, 0), (0, 1 - 1e-7, 0)]).extrude(1), {"tiny edge", "sliver face"}, 1e-6, 2
    yield "sliver", m.polygon([(0, 0, 0), (2, 0, 0), (2, 5e-7, 0), (0, 5e-7, 0)]), {"sliver face", "tiny edge", "unsewn edge"}, None, None
    yield "crossing-sheets", c([m.rect(2, 2), m.rect(2, 2, origin=(1, 1, -1), normal=(1, 0, 0), xdir=(0, 1, 0))]), {"faces cross"}, None, None
    yield "self-crossing-prism", m.wire(m.polyline([(0, 0, 0), (2, 0, 0), (2, 1, 0), (1, 1, 0), (1, -.5, 0)])).extrude(1), {"faces cross"}, None, None
    yield "ring-of-solids", m.box(3, 3, 1) - m.box(1, 1, 1, origin=(1, 1, 0)), set(), None, 8
    yield "hollow", m.box(4, 4, 4) - m.sphere(1, (2, 2, 2)), set(), None, 64 - 4 / 3 * math.pi


def sc_main(D):
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.join(here, "..", "..", "python"))
    import structcad as sc
    out = {}
    m = sc.Model()
    for n, s, want, tol, v in cases(m):
        s.export(os.path.join(D, n + ".step"))
        t = time.perf_counter()
        found = sorted({d.kind for d in s.check(1e-6)})
        t1 = time.perf_counter()
        h = s.heal(tol)
        t2 = time.perf_counter()
        out[n] = dict(found=found, ok=set(found) == want, t=t1 - t, th=t2 - t1, v=h.volume if h.solids else None, want=v, tol=tol, left=sorted({d.kind for d in h.check(1e-6)}))
    json.dump(out, open(os.path.join(D, "sc.json"), "w"))


def occ_main(D):
    from OCC.Core.BOPAlgo import BOPAlgo_ArgumentAnalyzer
    from OCC.Core.BRep import BRep_Tool
    from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeSolid, BRepBuilderAPI_Sewing
    from OCC.Core.BRepCheck import BRepCheck_Analyzer
    from OCC.Core.BRepGProp import brepgprop
    from OCC.Core.GProp import GProp_GProps
    from OCC.Core.STEPControl import STEPControl_Reader
    from OCC.Core.ShapeFix import ShapeFix_Shape, ShapeFix_Solid
    from OCC.Core.TopAbs import TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID
    from OCC.Core.TopExp import TopExp_Explorer
    from OCC.Core.TopoDS import topods
    out = {}
    for n, q in json.load(open(os.path.join(D, "sc.json"))).items():
        r = STEPControl_Reader()
        r.ReadFile(os.path.join(D, n + ".step"))
        r.TransferRoots()
        s = r.OneShape()
        t = time.perf_counter()
        valid = bool(BRepCheck_Analyzer(s).IsValid())
        a = BOPAlgo_ArgumentAnalyzer()
        a.SetShape1(s)
        a.SetRunParallel(False)
        a.SetArgumentTypeMode(True)
        a.SetSelfInterMode(True)
        a.SetSmallEdgeMode(True)
        a.Perform()
        t1 = time.perf_counter()
        fix = ShapeFix_Shape(s)
        if q["tol"]:
            fix.SetPrecision(q["tol"])
        fix.Perform()
        sew = BRepBuilderAPI_Sewing(q["tol"] or 1e-6)
        x = TopExp_Explorer(fix.Shape(), TopAbs_FACE)
        while x.More():
            sew.Add(x.Current())
            x.Next()
        sew.Perform()
        shells, x = [], TopExp_Explorer(sew.SewedShape(), TopAbs_SHELL)
        while x.More():
            shells.append(topods.Shell(x.Current()))
            x.Next()
        v, k = 0.0, 0
        for sh in shells:
            if BRep_Tool.IsClosed(sh):                      # the flag Closed() can be missing
                f = ShapeFix_Solid()
                b = f.SolidFromShell(sh)
                g = GProp_GProps()
                brepgprop.VolumeProperties(b, g, 1e-10)
                v = max(v, abs(g.Mass())) if k == 0 else abs(abs(v) - abs(g.Mass()))
                k += 1
        out[n] = dict(valid=valid and not a.HasFaulty(), t=t1 - t, th=time.perf_counter() - t1, v=v if k else None)
    json.dump(out, open(os.path.join(D, "occ.json"), "w"))


def compare(D):
    a, b = (json.load(open(os.path.join(D, f))) for f in ("sc.json", "occ.json"))
    f = lambda v, w: "sheet   " if v is None else f"{v - w:+8.1e}" if w is not None else f"{v:8.5f}"
    print("volumes after healing: difference from the closed formula; times: check, heal in ms")
    bad = 0
    for n, s in a.items():
        o, w = b[n], s["want"]
        good = s["ok"] and (s["v"] is None) == (w is None) and (w is None or abs(s["v"] - w) < 1e-6 * w)
        bad += not good
        print(f"{'ok  ' if good else 'FAIL'} {n:20s} structCAD {f(s['v'], w)} {s['t'] * 1e3:6.1f} {s['th'] * 1e3:6.1f}  found {', '.join(s['found']) or 'nothing':32s} after {', '.join(s['left']) or 'nothing':14s} | OCCT {'valid ' if o['valid'] else 'faulty'} {f(o['v'], w)} {o['t'] * 1e3:6.1f} {o['th'] * 1e3:6.1f}")
    sys.exit(bad > 0)


if __name__ == "__main__":
    dict(sc=sc_main, occ=occ_main, compare=compare)[sys.argv[1]](sys.argv[2])
