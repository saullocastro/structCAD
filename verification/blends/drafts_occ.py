"""The drafts written by drafts.py --out=directory, made by OCCT: python drafts_occ.py directory. OCCT drafts the faces that join a
wall smoothly with it, also those in one plane, so a solid with divided walls is cut at the neutral plane, and both parts are drafted."""
import glob
import json
import os
import sys
import time
from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Common
from OCC.Core.BRepAdaptor import BRepAdaptor_Surface
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeHalfSpace
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCC.Core.BRepOffsetAPI import BRepOffsetAPI_DraftAngle
from OCC.Core.GProp import GProp_GProps
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.TopAbs import TopAbs_FACE
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopoDS import topods
from OCC.Core.gp import gp_Dir, gp_Pln, gp_Pnt


def volume(s):
    g = GProp_GProps()
    brepgprop.VolumeProperties(s, g, 1e-10)
    return g.Mass()


def centre(f):
    g = GProp_GProps()
    brepgprop.SurfaceProperties(f, g)
    return g.CentreOfMass()


count = {}
for path in sorted(glob.glob(os.path.join(sys.argv[1], "*.json")), key=lambda x: int(os.path.basename(x)[:-5])):
    p, i = json.load(open(path)), os.path.basename(path)[:-5]
    r = STEPControl_Reader()
    r.ReadFile(path.replace(".json", ".step"))
    r.TransferRoots()
    s, q, c = r.OneShape(), p["q"], count.setdefault(p["kind"] + (", one wall" if p["whole"] else ", divided") + (", oblique plane" if p["sheet"] and any(p["q"]) else ""), [0, 0, 0, 0, []])
    c[0] += 1
    t, v, ok = time.perf_counter(), 0, True
    plane = gp_Pln(gp_Pnt(0, 0, p["z"]), gp_Dir(-q[0], -q[1], 1))
    try:
        for side in ([1] if p["whole"] else [1, -1]):
            b = s if p["whole"] else BRepAlgoAPI_Common(s, BRepPrimAPI_MakeHalfSpace(BRepBuilderAPI_MakeFace(plane).Face(), gp_Pnt(0, 0, 9 * side)).Solid()).Shape()
            d, x = BRepOffsetAPI_DraftAngle(b), TopExp_Explorer(b, TopAbs_FACE)
            while x.More():
                f = topods.Face(x.Current())
                x.Next()
                g = centre(f)
                flat = BRepAdaptor_Surface(f).GetType() == 0
                if flat and (p["kind"] == "hole" or min(abs(g.Z() - z) for z in (p["lo"], p["hi"], p["z"] + q[0] * g.X() + q[1] * g.Y())) < 1e-7):
                    continue
                d.Add(f, gp_Dir(0, 0, side), p["a"] if side > 0 else p["b"], plane)
                if not d.AddDone():
                    raise RuntimeError("the face is refused")
            d.Build()
            v += volume(d.Shape())
            ok = ok and BRepCheck_Analyzer(d.Shape()).IsValid()
    except RuntimeError:
        c[3] += 1
        continue
    c[4].append(time.perf_counter() - t)
    e = v / p["V"] - 1
    if ok and abs(e) < 1e-7:
        c[1] += 1
    else:
        c[2] += 1
        print(f"{i} {p['kind']}: OCCT valid {ok}, difference {e:.1e}, angles {p['a']:.3f} {p['b']:.3f}", flush=True)
for k, c in sorted(count.items()):
    print(f"{k:34s} {c[0]:3d} parts: {c[1]} equal, {c[2]} differ or invalid, {c[3]} not made" + (f", {1e3 * sorted(c[4])[len(c[4]) // 2]:.1f} ms" if c[4] else ""))
