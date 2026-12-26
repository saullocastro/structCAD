"""What OCCT makes of the requests that structCAD refuses, by the rule of rule.py: python rule_occ.py FOLDER (made by rule.py --save=FOLDER). OCCT is right if its check finds nothing, the
result is a solid and at most one of the points farther than 0.06 from its surface is on the wrong side."""
import collections
import glob
import json
import os
import re
import sys

from OCC.Core.BRep import BRep_Tool
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepClass3d import BRepClass3d_SolidClassifier
from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.BRepOffset import BRepOffset_MakeOffset, BRepOffset_Skin
from OCC.Core.BRepOffsetAPI import BRepOffsetAPI_MakeThickSolid
from OCC.Core.GeomAbs import GeomAbs_Arc, GeomAbs_Intersection
from OCC.Core.gp import gp_Pnt
from OCC.Core.GProp import GProp_GProps
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.TopAbs import TopAbs_FACE, TopAbs_IN, TopAbs_SHELL
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopTools import TopTools_ListOfShape


def explore(s, kind):
    x, r = TopExp_Explorer(s, kind), []
    while x.More():
        r.append(x.Current())
        x.Next()
    return r


def away(x, s):
    return BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*x)).Vertex(), s).Value()


def make(s, q, full):
    if q["kind"] == "shell":
        l, f = TopTools_ListOfShape(), BRepOffsetAPI_MakeThickSolid()
        for x in q["faces"]:
            l.Append(min(explore(s, TopAbs_FACE), key=lambda w: away(x, w)))
        f.MakeThickSolidByJoin(s, l, q["d"], 1e-5, BRepOffset_Skin, full, False, GeomAbs_Intersection)
    else:
        f = BRepOffset_MakeOffset()
        f.Initialize(s, q["d"], 1e-5, BRepOffset_Skin, full, False, GeomAbs_Intersection if q["sharp"] else GeomAbs_Arc)
        f.MakeOffsetShape()
    return f.Shape() if f.IsDone() else None


def judge(r, q):
    if r is None or r.IsNull() or not explore(r, TopAbs_SHELL):
        return "refused"
    if not BRepCheck_Analyzer(r).IsValid():
        return "invalid"
    g, wrong, skin = GProp_GProps(), 0, explore(r, TopAbs_SHELL)
    brepgprop.VolumeProperties(r, g, 1e-6)
    c = BRepClass3d_SolidClassifier(r)
    for x, want in zip(q["x"], q["inside"]):
        c.Perform(gp_Pnt(*x), 1e-7)
        wrong += (c.State() == TopAbs_IN) != bool(want) and min(away(x, k) for k in skin) > .06
        if wrong > 1:
            return "wrong"
    return "right" if g.Mass() > 0 else "wrong"


if __name__ == "__main__":
    G = collections.defaultdict(collections.Counter)
    for f in sorted(glob.glob(os.path.join(sys.argv[1], "*.json")), key=lambda f: int(os.path.basename(f)[:-5])):
        q, a = json.load(open(f)), "refused"
        d = STEPControl_Reader()
        d.ReadFile(f[:-4] + "step")
        d.TransferRoots()
        for full in (False, True):                          # its option for complete intersection
            try:
                b = judge(make(d.OneShape(), q, full), q)
            except (RuntimeError, KeyError, ValueError):       # what its errors become in Python
                b = "refused"
            a = b if a != "right" else a
        G[re.sub(r"\([^()]*\)|[-\d.e]+", "#", q["why"])[:110]][a] += 1
        print(q["seed"], a, q["name"], q["why"][:160], sep=" | ", flush=True)
    for k, c in sorted(G.items(), key=lambda w: -sum(w[1].values())):
        print(sum(c.values()), dict(c), k, sep=" | ")
    print("all", dict(sum(G.values(), collections.Counter())))
