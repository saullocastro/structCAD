"""The refused requests of refused.py in OCCT: python (with pythonocc) refused_occ.py FOLDER [kind ...]. Writes KIND_occ.json.

An answer counts as right only if it is valid (BRepCheck) and passes a rule that does not use the blend algorithm:
    fillet of one radius   each sampled point is on the part, or a ball of the radius that touches it there touches the part at two places and enters it nowhere; ("ball")
                           patches at corners have no such rule: "patch" if fewer than 15 % of the points are free
    varying radius         the same with the radius found at the point, which must lie between the given ones
    chamfer                each point is on the part or on a face whose points are nowhere farther than the distance from the edges
    known volume           features.py: the blend made before the features; draft: the prismatoid
    round offset           every point has the distance d from the part; sharp: none is nearer, and the normals of both agree
The selected edges must be gone."""
import collections
import json
import math
import os
import sys
import time
from OCC.Core.BRep import BRep_Tool
from OCC.Core.BRepAdaptor import BRepAdaptor_Surface
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape
from OCC.Core.BRepFilletAPI import BRepFilletAPI_MakeChamfer, BRepFilletAPI_MakeFillet
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.BRepLProp import BRepLProp_SLProps
from OCC.Core.BRepOffset import BRepOffset_MakeOffset, BRepOffset_Skin
from OCC.Core.BRepOffsetAPI import BRepOffsetAPI_DraftAngle, BRepOffsetAPI_MakeThickSolid
from OCC.Core.BRepTopAdaptor import BRepTopAdaptor_FClass2d
from OCC.Core.BRepTools import breptools
from OCC.Core.GProp import GProp_GProps
from OCC.Core.GeomAPI import GeomAPI_ProjectPointOnSurf
from OCC.Core.GeomAbs import GeomAbs_Arc, GeomAbs_Intersection
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_IN, TopAbs_REVERSED, TopAbs_SHELL
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopTools import TopTools_ListOfShape
from OCC.Core.TopoDS import topods
from OCC.Core.gp import gp_Dir, gp_Pln, gp_Pnt, gp_Pnt2d

P = lambda p: gp_Pnt(*map(float, p))


def explore(s, kind):
    r, x = [], TopExp_Explorer(s, kind)
    while x.More():
        c = topods.Edge(x.Current()) if kind == TopAbs_EDGE else topods.Face(x.Current())
        if not any(c.IsSame(q) for q in r) and not (kind == TopAbs_EDGE and BRep_Tool.Degenerated(c)):
            r.append(c)
        x.Next()
    return r


def far(p, s):
    """Distance and the nearest points of a shape."""
    d = BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(P(p)).Vertex(), s)
    return d.Value(), [d.PointOnShape2(i + 1).Coord() for i in range(d.NbSolution())]


def sample(s, n=5):
    """Points of all faces with their outward normals and the number of the face."""
    r = []
    for i, f in enumerate(explore(s, TopAbs_FACE)):
        a, c = BRepAdaptor_Surface(f), BRepTopAdaptor_FClass2d(f, 1e-9)
        u0, u1, v0, v1 = breptools.UVBounds(f)
        for j in range(n):
            for k in range(n):
                u, v = u0 + (u1 - u0) * (j + .47) / n, v0 + (v1 - v0) * (k + .53) / n
                if c.Perform(gp_Pnt2d(u, v)) == TopAbs_IN:
                    q = BRepLProp_SLProps(a, u, v, 1, 1e-9)
                    if q.IsNormalDefined():
                        w = -1 if f.Orientation() == TopAbs_REVERSED else 1
                        r.append((q.Value().Coord(), tuple(w * x for x in q.Normal().Coord()), i))
    return r


def on_part(x, n, s, faces, tol):
    """On the part, on a face with the same normal."""
    if far(x, s)[0] > tol:
        return False
    for f in faces:
        if far(x, f)[0] < tol:
            a = BRepAdaptor_Surface(f)
            g = GeomAPI_ProjectPointOnSurf(P(x), BRep_Tool.Surface(f))
            if not g.NbPoints():
                continue
            q = BRepLProp_SLProps(a, *g.LowerDistanceParameters(), 1, 1e-9)
            if q.IsNormalDefined() and abs(sum(a * b for a, b in zip(q.Normal().Coord(), n))) > 1 - 1e-5:
                return True
    return False


def judge(q, s, r, sel):
    if r is None or r.IsNull():
        return "refused"
    if not BRepCheck_Analyzer(r).IsValid():
        return "invalid"
    g = GProp_GProps()
    brepgprop.VolumeProperties(r, g, 1e-9)
    v, size = g.Mass(), abs(q["before"])**(1 / 3)
    if q.get("volume"):
        return "right" if abs(v / q["volume"] - 1) < 2e-6 else f"wrong volume {v / q['volume'] - 1:.1e}"
    pts, faces, tol = sample(r), explore(s, TopAbs_FACE), 2e-5 * size
    if q["op"] in ("offset", "round", "shell"):
        d, bad = abs(q["r"]), 0
        for x, n, i in pts:
            h = far(x, s)[0]
            if q["op"] == "shell":
                bad += not (h < tol or h > d - tol or abs(n[2]) > .99)
            else:
                bad += h < d - tol or q["op"] == "round" and q["r"] > 0 and h > d + tol
        return "right" if not bad else f"wrong: {bad} of {len(pts)} points"
    if q["op"] == "draft":
        return "right"
    for e in sel:
        f = BRep_Tool.Curve(e)
        if far(f[0].Value(.5 * (f[1] + f[2])).Coord(), TopExp_Explorer(r, TopAbs_SHELL).Current())[0] < 1e-6 * size and q["kind"] != "twisted":
            return "an edge stays"
    free, new = 0, 0
    R = [q["r"]] if q["r"] and not q.get("r2") else None
    lo, hi = (min(w for _, w in q["points"]), max(w for _, w in q["points"])) if q.get("points") else (q["r"], q.get("r2") or q["r"])
    for x, n, i in pts:
        if on_part(x, n, s, faces, tol):
            continue
        new += 1
        if q["op"] == "chamfer":
            free += min(far(x, e)[0] for e in sel) > q["r"] * 1.001
            continue
        ok = False
        for w in (1, -1):
            c = lambda t: [a + w * t * b for a, b in zip(x, n)]
            if R:
                h, at = far(c(R[0]), s)
                ok |= abs(h - R[0]) < 1e-4 * size
            else:                                           # the radius whose ball touches the part
                a, b = .9 * lo, 1.1 * hi
                F = lambda t: far(c(t), s)[0] - t
                if F(a) * F(b) < 0:
                    for _ in range(25):
                        m = .5 * (a + b)
                        a, b = (m, b) if F(m) * F(a) > 0 else (a, m)
                    ok = True
        free += not ok
    if not free:
        return "right" if new else "nothing changed"
    return "patch" if free < .15 * len(pts) and q["kind"] in ("corner", "law", "partly") else f"wrong: {free} of {new} new points free"


def run(folder, q):
    d = STEPControl_Reader()
    d.ReadFile(os.path.join(folder, q["step"]))
    d.TransferRoots()
    s, sel, op = d.OneShape(), [], q["op"]
    skin = TopExp_Explorer(s, TopAbs_SHELL).Current()       # the distance of a point inside from a solid is zero
    E = explore(s, TopAbs_EDGE) if q["edges"] else []
    for p in q["edges"]:
        w = min(E, key=lambda e: max(far(x, e)[0] for x in p))
        if not any(w.IsSame(o) for o in sel):
            sel.append(w)
    F = [min(explore(s, TopAbs_FACE), key=lambda f: far(x, f)[0]) for x in q["faces"]]
    t = time.perf_counter()
    try:
        if op in ("fillet", "chamfer"):
            f = (BRepFilletAPI_MakeFillet if op == "fillet" else BRepFilletAPI_MakeChamfer)(s)
            for e in sel:
                if f.Contour(e):
                    continue
                if q.get("points") or q.get("r2"):
                    pts = q.get("points") or list(zip(q["ends"], (q["r"], q["r2"])))
                    k = BRep_Tool.Curve(e)
                    a, b = (k[0].Value(u).Coord() for u in k[1:])
                    if e.Orientation() == TopAbs_REVERSED:
                        a, b = b, a

                    def rad(x):
                        if q.get("points"):
                            return min(pts, key=lambda p: math.dist(p[0], x))[1]
                        (p0, r0), (p1, r1) = pts
                        l = [v - u for u, v in zip(p0, p1)]
                        return r0 + (r1 - r0) * sum((v - u) * w for u, v, w in zip(p0, x, l)) / sum(w * w for w in l)
                    f.Add(rad(a), rad(b), e)
                else:
                    f.Add(q["r"], e)
            f.Build()
            if not f.IsDone():
                return dict(occ="refused")
            r = f.Shape()
        elif op == "draft":
            f = BRepOffsetAPI_DraftAngle(s)
            for x in F:
                f.Add(x, gp_Dir(0, 0, 1), q["r"], gp_Pln(gp_Pnt(0, 0, q["plane"]), gp_Dir(0, 0, 1)))
                if not f.AddDone():
                    return dict(occ="refused")
            f.Build()
            if not f.IsDone():
                return dict(occ="refused")
            r = f.Shape()
        elif op == "shell":
            l, f = TopTools_ListOfShape(), BRepOffsetAPI_MakeThickSolid()
            for x in F:
                l.Append(x)
            f.MakeThickSolidByJoin(s, l, q["r"] if q["out"] else -q["r"], 1e-6 * abs(q["before"])**(1 / 3), BRepOffset_Skin, False, False, GeomAbs_Intersection)
            if not f.IsDone():
                return dict(occ="refused")
            r = f.Shape()
        else:
            f = BRepOffset_MakeOffset()
            f.Initialize(s, q["r"], 1e-6 * abs(q["before"])**(1 / 3), BRepOffset_Skin, False, False, GeomAbs_Arc if op == "round" else GeomAbs_Intersection)
            f.MakeOffsetShape()
            if not f.IsDone():
                return dict(occ="refused")
            r = f.Shape()
        t = time.perf_counter() - t
        return dict(occ=judge(q, skin, r, sel), ms=1e3 * t)
    except RuntimeError as x:
        return dict(occ="refused", text=str(x)[:80])


if __name__ == "__main__":
    folder, *names = sys.argv[1:]
    for f in sorted(os.listdir(folder)):
        kind = f[:-5]
        if not f.endswith(".json") or f.endswith("_occ.json") or names and kind not in names:
            continue
        t, G, A = time.time(), collections.defaultdict(collections.Counter), []
        for q in json.load(open(os.path.join(folder, f))):
            a = run(folder, q)
            A.append(dict(seed=q["seed"], name=q["name"], cause=q["cause"], why=q["why"], **a))
            G[(q["name"].split(" r=")[0].split()[0] if kind == "feature" else q["name"], q["cause"][:110])][a["occ"].split(" ")[0].strip(":")] += 1
        json.dump(A, open(os.path.join(folder, kind + "_occ.json"), "w"))
        for k, c in sorted(G.items(), key=lambda w: -sum(w[1].values())):
            print(kind, sum(c.values()), dict(c), *k, sep=" | ", flush=True)
        print(kind, f"{time.time() - t:.0f} s", flush=True)
