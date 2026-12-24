"""Reference side of models.py: OpenCASCADE reads the assembly with XDE (names, colours, layers, places of the parts), the assembly in IGES, and the shaded models
(glTF and OBJ); VRML is read by a small parser here. The triangles must have the box, area and volume of the shape, and normals that fit them (at the tip of a cone the mesher
allows a quarter turn per triangle, so up to 45 degrees there). The sheet of the assembly is open: no volume there."""
import json
import os
import re
import sys
import numpy as np
from OCC.Core.BRep import BRep_Tool
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.GProp import GProp_GProps
from OCC.Core.IGESControl import IGESControl_Reader
from OCC.Core.Message import Message_ProgressRange
from OCC.Core.Quantity import Quantity_Color, Quantity_TOC_sRGB
from OCC.Core.RWGltf import RWGltf_CafReader
from OCC.Core.RWObj import RWObj_CafReader
from OCC.Core.STEPCAFControl import STEPCAFControl_Reader
from OCC.Core.TCollection import TCollection_AsciiString
from OCC.Core.TDF import TDF_Label, TDF_LabelSequence
from OCC.Core.TDocStd import TDocStd_Document
from OCC.Core.TopAbs import TopAbs_FACE, TopAbs_SOLID
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopLoc import TopLoc_Location
from OCC.Core.TopoDS import topods
from OCC.Core.XCAFDoc import XCAFDoc_ColorGen, XCAFDoc_ColorSurf, XCAFDoc_ColorTool, XCAFDoc_DocumentTool, XCAFDoc_ShapeTool
d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "models")
ref, bad = json.load(open(f"{d}/ref.json")), 0


def say(ok, *t):
    global bad
    bad += not ok
    print("ok  " if ok else "FAIL", *t, flush=True)


def parts(s, kind):
    e, out = TopExp_Explorer(s, kind), []
    while e.More():
        out.append(e.Current())
        e.Next()
    return out


def props(s, solid):
    g = GProp_GProps()
    (brepgprop.VolumeProperties if solid else brepgprop.SurfaceProperties)(s, g, 1e-9)
    c = g.CentreOfMass()
    return g.Mass(), np.array([c.X(), c.Y(), c.Z()])


def places(s, r):
    """Largest distance of the bolts from their places."""
    c = [props(q, True)[1] for q in parts(s, TopAbs_SOLID)]
    return max(min(np.linalg.norm(np.array(b) - x) for x in c) for b in r)


R = ref["frame"]
for u, k in (("mm", 1.0), ("in", 25.4), ("m", 1000.0)):
    doc = TDocStd_Document("XmlXCAF")
    rd = STEPCAFControl_Reader()
    rd.SetColorMode(True), rd.SetNameMode(True), rd.SetLayerMode(True)
    say(rd.ReadFile(f"{d}/frame-{u}.step") == 1 and rd.Transfer(doc), f"XDE reads frame-{u}.step")
    st, ct, lt = (f(doc.Main()) for f in (XCAFDoc_DocumentTool.ShapeTool, XCAFDoc_DocumentTool.ColorTool, XCAFDoc_DocumentTool.LayerTool))
    free = TDF_LabelSequence()
    st.GetFreeShapes(free)
    s = XCAFDoc_ShapeTool.GetShape(free.Value(1))
    v, a = sum(props(q, True)[0] for q in parts(s, TopAbs_SOLID)), props(s, False)[0]
    e = max(abs(v / R["v"] / k**3 - 1), abs(a / R["a"] / k**2 - 1), places(s, np.array(R["bolts"]) * k) / k)
    say(free.Length() == 1 and len(parts(s, TopAbs_SOLID)) == R["solids"] and e < 1e-9, f"one assembly, {len(parts(s, TopAbs_SOLID))} solids; volume, area and places to {e:.1e}")
    if u != "mm":
        continue
    names, comps, colors = set(), [], {}

    def look(l):
        c = Quantity_Color()
        for t in (XCAFDoc_ColorSurf, XCAFDoc_ColorGen):
            if XCAFDoc_ColorTool.GetColor(l, t, c):
                return "#" + "".join(f"{round(255 * x):02x}" for x in c.Values(Quantity_TOC_sRGB))
        return None

    def walk(l):
        names.add(l.GetLabelName())
        q = TDF_LabelSequence()
        XCAFDoc_ShapeTool.GetComponents(l, q)
        for i in range(1, q.Length() + 1):
            comps.append(q.Value(i).GetLabelName())
            to = TDF_Label()
            XCAFDoc_ShapeTool.GetReferredShape(q.Value(i), to)
            walk(to)
        q = TDF_LabelSequence()
        XCAFDoc_ShapeTool.GetSubShapes(l, q)
        for i in range(0, q.Length() + 1):
            x = q.Value(i) if i else l
            if look(x):
                colors.setdefault(look(x), []).append(sum(1 for _ in parts(XCAFDoc_ShapeTool.GetShape(x), TopAbs_FACE)))
    walk(free.Value(1))
    say(set(R["products"]) <= names, "products", sorted(names))
    say(sorted(comps) == sorted(["plate", "pair", "left", "right", "Fl\u00e4che"]), "uses", comps)
    say(set(colors) == set(R["colors"].values()), "colours with the number of faces", colors)
    q = TDF_LabelSequence()
    lt.GetLayerLabels(q)
    n = set()
    for i in range(1, q.Length() + 1):
        n.add(q.Value(i).GetLabelName())
    say(set(R["layers"]) == n, "layers", sorted(n))
for u, k in (("mm", 1.0), ("in", 25.4), ("m", 1000.0)):
    r = IGESControl_Reader()
    r.ReadFile(f"{d}/frame-{u}.igs")
    r.TransferRoots()
    s = r.OneShape()
    v, a = sum(props(q, True)[0] for q in parts(s, TopAbs_SOLID)), props(s, False)[0]
    e = max(abs(v / R["v"] / k**3 - 1), abs(a / R["a"] / k**2 - 1), places(s, np.array(R["bolts"]) * k) / k)
    say(len(parts(s, TopAbs_SOLID)) == R["solids"] and e < 1e-9, f"frame-{u}.igs with subfigures: {len(parts(s, TopAbs_SOLID))} solids; volume, area and places to {e:.1e}")


def mesh(s):
    """Triangles (n, 3, 3) and normals of a shape read from a mesh file."""
    P, N = [], []
    for f in parts(s, TopAbs_FACE):
        l = TopLoc_Location()
        t = BRep_Tool.Triangulation(topods.Face(f), l)
        T = l.Transformation()
        X = [t.Node(i).Transformed(T) for i in range(1, t.NbNodes() + 1)]
        X = np.array([[p.X(), p.Y(), p.Z()] for p in X])
        W = [t.Normal(i).Transformed(T) for i in range(1, t.NbNodes() + 1)] if t.HasNormals() else []
        W = np.array([[p.X(), p.Y(), p.Z()] for p in W])
        I = np.array([t.Triangle(i).Get() for i in range(1, t.NbTriangles() + 1)]) - 1
        P.append(X[I])
        N.append(W[I])
    return np.concatenate(P), np.concatenate(N)


def vrml(path):
    """The part of VRML 97 that structCAD writes: DEF, USE, Transform, Group, IndexedFaceSet."""
    tok = re.findall(r"[\[\]{}]|[^\s,\[\]{}]+", re.sub(r"#.*", "", open(path).read()))
    defs, P, N = {}, [], []

    def value(i):
        """Value of a field: list, node or word(s)."""
        if tok[i] == "[":
            out, i = [], i + 1
            while tok[i] != "]":
                q, i = node(i) if tok[i][0].isalpha() else (float(tok[i]), i + 1)
                out.append(q)
            return out, i + 1
        if tok[i][0].isalpha() and tok[i] not in ("TRUE", "FALSE"):
            return node(i)
        out = []
        while tok[i] in ("TRUE", "FALSE") or re.match(r"[-+.\d]", tok[i]):
            out.append(tok[i])
            i += 1
        return out, i

    def node(i):
        if tok[i] == "USE":
            return defs[tok[i + 1]], i + 2
        key = None
        if tok[i] == "DEF":
            key, i = tok[i + 1], i + 2
        q, i = dict(kind=tok[i]), i + 2
        while tok[i] != "}":
            q[tok[i]], i = value(i + 1)
        if key:
            defs[key] = q
        return q, i + 1

    def walk(q, R, t):
        if q["kind"] == "Transform":
            x, y, z, a = map(float, q["rotation"])
            K = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
            t = t + R @ np.array(q["translation"], float)
            R = R @ (np.eye(3) + np.sin(a) * K + (1 - np.cos(a)) * K @ K)
        for c in q.get("children", []):
            walk(c, R, t)
        g = q.get("geometry")
        if g and g["kind"] == "IndexedFaceSet":
            X, W = (np.array(g[k][f]).reshape(-1, 3) for k, f in (("coord", "point"), ("normal", "vector")))
            P.append((X @ R.T + t)[np.array(g["coordIndex"], int).reshape(-1, 4)[:, :3]])
            N.append((W @ R.T)[np.array(g["normalIndex"], int).reshape(-1, 4)[:, :3]])
    walk(node(0)[0], np.eye(3), np.zeros(3))
    return np.concatenate(P), np.concatenate(N)


TURN = np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0]]) * 1e-3   # what the root node of glTF does: metres, y upwards
for k, r in ref["shaded"].items():
    for ext in ("glb", "gltf", "obj", "wrl"):
        if ext == "wrl":
            P, N = vrml(f"{d}/{k}.wrl")
        else:
            doc = TDocStd_Document("XmlXCAF")
            c = RWObj_CafReader() if ext == "obj" else RWGltf_CafReader()
            c.SetDocument(doc)
            if ext != "obj":                                # OCCT turns files to its own system by itself unless both are given
                c.SetSystemLengthUnit(1.0), c.SetFileLengthUnit(1.0)
            if not c.Perform(TCollection_AsciiString(f"{d}/{k}.{ext}"), Message_ProgressRange()):
                say(False, k, ext, "not read")
                continue
            P, N = mesh(c.SingleShape())
        got = np.array([P.min((0, 1)), P.max((0, 1))])
        want = np.array(r["box"])
        k3 = 1.0
        if ext in ("glb", "gltf"):
            turned = np.sort(want @ TURN.T, axis=0)
            if abs(got - turned).max() < abs(got - want * 1e-3).max():
                want = turned
            else:
                want = want * 1e-3
            k3 = 1e-3
        n = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
        A = np.linalg.norm(n, axis=1) / 2
        n = n / np.maximum(2 * A, 1e-300)[:, None]
        e = [abs(got - want).max() / k3 / r["size"], abs(A.sum() / k3**2 / r["a"] - 1), abs(np.einsum("ij,ij->", P[:, 0], np.cross(P[:, 1], P[:, 2])) / 6 / k3**3 / r["v"] - 1) if r["v"] else 0]
        turn = np.degrees(np.arccos(np.clip(np.einsum("ij,ikj->ik", n, N), -1, 1).min()))
        say(len(P) == r["triangles"] and e[0] < 1e-6 and max(e[1:]) < 1e-2 and turn < (50 if k == 'cone' else 20), f"{k:9s}{ext:5s}{len(P):6d} triangles, box {e[0]:.1e} area {e[1]:.1e} volume {e[2]:.1e} normals within {turn:.0f} degrees of the triangles")
print("failures:", bad)
sys.exit(bad > 0)
