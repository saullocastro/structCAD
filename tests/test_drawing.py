"""Projections, sections and drawings against closed formulas, rays, finite differences and the files read back; OCCT: verification/hlr."""
import math
import os
import re
import sys
import xml.etree.ElementTree as ET
import zlib
from math import cos, pi, sin, sqrt
import numpy as np
import pytest
import structcad as sc
from structcad.drawing import Projection

near = lambda a, b, tol=1e-9: abs(a - b) <= tol * max(1, abs(b))
WAYS = {"iso": ((-1, 1, -1), None), "low": ((-1, -.35, -.2), None), "eye": ((-.9, -.7, -.5), 11.)}


def lengths(p):
    return [p.length(k, v) for v in (True, False) for k in ("sharp", "smooth", "outline")]


# -- known drawings
def test_box():
    m = sc.Model(a=3.0)
    b = m.box(m["a"], 2, 1)
    p = b.project("front")
    assert near(p.length(), 8) and p.length(visible=False) == 0                          # what is behind lies on the same lines
    p = b.project("iso")
    k = sqrt(2 / 3)                                                                      # all three axes are shortened alike
    assert near(p.length(), 3 * k * 6) and near(p.length(visible=False), k * 6)
    assert near(p.rebuild(a=4.0).length(), 3 * k * 7) and near(p.length(), 18 * k)


def test_named_views():
    b = sc.Model().box(1, 2, 3)
    at = dict(front=(1, 3), rear=(-1, 3), right=(2, 3), left=(-2, 3), top=(1, 2), bottom=(1, -2))
    for n, q in at.items():
        assert np.allclose(b.project(n).image([1, 2, 3]), [q], atol=1e-15), n
        lo, hi = b.project(n).bbox
        assert np.allclose(np.abs(hi - lo), np.abs(q))


def test_sphere():
    m = sc.Model(r=2.0, f=9.0)
    p = m.sphere(m["r"]).project((1, 2, 3))
    assert [c.kind for c in p.curves] == ["outline"] * len(p.curves) and near(p.length(), 4 * pi)
    p = m.sphere(m["r"]).project((1, 2, 3), perspective=m["f"])                          # tangent cone from the eye
    R = lambda r, f: r * f / sqrt(f * f - r * r)
    assert near(p.length(), 2 * pi * R(2, 9))
    for c in p.curves:
        x, g = c.point_at([0, .3, 1]), c.gradient_at([0, .3, 1])
        u = x / np.linalg.norm(x, axis=1)[:, None]
        assert np.allclose(np.einsum("ni,nik->nk", u, g), [[(9 / sqrt(77))**3, -8 / sqrt(77)**3]], atol=1e-12)


def test_torus():
    t = sc.Model().torus(2, .5)
    assert near(t.project("front").length("outline"), 8 + pi)
    assert near(t.project("top").length("outline"), 2 * pi * (2.5 + 1.5))
    p = t.project((0, 1, -.35))                                                          # the hole is seen through; its outline has four cusps
    assert sum(2 in c._ends for c in p.curves) >= 4 and p.length("outline", False) > 0
    top = max(np.abs(c.point_at(np.linspace(0, 1, 9))[:, 1]).max() for c in p.select("outline"))
    assert near(top, 2 * sin(math.atan(.35)) + .5)
    u = np.linspace(0, 2 * pi, 200001)                                                   # outer outline: parallel curve of the ellipse of the centre circle
    e = 2 * np.stack([np.cos(u), sin(math.atan(.35)) * np.sin(u)], 1)
    outer = [c for c in p.select("outline") if abs(c.point_at(0)[0, 0]) > 2.4]
    assert near(sum(c.length for c in outer), np.linalg.norm(np.diff(e, axis=0), axis=1).sum() + 2 * pi * .5, 1e-8)


def test_outlines_that_cross():
    """Seen along its plane, the top circle of a torus is an outline and meets the outline of the tube."""
    p = sc.Model().torus(9, 3).project("front")
    s = np.array([0, 1e-6, .5, 1 - 1e-6, 1])
    for c in p.curves:
        assert np.abs(c.tangent_at(s)).max() < 100
        assert np.allclose(c.tangent_at([0, 1]), c.tangent_at([1e-3, 1 - 1e-3]), atol=.2)


def test_classes():
    m = sc.Model()
    b = m.box(4, 3, 2).fillet(.5, lambda e: abs(e.point_at(.5)[0] - 4) < 1e-9 and abs(e.tangent[2]) > .9)
    p = b.project("front")
    assert near(p.length("smooth"), 2) and near(p.length("outline"), 2) and near(p.length("sharp"), 4 + 4 + 2)
    assert not m.cylinder(1, 2).project("iso").select("seam") and m.cylinder(1, 2).project("iso", seams=True).select("seam")
    with pytest.raises(ValueError, match="unknown kind"):
        p.select("dashed")


# -- hard cases
def test_edges_end_on_and_coincident():
    m = sc.Model()
    s = m.box(1, 1, 1) + m.box(1, 1, 1, origin=(0, 1, 0))                                # the edge between them lies in a face
    p = s.project("front")
    assert near(p.length(), 4) and p.length(visible=False) == 0
    a = sc.Assembly().add(m.box(1, 1, 1), "a").add(m.box(1, 1, 1), "b", at=(1, 0, 0)).add(m.box(1, 1, 1), "c", at=(0, 5, 0))
    p = a.project("front")
    assert near(p.length(), 7) and p.length(visible=False) == 0 and not p.overlaps      # c is exactly behind a


def test_equal_cylinders_and_tangent_plane():
    m = sc.Model()
    s = m.cylinder(1, 6, origin=(0, 0, -3)) + m.cylinder(1, 6, origin=(-3, 0, 0), axis=(1, 0, 0))
    assert near(s.project("front").length(), 8 * 2 + 4 * 2 + 4 * sqrt(2), 1e-6)         # cross with the two diagonals
    s = m.cylinder(1, 2) + m.box(3, 2, 2, origin=(0, -1, 0))                            # box tangent to the cylinder
    assert near(s.project("top").length(), pi + 2 * 3 + 2)


@pytest.mark.parametrize("k", [1e-3, 1e3])
def test_scale(k):
    a = [part(s).project((-1, .8, -.6)) for s in (1, k)]
    assert np.allclose(np.array(lengths(a[1])) / k, lengths(a[0]), rtol=1e-7)


def part(s):
    m = sc.Model()
    return m.box(4 * s, 3 * s, s) - m.cylinder(.5 * s, s, origin=(2 * s, 1.5 * s, 0)) + m.torus(s, .3 * s).translate(s, s, s)


def test_holes_speed():
    import time
    m, n = sc.Model(), 10
    s = m.box(n, n, 1)
    for i in range(n):
        s = s - m.collect([m.cylinder(.3, 1, origin=(i + .5, j + .5, 0)) for j in range(n)])
    t = time.perf_counter()
    p = s.project("front")
    assert time.perf_counter() - t < 2
    assert near(p.length(visible=False), 2 * n) and near(s.project("top").length(), 4 * n + n * n * .6 * pi)


# -- independent visibility: rays to the eye from points of the curves
@pytest.mark.parametrize("name", ["bracket", "torus", "torus&sphere", "pipe", "bump-shell", "hard-near-coincident", "vase"])
def test_rays(name):
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "verification", "hlr"))
    try:
        from rays import check
        from shapes import VIEWS, shapes
    finally:
        sys.path.pop(0)
    f = dict(shapes()).get(name)
    if f is None:
        pytest.fail(f"no shape {name}")
    s = f()
    for v in ("iso", "low"):
        _, bad, *_ = check(s, VIEWS[v], None)
        assert bad < 5e-3, v


def test_outline_on_a_knot():
    """The end walls of this shell are saddles; their outline through the thickness lies exactly between two spline patches (once missed)."""
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "verification", "hlr"))
    try:
        from shapes import shapes
    finally:
        sys.path.pop(0)
    s = dict(shapes())["bump-shell"]()
    wall = [c for c in s.project("front").curves if c.kind == "outline" and np.ptp(c.point_at([0, 1])[:, 0]) < .1]
    assert near(sum(c.length for c in wall), 2 * .1, 1e-6)                               # both walls, thickness 0.1


# -- derivatives against central differences of rebuilt projections
PARTS = {
    "drilled": lambda m: m.box(m["a"], 3, m["b"]) - m.cylinder(m["r"], 9, origin=(2, 1.5, -2)) - m.cylinder(m["r"] * .7, 9, origin=(1, -2, m["b"] / 2), axis=(0, 1, 0)),
    "pipes": lambda m: m.cylinder(m["r"] + .5, m["a"], origin=(0, 0, -2)) + m.cylinder(m["r"], m["a"], origin=(-2, 0, 0), axis=(1, 0, 0)),
    "torus": lambda m: m.torus(m["a"] / 2, m["r"]) + m.sphere(m["b"] * .7).translate(1.6, .2, .3),
    "spline": lambda m: m.spline([(1, 0, 0), (m["r"] + .9, 0, .8), (.7, 0, 1.7), (m["b"] - .6, 0, 2.6)]).revolve()}


@pytest.mark.parametrize("way", WAYS)
@pytest.mark.parametrize("name", PARTS)
def test_gradient(name, way):
    P, S, h = dict(a=4., b=1.5, r=.5, al=.3), np.array([0, .21, .5, 1]), 2e-5
    d, f = WAYS[way]

    def draw(**q):
        m = sc.Model(**{**P, **q})
        c, s = sc.cos(m["al"]), sc.sin(m["al"])
        return PARTS[name](m).project((c * d[0] - s * d[1], s * d[0] + c * d[1], d[2]), perspective=f and f + m["b"], origin=(0, 0, m["b"] * .3))
    p = draw()
    key = lambda c: (c.kind, c.visible, c.covered, c.entity.index, c._ends)
    done = 0
    for k, q in enumerate(P):
        near_by = [{}, {}, {}, {}]
        for g, x in zip(near_by, (P[q] + h, P[q] - h, P[q] + h / 2, P[q] - h / 2)):
            for c in draw(**{q: x}).curves:
                g.setdefault(key(c), []).append(c.point_at(S))
        for c in p.curves:
            x = c.point_at(S)
            pair = [min(g.get(key(c), [x + 9]), key=lambda y: abs(y - x).max()) for g in near_by]
            if max(abs(y - x).max() for y in pair) > .02:                                # the end of the curve is another one now
                continue
            err = (4 * (pair[2] - pair[3]) / h - (pair[0] - pair[1]) / 2 / h) / 3 - c.gradient_at(S)[:, :, k]
            t = c.tangent_at(S)
            t /= np.maximum(np.linalg.norm(t, axis=1), 1e-12)[:, None]
            err[1:-1] -= np.einsum("ni,ni->n", err, t)[1:-1, None] * t[1:-1]             # inside, only the normal part has a meaning
            assert np.abs(err).max() < 1e-5 * (1 + np.abs(c.gradient_at(S)).max()), (q, c)
            done += 1
    assert done > .9 * len(P) * len(p.curves)


def test_no_derivative():
    m = sc.Model(x=1.0)
    s = m.box(m["x"], 1, 1) + m.box(1, 1, 1, origin=(0, 3, 0))                           # equal by accident: seen from the front the ends coincide
    p = s.project((0.3, 1, 0))
    for c in p.curves:
        assert c.gradient_at([0, 1]).shape == (2, 2, 1)
    a = sc.Assembly().add(m.box(1, 1, 1)).add(sc.Model().box(1, 1, 1), at=(2, 0, 0)).project("iso")
    with pytest.raises(ValueError, match="one model"):
        a.curves[0].gradient_at(0)


# -- assemblies
def test_assembly():
    m = sc.Model(a=1.0)
    q, r = m.box(m["a"], 1, 1), m.cylinder(.3, 3)
    a = sc.Assembly().add(q, "q").add(q, "q2", at=(2, .5, .3), angle=.4).add(r, "r", at=(-1, .2, -.5), angle=.7)
    b = sc.Assembly().add(q).add(q.rotate(.4).translate(2, .5, .3)).add(r.rotate(.7).translate(-1, .2, -.5))
    x, y = a.project((-1, -.8, -.6)), b.project((-1, -.8, -.6))
    assert np.allclose(lengths(x), lengths(y), rtol=1e-9) and {c.part for c in x.curves} == {0, 1, 2}
    with pytest.raises(ValueError, match="assembly cannot be rebuilt"):
        x.rebuild(a=2.0)
    with pytest.warns(UserWarning, match="overlap"):
        p = sc.Assembly().add(q).add(q, at=(.5, .5, .5)).project("iso")
    assert p.overlaps == [(0, 1)]


# -- refusals
def test_refused():
    m = sc.Model()
    b = m.box(1, 1, 1)
    for match, f in (("unknown view", lambda: b.project("above")), ("parallel", lambda: b.project("front", up=(0, 1, 0))), ("zero", lambda: b.project((0, 0, 0))),
                     ("larger distance", lambda: b.project((0, 1, 0), perspective=1., origin=(0, 1, 0))), ("no edges", lambda: (b & m.box(1, 1, 1, origin=(5, 5, 5))).project("iso"))):
        with pytest.raises(ValueError, match=match):
            f()


# -- sections
def test_section_measures():
    m = sc.Model(r=.5, z=.2, a=0.3)
    t = m.torus(2, m["r"])
    s = t.section(((0, 0, m["z"]), (0, 0, 1)))                                           # ring: 4 pi R sqrt(r^2 - z^2)
    q = sqrt(.25 - .04)
    v = s.measure()
    assert near(v["measure"], 8 * pi * q) and np.allclose(v["d_measure"], [8 * pi * .5 / q, -8 * pi * .2 / q, 0], atol=1e-9)
    assert all(f.tags == ["section"] and near(f.normal[2], 1) for f in s.faces)
    s = m.cylinder(1, 4, origin=(0, 0, -2)).section(((0, 0, 0), (sc.sin(m["a"]), 0, sc.cos(m["a"]))))                     # ellipse pi / cos(a)
    v = s.measure()
    assert near(v["measure"], pi / cos(.3)) and near(v["d_measure"][2], pi * sin(.3) / cos(.3)**2)
    assert near(s.rebuild(a=.5).area, pi / cos(.5))


def test_section_of_sheets():
    m = sc.Model(r=1.0, z=1.0)
    s = m.arc(m["r"], 0, pi, (0, 0, 0)).extrude((0, 0, 3))
    w = s.section(((0, 0, m["z"]), (0, 0, 1)))
    v = w.measure()
    assert w.dim == 1 and near(v["measure"], pi) and np.allclose(v["d_measure"], [pi, 0], atol=1e-9)
    with pytest.raises(ValueError, match="lies in the plane"):
        m.polygon([(0, 0, 0), (1, 0, 0), (1, 1, 0)]).section(((0, 0, 0), (0, 0, 1)))
    with pytest.raises(ValueError, match="does not meet"):
        s.section(((0, 0, 4), (0, 0, 1)))


def test_section_view():
    m = sc.Model()
    s = m.box(40, 20, 10) - m.cylinder(3, 10, origin=(20, 10, 0))
    d = sc.Drawing(s)
    v = d.section(((0, 10, 0), (0, -1, 0)), "A")
    assert near(v.projection.length(), 2 * 40 + 4 * 10)
    h = [x for x in v._prims(1.0) if x[0] == "HATCH"]                                    # lines 3 mm apart: their length times 3 is the area
    assert abs(3 * sum(np.linalg.norm(q - p) for _, _, p, q in h) - 34 * 10) < .03 * 340
    x = np.array([p for q in h for p in q[2:]])
    assert not ((x[:, 0] > 17.01) & (x[:, 0] < 22.99)).any() and x[:, 0].max() < 40.01
    with pytest.raises(ValueError, match="does not cut"):
        d.section(((0, 50, 0), (0, 1, 0)), "B")
    with pytest.raises(ValueError, match="exists already"):
        d.section(((0, 10, 0), (0, -1, 0)), "A")


# -- dimensions
def test_dimensions():
    m = sc.Model(L=40.0, r=3.0, h=10.0)
    s = m.box(m["L"], 20, m["h"]) - m.cylinder(m["r"], 20, origin=(m["L"] / 2, 10, -5))
    d = sc.Drawing(s)
    f, t = d.view("front"), d.view("top")
    rim = [e for e in s.edges if e.type != "line" and e.midpoint[2] > 9][0]
    bottom = [e for e in s.edges if e.type == "line" and np.ptp([v.point[0] for v in e.vertices]) > 1][0]
    for x, value, grad, text in ((f.linear(bottom), 40, [1, 0, 0], "40"), (t.radius(rim), 3, [0, 1, 0], "R3"), (t.diameter(rim, text="2x \xd8{} H7"), 6, [0, 2, 0], "2x \xd86 H7"),
                                 (f.diameter(rim), 6, [0, 2, 0], "\xd86"), (f.linear((0, 0, 0), (m["L"], 0, m["h"]), digits=3), sqrt(1700), [40 / sqrt(1700), 0, 10 / sqrt(1700)], "41.231"),
                                 (f.linear((m["L"], 0, 0), (0, 0, m["h"]), along="x"), 40, [1, 0, 0], "40")):
        assert near(x.value, value) and np.allclose(x.gradient, grad, atol=1e-9) and x.text == text
    for match, g in (("true length", lambda: f.linear([e for e in s.project((1, 1, 0)).curves][0].entity) and d.view("oblique", (1, 1, 1)).linear(bottom)), ("no distance", lambda: f.linear((0, 0, 0), (0, 5, 0))),
                     ("not straight", lambda: t.linear(rim)), ("is straight", lambda: t.radius(bottom)), ("write {}", lambda: f.linear(bottom, text="40")), ("not seen as a circle", lambda: f.radius(rim)),
                     ("two points", lambda: f.linear((0, 0, 0))), ("digits", lambda: f.linear((0, 0, 0), (1e-4, 0, 0))), ("along", lambda: f.linear(bottom, along="z")), ("cp1252", lambda: f.linear(bottom, text="{} \u2300")),
                     ("another model", lambda: f.linear(sc.Model().box(1, 1, 1).edges[0]))):
        with pytest.raises(ValueError, match=match):
            g()


def test_angle():
    m = sc.Model(h=10.0)
    t = m.polygon([(0, 0, 0), (10, 0, 0), (0, m["h"], 0)]).extrude(2)
    v = sc.Drawing(t).view("top")
    e = [e for e in t.edges if all(p.point[2] > 1 for p in e.vertices)]
    a = sorted((v.angle(e[i], e[j]) for i, j in ((0, 1), (1, 2), (0, 2))), key=lambda x: x.value)
    assert np.allclose([x.value for x in a], [pi / 4, pi / 4, pi / 2]) and [x.text for x in a] == ["45\xb0", "45\xb0", "90\xb0"]
    assert np.allclose(sorted(x.gradient[0] for x in a), [-.05, 0, .05], atol=1e-12)      # atan(h / 10) and its complement
    b = m.box(1, 1, 1)
    w = sc.Drawing(b).view("top")
    par = [q for q in b.edges if abs(q.tangent[0]) > .5]
    with pytest.raises(ValueError, match="parallel"):
        w.angle(par[0], par[1])


def test_assembly_dimensions():
    m = sc.Model(r=3.0)
    bolt = m.cylinder(m["r"], 15)
    a = sc.Assembly().add(m.box(20, 20, 5) - m.cylinder(m["r"], 5, origin=(10, 10, 0)), "plate").add(bolt, "bolt", at=(10, 10, -2))
    d = sc.Drawing(a)
    e = [e for e in bolt.edges if e.type == "circle"][0]
    x = d.view("front").diameter(("bolt", e))
    assert near(x.value, 6) and np.allclose(x.gradient, [2])
    y = d.view("front").linear(("plate", a.parts[0][0].vertices[0]), (1, bolt.vertices[0]), along="y")
    assert near(y.value, 2)
    for match, g in (("several parts", lambda: d.view("front").diameter(e)), ("no part", lambda: d.view("front").diameter(("nut", e)))):
        with pytest.raises(ValueError, match=match):
            g()


# -- sheets and files
def sheet(projection="first", **kw):
    m = sc.Model(L=80.0, r=6.0)
    s = m.box(m["L"], 40, 20) - m.cylinder(m["r"], 20, origin=(m["L"] / 2, 20, 0)) + m.torus(9, 3).translate(60, 20, 20)
    d = sc.Drawing(s, projection=projection, title="Plate (left) & \\ <b>", **kw).standard()
    d.view("front").linear((0, 0, 0), (m["L"], 0, 0), along="x")
    d.view("top").linear((0, 0, 0), (0, 40, 0), along="y")
    d.section(((0, 20, 0), (0, -1, 0)))
    return d


def read_dxf(path):
    """Entities as (type, layer, points, {code: value}): a reader of its own, not the writer turned round."""
    L = open(path, encoding="cp1252").read().split("\n")
    pairs = [(int(a), b) for a, b in zip(L[::2], L[1::2])]
    assert pairs[-1] == (0, "EOF") and len(L) % 2 == 1 and L[-1] == ""
    i = pairs.index((2, "ENTITIES")) + 1
    out = []
    for c, v in pairs[i:-1]:
        if c == 0:
            out.append((v, {}))
        else:
            out[-1][1].setdefault(c, []).append(v)
    layers = {pairs[j + 1][1] for j, q in enumerate(pairs[:i]) if q == (0, "LAYER")}
    assert out[-1][0] == "ENDSEC" and all(g[8][0] in layers for _, g in out[:-1])
    num = lambda g, c: np.array([float(g[c][0]), float(g[c + 10][0])])
    ents, poly = [], None
    for t, g in out[:-1]:
        if t == "POLYLINE":
            poly = []
        elif t == "VERTEX":
            poly.append(num(g, 10))
        elif t == "SEQEND":
            ents.append((t, g[8][0], np.array(poly), g))
        else:
            ents.append((t, g[8][0], [num(g, c) for c in (10, 11, 12, 13) if c in g], g))
    return ents


def dxf_length(ents, layer):
    r = 0
    for t, l, p, g in ents:
        if l == layer:
            if t == "ARC":
                r += math.radians((float(g[51][0]) - float(g[50][0])) % 360) * float(g[40][0])
            elif t == "CIRCLE":
                r += 2 * pi * float(g[40][0])
            else:
                r += np.linalg.norm(np.diff(p, axis=0), axis=1).sum()
    return r


def test_dxf_of_a_projection(tmp_path):
    s = part(1.0)
    p = s.project("iso")
    e = read_dxf(p.export(str(tmp_path / "p.dxf"), scale=2.0))
    for layer, kind, visible in (("VISIBLE", "sharp", True), ("OUTLINE", "outline", True), ("HIDDEN", ("sharp", "outline"), False)):
        assert near(dxf_length(e, layer), 2 * p.length(kind, visible), 1e-4), layer
    q = np.concatenate([x for t, _, x, _ in e if t in ("LINE", "SEQEND")])
    assert (q.min(0) >= 2 * p.bbox[0] - 1e-3).all() and (q.max(0) <= 2 * p.bbox[1] + 1e-3).all()
    p = sc.Model().cylinder(2, 1).project("top")
    e = read_dxf(p.export(str(tmp_path / "c.dxf")))
    assert {t for t, *_ in e} <= {"ARC", "CIRCLE"} and near(dxf_length(e, "VISIBLE"), 4 * pi, 1e-7)


def test_dxf_of_a_drawing(tmp_path):
    d = sheet()
    e = read_dxf(d.export(str(tmp_path / "d.dxf")))
    assert d.scale_text == "1:1"
    want = sum(v.projection.length("sharp") for v in d.views.values())
    assert near(dxf_length(e, "VISIBLE"), want, 1e-4)
    text = [g[1][0] for t, _, _, g in e if t == "TEXT"]
    assert {"80", "40", "A-A", "1:1", "A3", "Plate (left) & \\ <b>"} <= set(text) and text.count("A") == 4          # the plane is marked in two views
    dim = [p for t, l, p, _ in e if t == "LINE" and l == "DIMENSION"]
    assert any(near(np.linalg.norm(p[1] - p[0]), 80, 1e-6) for p in dim)


def test_svg(tmp_path):
    d = sheet()
    r = ET.parse(d.export(str(tmp_path / "d.svg"))).getroot()
    ns = "{http://www.w3.org/2000/svg}"
    assert r.get("width") == "420.0000mm"
    g = {x.get("id"): x for x in r.iter(ns + "g")}
    lines = [re.fullmatch(r"M(\S+) (\S+)L(\S+) (\S+)", x.get("d")) for x in g["VISIBLE"]]
    total = sum(np.hypot(*(np.array(q.groups()[2:], float) - np.array(q.groups()[:2], float))) for q in lines if q)
    want = sum(c.length for v in d.views.values() for c in v.projection.select("sharp") if c.form == "line")
    assert near(total, want, 1e-4) and "Plate (left) & \\ <b>" in [x.text for x in r.iter(ns + "text")]
    assert sheet()._repr_svg_().startswith("<svg") and sc.Model().box(1, 1, 1).project("iso")._repr_svg_().startswith("<svg")


def test_pdf(tmp_path):
    data = open(sheet().export(str(tmp_path / "d.pdf")), "rb").read()
    at = int(re.search(rb"startxref\n(\d+)\n%%EOF\n$", data).group(1))
    assert data[at:at + 4] == b"xref"
    for i, m in enumerate(re.findall(rb"(\d{10}) 00000 n", data), 1):                    # every object is where the table says
        assert data[int(m):].startswith(b"%d 0 obj" % i)
    n = int(re.search(rb"/Length (\d+)", data).group(1))
    c = zlib.decompress(data[data.index(b"stream\n") + 7:][:n]).decode("latin-1")
    assert r"(Plate \(left\) & \\ <b>) Tj" in c and "(80) Tj" in c
    w, h = map(float, re.search(rb"MediaBox \[0 0 (\S+) (\S+)\]", data).groups())
    assert near(w / 72 * 25.4, 420, 1e-6) and near(h / 72 * 25.4, 297, 1e-6)


def positions(d):
    """Middle of the sharp lines of each view on paper."""
    s, _ = d._layout()
    out, prims = {}, d._layout()[1]
    i = 0
    for n, v in d.views.items():
        k = len(v._prims(s))
        q = np.array([p for x in prims[i:i + k] if x[0] == "VISIBLE" and x[1] == "line" for p in x[2:]])
        out[n], i = (q.min(0), q.max(0)), i + k
    return out


def test_first_and_third_angle():
    a, b = positions(sheet()), positions(sheet("third"))
    assert a["top"][1][1] < a["front"][0][1] and a["right"][1][0] < a["front"][0][0]     # first angle: from above below, from the right on the left
    assert b["top"][0][1] > b["front"][1][1] and b["right"][0][0] > b["front"][1][0]
    for p in (a, b):                                                                     # in line with each other
        assert near(p["top"][0][0], p["front"][0][0]) and near(p["right"][0][1], p["front"][0][1]) and near(p["A"][0][1], p["front"][0][1])


def test_sheet_and_scale(tmp_path):
    m = sc.Model()
    b = m.box(.4, .3, .2)
    assert sc.Drawing(b, unit=1000).scale_text == "1:5" and sc.Drawing(b).scale_text == "200:1"
    for match, f in (("do not fit", lambda: sc.Drawing(m.box(900, 9, 9), scale=1).export(str(tmp_path / "x.svg"))), ("unknown sheet", lambda: sc.Drawing(b, sheet="B5")),
                     ("first", lambda: sc.Drawing(b, projection="second")), ("positive", lambda: sc.Drawing(b, scale=-1)), ("written as", lambda: sc.Drawing(b).export(str(tmp_path / "x.png"))),
                     ("unknown view", lambda: sc.Drawing(b).view("behind")), ("fixed direction", lambda: sc.Drawing(b).view("top", (1, 0, 0))),
                     ("perspective", lambda: sc.Drawing(b).view("photo", (-1, 1, -1), perspective=5.).linear((0, 0, 0), (1, 0, 0)))):
        with pytest.raises(ValueError, match=match):
            f()


def test_bezier():
    for c in Projection(part(1.0), "iso").curves:
        B = c.bezier(1e-4)
        s = np.linspace(0, 1, 2001)
        P, t = c.point_at(s), np.linspace(0, 1, 7)[:, None]
        for b in B[:: max(1, len(B) // 3)]:
            q = (1 - t)**3 * b[0] + 3 * t * (1 - t)**2 * b[1] + 3 * t * t * (1 - t) * b[2] + t**3 * b[3]
            assert np.linalg.norm(q[:, None] - P[None], axis=2).min(1).max() < 1e-4 + c.length / 2000
