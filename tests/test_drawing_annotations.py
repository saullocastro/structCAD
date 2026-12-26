"""Features found on the model, dimensions, tolerances, symbols, special views and sheets; read back from the files with a reader of its own."""
import math
import re
import warnings
import zlib
from math import pi, radians, sqrt, tan
import numpy as np
import pytest
import structcad as sc
from structcad.drawing import WELDS
from structcad.features import chamfers, holes
from structcad.paper import _corners, _extent, _plain, _separate
from structcad.tolerance import fit, general, grade

near = lambda a, b, tol=1e-9: abs(float(a) - b) <= tol * max(1, abs(b))


def bracket(**p):
    m = sc.Model(**{**dict(L=100.0, W=60.0, t=12.0, H=70.0, d=9.0, x=20.0, bore=16.0), **p})
    L, W, t, H = m["L"], m["W"], m["t"], m["H"]
    s = m.box(L, W, t) + m.box(15.0, W, H)
    s = s.fillet(6.0, edges=lambda e: abs(e.tangent[1]) > .99 and abs(e.point_at(.5)[0] - 15) < 1e-6 and abs(e.point_at(.5)[2] - m.values["t"]) < 1e-6)
    s = s - m.cylinder(m["bore"] / 2, 40, origin=(-5, W / 2, H - 22), axis=(1, 0, 0))
    for y in (15.0, 45.0):
        s = s.hole(m["d"] / 2, (L - m["x"], y, t), counterbore=(7.5, 5.0))
    return m, s.hole(2.5, (50.0, 30.0, t), depth=8.0)


def grad(m, e, **want):
    g = sc.structural._grad(m, [e])[1][0]
    return np.allclose(g, [want.get(n, 0.0) for n in m.names], atol=1e-10)


def pdf_texts(path):
    """Texts of every page."""
    b = open(path, "rb").read()
    pages = [zlib.decompress(q) if q[:1] == b"x" else q for q in (b[k.end():k.end() + int(k.group(1))] for k in re.finditer(rb"/Length (\d+)[^>]*>>\s*stream\r?\n", b))]
    return [[re.sub(r"\\([()\\])", r"\1", t.decode("cp1252")) for t in re.findall(rb"\(((?:\\.|[^\\)])*)\) ?Tj", q)] for q in pages if b" Tf" in q]


def dxf(path):
    v = open(path, encoding="cp1252").read().split("\n")
    out = []
    for c, t in zip(map(str.strip, v[::2]), v[1::2]):
        if c == "0":
            out.append([t, {}])
        elif out:
            out[-1][1].setdefault(int(c), []).append(t)
    return out


def texts_apart(d):
    """No text of a view lies over another one."""
    _, prims = d._layout()
    T = [_corners(*q[2:]) for q in _plain(prims) if q[1] == "text" and q[-1]]
    for i, a in enumerate(T):
        for b in T[:i]:
            ax = [(a[1] - a[0]), (a[3] - a[0])]
            if not _separate(a, b, [v / np.linalg.norm(v) for v in ax] + [np.array([1., 0]), np.array([0., 1])]) and np.linalg.norm(a[0] - b[0]) > 1e-9:
                return False
    return True


# -- features of the model
def test_holes_found():
    m, s = bracket()
    H = holes(s)
    assert sorted((round(float(h.diameter), 9), h.through, None if h.through else float(h.depth)) for h in H) == [(5, False, 8), (9, True, None), (9, True, None), (16, True, None)]
    b = [h for h in H if h.counterbore]
    assert all(near(h.counterbore[0], 15) and near(h.counterbore[1], 5) for h in b) and b[0].same_as(b[1]) and grad(m, b[0].diameter, d=1)
    m = sc.Model(a=radians(45), R=8.0)
    h, = holes(m.box(40, 40, 20).hole(4, (20, 20, 20), countersink=(m["R"], 2 * m["a"])))
    assert near(h.countersink[0], 16) and near(h.countersink[1], pi / 2) and grad(m, h.countersink[1], a=2)
    assert not holes(sc.Model().cylinder(3, 5))


@pytest.mark.parametrize("k", [1e-3, 1.0, 1e3])
def test_features_at_all_sizes(k):
    m = sc.Model(c=2 * k)
    s = m.box(40 * k, 40 * k, 20 * k).hole(5 * k, (20 * k, 20 * k, 20 * k), depth=9 * k).chamfer(m["c"], edges=lambda e: abs(e.point_at(.5)[0]) < 1e-6 * k and abs(e.point_at(.5)[2] - 20 * k) < 1e-6 * k)
    h, = holes(s)
    c, = chamfers(s)
    assert near(h.depth / k, 9) and near(c.size / k, 2) and near(c.angle, pi / 4) and grad(m, c.size, c=1)


def test_chamfer_with_angle():
    m = sc.Model(a=30.0)
    s = m.box(40, 30, 20).chamfer(3.0, edges=lambda e: abs(e.point_at(.5)[0]) < 1e-6 and abs(e.point_at(.5)[2] - 20) < 1e-6, angle=m["a"] * pi / 180, on="zmax")
    c, = chamfers(s)
    assert {round(float(c.size), 9), round(float(c.other), 9)} == {3, round(3 * tan(radians(30)), 9)}
    with pytest.raises(ValueError, match="not a chamfer"):
        chamfers(s, [s.faces_with("zmin")[0]])


# -- tolerances
def test_tolerances():
    """Published values: ISO 286 grades, and the zones of G7, F8, g6, f7 for 25 mm; ISO 2768-1 classes."""
    assert [grade(25, n) for n in (6, 7, 8)] == [.013, .021, .033] and grade(3, 7) == .010 and grade(3.0001, 7) == .012
    for t, v in {"H7": (.021, 0), "h6": (0, -.013), "g6": (-.007, -.020), "f7": (-.020, -.041), "G7": (.028, .007), "F8": (.053, .020), "js6": (.0065, -.0065)}.items():
        assert np.allclose(fit(25, t), v, atol=1e-12), t
    assert (general(100, "m"), general(30, "f"), general(31, "f"), general(1000, "c")) == (.3, .1, .15, 2)
    m, s = bracket()
    d = sc.Drawing(s, general="m")
    f = d.view("front")
    q = f.linear((0, 0, 0), (m["L"], 0, 0), along="x")
    assert np.allclose(q.limits, (99.7, 100.3)) and near(q.value, 100) and q.gradient[m.names.index("L")] == 1
    q = f.linear((0, 0, 0), (0, 0, m["H"]), along="y", tol=(0.2, -0.1))
    assert np.allclose(q.limits, (69.9, 70.2)) and "+0.2" in q.text and "-0.1" in q.text.replace("\u2212", "-")
    h = next(h for h in holes(s) if near(h.diameter, 16))
    q = d.view("right").hole(h, tol="H7")
    assert q.text == "\xd816 H7" and np.allclose(q.limits, (16, 16.018))
    for bad, why in (((0.1, 0.2), "larger"), ("Q9", "fit"), ("H", "fit")):
        with pytest.raises(ValueError, match=why):
            f.linear((0, 0, 0), (m["L"], 0, 0), tol=bad)


# -- dimensions in groups
def test_chain_baseline_ordinate():
    m, s = bracket()
    d = sc.Drawing(s)
    f = d.view("front")
    P = [(0, 0, 0), (m["L"], 0, 0), (50, 0, 0), (m["L"] - m["x"], 0, 0)]
    c = f.chain(P)
    assert [round(q.value, 9) for q in c] == [50, 30, 20] and near(sum(q.gradient for q in c)[m.names.index("L")], 1)
    assert sorted(round(q.value, 9) for q in d.view("top").baseline([(0, 0, 0), (0, 15, 0), (0, 45, 0), (0, m["W"], 0)], along="y")) == [15, 45, 60]
    o = d.view("top").ordinate((0, 0, 0), P[1:], side="above")
    assert sorted(round(q.value, 9) for q in o if q.text != "0") == [50, 80, 100]
    assert texts_apart(d)


def test_many_dimensions_stay_apart():
    """Texts of 30 holes with coordinates, callouts and lengths."""
    m = sc.Model()
    s = m.box(300, 200, 10)
    at = [(20 + 52 * i, 20 + 40 * j) for i in range(6) for j in range(5)]
    s = s - m.fuse([m.cylinder(3 + (i + j) % 3, 10, origin=(20 + 52 * i, 20 + 40 * j, 0)) for i in range(6) for j in range(5)])
    d = sc.Drawing(s, "A2")
    t = d.view("top")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        c = t.holes()
        t.chain([(0, 0, 0)] + [(x, 20, 0) for x in sorted({x for x, _ in at})] + [(300, 0, 0)])
        t.ordinate((0, 0, 0), [(0, y, 0) for y in (0, 20, 60, 100, 140, 180, 200)], along="y")
        assert len(c) == 3 and texts_apart(d)
    assert sorted(q.text for q in c) == ["10\xd7 \xd810", "10\xd7 \xd86", "10\xd7 \xd88"]


def test_callouts():
    m, s = bracket()
    t = sc.Drawing(s).view("top")
    q = t.holes()
    assert [x.text for x in q] == ["\xd85 depth 8", "2\xd7 \xd89; counterbore \xd815 depth 5"]
    h = [h for h in holes(s) if near(h.diameter, 5)][0]
    assert t.hole(h, thread="M6").text.startswith("M6")
    with pytest.raises(ValueError, match="hole has the diameter 5"):
        t.hole(h, thread="M10")
    with pytest.raises(ValueError, match="as in 'M10x1.25'"):
        t.hole(h, thread="M7")


# -- changed parameters
def test_other_parameters_other_drawing(tmp_path):
    def draw(**p):
        m, s = bracket(**p)
        d = sc.Drawing(s, general="m", title="Bracket").standard()
        d.views["front"].linear((0, 0, 0), (m["L"], 0, 0))
        d.views["top"].holes()
        d.section(((0, 15.0, 0), (0, -1, 0)))
        return pdf_texts(d.export(tmp_path / "a.pdf"))[0]
    a, b = draw(), draw(L=110.0, d=8.0)
    assert "100" in a and "110" in b and any("\xd89" in x for x in a) and any("\xd88" in x for x in b) and "ISO 2768-m" in a and "A-A" in a


# -- symbols
def test_geometric_tolerances(tmp_path):
    m, s = bracket()
    d = sc.Drawing(s)
    f, r = d.view("front"), d.view("right")
    wall = next(q for q in s.faces if q.type == "plane" and near(q.centroid[0], 15))
    a = f.geometric(wall, "perpendicularity", 0.05, ["A"])
    assert a.text == "perpendicularity 0.05 A"
    with pytest.raises(ValueError, match="datum A, which no view defines"):
        d.export(tmp_path / "a.pdf")
    f.datum(s.faces_with("zmin")[0], "A")
    h = next(h for h in holes(s) if near(h.diameter, 16))
    r.geometric(r.hole(h, tol="H7"), "position", 0.1, ["A"], diameter=True)
    f.finish(s.faces_with("zmin")[0], "Ra 1.6")
    d.export(tmp_path / "a.pdf")
    assert texts_apart(d)
    for k, v, D, why in (("flatness", .1, ["A"], "form"), ("position", -1, ["A"], "positive"), ("parallelism", .1, [], "needs a datum"), ("shape", .1, [], "unknown"), ("cylindricity", .1, [], "a plane, not")):
        with pytest.raises(ValueError, match=why):
            f.geometric(wall, k, v, D)
    with pytest.raises(ValueError, match="defined already"):
        f.datum(wall, "A")
    with pytest.raises(ValueError, match="Ra 1.6"):
        f.finish(wall, "smooth")


def test_welds(tmp_path):
    m = sc.Model()
    T = m.box(200, 60, 8) + m.box(8, 60, 80, origin=(96, 0, 8))
    d = sc.Drawing(T, center_lines=False)
    f = d.view("front")
    e = [e for e in T.edges if e.type == "line" and abs(e.point_at(.5)[1]) < 1e-9]
    for i, k in enumerate(WELDS):
        f.weld(e[i % len(e)], k, size="a4", tail="111", around=i % 2 == 0, other=k if i % 3 == 0 else None)
    t = pdf_texts(d.export(tmp_path / "w.pdf"))[0]
    assert t.count("111") == len(WELDS)
    with pytest.raises(ValueError, match="unknown weld"):
        f.weld(e[0], "glue")


# -- special views
def test_detail_and_auxiliary():
    m, s = bracket()
    d = sc.Drawing(s, scale=0.5)
    f = d.view("front")
    q = d.detail(f, (m["L"] - m["x"], 15.0, m["t"]), 12.0)
    assert q._scale(0.5) == 1.0
    c = [p for p in _plain(q._prims(0.5)) if p[1] == "arc" and near(p[3], 12)]
    assert c                                                                             # the outline of the region at the scale of the detail
    with pytest.raises(ValueError, match="nothing is within"):
        d.detail(f, (500, 0, 0), 1.0, "D")
    # true shape of an inclined face
    m = sc.Model(h=60.0)
    P = m.polygon([(0, 0, 0), (80, 0, 0), (80, 0, 20), (40, 0, m["h"]), (0, 0, m["h"])]).extrude((0, 40, 0))
    slope = next(f for f in P.faces if f.type == "plane" and min(abs(f.normal[0]), abs(f.normal[2])) > .1)
    d = sc.Drawing(P)
    v = d.auxiliary(d.view("front"), slope)
    e = [e for e in slope.edges if abs(e.point_at(.5)[1]) < 1e-9][0]
    assert near(v.linear(e).value, 40 * sqrt(2)) and near(v.linear(e).gradient[0], 1 / sqrt(2))
    o, x, y, w = v.projection.frame
    assert np.allclose(w, slope.normal) or np.allclose(w, -np.array(slope.normal))
    with pytest.raises(ValueError, match="true length"):
        d.view("top").linear(e)
    with pytest.raises(ValueError, match="from its edge"):
        d.auxiliary("top", slope, "D")


def test_shortened():
    m = sc.Model(L=600.0)
    s = m.cylinder(15, 60) + m.cylinder(20, m["L"] - 60, origin=(0, 0, 60))
    d = sc.Drawing(s, "A4", scale=1.0)
    f = d.view("front")
    d.shorten("z", 90.0, m["L"] - 40)
    q = f.linear((0, 0, 0), (0, 0, m["L"]), along="y")
    lo, hi = _extent([p for p in _plain(f._prims(1.0)) if p[0] in ("VISIBLE", "OUTLINE")])
    assert q.value == 600 and near(hi[1] - lo[1], 136, 1e-6)                              # 90 + 40 and the gap of 6 mm
    with pytest.raises(ValueError, match="meets that"):
        d.shorten("z", 100.0, 120.0)
    d = sc.Drawing(s)
    d.view("front")
    d.shorten("z", 40.0, 100.0)
    with pytest.raises(ValueError, match="constant section"):
        d._layout()


def hatched(v, S):
    return sum(float(np.linalg.norm(p[3] - p[2])) for p in v._prims(S) if p[0] == "HATCH" and p[1] == "line")


def test_partial_sections():
    """The lines of a hatching at the distance g cover the area g times their length."""
    m = sc.Model()
    s = m.box(60, 40, 30) - m.cylinder(8, 30, origin=(30, 20, 0))
    d = sc.Drawing(s)
    f = d.view("front").half_section()
    assert near(hatched(f, 1.0) * 3, 22 * 30, .02)
    d = sc.Drawing(s)
    f = d.view("front").broken_out((10.0, 0, 15.0), 5.0, through=(0, 20, 0))
    a = hatched(f, 4.0) * 3 / 16
    assert .8 * pi * 25 < a < 1.2 * pi * 25
    with pytest.raises(ValueError, match="has a section inside already"):
        f.half_section()


# -- assemblies and sheets
def stack():
    m = sc.Model()
    bolt = m.cylinder(4, 30) + m.cylinder(6.5, 5, origin=(0, 0, 30))
    plate = m.box(80, 40, 10).hole(4, (20, 20, 10)).hole(4, (60, 20, 10))
    return sc.Assembly("stack").add(plate, "plate").add(plate, "plate", at=(0, 0, 10)).add(bolt, "bolt1", at=(20, 20, -10)).add(bolt, "bolt2", at=(60, 20, -10))


def test_parts_list_and_sheets(tmp_path):
    A = stack()
    d = sc.Drawing(A, title="Stack").parts_list({"plate": ("steel", 7.85e-6), "bolt": ("8.8", 7.85e-6)})
    v = d.section(((0, 20.0, 0), (0, -1, 0)), uncut=("bolt1", "bolt2"))
    b = v.balloons()
    assert [x.text for x in b] == ["item 1", "item 2"]
    d.new_sheet().view("iso")
    d.view("top")
    p = pdf_texts(d.export(tmp_path / "s.pdf"))
    assert len(p) == 2 and {"steel", "8.8", "bolt", "plate", "A3  1/2"} <= set(p[0]) and "A3  2/2" in p[1]
    mass = 2 * 7.85e-6 * (80 * 40 * 10 - 2 * pi * 16 * 10)
    assert f"{mass:.4g}" in p[0]
    files = d.export(tmp_path / "s.svg")
    assert [f[-6:] for f in files] == ["-1.svg", "-2.svg"]
    # the bolts are not hatched, and the numbers of the parts are those of the assembly
    n = hatched(v, 1.0) * 2.5
    assert .75 < n / (2 * (80 - 16) * 10) < 1.35
    v = d.section(((0, 5.0, 0), (0, -1, 0)), "B")
    assert {c.part for c in v.projection.curves} == {0, 1, 2, 3}
    v = d.section(((0, 30.0, 0), (0, -1, 0)), "C")
    assert {c.part for c in v.projection.curves} == {0, 1}
    with pytest.raises(ValueError, match="no part has the name"):
        d.section(((0, 20.0, 0), (0, -1, 0)), "D", uncut=("nut",))
    with pytest.raises(ValueError, match="needs an assembly"):
        sc.Drawing(bracket()[1]).parts_list()


def test_dxf_dimensions(tmp_path):
    """DIMENSION entities measure the model: distance of their points times the factor of the style."""
    m, s = bracket()
    d = sc.Drawing(s, scale=0.5)
    f = d.view("front")
    want = [100, 70, 12]
    f.linear((0, 0, 0), (m["L"], 0, 0)), f.linear((0, 0, 0), (0, 0, m["H"])), f.linear((m["L"], 0, 0), (m["L"], 0, m["t"]), along="y")
    q = dxf(d.export(tmp_path / "a.dxf", associative=True))
    style = {e[2][0]: float(e[144][0]) for k, e in q if k == "DIMSTYLE" and 144 in e}
    got = []
    for k, e in q:
        if k == "DIMENSION":
            a, b = (np.array([float(e[c][0]), float(e[c + 10][0])]) for c in (13, 14))
            t = radians(float(e.get(50, ["0"])[0]))
            got.append((abs((b - a) @ (math.cos(t), math.sin(t))) if int(e[70][0]) % 32 == 0 else np.linalg.norm(b - a)) * style[e[3][0]])
            assert e.get(1, ["<>"])[0] == "<>" and any(k == "BLOCK" and z[2][0] == e[2][0] for k, z in q)
    assert np.allclose(sorted(got), sorted(want), atol=1e-6)
    with pytest.raises(ValueError, match="only DXF"):
        d.export(tmp_path / "a.pdf", associative=True)
