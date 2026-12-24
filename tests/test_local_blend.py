"""Fillets and chamfers made in place (src/local.cpp): closed formulas, untouched entities, corners, ends, refusals and touching contact curves."""
import math
import sys
from collections import Counter
from math import pi
from pathlib import Path

import pytest
import structcad as sc
from test_shapes import check
sys.path.insert(0, str(Path(__file__).parent.parent / "verification" / "blends"))
from cases_sc import chosen, make  # noqa: E402
from parts import parts  # noqa: E402


def at(z, k=1.):
    """Edges in the plane at height z."""
    return lambda e: all(abs(e.at(w)[2] - z) < 1e-9 * k for w in (0., .3, 1.))


def outline(p):
    """Area, perimeter and the sum of tan(half angle) at the corners: moved inwards by d the area is A - P d + T d^2."""
    n = len(p)
    A = sum(p[i - 1][0] * p[i][1] - p[i][0] * p[i - 1][1] for i in range(n)) / 2
    T = 0
    for a, b, c in zip(p[-1:] + p[:-1], p, p[1:] + p[:1]):
        u, v = (b[0] - a[0], b[1] - a[1]), (c[0] - b[0], c[1] - b[1])
        T += math.tan(math.atan2(u[0] * v[1] - u[1] * v[0], u[0] * v[0] + u[1] * v[1]) / 2)
    return A, sum(math.dist(p[i - 1], p[i]) for i in range(n)), T


def removed(P, T, r, op):
    """Volume between the edges around a prism and their blends: integrals of d and d^2 over the height of the blend."""
    a, b = (r * r * (1 - pi / 4), r**3 * (5 / 3 - pi / 2)) if op == "fillet" else (r * r / 2, r**3 / 3)
    return P * a - T * b


def new_faces(old, new):
    return [f for f in new.faces if f.index not in {g.index for g in old.faces}]


@pytest.mark.parametrize("op", ["fillet", "chamfer"])
@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
def test_outline_with_inner_corner(op, k):
    """Around the top of a prism with oblique angles and an inner corner: mitres at all corners; volume, derivatives, number of faces."""
    m = sc.Model(k=k, r=.05 * k)
    p = [(0., 0.), (3., 0.), (1.4, 1.2), (.2, 2.5)]
    s = m.polygon([(m["k"] * x, m["k"] * y, 0) for x, y in p]).extrude(m["k"])
    b = getattr(s, op)(m["r"], at(k, k))
    A, P, T = outline(p)
    V = k**3 * (A - removed(P, T, .05, op))
    check(b, V, r=-k * k * (removed(P, T, .05 + 1e-5, op) - removed(P, T, .05 - 1e-5, op)) / 2e-5)
    d = dict(zip(m.names, b.measure()["d_measure"]))
    assert d["k"] * k + d["r"] * .05 * k == pytest.approx(3 * V, rel=1e-13)       # the volume is homogeneous of degree 3
    assert len(b.faces) == 6 + 4 and len(new_faces(s, b)) == 9
    assert [f.index for f in s.faces if f.index not in {g.index for g in b.faces}] == [f.index for f in s.faces if "start" not in f.tags]


def test_pocket_floor():
    """Concave edges and corners of a pocket: Steiner's formula for the box that a ball can sweep; spheres in the corners, exact cylinders."""
    m = sc.Model(r=.2)
    a, b, h = 2., 1.5, .7
    s = m.box(4, 3, 1) - m.box(a, b, 1, origin=(1, .75, 1 - h))
    f = s.fillet(m["r"], lambda e: 1 - h - 1e-9 < e.midpoint[2] < .99 and .9 < e.midpoint[0] < 3.1 and .7 < e.midpoint[1] < 2.3)

    def pocket(r):
        x, y, z = a - 2 * r, b - 2 * r, h - r
        return (x * y + 2 * r * (x + y) + pi * r * r) * z + x * y * r + pi * r * r * (x + y) / 2 + 2 / 3 * pi * r**3
    check(f, 12 - pocket(.2), r=-(pocket(.2 + 1e-5) - pocket(.2 - 1e-5)) / 2e-5)
    assert sorted(x.type for x in f.faces_with("fillet")) == ["cylinder"] * 8 + ["sphere"] * 4
    M = f.mesh(.3)
    assert M.measure() == pytest.approx(f.volume, rel=1e-3)


@pytest.mark.parametrize("op", ["fillet", "chamfer"])
def test_rims(op):
    """Hole with the seams of its wall, boss and its foot in one call: theorem of Pappus; other faces keep their numbers and tags."""
    m = sc.Model(R=.5, r=.1)
    s = m.box(4, 3, 1, origin=(-1, -1.5, 0)) - m.cylinder(m["R"], 3, origin=(0, 0, -1)) + m.cylinder(.6, 1, origin=(2, 0, 1))
    [f for f in s.faces if f.type == "plane" and f.point[2] == 0][0].tag("bottom")
    b = getattr(s, op)(m["r"], lambda e: e.type != "line" and e.midpoint[2] > .5)

    def ring(R, r, side):                                   # area of the section times the way of its centroid; side: is the material that is moved outside of R?
        A, c = (r * r * (1 - pi / 4), r * (5 / 6 - pi / 4) / (1 - pi / 4)) if op == "fillet" else (r * r / 2, r / 3)
        return 2 * pi * (R + side * c) * A

    def V(R, r):
        return 12 - pi * R * R + pi * .36 - ring(R, r, 1) - ring(.6, r, -1) + ring(.6, r, 1)
    check(b, V(.5, .1), R=(V(.5 + 1e-5, .1) - V(.5 - 1e-5, .1)) / 2e-5, r=(V(.5, .1 + 1e-5) - V(.5, .1 - 1e-5)) / 2e-5)
    assert {f.type for f in b.faces_with(op)} == ({"torus"} if op == "fillet" else {"cone"}) and len(b.faces_with(op)) == 6
    assert [f.index for f in b.faces_with("bottom")] == [f.index for f in s.faces_with("bottom")]


def test_one_edge_at_an_inner_corner():
    """The neighbouring edge becomes longer: one edge around the foot of a block, and one of the rim of a pocket."""
    m = sc.Model(r=.1)
    g = .01 * (1 - pi / 4)
    foot = (m.box(4, 3, 1) + m.box(2, 1, 1, origin=(1, 1, 1))).fillet(m["r"], lambda e: at(1)(e) and abs(e.midpoint[1] - 1) < 1e-9)
    check(foot, 14 + 2 * g, r=4 * .1 * (1 - pi / 4))
    rim = (m.box(4, 3, 2) - m.box(2, 1, 2, origin=(1, 1, 1))).fillet(m["r"], lambda e: at(2)(e) and abs(e.midpoint[1] - 1) < 1e-9)
    check(rim, 22 - 2 * g, r=-4 * .1 * (1 - pi / 4))
    assert len(foot.faces) == len(rim.faces) == 12


@pytest.mark.parametrize("op", ["fillet", "chamfer"])
def test_flush_ends(op):
    """A rib as long as its plate: the blends of its feet end in the planes of two faces."""
    m = sc.Model(r=.1, a=3.)
    s = m.box(m["a"], 2, .5) + m.box(m["a"], .4, 1, origin=(0, .8, .5))
    b = getattr(s, op)(m["r"], lambda e: at(.5)(e) and abs(e.midpoint[0] - 1.5) < 1e-9 and .7 < e.midpoint[1] < 1.3)
    A = .01 * (1 - pi / 4 if op == "fillet" else .5)
    check(b, 3 * (1.4 + 2 * A), a=1.4 + 2 * A, r=3 * 4 * A / .1)
    assert len(b.faces) == len(s.faces) + 6
    assert b.mesh(.3).measure() == pytest.approx(b.volume, rel=1e-2)


def test_end_across():
    """An end face that is oblique, or normal to the edge only now."""
    m = sc.Model(e=.3, r=.2)
    for w in (.3, 0.):
        m = sc.Model(e=w, r=.2)
        s = m.box(4, 2, 1) - m.box(4, 6, 4, origin=(3, -2, -2)).rotate(m["e"], axis=(0, 0, 1), origin=(3, 0, 0))
        b = s.fillet(m["r"], lambda e: at(1)(e) and abs(e.midpoint[1]) < 1e-9)
        # the section is swept to x = 3 - y tan(e), with its centroid at y = r (5/6 - pi/4) / (1 - pi/4)
        A, c = .04 * (1 - pi / 4), .2 * (5 / 6 - pi / 4) / (1 - pi / 4)
        check(b, s.volume - A * (3 - c * math.tan(w)))
        d = dict(zip(m.names, b.measure()["d_measure"]))["e"]
        assert d == pytest.approx(dict(zip(m.names, s.measure()["d_measure"]))["e"] + A * c / math.cos(w)**2, rel=1e-11)


def test_moved_and_mirrored():
    """Rotated, mirrored and scaled bodies give the same volumes and faces."""
    m = sc.Model(r=.1)
    s = m.box(3, 2, 1) - m.cylinder(.4, 3, origin=(1, 1, -1)) + m.box(.5, .6, .7, origin=(2, .5, 1))
    a = s.fillet(m["r"])
    for t in (s.rotate(1., axis=(1, 2, 3)), s.mirror((1, 1, 0)), s.scale(1.)):
        b = t.fillet(m["r"])
        assert b.volume == pytest.approx(a.volume, rel=1e-13) and b.area == pytest.approx(a.area, rel=1e-13)
        assert sorted(f.type for f in b.faces) == sorted(f.type for f in a.faces)


def test_partly_in_place():
    """Edges that need the general method do not stop the others: straight edges give planes, the joint of two cylinders a spline."""
    m = sc.Model(r=.05)
    s = m.box(4, 4, 1, origin=(-2, -2, -4)) + m.cylinder(1, 7, origin=(0, 0, -3.5)) + m.cylinder(.6, 3, axis=(1, 0, 0))
    joint = lambda e: e.type not in ("line", "circle") and e.midpoint[2] > -2     # noqa: E731
    corner = lambda e: e.type == "line" and abs(e.midpoint[2] + 3.5) < 1e-9 and abs(e.midpoint[0]) > 1.9     # noqa: E731
    b = s.chamfer(m["r"], lambda e: joint(e) or corner(e))
    one, two = s.chamfer(m["r"], joint), s.chamfer(m["r"], corner)
    assert b.volume - s.volume == pytest.approx(one.volume + two.volume - 2 * s.volume, rel=1e-9)
    assert sorted(f.type for f in b.faces_with("chamfer")).count("plane") == 4
    assert two.volume == pytest.approx(s.volume - 4 * .05**2 / 2, rel=1e-13)


def test_rebuild():
    """The recipe is evaluated again at other values, also where a radius then asks for the refusal."""
    m = sc.Model(a=2., r=.1)
    b = m.box(m["a"], 2, 1).fillet(m["r"])
    c = b.rebuild(a=3., r=.2)
    assert c.volume == pytest.approx(sc.Model().box(3, 2, 1).fillet(.2).volume, rel=1e-13)
    with pytest.raises(ValueError, match="too large"):
        b.rebuild(r=.6)


@pytest.mark.parametrize("op", ["fillet", "chamfer"])
def test_refusals(op):
    """Something in the space of a blend: a hole next to the edge, a hole under the face, rims that overlap, a wall that is used up."""
    m = sc.Model()
    plate = m.box(4, 2, 1)
    edge = lambda e: at(1)(e) and abs(e.midpoint[1]) < 1e-9     # noqa: E731
    rims = lambda e: at(1)(e) and e.type != "line"     # noqa: E731
    for s, e in ((plate - m.cylinder(.3, 3, origin=(2, .45, -1)), edge), (plate - m.cylinder(.3, 3, origin=(1, 1, -1)) - m.cylinder(.3, 3, origin=(1.9, 1, -1)), rims),
                 (m.box(4, .3, 1), at(1)), (m.box(4, 2, 1) - m.box(3.7, 1.7, 1, origin=(.15, .15, .5)), at(1))):
        with pytest.raises((ValueError, RuntimeError)):
            getattr(s, op)(.2, e)


def test_refusal_outlines_exchanged():
    """The walls of a pocket are thinner than two radii all around: the outlines on top pass each other without crossing."""
    m = sc.Model()
    s = m.box(4, 3, 1) - m.box(3.6, 2.6, 1, origin=(.2, .2, .5))
    for method in (None, "general"):
        with pytest.raises(ValueError, match="too large"):
            s.fillet(.21, at(1), method=method)


def test_touching_contact_curves():
    """degenerate_parameters where a contact curve touches another one, or an edge, only now; along a line or at one point."""
    top = lambda e: at(1)(e) and abs(e.midpoint[0] - 1) < 1e-9     # noqa: E731
    m = sc.Model(r=.5, b=1.)
    s = m.box(2, m["b"], 1).fillet(m["r"], top)
    d = s.degenerate_parameters()
    assert d["r"][0] == pytest.approx(2) and d["b"][0] == pytest.approx(1)
    assert set(s.translate(1, 0, 0).degenerate_parameters()) == {"r", "b"}
    assert not m.box(2, 2 * m["r"], 1).fillet(m["r"], top).degenerate_parameters()
    assert set(m.box(2, 1, 1).fillet(2 * m["r"], lambda e: top(e) and e.midpoint[1] < .1).degenerate_parameters()) == {"r"}
    m = sc.Model(x=2., r=.1)
    s = m.box(3, 2, 1) - m.cylinder(.4, 3, origin=(1, 1, -1)) - m.cylinder(.4, 3, origin=(m["x"], 1, -1))
    rims = lambda e: at(1)(e) and e.type != "line"     # noqa: E731
    for op in ("fillet", "chamfer"):
        d = getattr(s, op)(m["r"], rims).degenerate_parameters()
        assert d["x"][0] == pytest.approx(1) and d["r"][0] == pytest.approx(2) and d["r"][1] == pytest.approx((1.5, 1, 1))
        assert not getattr(s, op)(.9 * m["r"], rims).degenerate_parameters()


@pytest.mark.parametrize("i", range(0, 90, 3))
def test_random_parts(i):
    """Random parts of verification/blends: derivatives fit a homogeneous function, nothing is degenerate, the boundary is closed for the mesher."""
    p = parts()[i]
    m = sc.Model(k=p["k"], r=p["r"] * p["k"])
    s = make(m, p)
    b = s.fillet(m["r"], chosen(s, p)) if p["op"] == "fillet" else s.chamfer(m["r"], chosen(s, p))
    q = b.measure()
    assert sum(x * m[n].value for x, n in zip(q["d_measure"], m.names)) == pytest.approx(3 * q["measure"], rel=1e-11)
    assert not b.degenerate_parameters()
    t = b.tessellate(.01 * p["k"])
    e = Counter((int(x), int(y)) for q in t.triangles for x, y in zip(q, q[[1, 2, 0]]))
    assert set(e.values()) == {1} and all((y, x) in e for x, y in e)      # every edge once in both directions
