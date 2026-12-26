"""Errors that a first user found: closed curves in one piece, empty selections, faces at an edge."""
import numpy as np
import pytest

import structcad as sc

OUTLINE = [(1, .1, 0), (.5, .2, 0), (0, 0, 0), (.5, -.1, 0), (1, .1, 0)]


def shoelace(curve, n=20000):
    x = np.array([curve.edges[0].point_at(f) for f in np.linspace(0, 1, n)])
    return abs(np.sum(x[:-1, 0]*x[1:, 1] - x[1:, 0]*x[:-1, 1]))/2


def test_face_of_one_closed_curve():
    """A spline whose last point is its first one gave a face of area 0 without a message, and could not be extruded."""
    m = sc.Model(r=.02)
    s = m.spline(OUTLINE)
    A = shoelace(s)
    for w in (s, m.wire(s)):
        f = m.face(w)
        assert len(f.edges) == 2 and not f.check() and f.area == pytest.approx(A, rel=1e-6)
        assert f.extrude((0, 0, 2)).volume == pytest.approx(2*A, rel=1e-6)
        assert m.face(w, m.circle(m["r"], (.5, .05, 0))).area == pytest.approx(A - np.pi*4e-4, rel=1e-6)
    b = m.bspline([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 0)])
    assert m.face(m.wire(b)).area == pytest.approx(shoelace(b), rel=1e-6)


def test_face_of_a_closed_spline_follows_the_parameters():
    m = sc.Model(c=2.)
    f = m.face(m.spline([(m["c"]*x, y, z) for x, y, z in OUTLINE]))
    h = 1e-5
    assert f.measure()["d_measure"][0] == pytest.approx((f.rebuild(c=2 + h).area - f.rebuild(c=2 - h).area)/(2*h), rel=1e-7)


def test_face_joins_ends_that_coincide_and_names_a_gap():
    m = sc.Model()
    assert m.face(m.polyline([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 0, 0)])).area == pytest.approx(.5)
    with pytest.raises(ValueError, match=r"not closed: its ends \(0, 0, 0\) and \(1, 1, 0\) are 1.41421 apart"):
        m.face(m.polyline([(0, 0, 0), (1, 0, 0), (1, 1, 0)]))


def test_empty_selections_say_why():
    m = sc.Model()
    pin = m.cylinder(3, 8)
    with pytest.raises(ValueError, match="no edge has the tag 'top'; the edges have no tags"):
        pin.fillet(.5, "top")
    with pytest.raises(ValueError, match="none of the 1 selected edges has a corner"):
        pin.fillet(.5, lambda e: e.smooth and e.midpoint[0] > 0)
    with pytest.raises(ValueError, match="no face has the tag 'top'; the faces have the tags 'end', 'side'"):
        pin.shell(.5, "top")
    with pytest.raises(ValueError, match="the rule is false for all 12 edges"):
        m.box(1, 1, 1).chamfer(.1, lambda e: e.length > 2)


def test_faces_at_an_edge():
    m = sc.Model()
    b = m.box(1, 2, 3)
    assert all(len(e.faces) == 2 and all(e in f.edges for f in e.faces) for e in b.edges)
    assert [len(e.faces) for e in m.rect(1, 1).edges] == [1]*4 and m.line((0, 0, 0), (1, 0, 0)).edges[0].faces == []
    s = b.fillet(.1, lambda e: any("zmax" in f.tags for f in e.faces))
    assert len(s.faces) == 10 and len(b.fillet(.1, lambda e: all("zmax" not in f.tags for f in e.faces)).check()) == 0
    with pytest.raises(ValueError, match="Shape.edges"):
        b.faces[0].edges[0].faces


def boundary_gap(shape, face, edge, n=60):
    """Largest distance of an edge from the surface of a face, whose patch is evaluated without the outline."""
    z, worst = face.spline(), 0
    for f in np.linspace(.01, .99, n):
        x = np.array(edge.point_at(f))
        g = min(((a, b) for a in np.linspace(0, 1, 81) for b in (0., 1.)), key=lambda q: np.linalg.norm(z.evaluate(np.array([q]))[0, 0] - x))
        uv = np.array(g)
        for _ in range(12):
            S = z.evaluate(uv[None])[0]
            uv = np.clip(uv + np.linalg.lstsq(S[1:].T, x - S[0], rcond=None)[0], 0, 1)
        worst = max(worst, np.linalg.norm(z.evaluate(uv[None])[0, 0] - x))
    return worst


@pytest.mark.parametrize("cut", [False, True])
def test_loft_of_a_part_of_a_spline_is_exact(cut):
    """The part was replaced by a cubic through fixed points: the surface missed its own section by 3e-5 of 80, and check() found faces that cross."""
    m = sc.Model(a=.6, q=.31)
    x = np.linspace(0, 1, 9)
    c = m.spline([(80*t, 9*np.sin(5*t), 0) for t in x])
    c = c.trim(m["q"]*10, 7.) if cut else m.wire(m.spline([(80*t, 9*np.sin(np.pi*t), 0) for t in x] + [(40, -9, 0), (0, 0, 0)]))
    s = m.loft([c.rotate(m["a"]*k).translate(0, 0, 100*k) for k in (0, .5, 1.)], solid=False)
    low = [e for e in s.edges if abs(e.point_at(.3)[2]) < 1e-9 and abs(e.point_at(.7)[2]) < 1e-9]
    assert low and max(boundary_gap(s, e.faces[0], e) for e in low) < 1e-9
    h, d = 1e-5, s.measure()["d_measure"]
    for i, k in enumerate(m.names):
        v = m.values[k]
        assert d[i] == pytest.approx((s.rebuild(**{k: v + h}).area - s.rebuild(**{k: v - h}).area)/(2*h), rel=1e-6, abs=1e-5)


def test_messages_for_a_first_script():
    m = sc.Model(L=2., r=1.)
    with pytest.raises(KeyError, match="unknown parameter 'x': the model has L, r"):
        m["x"]
    with pytest.raises(ValueError, match="use 'tri', 'quad', 'tet'"):
        m.box(1, 1, 1).mesh(1, element="tet10")
    with pytest.warns(UserWarning, match=r"sc.rad\(90\)"):
        m.box(1, 1, 1).rotate(90)
