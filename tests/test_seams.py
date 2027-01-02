"""Unions and cuts leave out the edges that divide nothing, and keep those that mean something."""
import warnings
from math import acos, pi, sqrt

import numpy as np
import pytest

import structcad as sc


def counts(s):
    return len(s.faces), len(s.edges)


def same(s, t, d=()):
    """The same solid as with its seams, with the same derivatives, and no worse in a rebuild."""
    assert s.volume == pytest.approx(t.volume, rel=1e-12) and s.area == pytest.approx(t.area, rel=1e-12)
    a, b = (np.array(q.measure()["d_measure"]) for q in (s, t))
    assert a == pytest.approx(b, rel=1e-9, abs=1e-9 * np.abs(b).max(initial=0))
    assert not s.check()


@pytest.mark.parametrize("scale", [1e-3, 1., 1e3])
def test_lug(scale):
    """A cylinder tangent to a block of the same thickness: no arc stays inside the two plane faces, and the round end is one half."""
    m = sc.Model(R=10. * scale, t=5. * scale, L=30. * scale)
    R, t, L = m["R"], m["t"], m["L"]
    a, b = m.box(2 * R, t, L, origin=(-R, 0, 0)), m.cylinder(R, t, origin=(0, 0, L), axis=(0, 1, 0))
    s = a + b
    assert counts(s) == (6, 12) and counts(a.fuse(b, seams=True)) == (10, 16)
    same(s, a.fuse(b, seams=True))
    assert s.volume == pytest.approx((600 + 50 * pi) * 5 * scale**3, rel=1e-13)
    dv = dict(zip(m.names, s.measure()["d_measure"]))
    assert dv["R"] == pytest.approx((60 + 10 * pi) * 5 * scale**2, rel=1e-11) and dv["L"] == pytest.approx(100 * scale**2, rel=1e-11)
    r = s.rebuild(R=12 * scale)
    assert counts(r) == (6, 12) and r.volume == pytest.approx((720 + 72 * pi) * 5 * scale**3, rel=1e-13)
    e = s.mesh(4. * scale, order=2)                                      # moved nodes are those of the exact shape
    assert e.measure() == pytest.approx(s.volume, rel=2e-3)
    h = 1e-5 * scale
    x = e.sensitivity("R")
    assert x == pytest.approx((e.morph(R=m["R"].value + h) - e.morph(R=m["R"].value - h)) / (2 * h), abs=1e-6)


def test_curved_pieces():
    """Pieces of equal cylinders and cones, from both ends or cut and joined again, make two halves; a cylinder turned against the other keeps its circle."""
    m = sc.Model(R=10., t=5., L=30.)
    R, t, L = m["R"], m["t"], m["L"]
    c = m.cylinder(R, t)
    up = m.cylinder(R, t, origin=(0, 0, t))
    for other in (up, m.cylinder(R, t, origin=(0, 0, 2 * t), axis=(0, 0, -1))):
        assert counts(c + other) == (4, 6)
        same(c + other, c.fuse(other, seams=True))
    assert counts(m.cone(R, R / 2, t) + m.cone(R / 2, R / 4, t / 2, origin=(0, 0, t))) == (4, 6)
    assert counts(m.cone(R, R / 2, t) + m.cone(R / 2, R / 5, t / 2, origin=(0, 0, t))) == (6, 10)
    q = m.box(L, L, L)
    assert counts((c - q) + (c & q)) == (4, 6)
    assert counts(c + up.rotate(.5, (0, 0, 1))) == (6, 12)
    bore = m.box(40, 40, 2 * t).cut(m.cylinder(R / 2, t, origin=(20, 20, 0)), m.cylinder(R / 2, t, origin=(20, 20, t)))
    assert counts(bore) == (8, 18) and bore.volume == pytest.approx(16000 - 250 * pi, rel=1e-13)


def test_edges_that_stay():
    """Only now in one plane; tags and colours; a patch that was there before; a tag on the edge."""
    m = sc.Model(h=1., r=.2)
    a, b = m.box(1, 1, m["h"]), m.box(1, 1, 1, origin=(1, 0, 0))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert len((a + b).faces) == 7
    pad = m.cylinder(m["r"], m["h"], origin=(.5, .5, 0))
    assert len((a + pad).faces) == 6
    for name in ("load", "color=#ff0000"):
        s = a + pad.tag(name)
        assert len(s.faces) == 8 and sum(f.area for f in s.faces_with(name)) == pytest.approx(2 * pi * .04)
        assert len((a.tag(name) + pad.tag(name)).faces) == 6
    s = a.fuse(pad, seams=True)
    assert len(s.faces) == 8
    assert len((s - m.cylinder(.05, m["h"], origin=(.1, .1, 0))).faces) == 10      # the circles were there before the cut, the new bore has two halves
    assert len(s.rebuild(r=.3).faces) == 8
    wide = a + m.box(1, 1, m["h"], origin=(1, 0, 0))
    assert set(max(wide.faces, key=lambda f: f.point[2]).tags) == {"end", "zmax"}
    sheets = m.rect(1, 1) + m.rect(1, 1, origin=(1, 0, 0))
    assert len(sheets.faces) == 2


def test_partial_arc():
    """A cylinder that stands out of a block by less than half a turn: its arc is one face, whatever the place of its seam."""
    for w in np.linspace(0, 2 * pi, 9)[:-1] + .1:
        m = sc.Model(h=3.)
        h, R = 3., 5.
        c = m.cylinder(R, 2).rotate(w, (0, 0, 1))
        s = m.box(20, 20, 2, origin=(-10, m["h"] - 20, 0)) + c
        g = R * R * acos(h / R) - h * sqrt(R * R - h * h)
        assert len(s.faces) == 8 and s.volume == pytest.approx(800 + 2 * g, rel=1e-12), w
        dv = s.measure()["d_measure"][0]
        assert dv == pytest.approx(-4 * sqrt(R * R - h * h), rel=1e-10)
        assert sum(f.type == "cylinder" for f in s.faces) == 1


def test_last_digits():
    """The same faces for 50 variants of the last digits, turned and far from the origin."""
    rng = np.random.default_rng(3)
    for k in range(50):
        e = 1 + 4e-16 * rng.integers(-3, 4, 4)
        m = sc.Model(R=10. * e[0], L=30. * e[1])
        s = m.box(2 * m["R"], 5. * e[2], m["L"], origin=(-m["R"], 0, 0)) + m.cylinder(m["R"], 5. * e[2], origin=(0, 0, m["L"]), axis=(0, 1, 0))
        t = (m.box(2 * m["R"], 5., m["L"], origin=(-m["R"], 0, 0)).rotate(.7, (1, 2, 3)).translate((100 * e[3], 7, 9))
             + m.cylinder(m["R"], 5., origin=(0, 0, m["L"]), axis=(0, 1, 0)).rotate(.7, (1, 2, 3)).translate((100 * e[3], 7, 9)))
        assert counts(s) == counts(t) == (6, 12)


def touch_lines(s):
    """Lengths of the edges with more than two sides of faces, where a solid touches itself."""
    return [d.entities[-1].length for d in s.check() if d.kind == "crowded edge"]


@pytest.mark.parametrize("scale", [1e-3, 1., 1e3])
def test_solid_that_touches_itself(scale):
    """A bore tangent to a side of its block: where a union makes this side larger, the line of contact stays an edge of both faces, and the mesh is joined there."""
    m = sc.Model(r=.5 * scale)
    r, k = m["r"], scale
    bore = m.box(2 * k, 2 * k, 2 * k) - m.cylinder(r, k, origin=(2 * k - r, k, .5 * k), axis=(0, 0, 1))              # closed at both ends: the line lies inside of the side
    through = m.box(2 * k, 2 * k, 2 * k) - m.cylinder(r, 3 * k, origin=(2 * k - r, k, -.5 * k), axis=(0, 0, 1))      # the line divides the side
    above, half, whole = m.box(k, k, k, origin=(k, 0, 2 * k)), m.box(1.5 * k, 1.5 * k, 1.5 * k, origin=(.5 * k, .25 * k, k)), m.box(2 * k, 2 * k, k, origin=(0, 0, 2 * k))
    for a, b, v, dv, line in ((bore, above, 9 - pi / 4, -pi, 1), (through, whole, 12 - pi / 2, -2 * pi, 2), (bore, half, 9.125 - pi / 8, -pi / 2, .5)):
        for s in (a + b, b + a, a.fuse(b, seams=True).unify()):
            assert len(s.solids) == 1 and len(s.faces) < len(a.fuse(b, seams=True).faces)
            assert [d.kind for d in s.check()] == ["crowded edge"] and touch_lines(s) == pytest.approx([line * k], rel=1e-12)
            assert s.volume == pytest.approx(v * k**3, rel=1e-12) and s.measure()["d_measure"][0] == pytest.approx(dv * k**2, rel=1e-10)
            M = s.mesh(.5 * k)
            assert M.n_inverted == 0 and M.measure() == pytest.approx(s.volume, rel=1e-2)
        t = (a + b).rebuild(r=.4 * k)
        assert touch_lines(t) == pytest.approx([line * k], rel=1e-12) and t.volume < (v + 1) * k**3
