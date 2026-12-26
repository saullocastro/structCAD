"""Offsets, corners and ends of planar wires."""
import numpy as np
import pytest
import structcad as sc
from math import hypot, pi, sqrt, tan
from test_curves import check, distances, points
from test_mesh import conforming, gradcheck


def ell(m, k=1.0):
    a = m["a"]
    return m.polyline([(0, 0, 0), (4 * k, 0, 0), (4 * k, k, 0), (a, k, 0), (a, 3 * k, 0), (0, 3 * k, 0)], closed=True)


def blob(m):
    return m.spline([(0, 0, 0), (2, -.5, 0), (3, m["a"], 0), (1, 2, 0), (0, 1, 0)], closed=True)


def peanut(m):
    return m.spline([(0, 1, 0), (-2, .8, 0), (-2.5, 0, 0), (-2, -.8, 0), (0, -m["a"], 0), (2, -.8, 0), (2.5, 0, 0), (2, .8, 0)], closed=True)


@pytest.mark.parametrize("k", [1e-3, 1.0, 1e3])
def test_polygon(k):
    m = sc.Model(a=1.5 * k, d=0.3 * k)
    w, d = ell(m, k), .3 * k
    A, P = 7 * k * k, 14 * k
    # outside: five convex corners and one that turns inwards, where d^2 (1 - pi/4) is lost
    o = w.offset_wire(m["d"])
    assert m.face(o).area == pytest.approx(A + P * d + 5 * pi / 4 * d * d - d * d, rel=1e-12)
    for j in ("sharp", "natural"):
        o = w.offset_wire(m["d"], j)
        assert len(o.edges) == 6 and m.face(o).area == pytest.approx(A + P * d + 4 * d * d, rel=1e-12)
    i = w.offset_wire(-m["d"])
    assert m.face(i).area == pytest.approx(A - P * d + 5 * d * d - pi / 4 * d * d, rel=1e-12)
    for s in (w.offset_wire(m["d"]), i):
        check(s, h=1e-3 * k)
        assert np.abs(distances(w, points(s, 12)) - d).max() < 1e-12 * k


def test_orientation_does_not_matter():
    m = sc.Model()
    p = [(0, 0, 1), (4, 0, 1), (4, 3, 1), (1, 1, 1)]
    a, b = (m.face(m.polyline(q, closed=True).offset_wire(.2)).area for q in (p, p[::-1]))
    assert a == pytest.approx(b, rel=1e-13)


def test_convex_steiner():
    """Outside a convex wire: area A + P d + pi d^2 and length P + 2 pi d, in any plane."""
    m = sc.Model(a=1.2, d=0.4, t=0.7)
    w = m.wire(m.spline([(0, 0, 0), (1.5, -m["a"], 0), (3, 0, 0)]), m.arc3((3, 0, 0), (2, 1.5, 0), (0, 1, 0)), m.line((0, 1, 0), (0, 0, 0))).rotate(m["t"], (1, 2, .5))
    o = w.offset_wire(m["d"])
    assert o.length == pytest.approx(w.length + 2 * pi * .4, rel=1e-10)
    assert m.face(o).area == pytest.approx(m.face(w).area + .4 * w.length + pi * .16, rel=1e-10)
    check(o)
    back = o.offset_wire(-.39)                                    # the joints shrink again
    assert m.face(back).area == pytest.approx(m.face(w).area + .01 * w.length + pi * 1e-4, rel=1e-9)
    whole = o.offset_wire(-.4)                                   # and vanish: the wire itself again
    assert m.face(whole).area == pytest.approx(m.face(w).area, rel=1e-9) and whole.length == pytest.approx(w.length, rel=1e-9)
    assert distances(w, points(whole, 12)).max() < 1e-6              # 5e-7 from the fit of the moved spline, the same at -.3


def test_parts_disappear_and_split():
    m = sc.Model(a=0.5, d=0.3)
    w = m.polyline([(0, 0, 0), (3, 0, 0), (3, 2, 0), (2, 2, 0), (2, m["a"], 0), (1, m["a"], 0), (1, 2, 0), (0, 2, 0)], closed=True)
    o = w.offset_wire(-m["d"])                                    # web thinner than twice the distance
    assert o.info["loops"] == 2 == len(o.loops) and np.abs(distances(w, points(o, 12)) - .3).max() < 1e-12
    check(o, h=5e-4)
    assert sum(m.face(l).area for l in o.loops) == pytest.approx(2 * m.face(o.loops[0]).area, rel=1e-12)
    o = w.offset_wire(.55)                                        # the gap between the legs closes
    assert np.abs(distances(w, points(o, 12)) - .55).max() < 1e-12
    with pytest.raises(ValueError, match="nothing is left"):
        w.offset_wire(-1.2)
    with pytest.raises(ValueError, match="changes at|exactly this"):
        w.offset_wire(-.25)


@pytest.mark.parametrize("make,a,d", [(blob, 1.0, .3), (blob, 1.0, -.3), (blob, 1.0, -.55), (peanut, .3, -.7), (peanut, .3, .7)])
def test_splines(make, a, d):
    """The last inner ones have parts with a smaller radius than the distance: loops with two tips."""
    m = sc.Model(a=a, d=abs(d))
    w = make(m)
    o = w.offset_wire(m["d"] if d > 0 else -m["d"])
    assert np.abs(distances(w, points(o, 12)) - abs(d)).max() < 5e-6
    assert len(o.loops) == (2 if d == -.7 else 1)
    check(o, 2e-8, 1e-3)


def test_circle_collapses():
    m = sc.Model(r=2.0)
    c = m.circle(m["r"])
    o = c.offset_wire(-.5)
    assert o.length == pytest.approx(3 * pi, rel=1e-13) and o.measure()["d_measure"][0] == pytest.approx(2 * pi)
    for d in (-2.0, -2.5):
        with pytest.raises(ValueError):
            c.offset_wire(d)


def test_open_wire():
    m = sc.Model(a=2.0, d=0.2)
    w = m.polyline([(0, 0, 0), (2, 0, 0), (2, m["a"], 0)])
    r, l = w.offset_wire(m["d"]), w.offset_wire(-m["d"])          # right is outside of this left turn
    assert r.length == pytest.approx(4 + pi / 2 * .2) and l.length == pytest.approx(4 - .4)
    assert w.offset_wire(m["d"], "sharp").length == pytest.approx(4.4)
    check(r)
    check(l)
    s = m.line((0, 0, 0), (0, 0, 1))
    with pytest.raises(ValueError, match="normal"):
        s.offset_wire(.1)
    assert s.offset_wire(.1, normal=(1, 0, 0)).edges[0].midpoint == pytest.approx((0, .1, .5))


def test_natural_joint_of_arcs():
    """Two equal arcs that meet at an angle: the moved circles are continued to their crossing."""
    m = sc.Model(h=0.6, d=0.2)
    w = m.wire(m.arc3((0, 0, 0), (1, -m["h"], 0), (2, 0, 0)), m.arc3((2, 0, 0), (1, m["h"], 0), (0, 0, 0)))
    o = w.offset_wire(m["d"], "natural")
    R, c = (1 + .36) / 1.2, (1 + .36) / 1.2 - .6
    assert len(o.edges) == 2 and max(abs(p[0] - 1) for p in points(o)) == pytest.approx(sqrt((R + .2)**2 - c * c), rel=1e-12)
    check(o)


def test_refused_wires():
    m = sc.Model(z=0.0)
    with pytest.raises(ValueError, match="itself"):
        m.polyline([(0, 0, 0), (2, 2, 0), (2, 0, 0), (0, 2, 0)], closed=True).offset_wire(.1)
    with pytest.raises(ValueError, match="planar"):
        m.polyline([(0, 0, 0), (2, 0, 0), (2, 2, .1), (0, 2, 0)], closed=True).offset_wire(.1)
    with pytest.raises(ValueError, match="only for the current value"):
        m.polyline([(0, 0, 0), (1, m["z"], 0), (2, 0, 0), (0, 2, 0)], closed=True).offset_wire(.1)
    with pytest.raises(ValueError, match="zero"):
        m.circle(1).offset_wire(0)


def test_fillet_and_chamfer_of_corners():
    m = sc.Model(a=1.5, r=0.3)
    w = ell(m)
    f = w.fillet_corners(m["r"])
    assert len(f.edges) == 12 and m.face(f).area == pytest.approx(7 - 4 * .09 * (1 - pi / 4), rel=1e-12)
    check(f)
    c = w.chamfer_corners(m["r"], lambda v: v.point[0] == 0, length2=.2)
    assert len(c.edges) == 8 and m.face(c).area == pytest.approx(7 - 2 * .5 * .3 * .2, rel=1e-12)
    check(c)
    with pytest.raises(ValueError, match="overlap"):
        w.fillet_corners(.6)
    with pytest.raises(ValueError, match="too large"):
        w.fillet_corners(5, lambda v: v.point[0] == 4 and v.point[1] == 0)
    s = m.wire(m.spline([(0, 0, 0), (1, .8, 0), (2, .5, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0))).fillet_corners(.1)
    assert len(s.edges) == 4
    unit = lambda t: np.array(t) / np.linalg.norm(t)
    for e in s.edges:                                             # smooth all along
        assert any(np.allclose(k.point_at(0.), e.point_at(1.)) and np.dot(unit(k.tangent_at(0.)), unit(e.tangent_at(1.))) > 1 - 1e-12 for k in s.edges)


def test_trim_and_extend():
    m = sc.Model(a=1.5, d=0.3)
    w = m.polyline([(0, 0, 0), (2, 0, 0), (2, m["a"], 0)])
    cut = m.line((0, .7, 0), (3, 1., 0))
    t = w.trim(start=m["d"], end=cut)
    assert t.length == pytest.approx(1.7 + .9)
    check(t)
    assert w.trim(end=2.5).length == pytest.approx(1.0)
    a = m.arc(m["a"], 0, 1, (0, 0, 0))
    assert a.extend(end=m["d"], natural=True).length == pytest.approx(1.8) and len(a.extend(end=.3, natural=True).edges) == 1
    e = a.extend(end=m.line((-1, 0, 0), (-1, 3, 0)))
    assert points(e)[:, 0].min() == pytest.approx(-1)
    check(e)
    assert m.line((0, 0, 0), (0, 0, 1)).extend(start=1, end=m.line((-1, 0, 3), (1, 0, 3))).length == pytest.approx(4)
    for f in (lambda: w.trim(start=5), lambda: w.trim(end=m.line((5, 0, 0), (5, 1, 0))), lambda: ell(m).trim(start=1), lambda: w.extend(end=m.line((5, 0, 0), (5, 1, 0))), lambda: w.trim()):
        with pytest.raises(ValueError):
            f()


def test_mesh_of_frame():
    m = sc.Model(a=1.0, d=0.2)
    w = blob(m)
    M = m.face(w, w.offset_wire(-m["d"])).mesh(0.3)
    conforming(M)
    gradcheck(M)


def test_notch():
    """Shallow to deep: the moved sides cross their neighbours, or edges far away."""
    m = sc.Model(h=0.5)
    w = m.polyline([(0, 0, 0), (2, 0, 0), (2, 2, 0), (1, 2 - m["h"], 0), (0, 2, 0)], closed=True)
    for h in (.05, .5, 1.5):
        o = w.rebuild(h=h).offset_wire(.2)
        assert np.abs(distances(w.rebuild(h=h), points(o, 12)) - .2).max() < 1e-12
