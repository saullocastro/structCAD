"""Filling of closed boundaries and holes."""
import numpy as np
import pytest
import structcad as sc
from math import pi
from test_curves import check
from test_mesh import conforming, gradcheck

X, Y = (1, 0, 0), (0, 1, 0)


def ball(m, r=1.0, top=pi / 2):
    return m.arc((0, 0, 0), r, -pi / 2, top, normal=(0, -1, 0)).revolve()


def tube(m, k=1.0):
    return m.circle((0, 0, 0), k).extrude(4 * k) - m.cylinder(m["r"], 2 * k, origin=(0, 0, 2 * k), axis=X)


hole = lambda k: lambda e: 0.5 * k < e.midpoint[2] < 3.5 * k


def distance(s, f):
    return max(abs(f(np.array(x))) for q in s.faces_with("fill") for x in s.model._m.facets(q.index)[0])


def test_flat():
    m = sc.Model(a=2.0)
    a = m["a"]
    for pts, area, d in [([(0, 0, 0), (a, 0, 0), (2, 2, 0), (0, 2, 0)], 4, 1), ([(0, 0, 0), (a, 0, 0), (1, 2, 0)], 2, 1)]:
        s = m.fill(m.polyline(pts, closed=True))
        assert s.area == pytest.approx(area, rel=1e-12) and s.measure()["d_measure"][0] == pytest.approx(d, rel=1e-9)
    s = m.fill(m.circle((0, 0, 0), a))
    assert s.area == pytest.approx(4 * pi, rel=1e-10) and s.measure()["d_measure"][0] == pytest.approx(4 * pi, rel=1e-9)


@pytest.mark.parametrize("c,far", [(0, .07), (1, 3.5e-3), (2, 3.5e-4)])
@pytest.mark.parametrize("k", [1e-3, 1.0, 1e3])
def test_round_hole_in_cylinder(k, c, far):
    m = sc.Model(r=0.5 * k)
    s = tube(m, k).fill_hole(hole(k), continuity=c)
    assert s.info["position"] < 1e-11 * k and (c == 0 or s.info["angle"] < 1e-9)
    assert distance(s, lambda x: np.hypot(x[0], x[1]) - k) < far * k
    assert s.area == pytest.approx(8 * pi * k * k, rel=far / 50)
    if c and k == 1:
        check(s, 2e-8, 4e-3)


@pytest.mark.parametrize("c,far", [(0, .03), (1, 2e-4), (2, 1e-3)])
def test_square_hole_in_sphere(c, far):
    m = sc.Model(r=0.6)
    s = (ball(m) - m.box(m["r"], .6, 2, origin=(-.3, -.25, 0)).rotate(.2, (1, 1, 0))).fill_hole(continuity=c)
    assert s.info["position"] < 1e-10 and distance(s, lambda x: np.linalg.norm(x) - 1) < far
    assert s.volume == pytest.approx(4 * pi / 3, rel=2e-3 if c == 0 else 5e-5)
    if c:
        assert s.info["angle"] < 1e-8 and s.info["inner_angle"] < 1e-5
    if c == 2:
        assert s.info["curvature"] < 1e-6
        check(s, 1e-8, 4e-3)


def test_cap_of_sphere_is_a_solid():
    m = sc.Model(R=1.1)
    e = []
    for c in (0, 1, 2):
        s = ball(m, m["R"], 1.0).fill_hole(continuity=c)
        assert len(s.solids) == 1 and s.contains((0, 0, 0))
        assert s.measure()["d_measure"][0] == pytest.approx(3 * s.volume / 1.1, rel=1e-9)      # similar shapes
        e.append(abs(s.volume / (4 * pi / 3 * 1.1**3) - 1))
    assert e[0] < 2e-2 and e[1] < 1.2e-3 and e[2] < 2e-4


def test_mesh_of_filled_hole():
    m = sc.Model(r=0.5)
    M = tube(m).fill_hole(hole(1), continuity=1).mesh(0.4)
    conforming(M)
    gradcheck(M)


def test_points_inside():
    m = sc.Model(b=2.0, z=0.5, y=0.6)
    P = [(1, 1, m["z"]), (.5, m["y"], .2)]
    s = m.fill(m.polyline([(0, 0, 0), (2, 0, .3), (2, m["b"], 0), (0, 2, .3)], closed=True), points=P)
    assert s.info["points"] < 1e-9 and s.info["inner_curvature"] < 0.1
    check(s, 1e-8)
    with pytest.raises(ValueError):
        m.fill(m.polyline([(0, 0, 0), (2, 0, .3), (2, 2, 0), (0, 2, .3)], closed=True), points=[(5, 5, 0)])


def test_reversed_boundary():
    m = sc.Model()
    p = [(0, 0, 0), (2, 0, .3), (2, 2, 0), (.5, 2.2, .3), (-.2, 1, 0)]
    assert m.fill(m.polyline(p, closed=True)).area == pytest.approx(m.fill(m.polyline(p[::-1], closed=True)).area, rel=1e-11)


def test_refused():
    m = sc.Model()
    with pytest.raises(ValueError):
        m.fill(m.polyline([(0, 0, 0), (1, 0, 0), (1, 1, 0)]))
    with pytest.raises(ValueError):
        m.fill(m.polyline([(0, 0, 0), (3, 0, 0), (3, 3, 0), (1.5, .5, 0), (0, 3, 0)], closed=True))
    with pytest.raises(ValueError):
        m.fill(m.circle((0, 0, 0), 1), continuity=1)
