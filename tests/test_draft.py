"""Draft angles: sections move in proportion to the height, which gives closed formulas; OCCT: verification/occt/draft_occ.py."""
import numpy as np
import pytest
import structcad as sc
from math import atan, pi, tan
from test_fillet import LOOP, rebuild_check
from test_mesh import gradcheck

Z = (0, 0, 1)
near = lambda a, b: abs(a - b) < 1e-9
side = lambda f: abs(f.normal[2]) < .5


def volume(A, P, lo, hi, t, k=pi):
    """Walls between the heights lo and hi over the neutral plane, section A - P h t + k (h t)^2 (k = pi for smooth outlines, 4 for rectangles)."""
    g = lambda h: A * h - P * t * h * h / 2 + k * t * t * h**3 / 3
    return g(hi) - g(lo)


def both(s, a, V):
    """Volume and its derivative with respect to the angle, the first parameter."""
    assert s.volume == pytest.approx(V(tan(a)), rel=1e-9)
    h = 1e-4
    assert s.measure()["d_measure"][0] == pytest.approx((V(tan(a + h)) - V(tan(a - h))) / 2 / h, rel=1e-7)


@pytest.mark.parametrize("a", [.1, 0., -.1])
def test_planes(a):
    m = sc.Model(a=a, z=1.)
    b = m.box(2, 3, 4)
    both(b.draft(m["a"], "xmax", ((0, 0, 0), Z)), a, lambda t: 24 - 24 * t)
    s = b.draft(m["a"], side, ((0, 0, m["z"]), Z))
    both(s, a, lambda t: volume(6, 10, -1, 3, t, 4))
    assert len(s.faces_with("xmax")) == 1
    rebuild_check(s)
    gradcheck(s.mesh(1.))
    # inclined pull direction: the angle counts from it
    both(b.draft(m["a"], "xmax", ((0, 0, 0), Z), direction=(.2, 0, 1)), a, lambda t: 24 + 24 * tan(atan(.2) - atan(t)))


@pytest.mark.parametrize("a", [.1, 0., -.1])
def test_cylinders(a):
    """Shaft, hole and boss; a drafted cylinder is a cone, and a second draft replaces the first."""
    m = sc.Model(a=a)
    c = m.cylinder(1, 2)
    V = lambda t: volume(pi, 2 * pi, 0, 2, t)
    both(c.draft(m["a"], side, ((0, 0, 0), Z)), a, V)
    both(c.draft(.3, side, ((0, 0, 0), Z)).draft(m["a"], side, ((0, 0, 0), Z)), a, V)
    both(m.cone(1, .5, 2).draft(m["a"], side, ((0, 0, 0), Z)), a, V)
    both(c.draft(m["a"], side, ((0, 0, 0), Z), direction=(0, 0, -1)), a, lambda t: V(-t))
    both((m.box(4, 4, 1, origin=(-2, -2, 0)) - m.cylinder(1, 3, origin=(0, 0, -1))).draft(m["a"], lambda f: f.type == "cylinder", ((0, 0, 0), Z)), a, lambda t: 16 - volume(pi, 2 * pi, 0, 1, -t))
    both((m.box(4, 4, 1, origin=(-2, -2, -1)) + m.cylinder(1, 1)).draft(m["a"], lambda f: f.type == "cylinder", ((0, 0, 1), Z)), a, lambda t: 16 + volume(pi, 2 * pi, -1, 0, t))


@pytest.mark.parametrize("a", [.1, 0., -.1])
def test_tangent_walls(a):
    """One wall is picked, those that join it smoothly follow; their common edges stay straight."""
    m = sc.Model(a=a)
    s = m.box(2, 3, 1).fillet(.5, lambda e: near(e.midpoint[2], .5)).draft(m["a"], "ymin", ((0, 0, .3), Z))
    both(s, a, lambda t: volume(6 - .25 * (4 - pi), 6 + pi, -.3, .7, t))
    assert sorted({f.type for f in s.faces}) == ["cone", "plane"]
    gradcheck(s.mesh(.6))


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
@pytest.mark.parametrize("a", [.1, 0., -.1])
def test_spline_walls(a, k):
    m = sc.Model(a=a)
    b = m.face(m.spline([tuple(k * x for x in p) for p in LOOP], closed=True))
    A, P = b.area / k**2, sum(e.length for e in b.edges) / k
    s = b.extrude(k).draft(m["a"], side, ((0, 0, .3 * k), Z))
    V, t = lambda t: volume(A, P, -.3, .7, t), tan(a)
    assert s.volume / k**3 == pytest.approx(V(t), rel=1e-8)
    assert s.measure()["d_measure"][0] / k**3 == pytest.approx((V(t + 1e-4) - V(t - 1e-4)) / 2e-4 * (1 + t * t), rel=1e-7)


@pytest.mark.parametrize("a", [.1, 0., -.1])
@pytest.mark.parametrize("all_", [True, False])
def test_spline_and_plane(a, all_):
    """The walls meet at sharp edges, so the spline wall is needed beyond its old ends. Checked at the walls: normal and neutral curve."""
    m = sc.Model(a=a, h=.8)
    b = m.face(m.wire(m.spline([(0, 0, 0), (1, m["h"], 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1)
    s = b.draft(m["a"], side if all_ else lambda f: f.type == "nurbs", ((0, 0, .3), Z))
    rebuild_check(s)
    gradcheck(s.mesh(.4))
    f = [f for f in s.faces if f.type == "nurbs"][0]
    assert f.normal[2] * (1 if f.normal[1] > 0 else -1) == pytest.approx(np.sin(a), abs=1e-9)


def test_refused():
    m = sc.Model()
    b, r = m.box(2, 3, 4), ((0, 0, 0), Z)
    for match, f in {
        "parallel to the neutral plane": lambda: b.draft(.1, "zmax", r),
        "sphere": lambda: m.sphere(1).draft(.1, lambda f: True, r),
        "not parallel to the direction": lambda: m.cylinder(1, 2, axis=(1, 0, 0)).draft(.1, lambda f: f.type == "cylinder", r),
        "vanishes|cross itself|run into": lambda: b.draft(.3, side, r),
        "axis of face": lambda: b.fillet(.2, lambda e: near(e.midpoint[2], 4)).draft(.1, "xmax", r),
        "reach its axis": lambda: m.cylinder(1, 2).draft(.5, side, r),
        "run into|cross itself": lambda: (m.box(4, 4, 1, origin=(-2, -2, 0)) - m.cylinder(1, 3, origin=(.9, 0, -1))).draft(.2, lambda f: f.type == "cylinder", r),
        "between -90": lambda: b.draft(2., side, r),
        "lies in the neutral plane": lambda: b.draft(.1, "xmax", r, direction=(1, 0, 0)),
        "no faces": lambda: b.draft(.1, "nothing", r),
        "tip": lambda: m.cone(1, 0, 2).draft(.1, lambda f: f.type == "cone", r),
    }.items():
        with pytest.raises(ValueError, match=match):
            f()
