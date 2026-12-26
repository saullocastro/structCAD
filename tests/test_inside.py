"""Points inside or outside of solids, decided by formulas for the points closest to the boundary, where triangles cannot decide."""
import numpy as np
import pytest
import structcad as sc


def box(x, a, b):
    """Negative inside the box from a to b."""
    return max(max(a[i] - x[i], x[i] - b[i]) for i in range(3))


def cyl(x, ax, c, r):
    """Negative inside the endless cylinder about the axis ax through c."""
    return np.hypot(*[x[i] - c[i] for i in range(3) if i != ax]) - r


def drilled(m):
    """Block with a hole."""
    return m.box(4, 3, 1) - m.cylinder(.5, 3, origin=(2, 1.5, -1)), lambda x: max(box(x, (0, 0, 0), (4, 3, 1)), -cyl(x, 2, (2, 1.5, 0), .5)), (-.1, -.1, -.1), (4.1, 3.1, 1.1)


def ball(m):
    """Sphere with an eccentric hole: thin rims beside the hole."""
    return m.sphere(1) - m.cylinder(.6, 3, origin=(.1, 0, -1.5)), lambda x: max(np.linalg.norm(x) - 1, -cyl(x, 2, (.1, 0, 0), .6)), (-1.1,) * 3, (1.1,) * 3


def cone(m):
    """Cone with a tip and a block cut away."""
    return m.cone(1, 0, 2) - m.box(1, 1, 1, origin=(0, 0, -.5)), lambda x: max(-x[2], np.hypot(x[0], x[1]) - (1 - x[2] / 2), -box(x, (0, 0, -.5), (1, 1, .5))), (-1.1, -1.1, -.1), (1.1, 1.1, 2.1)


def tubes(m):
    """Two cylinders that cross."""
    return m.cylinder(1, 4, origin=(0, 0, -2)) + m.cylinder(.8, 4, origin=(-2, .1, 0), axis=(1, 0, 0)), lambda x: min(max(cyl(x, 2, (0, 0, 0), 1), abs(x[2]) - 2), max(cyl(x, 0, (0, .1, 0), .8), abs(x[0]) - 2)), (-2.1, -1.1, -2.1), (2.1, 1.1, 2.1)


def prism(m):
    """Prism over a spline, extruded at an angle: a flat face beside a curved one."""
    s = m.spline([(0, 0, 0), (1, .8, 0), (2, .8, 0), (3, 0, 0)])
    c = np.array([s.edges[0].point_at(t) for t in np.linspace(0, 1, 4001)])
    return m.face(m.wire(s, m.line((3, 0, 0), (0, 0, 0)))).extrude((0, .1, 1)), lambda x: max(-x[2], x[2] - 1, .1 * x[2] - x[1], x[1] - .1 * x[2] - np.interp(x[0], c[:, 0], c[:, 1])), (-.1, -.1, -.1), (3.1, 1.1, 1.1)


@pytest.mark.parametrize("make", [drilled, ball, cone, tubes, prism])
def test_points_near_the_boundary(make):
    """The 1500 of 9000 random points that are closest to the boundary."""
    s, f, lo, hi = make(sc.Model())
    x = np.random.default_rng(3).uniform(lo, hi, (9000, 3))
    g = np.array([f(p) for p in x])
    k = np.argsort(abs(g))[:1500]
    k = k[abs(g[k]) > 1e-6]
    assert [s.contains(tuple(p)) for p in x[k]] == list(np.where(g[k] < 0, 1, -1))


def test_flat_face_beside_a_curved_one():
    """The nearest face decides, not a farther one with coarse triangles."""
    s = prism(sc.Model())[0]
    assert s.contains((1, .003, .04)) == -1 and s.contains((1, .005, .04)) == 1 and s.contains((1, .004, .04)) == 0


def test_area_with_a_pole():
    """Surface of revolution with a tip: derivatives of the area."""
    def f(m):
        return m.spline([(0, 0, 0), (m["a"], 0, .5), (.7, 0, 1.4)]).revolve()
    s = f(sc.Model(a=1.))
    d = s.measure()["d_measure"][0]
    assert d == pytest.approx((s.rebuild(a=1 + 1e-4).area - s.rebuild(a=1 - 1e-4).area) / 2e-4, rel=1e-7)


def test_foot_on_the_border_of_a_face():
    """Beside the end of a rounded inner edge the foot lies on that edge, within the tolerance of the plane end face: its normal is across the way there and must not tell the side (rule.py 1105438)."""
    a, b, h, x0, x1, t = 29.548728488145937, 30.479038526819807, 9.662169896795666, 12.581151720946677, 17.582941284360757, 4.21131098928473
    m = sc.Model()
    s = (m.box(a, b, h) + m.box(x1 - x0, 29.09188013325817, 21.477882, origin=(x0, 0, h / 2))).offset(-t, joints="round")
    g = np.random.default_rng(0)
    for scale in (1e-2, 1e-3, 1e-4, 1e-5):
        y = np.array([12.5811, 4.2113, 5.5151]) + scale * g.normal(size=(500, 3))
        rim = np.minimum(abs(y[:, 0] - x0), abs(y[:, 0] - x1))                  # the open top ends at the two edges under the rib
        top = np.where((y[:, 0] > x0) & (y[:, 0] < x1), np.hypot(rim, h - y[:, 2]), h - y[:, 2]) - t
        want = np.min([y[:, 0] - t, a - t - y[:, 0], y[:, 1] - t, b - t - y[:, 1], y[:, 2] - t, top], axis=0) > 0
        d = np.asarray(s.distances(y).value)
        assert ((d < 0) == want)[abs(d) > 1e-7].all()
