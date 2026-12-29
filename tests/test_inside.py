"""Points inside or outside of solids, decided by formulas for the points closest to the boundary, where triangles cannot decide."""
import sys
from pathlib import Path
import numpy as np
import pytest
import structcad as sc
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "verification" / "robust"))
import tip_sides  # noqa: E402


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


def test_beside_the_tip_of_a_cavity():
    """The tip of a conical cavity is nearest, where no normal tells the side, and the outer wall is nearer than its triangles are to it: a ray through them gave the wrong side (rule.py 1701570)."""
    m = sc.Model()
    s = (m.cylinder(6, 22) + m.cone(3, 1, 19, origin=(4, -5, 3))).shell(1.3)
    k, g = 2 / 19, np.random.default_rng(0)
    tip = np.array([4, -5, 3 + (3 - 1.3 * np.hypot(1, k)) / k])
    u = g.normal(size=(1500, 3))
    x = tip + u / np.linalg.norm(u, axis=1)[:, None] * g.choice([1e-4, .1, .6, .68], 1500)[:, None]
    x = np.concatenate([[(3.934, -5.553, 19.349)], x])
    # in the wall unless in the cavity: the outer surface is 0.7 away
    want = np.hypot(x[:, 0] - tip[0], x[:, 1] - tip[1]) > (tip[2] - x[:, 2]) * k
    assert ([s.contains(tuple(p)) > 0 for p in x] == want).all() and ((np.asarray(s.distances(x).value) < 0) == want).all()
    ball = m.sphere(.1, center=tuple(x[0]))                  # the same side decides in Booleans and distances of shapes
    assert len((s - ball).faces) > len(s.faces) and (s & ball).volume == pytest.approx(ball.volume) and s.distance(ball).value == 0


def test_beside_walls_that_touch_without_an_edge():
    """Two cylinders of a cavity touch inside along a line where the body has no edge. Rounding tells which wall is the nearer one there, so the normal of the nearest face must not tell the side."""
    m, wrong = sc.Model(), 0
    for r, q, w in ((1.1, .7, .37), (1.3, .9, 1.23), (.9, .3, 2.71)):
        n, a = np.array([np.cos(w), np.sin(w), 0]), np.array([0, 0, 1.])
        s = m.cylinder(4, 8) - (m.cylinder(r, 4, origin=tuple(n * (3.5 - r) + 2 * a)) - m.cylinder(q, 9, origin=tuple(n * (3.5 - q))))
        g = np.random.default_rng(1)
        d = 10**g.uniform(-5, -1, 400) * g.choice([-1, 1], 400)
        t = 10**g.uniform(-9, -4, 400)
        x = n * (3.5 + d)[:, None] + a * g.uniform(2.5, 5.5, 400)[:, None] + np.cross(a, n) * t[:, None]      # wall outside, the rod in the cavity inside
        assert (np.asarray(s.distances(x).value) < 0).all() and all(s.contains(tuple(p)) == 1 for p in x[:100])


def test_random_bodies_with_sharp_places():
    """A few of the bodies of verification/robust/tip_sides.py, where contains() or distances() had wrong sides."""
    for seed in (268, 312, 315, 336, 342, 510, 10039, 10161, 10282, 10343, 10537):
        assert tip_sides.sides(seed)[0] == "right"
