"""The short ways of the kernel (whole faces, closed places of circles, text in C++) against closed formulas, where they apply and just where they stop to apply."""
import numpy as np
import pytest
import structcad as sc
from math import hypot, pi, sqrt
from structcad import _core

RNG = np.random.default_rng(7)


@pytest.mark.parametrize("x", (RNG.uniform(-1, 1, (12, 3)) * (6, 6, 3)).tolist())
def test_speed_sphere_to_torus(x):
    """Torus 3, 1 and a sphere 0.3 outside of it; with half of the torus the nearest point is often on the cut."""
    m = sc.Model()
    d = hypot(hypot(x[0], x[1]) - 3, x[2])
    if d < 1.4:                                             # push the centre out of the tube
        x[2] += 2
        d = hypot(hypot(x[0], x[1]) - 3, x[2])
    T, s = m.torus(3, 1), m.sphere(.3, x)
    assert T.distance(s).value == pytest.approx(d - 1.3, abs=1e-12)
    H = T & m.box(10, 5, 10, origin=(-5, 0, -5))            # the half with y > 0; the cut is two discs in the plane y = 0
    disc = hypot(x[1], max(0, hypot(abs(x[0]) - 3, x[2]) - 1))
    assert H.distance(s).value == pytest.approx((d - 1 if x[1] >= 0 else disc) - .3, abs=1e-10)


def test_speed_points_to_faces():
    """Signed distances of points: a torus as a whole, and a box where corners and edges are nearest."""
    m, X = sc.Model(), RNG.uniform(-5, 5, (200, 3))
    d = np.hypot(np.hypot(X[:, 0], X[:, 1]) - 3, X[:, 2]) - 1
    np.testing.assert_allclose(m.torus(3, 1).distances(X).value, d, atol=1e-12)
    q = np.abs(X) - (1, 2, 3)
    d = np.linalg.norm(np.maximum(q, 0), axis=1) + np.minimum(q.max(axis=1), 0)
    np.testing.assert_allclose(m.box(2, 4, 6, origin=(-1, -2, -3)).distances(X).value, d, atol=1e-12)


def test_speed_distance_derivatives():
    m = sc.Model()
    r, z, s = m.param("r", 1.), m.param("z", 3.), m.param("s", .5)
    e = hypot(sqrt(17) - 3, 3)
    d = m.torus(3, r).distance(m.sphere(s, (4, 1, z)))
    assert d.value == pytest.approx(e - 1.5, abs=1e-14)
    np.testing.assert_allclose(d.gradient, [-1, 3 / e, -1], atol=1e-13)


@pytest.mark.parametrize("h", [.3, 1.7])
def test_speed_circles_in_charts(h):
    """Circles across cylinder, cone, sphere and torus, turned in space: volumes and areas by formula."""
    m = sc.Model()
    for s, V, A in ((m.cylinder(h, 2), 2 * pi * h**2, 2 * pi * h * (h + 2)),
                    (m.cone(h, h / 2, 2), pi * 2 / 3 * 1.75 * h**2, pi * (1.25 * h**2 + 1.5 * h * hypot(h / 2, 2))),
                    (m.sphere(h), 4 / 3 * pi * h**3, 4 * pi * h**2), (m.torus(2, h), 4 * pi**2 * h**2, 8 * pi**2 * h)):
        s = s.rotate(.7, (1, 2, 3))
        assert s.volume == pytest.approx(V, rel=1e-13) and s.area == pytest.approx(A, rel=1e-13)


def test_speed_numbers_of_files():
    """Shortest text that gives the same number back, with a point as STEP demands."""
    x = np.concatenate([RNG.normal(size=300) * 10.**RNG.integers(-30, 30, 300), [0, 1, -1, .1, 1e5, 1e22, 1 / 3, 5e-324, 1.7976931348623157e308]])
    for v in x:
        t = _core.step_number(float(v))
        assert float(t) == v and "." in t and t == t.upper() and len(t) <= 26
    assert _core.step_triple("DIRECTION", 1., .5, -2e-7) == "DIRECTION('',(1.0,0.5,-2.E-07))"
