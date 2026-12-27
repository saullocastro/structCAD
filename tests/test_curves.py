"""Conics, helix, approximation of points, Coons and Gordon surfaces."""
import numpy as np
import pytest
import structcad as sc
from math import asinh, cosh, hypot, pi, sin, sinh, sqrt
from test_mesh import gradcheck


def check(s, tol=1e-8, h=2e-3):
    """Derivatives of the mass properties of a wire, sheet or solid against rebuilds."""
    raw = lambda q: np.r_[q[0], q[0] * q[1:4], q[4:]]
    v, d = s._props()
    for i, (n, x) in enumerate(s.model.values.items()):
        D = [(raw(s.rebuild(**{n: x + z})._props()[0]) - raw(s.rebuild(**{n: x - z})._props()[0])) / (2 * z) for z in (h, h / 2)]
        fd, g = (4 * D[1] - D[0]) / 3, np.r_[d[0, i], d[0, i] * v[1:4] + v[0] * d[1:4, i], d[4:, i]]
        assert np.isfinite(g).all() and np.abs(g - fd).max() < tol * max(np.abs(g).max(), np.abs(raw(v)).max()), n


def points(s, n=9):
    return np.vstack([[e.point_at(f) for f in np.linspace(0, 1, n)] for e in s.edges])


def distances(w, X, n=1500):
    """Smallest distances of the points X to a wire (sampled, second order)."""
    r = np.full(len(X), np.inf)
    for e in w.edges:
        p = np.array([e.point_at(f) for f in np.linspace(0, 1, n)])
        a, u = p[:-1], np.diff(p, axis=0)
        for i, x in enumerate(np.asarray(X)):
            f = np.clip(((x - a) * u).sum(1) / (u * u).sum(1), 0, 1)
            r[i] = min(r[i], np.linalg.norm(x - a - f[:, None] * u, axis=1).min())
    return r


@pytest.mark.parametrize("f", [1e-3, 1.0, 1e3])
def test_parabola(f):
    m = sc.Model(f=f)
    c = m.parabola(m["f"], -f, 2 * f, (f, 0, 0))
    s = lambda t: f * (t / 2 * sqrt(1 + t * t / 4) + asinh(t / 2))      # length from the vertex to the height t f
    assert c.length == pytest.approx(s(2) + s(1), rel=1e-13)
    P = points(c)
    assert np.abs(P[:, 1]**2 - 4 * f * (P[:, 0] - f)).max() < 1e-14 * f * f
    check(c, h=1e-3 * f)


def test_paraboloid_volume():
    m = sc.Model(f=0.5, h=2.0)
    c = m.parabola(m["f"], 0, (4 * m["f"] * m["h"])**0.5, (0, 0, 0), axis=(0, 0, 1), normal=(0, -1, 0))
    s = c.revolve()
    assert s.area == pytest.approx(8 * pi / 3 * .25 * ((1 + 2 / .5)**1.5 - 1), rel=1e-10)


def test_hyperbola():
    m = sc.Model(a=1.3, b=0.5)
    c = m.hyperbola(m["a"], m["b"], -0.3, 2, (0, 0, 0))
    P = points(c)
    assert np.abs(P[:, 0]**2 / 1.69 - P[:, 1]**2 / .25 - 1).max() < 1e-13 and P[:, 0].min() > 0
    assert P[0, 1] == pytest.approx(-0.3) and P[-1, 1] == pytest.approx(2)
    check(c)


def test_helix():
    m = sc.Model(r=10.0, p=2.0)
    c = m.helix(m["r"], pitch=m["p"], turns=3)
    assert c.length == pytest.approx(3 * hypot(20 * pi, 2), rel=1e-12)
    P = points(c, 301)
    assert np.abs(np.hypot(P[:, 0], P[:, 1]) - 10).max() < 1e-10
    assert np.abs(np.exp(1j * pi * P[:, 2]) * 10 - (P[:, 0] + 1j * P[:, 1])).max() < 1e-10
    assert c.measure()["d_measure"][m.names.index("p")] == pytest.approx(3 * 2 / hypot(20 * pi, 2), rel=1e-9)
    check(m.helix(m["r"], pitch=m["p"], turns=1.5, end_radius=4, left=True))
    with pytest.raises(ValueError):
        m.helix(1.0, pitch=1.0)


@pytest.mark.parametrize("scale", [1e-3, 1.0, 1e3])
def test_approximate(scale):
    m = sc.Model(h=0.7 * scale)
    pts = [(x / 10 * scale, m["h"] * sin(x / 7) * (1 + .1 * sin(x)), 0) for x in range(41)]
    X = np.array([(p[0], .7 * scale * sin(x / 7) * (1 + .1 * sin(x)), 0) for x, p in enumerate(pts)])
    for tol in (1e-2, 1e-4):
        c = m.approximate(pts, tol=tol * scale)
        assert distances(c, X, 2000).max() <= tol * scale and c.info["error"] <= tol * scale
    assert m.approximate(pts, n_control=9).info["error"] > m.approximate(pts, n_control=15).info["error"]
    check(m.approximate(pts, n_control=9), h=1e-3 * scale)
    e = m.approximate(pts, n_control=41).edges[0]
    assert np.allclose(e.point_at(0.0), X[0], atol=1e-12 * scale) and np.allclose(e.point_at(1.0), X[-1], atol=1e-12 * scale)


def test_approximate_keeps_polynomials():
    """A cubic is reproduced whatever the number of control points."""
    m = sc.Model()
    t = np.linspace(0, 1, 30)
    c = m.approximate([(x, x**3 - x, 2 * x * x) for x in t], n_control=6, params=list(t))
    P = points(c)
    assert np.abs(P[:, 1] - P[:, 0]**3 + P[:, 0]).max() < 1e-13 and np.abs(P[:, 2] - 2 * P[:, 0]**2).max() < 1e-13


def test_surfaces_through_grid():
    m = sc.Model(h=0.7, a=1.3)
    z = lambda x, y, h=0.7, a=1.3: h * sin(x) * np.cos(y * a)
    g = [[(x, y + .1 * x, m["h"] * sin(x) * sc.cos(y * m["a"])) for y in np.linspace(0, 2, 9)] for x in np.linspace(0, 3, 12)]
    s = m.surface_through(g)
    assert s.info["error"] < 1e-13
    check(s)
    a = m.approximate_surface(g, tol=1e-2)
    assert 1e-13 < a.info["error"] <= 1e-2
    check(a)
    M = a.mesh(0.6)
    gradcheck(M)
    X = M.nodes
    assert max(abs(p[2] - z(p[0], p[1] - .1 * p[0])) for p in X) < 2e-2


def test_coons():
    m = sc.Model(r=2.0, h=3.0)
    a, b = m.arc(m["r"], 0, pi / 2, (0, 0, 0)), m.arc(m["r"], 0, pi / 2, (0, 0, m["h"]))
    s = m.coons(a, m.line((0, m["r"], 0), (0, m["r"], m["h"])), b, m.line((m["r"], 0, 0), (m["r"], 0, m["h"])))
    assert s.area == pytest.approx(3 * pi, rel=1e-11)
    assert s.measure()["d_measure"] == pytest.approx([1.5 * pi, pi], rel=1e-9)
    gradcheck(s.mesh(0.8))
    # bilinear patch between four lines
    p = [(0, 0, 0), (2, 0, m["r"]), (2, 2, 0), (0, 2, 1)]
    check(m.coons(*[m.line(p[i], p[(i + 1) % 4]) for i in range(4)]))
    check(m.coons(*[m.line(p[i], p[(i + 1) % 3]) for i in range(3)]))


def test_coons_open_boundary_refused():
    m = sc.Model()
    p = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)]
    with pytest.raises(ValueError):
        m.coons(m.line(p[0], p[1]), m.line(p[1], p[2]), m.line(p[2], p[3]), m.line(p[3], (0, 0, .1)))


def test_gordon():
    """Curves of a surface that is a sum f(x) + g(y): the net gives this surface back."""
    m = sc.Model(a=0.4)
    f = lambda x: m["a"] * sin(x)
    X, Y = np.linspace(0, 2, 7), np.linspace(0, 1.5, 5)
    us = [m.spline([(x, y, f(x) + y * y) for x in X]) for y in Y[::2]]
    vs = [m.spline([(x, y, f(x) + y * y) for y in Y]) for x in X[::3]]
    s = m.gordon(us, vs)
    assert s.info["position"] < 1e-10 and s.info["gap"] < 1e-12
    check(s)
    gradcheck(s.mesh(0.5))
    assert max(abs(p[2] - .4 * sin(p[0]) - p[1]**2) for p in s.mesh(0.2).nodes) < 1e-2
    with pytest.raises(ValueError, match="u|v"):
        m.gordon(us, [vs[0], vs[1].translate(0, 0, .1), vs[2]])


def test_points_of_edges_do_not_depend_on_the_order_of_the_questions():
    """Edges between two surfaces are solved from a start near the point: the same bits, whatever was asked before."""
    import random
    import structcad as sc
    m, g = sc.Model(), random.Random(1)
    for s in (m.cylinder(3, 8) - m.cylinder(1, 9, axis=(1, 0, 0)), m.torus(3, 1) - m.cylinder(.5, 9, origin=(3, .2, -4), axis=(.2, .1, 1)), m.sphere(2) - m.cylinder(.7, 9, origin=(.6, 0, -4))):
        for e in s.edges:
            T = [g.random() for _ in range(60)]
            first = {t: tuple(e.point_at(t)) for t in T}
            g.shuffle(T)
            assert all(first[t] == tuple(e.point_at(t)) for t in T)


def cam_points(n, c=30.0):
    return [(c * (1 + .2 * np.cos(a)) * np.cos(a), c * np.sin(a) * (1 + .1 * np.sin(2 * a)), 0.0) for a in 2 * np.pi * np.arange(n) / n]


@pytest.mark.parametrize("n", [4, 5, 12, 13])
@pytest.mark.parametrize("size", [1e-3, 1.0, 1e3])
def test_closed_spline_is_the_periodic_one(n, size):
    """The same system written with full matrices: slopes b with continuous second derivatives. The area is an integral of polynomials of degree 5, exact with 3 points of Gauss."""
    P = np.array(cam_points(n, 30 * size))[:, :2]
    D = np.roll(P, -1, 0) - P
    h = np.linalg.norm(D, axis=1)
    A, r = np.zeros((n, n)), np.zeros((n, 2))
    for i in range(n):
        k, j = (i - 1) % n, (i + 1) % n
        A[i, i] += 2 / h[k] + 2 / h[i]
        A[i, k] += 1 / h[k]
        A[i, j] += 1 / h[i]
        r[i] = 3 * D[k] / h[k]**2 + 3 * D[i] / h[i]**2
    b, area = np.linalg.solve(A, r), 0.0
    for t, w in zip(.5 + np.sqrt(.15) * np.array([-1, 0, 1]), np.array([5, 8, 5]) / 18):
        for i in range(n):
            j = (i + 1) % n
            x = P[i] + D[i] * t * t * (3 - 2 * t) + h[i] * (b[i] * t * (1 - t)**2 - b[j] * t * t * (1 - t))
            v = D[i] * 6 * t * (1 - t) + h[i] * (b[i] * (1 - t) * (1 - 3 * t) - b[j] * t * (2 - 3 * t))
            area += w * (x[0] * v[1] - x[1] * v[0]) / 2
    m = sc.Model()
    for first in (0, 1, n - 1):                                          # whichever point comes first
        f = m.face(m.spline([tuple(q) for q in np.roll(cam_points(n, 30 * size), -first, 0)], closed=True))
        assert abs(f.measure()["measure"] / area - 1) < 1e-12


def test_closed_spline_has_no_jump_of_curvature():
    w = sc.Model().spline(cam_points(12), closed=True)

    def curvature(e, f, h=1e-3):
        a, b, c = (np.array(e.point_at(f + k * h)) for k in (-1, 0, 1))
        u, v = b - a, c - b
        return 2 * np.cross(u, v)[2] / (np.linalg.norm(u) * np.linalg.norm(v) * np.linalg.norm(c - a))
    near = [[2 * curvature(e, f) - curvature(e, g) for f, g in ((.002, .004), (.998, .996))] for e in w.edges]      # extrapolated to the ends
    for x, y in ((near[0][1], near[1][0]), (near[1][1], near[0][0])):
        assert abs(x / y - 1) < 1e-3


def test_closed_spline_with_moving_points():
    m = sc.Model(a=30.0, b=4.0)
    P = [(x * m["a"] / 30, y + (m["b"] if k == 3 else 4.0), z) for k, (x, y, z) in enumerate(cam_points(9))]
    s = m.face(m.spline(P, closed=True)).extrude((0, 0, 10))
    check(s)
    assert s.check() == []
    gradcheck(s.mesh(6.0))
