"""General rolling-ball fillets. Comparison with OCCT: verification/occt/fillet_occ.py and ball_check.py."""
import numpy as np
import pytest
import structcad as sc
from math import pi
from scipy.integrate import quad
from test_mesh import gradcheck

curved = lambda e: e.type not in ("line", "circle")
front = lambda e: abs(e.midpoint[1]) < 1e-9 and abs(e.midpoint[2] - 1) < 1e-9


def tee(m, r=None):
    s = m.cylinder(1, 6, origin=(0, 0, -3)) + m.cylinder(m["R"], 3, axis=(1, 0, 0))
    return s if r is None else s.fillet(r, curved)


def rebuild_check(s, h=1e-4, rel=1e-6):
    """Exact derivatives of the volume against complete rebuilds."""
    v, d = s.volume, s.measure()["d_measure"]
    for k, (n, p) in enumerate(s.model.values.items()):
        fd = (s.rebuild(**{n: p + h}).volume - s.rebuild(**{n: p - h}).volume) / (2 * h)
        assert d[k] == pytest.approx(fd, rel=rel, abs=rel * abs(v)), n


def test_same_as_exact():
    m = sc.Model(r=0.2)
    B = m.box(4, 3, 1)
    assert B.fillet(m["r"], front, method="general").volume == pytest.approx(B.fillet(m["r"], front, method="exact").volume, rel=1e-12)
    P = m.polygon([(0, 0, 0), (4, 0, 0), (1, 3, 0)]).extrude(2)            # oblique end faces
    e = lambda e: abs(e.midpoint[1]) < 1e-9 and abs(e.midpoint[2] - 2) < 1e-9
    assert P.fillet(m["r"], e, method="general").volume == pytest.approx(P.fillet(m["r"], e, method="exact").volume, rel=1e-12)
    C = m.box(4, 4, 1, origin=(-2, -2, 0)) + m.cylinder(1, 2, origin=(0, 0, 1))
    for z in (1, 3):                                                       # concave and convex circle
        e = lambda e: e.type == "circle" and abs(e.midpoint[2] - z) < 1e-9
        a, b = (C.fillet(m["r"], e, method=k) for k in ("general", "exact"))
        assert a.volume == pytest.approx(b.volume, rel=1e-9)
        assert a.measure()["d_measure"] == pytest.approx(b.measure()["d_measure"], rel=1e-7)


def test_ball_property_and_derivatives():
    m = sc.Model(r=0.2, R=0.6)
    s = tee(m, m["r"])
    F = s.faces_with("fillet")
    assert len(F) == 4 and s.volume > tee(m).volume
    M = s.mesh(0.4)
    for f in F:                                   # one radius along the normal is the ball centre
        X = M.nodes[M.nodes_of(f)]
        c = [X, X]
        for _ in range(60):                       # centre at the distance r from both cylinders, nearest to the point
            C = c[0]
            a, b = np.hypot(C[:, 0], C[:, 1]), np.hypot(C[:, 1], C[:, 2])
            n1 = np.c_[C[:, 0] / a, C[:, 1] / a, 0 * a]
            n2 = np.c_[0 * b, C[:, 1] / b, C[:, 2] / b]
            t = np.cross(n1, n2)
            g = np.stack([n1, n2, t], 1)
            q = np.c_[a - 1.2, b - 0.8, ((C - X) * t).sum(1)]
            c[0] = C - np.linalg.solve(g, q[:, :, None])[:, :, 0]
        assert np.linalg.norm(c[0] - X, axis=1) == pytest.approx(0.2, abs=1e-8)
    gradcheck(M)
    rebuild_check(s)


def test_open_curved_edge():
    """Edges between a plane and a cylinder that end on other faces."""
    m = sc.Model(r=0.1, z=1.5)
    s = m.box(4, 4, 1, origin=(-2, -2, 0)) - m.cylinder(1, 8, axis=(1, 0, 0), origin=(-4, 0, m["z"]))
    y = 0.75**.5
    f = s.fillet(m["r"], lambda e: abs(abs(e.midpoint[1]) - y) < 0.05 and abs(e.midpoint[0]) < 1e-6)
    assert len(f.faces_with("fillet")) == 2
    # section: centre at height 1 - r and at the distance 1 + r from the axis
    r = 0.1
    k = 0.5 + r
    a = np.arccos(k / (1 + r))                    # angle at the cylinder axis between the vertical and the ball centre
    yc = (1 + r) * np.sin(a)
    big = np.arcsin(y)
    # polygon axis, edge, foot on the plane, ball centre; minus the sectors of the groove and of the ball
    P = np.array([(0, 1.5), (y, 1), (yc, 1), (yc, 1 - r)])
    x, z = P[:, 0], P[:, 1]
    area = abs(np.sum(x * np.roll(z, -1) - np.roll(x, -1) * z)) / 2 - (big - a) / 2 - a * r * r / 2
    assert s.volume - f.volume == pytest.approx(2 * 4 * area, rel=1e-6)
    rebuild_check(f)


def test_variable_radius():
    """Removed volume of the envelope of balls of radius a + k x along a box edge, from the definition of the envelope."""
    m = sc.Model(a=0.1, k=0.05)
    B = m.box(4, 3, 1)
    s = B.fillet((m["a"], m["a"] + 4 * m["k"]), front, between=((0, 0, 1), (4, 0, 1)))

    def area(k):                                  # section where the ball in the plane of the point has unit radius law r = k x at x = 1
        def rho(t):                               # along the ray (cos t, sin t) from the edge: leave the region at the first ball
            c, d = np.cos(t), np.sin(t)
            # min over x0 of (1-x0)^2 + (p c - k x0)^2 + (p d - k x0)^2 - k^2 x0^2 = 0
            A, w = 1 + k * k, c + d
            # x0 = (1 + k p w) / A:  1 + p^2 - (1 + k p w)^2 / A = 0
            return min(q.real for q in np.roots([A - (k * w)**2, -2 * k * w, A - 1]))
        return quad(lambda t: rho(t)**2 / 2, 0, pi / 2, epsabs=1e-13)[0]
    A = area(0.05)
    V = A * ((0.1 / 0.05 + 4)**3 - (0.1 / 0.05)**3) / 3
    assert 12 - s.volume == pytest.approx(V, rel=1e-6)
    rebuild_check(s)
    C = m.box(4, 4, 1, origin=(-2, -2, 0)) + m.cylinder(1, 2, origin=(0, 0, 1))
    c = C.fillet((m["a"], 2 * m["a"]), lambda e: e.type == "circle" and abs(e.midpoint[2] - 1) < 1e-9, between=((-1, 0, 0), (1, 0, 0)))
    lo, hi = (C.fillet(q, lambda e: e.type == "circle" and abs(e.midpoint[2] - 1) < 1e-9).volume for q in (0.1, 0.2))
    assert lo < c.volume < hi


def test_smooth_continuation():
    """One picked edge brings along the edges that continue it smoothly."""
    m = sc.Model(r=0.1)
    s = m.box(4, 3, 2).fillet(0.5, lambda e: abs(e.midpoint[2] - 1) < 1e-9)
    one = lambda e: abs(e.midpoint[1]) < 1e-9 and abs(e.midpoint[2] - 2) < 1e-9
    f = s.fillet(m["r"], one, method="general")
    assert len(f.faces_with("fillet")) == 4 + 8
    r, q = 0.1, 0.1 * (10 - 3 * pi) / (12 - 3 * pi)       # Pappus for the four corners
    A = r * r * (1 - pi / 4)
    assert s.volume - f.volume == pytest.approx(A * 2 * (3 + 2) + 2 * pi * (0.5 - q) * A, rel=1e-6)


def test_refused():
    m = sc.Model(R=0.6)
    with pytest.raises(ValueError, match="fillet"):
        tee(m, 2.5)                               # runs off the branch
    with pytest.raises(ValueError, match="three or more|angle"):
        m.box(1, 1, 1).fillet(0.1, method="general")
    with pytest.raises(ValueError, match="positive along"):
        m.box(4, 3, 1).fillet((0.1, -0.1), front, between=((0, 0, 1), (4, 0, 1)))
    with pytest.raises(ValueError, match="between"):
        m.box(4, 3, 1).fillet((0.1, 0.2), front)
    with pytest.raises(ValueError):
        m.box(4, 3, 1).fillet(1.5, front, method="general")
