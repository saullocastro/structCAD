"""General rolling-ball fillets. Comparison with OCCT: verification/occt/fillet_occ.py and ball_check.py."""
import numpy as np
import pytest
import structcad as sc
from math import acos, cos, pi, sin, sqrt, tan
from scipy.integrate import quad
from test_mesh import gradcheck

curved = lambda e: e.type not in ("line", "circle")
front = lambda e: abs(e.midpoint[1]) < 1e-9 and abs(e.midpoint[2] - 1) < 1e-9


def tee(m, r=None):
    """Pipe junction, with its curved edges rounded if a radius is given."""
    s = m.cylinder(1, 6, origin=(0, 0, -3)) + m.cylinder(m["R"], 3, axis=(1, 0, 0))
    return s if r is None else s.fillet(r, curved)


def rebuild_check(s, h=1e-4, rel=1e-6):
    """Exact derivatives of the volume against complete rebuilds."""
    v, d = s.volume, s.measure()["d_measure"]
    for k, (n, p) in enumerate(s.model.values.items()):
        fd = (s.rebuild(**{n: p + h}).volume - s.rebuild(**{n: p - h}).volume) / (2 * h)
        assert d[k] == pytest.approx(fd, rel=rel, abs=rel * abs(v)), n


def test_same_as_exact():
    """General fillets of edges that also have an exact solution: same volume and derivatives, for straight, concave and convex edges."""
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
    """Pipe junction: from every node of the fillet, the ball centre lies at the distance r from both cylinders, to 1e-8.
    Derivatives of the nodes and of the volume against finite differences and rebuilds.
    """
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
    """Radii that are too large, not positive, or given without the data they need are refused with a message."""
    m = sc.Model(R=0.6)
    with pytest.raises(ValueError, match="fillet"):
        tee(m, 2.5)                               # runs off the branch
    with pytest.raises(ValueError, match="positive along"):
        m.box(4, 3, 1).fillet((0.1, -0.1), front, between=((0, 0, 1), (4, 0, 1)))
    with pytest.raises(ValueError, match="between"):
        m.box(4, 3, 1).fillet((0.1, 0.2), front)
    with pytest.raises(ValueError):
        m.box(4, 3, 1).fillet(1.5, front, method="general")


def test_corners_same_as_exact():
    """Balls in the corners of a box and mitres along its rim, against the exact cylinders and spheres."""
    m = sc.Model(r=0.3)
    b = m.box(4, 3, 2)
    s = b.fillet(m["r"], method="general")
    r = 0.3
    a, c, d = 4 - 2 * r, 3 - 2 * r, 2 - 2 * r
    V = a * c * d + 2 * r * (a * c + a * d + c * d) + pi * r * r * (a + c + d) + 4 / 3 * pi * r**3          # Steiner
    assert len(s.faces) == 26 and s.volume == pytest.approx(V, rel=1e-8)
    assert s.measure()["d_measure"][0] == pytest.approx(b.fillet(m["r"], method="exact").measure()["d_measure"][0], rel=1e-7)
    top = lambda e: abs(e.midpoint[2] - 2) < 1e-9
    p, q = (b.fillet(m["r"], top, method=k) for k in ("general", "exact"))
    assert len(p.faces) == 10 and p.volume == pytest.approx(q.volume, rel=1e-8)
    assert p.measure()["d_measure"][0] == pytest.approx(q.measure()["d_measure"][0], rel=1e-6)
    M = s.mesh(0.6)
    gradcheck(M)


@pytest.mark.parametrize("rim", [False, True])
def test_corners_between_curved_faces(rim):
    """Half a disk: all edges (four corner balls) or the top rim only (two mitres on a cylinder and a plane)."""
    m = sc.Model(R=2.0, r=0.2)
    R = m["R"]
    s = m.face(m.wire(m.arc((0, 0, 0), R, 0, pi), m.line((-R, 0, 0), (R, 0, 0)))).extrude(1)
    f = s.fillet(m["r"], (lambda e: abs(e.midpoint[2] - 1) < 1e-9) if rim else None)
    assert len(f.faces) == (6 if rim else 14)
    d = f.measure()["d_measure"]
    for i, (n, x) in enumerate((("R", 2.0), ("r", 0.2))):
        assert d[i] == pytest.approx((f.rebuild(**{n: x + 1e-4}).volume - f.rebuild(**{n: x - 1e-4}).volume) / 2e-4, rel=1e-6)
    if rim:                                           # the section at height z is the half disk cut back by u = r - sqrt(r^2 - (z - 1 + r)^2)
        z, w = np.polynomial.legendre.leggauss(40)
        t = (z + 1) * pi / 4                          # angle on the ball
        u = 0.2 * (1 - np.cos(t))
        q = 2 - u
        A = q * q * np.arccos(u / q) - u * np.sqrt(q * q - u * u)
        assert f.volume == pytest.approx(0.8 * 2 * pi + np.sum(A * 0.2 * np.cos(t) * w) * pi / 4, rel=1e-8)


def rounded_cone_segment(a, r):
    """Cone frustum (radii 2 and a, height 2) cut at x = 0.5 with all edges rounded: the inner parallel body rolled around by a
    ball, so Steiner's formula V + r S + r^2 M + 4/3 pi r^3 is exact."""
    from math import acos
    I = lambda f: quad(f, r, 2 - r, epsabs=1e-13, epsrel=1e-13)[0]
    b = (2 - a) / 2
    c, x = np.sqrt(1 + b * b), 0.5 - r
    R = lambda z: 2 - b * z - r * c
    th, y = (lambda z: 2 * pi - 2 * acos(x / R(z))), (lambda z: np.sqrt(R(z)**2 - x * x))
    A = lambda z: R(z)**2 * th(z) / 2 + x * y(z)
    lo, hi = r, 2 - r
    S = A(lo) + A(hi) + I(lambda z: 2 * y(z)) + I(lambda z: R(z) * th(z) * c)
    edges = pi * (y(lo) + y(hi)) + acos(b / c) * R(hi) * th(hi) + acos(-b / c) * R(lo) * th(lo)
    edges += 2 * I(lambda z: acos(x / R(z) / c) * np.sqrt(1 + (b * R(z) / y(z))**2))
    return I(A) + r * S + r * r * (I(th) + edges) / 2 + 4 / 3 * pi * r**3


def test_corners_on_a_cone():
    """Cut cone with all edges rounded: volume and derivatives by Steiner's formula, see rounded_cone_segment()."""
    m = sc.Model(a=1.0, r=0.15)
    s = (m.cone(2, m["a"], 2) - m.box(3, 6, 3, origin=(0.5, -3, -0.5))).fillet(m["r"])
    f, h = rounded_cone_segment, 1e-4
    assert s.volume == pytest.approx(f(1, 0.15), rel=1e-9)
    d = [(f(1 + h, .15) - f(1 - h, .15)) / 2 / h, (f(1, .15 + h) - f(1, .15 - h)) / 2 / h]
    assert s.measure()["d_measure"] == pytest.approx(d, rel=1e-7)


LOOP = [(0, 0, 0), (2, -.5, 0), (3, 1, 0), (1, 2, 0), (0, 1, 0)]


def test_rim_of_a_spline_plate():
    """Convex plate, equal radius along the whole rim: V = A h - L r^2 (1 - pi/4) + 2 pi r^3 (5/6 - pi/4) (parallel curves)."""
    r = 0.15
    m = sc.Model(r=r)
    b = m.face(m.spline(LOOP, closed=True))
    A, L = b.area, sum(e.length for e in b.edges)
    s = b.extrude(1).fillet(m["r"], lambda e: e.midpoint[2] > .9 and e.at(0.)[2] > .9)
    assert s.volume == pytest.approx(A - L * r**2 * (1 - pi / 4) + 2 * pi * r**3 * (5 / 6 - pi / 4), rel=1e-9)
    assert s.measure()["d_measure"][0] == pytest.approx(-2 * L * r * (1 - pi / 4) + 6 * pi * r**2 * (5 / 6 - pi / 4), rel=1e-7)


def drafted(m, a):
    """Block whose top is shorter by a than its foot: one drafted side."""
    return m.loft([m.polyline([(0, 0, 0), (1, 0, 0), (1, .8, 0), (0, .8, 0)], closed=True), m.polyline([(0, 0, 1), (1 - a, 0, 1), (1 - a, .8, 1), (0, .8, 1)], closed=True)])


@pytest.mark.parametrize("a", [0.2, 1e-3, 0.0, -0.2])
@pytest.mark.parametrize("rim", [True, False])
def test_drafted_corners(rim, a):
    """The fillets reach the sharp edge at different points unless a = 0; the derivative with respect to a is smooth there."""
    def make(a, r=0.05):
        m = sc.Model(r=r, a=a)
        s = drafted(m, m["a"]) if rim else m.box(4, 4, 1, origin=(-2, -2, -1)) + drafted(m, m["a"])
        z = 1 if rim else 0
        return s.fillet(m["r"], lambda e: abs(e.midpoint[2] - z) < 1e-9 and abs(e.at(0.)[2] - z) < 1e-9 and -.1 < e.midpoint[0] < 1.3 and -.1 < e.midpoint[1] < .9)
    s = make(a)
    assert len(s.faces) == (10 if rim else 15)
    d = s.measure()["d_measure"]
    assert d[1] == pytest.approx((make(a + 4e-3).volume - make(a - 4e-3).volume) / 8e-3, rel=1e-6)
    assert d[0] == pytest.approx((make(a, 0.0502).volume - make(a, 0.0498).volume) / 4e-4, rel=2e-6)


def test_wing_root():
    """Fillet between a plate and a tapered wing of spline sections: number of faces, and gradient of a quadratic mesh."""
    m = sc.Model(r=0.02, c=0.5)
    def section(c, z, x):
        u = m.spline([(x + c, .01, z), (x + .6 * c, .07, z), (x + .2 * c, .08, z), (x, 0, z)], tangents=((-.6 * c, .1, 0), (0, -.25, 0)))
        d = m.spline([(x, 0, z), (x + .2 * c, -.06, z), (x + .6 * c, -.04, z), (x + c, -.01, z)], tangents=((0, -.25, 0), (.6 * c, .06, 0)))
        return m.wire(u, d, m.line((x + c, -.01, z), (x + c, .01, z)))
    b = m.box(2, 1, .3, origin=(-.5, -.5, -.3)) + m.loft([section(1, 0, 0), section(m["c"], 3, .4)])
    s = b.fillet(m["r"], lambda e: abs(e.midpoint[2]) < 1e-9 and abs(e.at(0.)[2]) < 1e-9 and -.1 < e.midpoint[0] < 1.1 and abs(e.midpoint[1]) < .2)
    assert len(s.faces) == len(b.faces) + 3
    gradcheck(s.mesh(0.08, order=2), tol=1e-5)


L = lambda m, k=1.0: m.polygon([(0, 0, 0), (4 * k, 0, 0), (4 * k, 1.5 * k, 0), (1.5 * k, 1.5 * k, 0), (1.5 * k, 4 * k, 0), (0, 4 * k, 0)]).extrude(k)
inner = lambda e: abs(e.midpoint[0] - 1.5) < 1e-9 and abs(e.midpoint[1] - 1.5) < 1e-9
box_edge = lambda e: abs(e.midpoint[1]) < 1e-9 and abs(e.midpoint[2] - 1) < 1e-9


def slope(s, h=5e-4, **p):
    """Derivative of the volume by rebuilds."""
    (n, x), = p.items()
    f = lambda z: (s.rebuild(**{n: x + z}).volume - s.rebuild(**{n: x - z}).volume) / (2 * z)
    return (4 * f(h) - f(2 * h)) / 3


@pytest.mark.parametrize("k", [1.0, 1e-3, 1e3])
def test_convex_and_concave_corners(k):
    """All edges of an L: slices are the rounded outline (five convex, one concave arc), moved inwards."""
    r, c = 0.2, 1 - pi / 4
    m = sc.Model(r=r * k)
    s = L(m, k).fillet(m["r"])
    P = 16 - 12 * r + 3 * pi * r
    V = 9.75 - 4 * c * r * r - 2 * P * c * r * r + 2 * pi * r**3 * (5 / 3 - pi / 2)
    dV = -8 * c * r - 4 * P * c * r - 2 * (3 * pi - 12) * c * r * r + 6 * pi * r * r * (5 / 3 - pi / 2)
    assert len(s.faces) == 38 and s.volume == pytest.approx(V * k**3, rel=1e-10)
    assert s.measure()["d_measure"][0] == pytest.approx(dV * k * k, rel=1e-7)
    if k == 1:
        gradcheck(s.mesh(0.6))


def test_pocket_and_notch():
    """Three concave edges at a corner; a corner of three concave edges whose ends meet two convex ones."""
    m = sc.Model(r=0.2)
    pocket = lambda e: 1 - 1e-9 < e.midpoint[0] < 3 + 1e-9 and 1 - 1e-9 < e.midpoint[1] < 2 + 1e-9 and e.midpoint[2] < 1.9
    s = (m.box(4, 3, 2) - m.box(2, 1, 1.5, origin=(1, 1, 1))).fillet(m["r"], pocket)
    r = 0.2
    assert s.volume == pytest.approx(22 + (1 - pi / 4) * r * r * (10 - 12 * r) + 4 * (1 - pi / 6) * r**3, rel=1e-10)
    s = (m.box(4, 4, 1) - m.box(2, 2, 2, origin=(2, 2, 0.5))).fillet(m["r"])
    assert s.measure()["d_measure"][0] == pytest.approx(slope(s, r=r), rel=1e-7)


def tip(m, n, tilt=0.0):
    s = m.box(8, 8, 3, origin=(-4, -4, 0))
    for i in range(n):
        s = s - m.box(20, 40, 40, origin=(0, -20, -20)).rotate(-(0.6 if i else 0.6 + tilt), axis=(0, 1, 0)).translate(0, 0, 1.5).rotate(2 * pi * i / n)
    return s


@pytest.mark.parametrize("n", [3, 4, 6])
def test_tip_of_a_pyramid(n):
    """Steiner's formula; the inner pyramid is similar to the whole one."""
    m, r, a = sc.Model(r=0.1), 0.1, 0.6
    s = tip(m, n).fillet(m["r"])
    h = 1.5 - r * (1 + sin(a)) / sin(a)
    w = h * tan(a)
    p, side = n * tan(pi / n), 2 * w * tan(pi / n)
    M = n * side * acos(-sin(a)) / 2 + n * sqrt(h * h + w * w + side**2 / 4) * acos(cos(a)**2 * cos(2 * pi / n) + sin(a)**2) / 2
    V = p * w * w * h / 3 + r * (p * w * w + n * side * sqrt(h * h + w * w) / 2) + M * r * r + 4 / 3 * pi * r**3
    assert len(s.faces) == 4 * n + 2 and s.volume == pytest.approx(V, rel=1e-10)


def test_varying_radius_at_corners():
    m = sc.Model(a=0.2, b=0.3)
    s = m.box(2, 3, 1).fillet((m["a"], m["b"]), between=((0, 0, 0), (0, 3, 0)))
    assert len(s.faces) == 26 and s.volume == pytest.approx(5.6960786742, rel=1e-7)        # hull of the balls in the corners
    d = s.measure()["d_measure"]
    assert d == pytest.approx([slope(s, a=0.2), slope(s, b=0.3)], rel=1e-7)
    t = m.box(2, 3, 1).fillet((m["b"], m["a"]), between=((0, 3, 0), (0, 0, 0)))
    assert t.volume == pytest.approx(s.volume, rel=1e-12)
    # a law along z does not change the ball that runs around the top
    q = 0.1 + 0.1 * (1 - 0.2 / 1.1) / 1.0
    top = lambda e: abs(e.midpoint[2] - 1) < 1e-9
    u = m.box(2, 3, 1).fillet((0.1, 0.2), top, between=((0, 0, 0), (0, 0, 1)))
    assert u.volume == pytest.approx(m.box(2, 3, 1).fillet(q, top).volume, rel=1e-9)
    s = L(m).fillet((m["a"], m["b"]), between=((0, 0, 0), (4, 0, 0)))                      # along the arc of the concave corner
    assert s.measure()["d_measure"] == pytest.approx([slope(s, a=0.2), slope(s, b=0.3)], rel=1e-6)


def test_radius_at_points():
    m = sc.Model(a=0.1, b=0.3, x=1.5)
    b = m.box(4, 3, 1)
    line = b.fillet((0.1, 0.3), box_edge, between=((0, 0, 1), (4, 0, 1)))
    many = b.fillet((0.1, 0.15, 0.2, 0.3), box_edge, between=((0, 0, 1), (1, 0, 1), (2, 0, 1), (4, 0, 1)))
    assert many.volume == pytest.approx(line.volume, rel=1e-11)                             # values on a line
    s = b.fillet((m["a"], m["b"], 0.15), box_edge, between=((0, 0, 1), (m["x"], 0, 1), (4, 0, 1)))
    assert s.volume == pytest.approx(11.949747524663, rel=1e-10)                           # envelope of the balls
    assert s.measure()["d_measure"] == pytest.approx([slope(s, a=0.1), slope(s, b=0.3), slope(s, x=1.5)], rel=1e-6)
    p = lambda w: (cos(w), sin(w), 1)
    rim = lambda e: abs(e.midpoint[2] - 1) < 1e-9
    c = m.cylinder(1, 1)
    s = c.fillet((m["a"], m["b"], 0.15), rim, between=(p(0.3), p(3.0), p(4.6)))             # a closed edge
    t = c.fillet((0.15, m["a"], m["b"]), rim, between=(p(4.6), p(0.3), p(3.0)))
    assert t.volume == pytest.approx(s.volume, rel=1e-11)
    assert s.measure()["d_measure"][:2] == pytest.approx([slope(s, a=0.1), slope(s, b=0.3)], rel=1e-5)


@pytest.mark.parametrize("message, make", [
    ("two points .* coincide", lambda m, b: b.fillet((.2, .1, .1), box_edge, between=((0, 0, 1), (0, 0, 1), (4, 0, 1)))),
    ("point 2 .* does not lie", lambda m, b: b.fillet((.2, .1, .1), box_edge, between=((0, 0, 1), (1, .1, 1), (4, 0, 1)))),
    ("must be the ends", lambda m, b: b.fillet((.2, .1, .1), box_edge, between=((0, 0, 1), (1, 0, 1), (3, 0, 1)))),
    ("must be positive", lambda m, b: b.fillet((.2, -.1, .1), box_edge, between=((0, 0, 1), (1, 0, 1), (4, 0, 1)))),
    ("edges meet at a corner", lambda m, b: b.fillet((.2, .1, .1), lambda e: abs(e.midpoint[2] - 1) < 1e-9, between=((0, 0, 1), (1, 0, 1), (4, 0, 1)))),
    ("sharp third edge", lambda m, b: L(m).fillet(.2, lambda e: inner(e) or abs(e.midpoint[1] - 1.5) < 1e-9 and abs(e.midpoint[2] - 1) < 1e-9, method="general")),
    ("no ball of this radius touches all faces", lambda m, b: tip(m, 4, 0.05).fillet(.1)),
    ("only at the current parameter values", lambda m, b: tip(m, 4, m["e"]).fillet(.1)),
])
def test_refused_corners_and_laws(message, make):
    m = sc.Model(e=0.0)
    with pytest.raises(ValueError, match=message):
        make(m, m.box(4, 3, 1))


def test_smooth_continuation_with_exact_surfaces():
    """An edge that runs on into an arc is filleted to its end, whatever the method."""
    m = sc.Model(r=0.2)
    b = L(m).fillet(0.2, inner, method="exact").unify()                     # the tool leaves its outline on the end faces
    s, t = (b.fillet(m["r"], lambda e: abs(e.midpoint[1] - 1.5) < 1e-9 and e.type == "line" and abs(e.midpoint[2] - 1) < 1e-9, method=k) for k in (None, "general"))
    assert s.volume == pytest.approx(t.volume, rel=1e-10) and len(s.faces) == len(t.faces) == 12
    assert s.measure()["d_measure"][0] == pytest.approx(slope(s, r=0.2), rel=1e-6)
