"""Chamfers and fillets of edges that change from convex to concave along their length."""
import math
import numpy as np
import pytest
import structcad as sc


def wall(m, a, c, h, k=1.):
    """Ruled wall whose front corner lies in front of the straight wall by a below and behind it by c above."""
    P = lambda d, z: m.polygon([(k * x, k * y, k * z) for x, y in ((0, 0), (20, d), (45, 0), (45, 30), (0, 30))])
    return m.loft([P(-a, 0), P(c, h)], ruled=True)


def corner(e):
    k = e.point_at(0)[0] / 20
    return k > 0 and all(abs(e.point_at(t)[0] - 20 * k) < 1e-6 * k for t in (0, .5, 1)) and abs(e.point_at(1)[2] - e.point_at(0)[2]) > 20 * k and k in (1., 1e-3, 1e3)


def section(a, c, h, d, d2, n=400):
    """Volume between the chamfer and the walls by the definition, on slices of the edge: half the product of the distances and the sine of the turn, positive where the edge is convex.
    The contact points lie in the plane normal to the edge, on walls that are straight in each height; both follow from the ruled walls by Newton steps."""
    x, w = np.polynomial.legendre.leggauss(40)
    e = np.array([0, a + c, h]) / math.hypot(a + c, h)
    long = math.hypot(a + c, h)
    r = 0
    for s, q in zip((x + 1) / 2, w / 2):
        G = np.array([20, -a + (a + c) * s, h * s])

        def on(side, dist):                                 # the wall goes from G(z) to the fixed upright line x = 0 or 45, y = 0
            X = 0. if side else 45.
            t, z = dist / abs(X - 20), h * s
            for _ in range(30):
                F = lambda t, z: np.array([20 + (X - 20) * t, (-a + (a + c) * z / h) * (1 - t), z]) - G
                f = np.array([F(t, z) @ e, np.linalg.norm(F(t, z)) - dist])
                J = np.array([(np.array([F(t + 1e-7, z) @ e, np.linalg.norm(F(t + 1e-7, z)) - dist]) - f) / 1e-7, (np.array([F(t, z + 1e-6) @ e, np.linalg.norm(F(t, z + 1e-6)) - dist]) - f) / 1e-6]).T
                t, z = np.array([t, z]) - np.linalg.solve(J, f)
            return F(t, z)
        p, o = on(True, d2), on(False, d)
        r += q * long * .5 * np.cross(o, p) @ e             # signed triangle; the ruled walls bend by less than the test allows
    return r


@pytest.mark.parametrize("a, c, d, d2", [(4, 4, 2., 2.), (1, 6, 3., 3.), (6, 2, 1., 1.), (3, 5, 2., 3.)])
def test_volume(a, c, d, d2):
    m = sc.Model(d=float(d), a=float(a))
    s = wall(m, m["a"], c, 40)
    b = s.chamfer(m["d"], corner, **({} if d == d2 else dict(length2=d2, on=lambda f: f.point[0] > 20 and f.point[2] > 1 and abs(f.normal[1]) > .5)))
    assert not b.check() and len(b.faces) == len(s.faces) + 1
    exact = section(a, c, 40, d, d2)
    scale = section(a, 0, 40, d, d2)
    assert abs(s.volume - b.volume - exact) < 2e-2 * abs(scale) + 1e-3, (s.volume - b.volume, exact)


def test_derivative_mesh_scale():
    """The place of the change moves with the parameters; derivatives against rebuilt parts, a mesh, small and large sizes."""
    for name in "dac":
        q = dict(d=2., a=3., c=4.)
        m = sc.Model(**q)

        def make(m, q):
            return wall(m, q["a"], q["c"], 40).chamfer(q["d"], corner)
        s = make(m, m)
        f = lambda h: make(sc.Model(), dict(q, **{name: q[name] + h})).volume
        assert s.measure()["d_measure"][m.names.index(name) if hasattr(m, "names") else "dac".index(name)] == pytest.approx((8 * (f(1e-2) - f(-1e-2)) - f(2e-2) + f(-2e-2)) / .12, rel=1e-6, abs=1e-6)
    assert s.mesh(3.).measure() == pytest.approx(s.volume, rel=1e-3)
    for k in (1e-3, 1e3):
        t = wall(sc.Model(), 3, 4, 40, k).chamfer(2 * k, corner)
        assert not t.check() and t.volume / k**3 == pytest.approx(s.volume, rel=1e-9)


def test_points():
    """Points of the chamfer lie on lines between points of both walls at the distance d from one point of the edge, in its normal plane."""
    a, c, h, d = 3, 5, 40, 2.
    b = wall(sc.Model(), a, c, h).chamfer(d, corner)
    f, = b.faces_with("chamfer")
    g = f.spline()
    u, v = (np.linspace(w[0], w[-1], 27) for w in g.knots)
    e = np.array([0, a + c, h]) / math.hypot(a + c, h)
    G0 = np.array([20., -a, 0])
    L, R = (g.evaluate(np.stack([u, np.full(len(u), z)], 1), 0).reshape(-1, 3) for z in (v[0], v[-1]))
    for l, r in zip(L, R):
        s = (l - G0) @ e
        G = G0 + s * e
        for x in (l, r):                                    # on one of the ruled walls, at the distance d
            q = 1 - (x[0] / 20 if x[0] < 20 else (45 - x[0]) / 25)
            assert abs(x[1] - (-a + (a + c) * x[2] / h) * (1 - q)) < 1e-8 and abs(np.linalg.norm(x - G) - d) < 1e-8 and abs((x - G) @ e) < 1e-8
    assert not b.check()


def foot(X, side, a, c, h):
    """Distance of X from one of the ruled walls, by Newton steps without the kernel."""
    x0 = 0. if side else 45.
    F = lambda t, z: np.array([20 + (x0 - 20) * t, (-a + (a + c) * z / h) * (1 - t), z])
    t, z = (X[0] - 20) / (x0 - 20), X[2]
    for _ in range(40):
        J = np.stack([(F(t + 1e-6, z) - F(t - 1e-6, z)) / 2e-6, (F(t, z + 1e-6) - F(t, z - 1e-6)) / 2e-6], 1)
        t, z = np.array([t, z]) + np.linalg.lstsq(J, X - F(t, z), rcond=None)[0]
    return np.linalg.norm(X - F(t, z))


@pytest.mark.parametrize("a, c, r", [(3, 4, 2.), (1, 6, 3.), (6, 2, 1.), (3, 4, (1., 3.))])
def test_fillet_ends_in_a_point(a, c, r):
    """Two blends that meet in the point of the edge where the walls are tangent; every section is an arc of a ball that touches both walls."""
    s = wall(sc.Model(), a, c, 40)
    b = s.fillet(r, corner, **(dict(between=((20, -a, 0), (20, c, 40))) if isinstance(r, tuple) else {}))
    F = b.faces_with("fillet")
    P = (20, 0, 40 * a / (a + c))
    assert not b.check() and len(F) == 2 and all(len(f.edges) == 3 for f in F) and len(b.faces) == len(s.faces) + 2
    assert all(min(np.linalg.norm(np.array(e.point_at(x)) - P) for e in f.edges for x in (0, 1)) < 1e-9 for f in F)
    for f in F:
        n = f.spline()
        for x in np.linspace(n.knots[0][0], n.knots[0][-1], 21)[1:-1]:
            A, B, C = n.evaluate(np.stack([np.full(3, x), [0, .5, 1]], 1), 0).reshape(-1, 3)
            u, v = B - A, C - A
            k = np.cross(u, v)
            O = A + (np.cross(k, u) * (v @ v) + np.cross(v, k) * (u @ u)) / (2 * k @ k)
            R = np.linalg.norm(O - A)
            assert abs(foot(A, True, a, c, 40)) < 1e-7 and abs(foot(C, False, a, c, 40)) < 1e-7 or abs(foot(C, True, a, c, 40)) < 1e-7 and abs(foot(A, False, a, c, 40)) < 1e-7
            if not isinstance(r, tuple):                    # where the radius varies, the circle of contact is no great circle of the ball
                assert abs(R - r) < 1e-7
                assert not 0 < O[2] < 40 or abs(foot(O, True, a, c, 40) - R) < 1e-7 and abs(foot(O, False, a, c, 40) - R) < 1e-7
    assert b.mesh(3.).measure() == pytest.approx(b.volume, rel=1e-3)


@pytest.mark.parametrize("law", [False, True])
def test_fillet_derivatives(law):
    """The point moves with the parameters."""
    q = dict(d=2., a=3., c=4.)

    def make(m, q):
        r = (q["d"], 3., 2.) if law else q["d"]
        return wall(m, q["a"], q["c"], 40).fillet(r, corner, **(dict(between=((20, -1 * q["a"], 0), (20, (q["c"] - q["a"]) * .5, 20), (20, q["c"], 40))) if law else {}))
    m = sc.Model(**q)
    g = make(m, m).measure()["d_measure"]
    f = lambda n, h: make(sc.Model(), dict(q, **{n: q[n] + h})).volume
    for x, n in zip(g, q):
        assert x == pytest.approx((8 * (f(n, 1e-2) - f(n, -1e-2)) - f(n, 2e-2) + f(n, -2e-2)) / .12, rel=1e-7, abs=1e-7)


def test_fillet_with_corners_sizes_and_two_turns():
    s = wall(sc.Model(), 3, 4, 40)
    V = s.fillet(2., corner).volume
    for k in (1e-3, 1e3):
        t = wall(sc.Model(), 3, 4, 40, k).fillet(2 * k, corner)
        assert not t.check() and t.volume / k**3 == pytest.approx(V, rel=1e-9)
    b = s.fillet(1.)                                        # all edges: the blends end at balls in the corners
    assert not b.check() and b.volume < V and len(b.faces) >= 7 + 16 + 10
    m = sc.Model()
    s = m.loft([m.polygon([(0, 0, z), (20, d, z), (45, 0, z), (45, 30, z), (0, 30, z)]) for d, z in ((-3, 0), (3, 20), (3.5, 40), (-3, 60))])
    e = [e for e in s.edges if all(abs(e.point_at(t)[0] - 20) < .5 for t in (.1, .5, .9)) and abs(e.point_at(1)[2] - e.point_at(0)[2]) > 10]
    b = s.fillet(2., e)
    assert not b.check() and len(b.faces_with("fillet")) == 3
    assert b.mesh(4.).measure() == pytest.approx(b.volume, rel=2e-3)


def test_refused():
    s = wall(sc.Model(), 3, 4, 40)
    with pytest.raises(ValueError, match=r"changes between convex and concave at \(20, .*17\.14"):
        s.chamfer(2., corner, angle=.5, on=lambda f: f.point[0] > 20 and abs(f.normal[1]) > .5)
