"""Faces as spline patches: exactness, derivatives against rebuilds, trimming, quadrature along edges, coupling."""
import numpy as np
import pytest
import structcad as sc
from structcad import _core
from structcad.splines import edge_quadrature, splines
from structcad.structural import rib_spar_grid, stiffened_panel


def aerofoil(m, c, y, t, x=0.0, nose=.25):
    """Section normal to y; the nose is the length of the vertical tangent there."""
    u = m.spline([(x + c, y, .004 * c), (x + .6 * c, y, .6 * t * c), (x + .25 * c, y, t * c), (x, y, 0)], tangents=((-.6 * c, 0, .1 * c), (0, 0, -nose * c)))
    d = m.spline([(x, y, 0), (x + .25 * c, y, -.7 * t * c), (x + .6 * c, y, -.4 * t * c), (x + c, y, -.004 * c)], tangents=((0, 0, -nose * c), (.6 * c, 0, .05 * c)))
    return m.wire(u, d, m.line((x + c, y, -.004 * c), (x + c, y, .004 * c)))


def wing(m, **k):
    return m.loft([m.face(aerofoil(m, m["c"], 0.0, m["t"], **k)), m.face(aerofoil(m, .7, 3.0, .08, x=.2, **k))])


def skin(m, w):
    return m._new("_st_faces", w, lambda f: not {"start", "end"} & set(f.tags))


def bump(m):
    return m.nurbs_face([[(x, y, m["a"] * (0 < x < 4 and 0 < y < 3)) for y in range(4)] for x in range(5)])


def drilled(m):
    s = m.circle((0, 0, 0), m["r"]).extrude((0, 0, m["h"]))
    for i in range(3):
        s = s - m.cylinder(m["a"], 3, origin=(0, 0, m["h"] / 3 + .2 * i), axis=(np.cos(1 + 2. * i), np.sin(1 + 2. * i), 0))
    return s


def panel(kind="blade", runout=False):
    d = dict(h=30., tw=3.)
    d.update(dict(b=20., tb=2.) if kind != "blade" else {})
    d.update(dict(f=18., tf=2.) if kind in ("I", "Z", "hat") else {})
    d.update(dict(c=40.) if kind == "hat" else {})
    return (lambda m: stiffened_panel(m, m["L"], 300, 2, 3, kind=kind, idealisation="shell", runout=(m["a"], 8.) if runout else None, **{k: m[k] for k in d})["shape"]), dict(L=500., a=60., **d)


def grid_model(m):
    return rib_spar_grid(wing(m, nose=.4), ribs=[((0, 1, 0), (0, 1, 0)), ((0, 2, 0), (m["s"], 1, 0))], spars=[((.25, 0, 0), (1, -.1, 0)), ((m["x"], 0, 0), (1, -.02, 0))],
                         holes=[(0, (.45, 1, .01), m["r"])])


CASES = {
    "sphere": (lambda m: m.sphere(m["r"], center=(m["a"], 0, 0)), dict(r=1.5, a=.3)),
    "octant": (lambda m: m.sphere(m["r"]).common(m.box(2, 2, 2)), dict(r=1.)),
    "sphere-zone": (lambda m: m.arc((0, 0, 0), m["r"], m["a"], 1.2, normal=(0, -1, 0)).revolve(m["b"]), dict(r=1., a=.3, b=1.)),
    "cylinder": (lambda m: m.cylinder(m["r"], m["h"], axis=(1, 2, m["r"])), dict(r=1., h=2.)),
    "cylinder-cut": (lambda m: m.cylinder(m["r"], 5, origin=(0, 0, -2)) - m.box(9, 9, 9, origin=(-4, -4, 0)).rotate(m["w"], axis=(0, 1, 0)).translate(0, 0, .5), dict(r=1., w=.4)),
    "cylinder-long-arc": (lambda m: m.arc((0, 0, 0), m["r"], .1, m["w"]).extrude((0, 0, 1)), dict(r=1., w=4.9)),
    "cone": (lambda m: m.cone(m["r"], 0, m["h"]), dict(r=1., h=2.)),
    "cone-drilled": (lambda m: m.cone(m["r"], .4, 2) - m.cylinder(m["a"], 4, origin=(-2, 0, .8), axis=(1, 0, 0)), dict(r=1., a=.25)),
    "torus": (lambda m: m.torus(m["R"], m["r"]) - m.cylinder(.3, 6, axis=(1, .2, 0)), dict(R=3., r=1.)),
    "mirrored": (lambda m: (m.cylinder(m["r"], 2).cut(m.sphere(.5, center=(m["r"], 0, 1)))).mirror((1, .2, 0)), dict(r=1.)),
    "annulus-sector": (lambda m: m.polygon([(1, 0, 0), (m["b"], 0, 0), (m["b"], 0, .1), (1, 0, .1)]).revolve(m["w"]), dict(b=2., w=1.1)),
    "nurbs-drilled": (lambda m: bump(m) - m.cylinder(m["r"], 3, origin=(2, 1.5, -1)), dict(a=.3, r=.6)),
    "nurbs-cut": (lambda m: bump(m).common(m.box(m["b"], 2, 3, origin=(.5, .5, -1))), dict(a=.3, b=2.)),
    "drilled": (drilled, dict(r=1., h=3., a=.3)),
    "skin-cut": (lambda m: skin(m, wing(m, nose=.4)) - m.cylinder(m["r"], 2, origin=(.5, 1.5, -1)), dict(c=1., t=.1, r=.08)),
    "grid": (grid_model, dict(c=1., t=.1, s=.1, x=.55, r=.02)),
    "slit": (lambda m: m.rect(4, 2).fragment(m.rect(m["b"], 1, origin=(1, 1, 0), normal=(0, 1, 0))), dict(b=2.)),
    **{"panel-" + k: panel(k) for k in ("blade", "T", "I", "Z", "hat")}, "panel-runout": panel(runout=True),
}


def fine(s, n):
    """At least n elements in both directions."""
    return s.grid(tuple(int(np.ceil(n / (len(np.unique(k)) - 1))) for k in s.knots))


def moments(v, d):
    """First moments instead of the centroid, so that they can be added."""
    v, d = np.array(v), np.array(d).reshape(10, -1)
    d[1:4] = d[1:4] * v[0] + np.outer(v[1:4], d[0])
    v[1:4] *= v[0]
    return v, d


@pytest.mark.parametrize("name", CASES)
def test_area_centroid_inertia(name):
    """The patches, outlines and rules give the mass properties of the kernel, which come from boundary integrals on the exact surfaces."""
    f, p = CASES[name]
    m = sc.Model(**p)
    s = f(m)
    n = 9 if name in ("skin-cut", "grid") else 3
    q = [moments(*x.measure(16 if n == 3 else 20, *fine(x, n))) for x in splines(s)]
    v, d = moments(*m._m.props(_core.Body.of([x.index for x in s.faces], [], []), 2))
    size = np.r_[v[0], [v[0] * np.sqrt(v[4:7].sum() / v[0])] * 3, [v[4:7].sum()] * 6]
    assert np.abs((sum(a for a, _ in q) - v) / size).max() < 1e-10
    assert (np.abs(sum(a for _, a in q) - d) / size[:, None] * np.array(list(p.values()))).max() < 1e-9


@pytest.mark.parametrize("name", ["octant", "sphere-zone", "cylinder", "cylinder-cut", "cylinder-long-arc", "cone", "torus", "mirrored", "annulus-sector", "nurbs-cut", "drilled", "skin-cut",
                                  "grid", "panel-hat", "panel-runout"])
def test_control_points_against_rebuilds(name):
    f, p = CASES[name]
    s = f(sc.Model(**p))
    S = splines(s)
    other = 0
    for i, (k, x) in enumerate(p.items()):
        D = []
        for h in (2e-3 * x, 1e-3 * x):
            a, b = (splines(s.rebuild(**{k: x + z})) for z in (h, -h))
            assert len(a) == len(b) == len(S)
            D.append([(np.r_[u.points.ravel(), u.weights.ravel()] - np.r_[w.points.ravel(), w.weights.ravel()]) / (2 * h) if u.points.shape == w.points.shape == q.points.shape else None
                      for u, w, q in zip(a, b, S)])
        for q, d2, d1 in zip(S, *D):
            if d2 is None or d1 is None:                    # an outline that ends on a knot line now: more or fewer spans around it for other values
                other += 1
                continue
            g = np.r_[q.d_points[..., i].ravel(), q.d_weights[..., i].ravel()]
            assert np.abs(g - (4 * d1 - d2) / 3).max() < 1e-7 * max(1, np.abs(q.points).max() / x), (k, q)
    assert other <= (6 if name == "grid" else 0)


def test_patch_is_the_surface_with_its_orientation():
    for name in ("octant", "sphere", "cylinder", "cone", "torus", "mirrored", "nurbs-cut", "annulus-sector", "cylinder-long-arc"):
        m = sc.Model(**CASES[name][1])
        for f in CASES[name][0](m).faces:
            s = f.spline()
            assert s.exact and s.error == 0
            q = s.trimmed_quadrature(4, *s.grid(2))
            X = s.evaluate(q.points)
            _, Y, N = _core.surface_points(m._m, f.index, X[:, 0])
            n = np.cross(X[:, 1], X[:, 2])
            assert np.abs(X[:, 0] - Y).max() < 1e-13 * 10
            assert (n * N).sum(1).min() > 0 and np.abs(np.cross(n, N)).max() < 1e-7 * np.abs(n).max()


def test_weights_are_positive():
    for name in CASES:
        f, p = CASES[name]
        assert min(s.weights.min() for s in splines(f(sc.Model(**p)))) > .05


def test_whole_and_sides():
    m = sc.Model(r=1.0, h=2.0, w=0.0)
    s = m.cylinder(m["r"], m["h"]).faces[-1].spline()
    assert s.whole and s.degrees == (3, 1) and not s.poles
    for k, line in s.sides.items():
        (e, back), = line                                   # the edge runs along the side, from its low to its high end or back
        a, b = (e.at(t) for t in ((1, 0) if back else (0, 1)))
        c = {"u0": s.points[0], "u1": s.points[-1], "v0": s.points[:, 0], "v1": s.points[:, -1]}[k]
        assert np.allclose(c[0], a, atol=1e-14) and np.allclose(c[-1], b, atol=1e-14)
    assert m.cone(m["r"], 0, m["h"]).faces[0].spline().poles == ("u0",)
    # a side that turns with a parameter: whole now, not for its other values
    t = (m.cylinder(1, 5, origin=(0, 0, -2)) - m.box(9, 9, 9, origin=(-4, -4, 0)).rotate(m["w"], axis=(1, 0, 0))).faces
    t = [f.spline() for f in t if f.type == "cylinder"]
    assert any(q.leaving == ["w"] for q in t) and not any(q.whole for q in t if q.leaving)
    # between four sides, also skew ones
    q = m.polygon([(0, 0, 0), (2, .1, 0), (1.8, m["r"], 0), (.1, 1.4, 0)]).faces[0]
    assert q.spline().whole and q.spline().kind == "ruled" and not q.spline(box=True).whole


def test_offset_surface_is_approximated_with_a_known_error():
    m = sc.Model(a=.3)
    f = bump(m).thicken(.2).faces[0]
    a, b = f.spline(tol=1e-5), f.spline(tol=1e-8)
    assert not a.exact and a.error < 1e-5 and b.error < 1e-8 and a.weights.size < b.weights.size and b.whole
    uv = np.random.default_rng(1).random((400, 2))
    for s in (a, b):
        X = s.evaluate(uv, 0)[:, 0]
        assert np.linalg.norm(_core.surface_points(m._m, f.index, X)[1] - X, axis=1).max() < 1.5 * s.error
    with pytest.raises(ValueError, match="tol must be positive"):
        f.spline(tol=0.0)


def test_disc_moments_closed_formula():
    """All monomials up to degree 8 over a disc against Gamma functions, on grids where the circle passes, touches and crosses the knot lines."""
    from math import gamma, pi
    s = sc.Model(r=1.0).disk((0, 0, 0), 1.0).faces[0].spline()
    X, a, b = s.evaluate([[0, 0]])[0]
    J = np.linalg.norm(np.cross(a, b))
    for n in (1, 2, 3, 7, 20):
        q = s.trimmed_quadrature(8, *s.grid(n))
        x, y = s.evaluate(q.points, 0)[:, 0, :2].T
        assert q.weights.min() > 0 and q.error.max() < 1e-12 and (x**2 + y**2).max() < 1
        for i in range(9):
            for j in range(9 - i):
                e = 0 if i % 2 or j % 2 else 2 * gamma((i + 1) / 2) * gamma((j + 1) / 2) / gamma((i + j + 2) / 2) / (i + j + 2)
                assert abs(q.weights @ (x**i * y**j) * J - e) < 2e-12
    assert abs(q.weights.sum() * J - pi) < 1e-13 * 10


def test_polygon_moments_from_its_triangles():
    """A polygon with reflex corners, corners on knot lines and sides along them against the exact integrals over a fan of signed triangles."""
    P = np.array([(0, 0), (4, 0), (4, 3), (3, 1), (2.5, 3), (2, 1), (2, 2), (1, 2), (1, 1), (0, 3)], float)
    m = sc.Model()
    s = m.polygon([(*p, 0) for p in P]).faces[0].spline()
    x, w = np.polynomial.legendre.leggauss(8)
    x, w = (x + 1) / 2, w / 2
    for u, v in (s.grid(1), s.grid((4, 3)), s.grid((8, 6)), s.grid((5, 7)), s.grid(40)):
        q = s.trimmed_quadrature(6, u, v)
        X = s.evaluate(q.points)
        J = np.linalg.norm(np.cross(X[:, 1], X[:, 2]), axis=1)
        for i in range(7):
            for j in range(7 - i):
                e = 0
                for a, b in zip(P, np.roll(P, -1, 0)):      # triangle (0, a, b) as the image of the unit square
                    r, t = (z.ravel() for z in np.meshgrid(x, x))
                    y = r[:, None] * (a + t[:, None] * (b - a))
                    e += np.outer(w, w).T.ravel() @ (r * y[:, 0]**i * y[:, 1]**j) * (a[0] * b[1] - a[1] * b[0])
                assert abs((q.weights * J) @ (X[:, 0, 0]**i * X[:, 0, 1]**j) - e) < 1e-12 * 4**i * 3**j * 12
    assert s.elements(*s.grid((4, 3))).tolist() == [[1, 2, 2], [1, 1, 0], [1, 2, 2], [1, 2, 2]]


def test_elements_against_points():
    """Status of the elements of a drilled plate against the position of a dense set of points."""
    m = sc.Model()
    s = (m.rect(3, 2) - m.disk((1.2, .9, 0), .55) - m.disk((2.4, 1.3, 0), .3)).faces[0].spline()
    u, v = s.grid((17, 13))
    st = s.elements(u, v)
    x = np.linspace(.001, .999, 25)
    for i in range(17):
        for j in range(13):
            p = np.stack(np.meshgrid(u[i] + x * (u[i + 1] - u[i]), v[j] + x * (v[j + 1] - v[j])), -1).reshape(-1, 2)
            X = s.evaluate(p, 0)[:, 0]
            inside = (np.hypot(X[:, 0] - 1.2, X[:, 1] - .9) > .55) & (np.hypot(X[:, 0] - 2.4, X[:, 1] - 1.3) > .3)
            assert st[i, j] == (1 if inside.all() else 0 if not inside.any() else 2) or (st[i, j] == 2 and min(inside.mean(), 1 - inside.mean()) < .01)


def test_cusp_and_thin_parts():
    """A circle that touches a side from inside leaves two cusps, and one that nearly touches a thin neck."""
    from math import pi
    m = sc.Model()
    for gap in (1e-3, 1e-6):
        s = (m.rect(2, 2) - m.disk((1, .5 + gap, 0), .5)).faces[0].spline()
        for n in (1, 4, 9):
            q = s.trimmed_quadrature(6, *s.grid(n))
            assert q.weights.min() > 0 and q.error.max() < 1e-11 and abs(q.weights.sum() * 4 - (4 - pi / 4)) < 1e-11
    # between a circle and its tangent, x from 0 to sin(pi/3): the angle at the cusp is zero
    x = np.sin(pi / 3)
    f = m.face(m.wire(m.line((0, 0, 0), (x, 0, 0)), m.line((x, 0, 0), (x, .5, 0)), m.arc((0, 1, 0), 1, -pi / 2, -pi / 6))).faces[0]
    s = f.spline()
    for n in (1, 3, 8):
        q = s.trimmed_quadrature(6, *s.grid(n))
        X = s.evaluate(q.points)
        A = q.weights @ np.linalg.norm(np.cross(X[:, 1], X[:, 2]), axis=1)
        assert q.weights.min() > 0 and q.error.max() < 1e-11 and abs(A - (x - pi / 6 - x / 4)) < 1e-12


@pytest.mark.parametrize("k", [1e-3, 1e3])
def test_size_does_not_matter(k):
    m = sc.Model(r=.3 * k)
    s = m.cylinder(k, 3 * k) - m.cylinder(m["r"], 3 * k, origin=(0, 0, 1.4 * k), axis=(1, .2, 0))
    for f in s.faces:
        q = f.spline()
        v, d = q.measure(16, *fine(q, 3))
        a, b = m._m.props(_core.Body.of([f.index], [], []), 2)
        assert abs(v[0] / a[0] - 1) < 1e-11 and abs(d[0, 0] - b[0][0]) < 1e-10 * k


def test_sharp_nose_against_plain_quadrature():
    """The whole lower skin of a wing with a sharp nose: the reference uses only B-splines of SciPy."""
    from scipy.interpolate import BSpline
    m = sc.Model(c=1., t=.08)
    f = max(skin(m, wing(m)).faces, key=lambda f: -f.point[2] if f.area > 1 else -9)
    s = f.spline()
    (ku, kv), P = s.knots, s.points
    x, w = np.polynomial.legendre.leggauss(16)
    B = lambda k, n, p, t, d: (BSpline(k, np.eye(n), p).derivative(d) if d else BSpline(k, np.eye(n), p))(t)
    ref = []
    for n in (40, 80):
        b = np.unique(np.concatenate([np.linspace(a, c, n + 1) for a, c in zip(np.unique(ku)[:-1], np.unique(ku)[1:])]))
        u, wu = ((b[:-1] + b[1:])[:, None] / 2 + np.diff(b)[:, None] / 2 * x).ravel(), (np.diff(b)[:, None] / 2 * w).ravel()
        v, wv = (x + 1) / 2, w / 2
        S = [np.einsum("ia,jb,abk->ijk", B(ku, P.shape[0], s.degrees[0], u, i), B(kv, P.shape[1], s.degrees[1], v, 1 - i), P) for i in (1, 0)]
        ref.append(wu @ np.linalg.norm(np.cross(*S), axis=2) @ wv)
    assert abs(ref[0] / ref[1] - 1) < 1e-13
    assert abs(s.measure(20, *s.grid((12, 1)))[0][0] / ref[1] - 1) < 1e-13


@pytest.mark.parametrize("name", ["panel-hat", "panel-runout", "grid", "drilled", "slit", "octant"])
def test_edges_and_joints(name):
    f, p = CASES[name]
    m = sc.Model(**p)
    s = f(m)

    def joints(s):
        S = splines(s)
        return edge_quadrature(S, 9, [x.grid((3, 2)) for x in S])
    for j in edge_quadrature(splines(s), 41):               # the length is that of the kernel once the rule has converged
        assert abs(j.weights.sum() - j.edge.length) < 1e-11 * max(e.length for e in s.edges)
    J = joints(s)
    assert sorted(j.edge.index for j in J) == sorted({e.index for x in s.faces for e in x.edges})
    size = max(j.edge.length for j in J)
    for j in J:
        assert j.weights.min() > 0
        for q in j.sides:
            S = q.curve.spline
            X, dX = S.evaluate(q.uv, 1, True)
            n = np.cross(X[:, 1], X[:, 2])
            n /= np.linalg.norm(n, axis=1)[:, None]
            assert np.abs(X[:, 0] - j.points).max() < 1e-12 * size
            assert np.abs(n - q.normal).max() < 1e-8 and np.abs((q.conormal * j.tangents).sum(1)).max() < 1e-12 and np.abs((q.conormal * q.normal).sum(1)).max() < 1e-12
            # moving with the place in the chart on every face is moving with the edge
            V = dX[:, 0] + np.einsum("nki,nkp->nip", X[:, 1:3], q.d_uv)
            assert np.abs((V - j.d_points) * np.array(list(p.values()))).max() < 1e-8 * size
            # a step against the conormal stays in the face, inside the element that is named
            u, v = S.grid((3, 2))
            a, b = X[:, 1], X[:, 2]
            G = np.stack([(a * a).sum(1), (a * b).sum(1), (b * b).sum(1)], 1)
            r, t = -(a * q.conormal).sum(1), -(b * q.conormal).sum(1)
            D = G[:, 0] * G[:, 2] - G[:, 1]**2
            z = q.uv + 1e-7 * size * np.stack([r * G[:, 2] - t * G[:, 1], t * G[:, 0] - r * G[:, 1]], 1) / D[:, None]
            i, k = q.element.T
            assert (z[:, 0] > u[i]).all() and (z[:, 0] < u[i + 1]).all() and (z[:, 1] > v[k]).all() and (z[:, 1] < v[k + 1]).all()
    # derivatives of sums over the points against rebuilds
    total = lambda J: np.array([sum(j.weights @ g(j, q) for j in J for q in j.sides[k:]) for k in (0, 1) for g in
                                (lambda j, q: q.conormal @ (1, .3, .2) + j.points[:, 0], lambda j, q: q.normal @ (.1, 1, .4), lambda j, q: np.sin(q.angle / 2 + .3))])
    d = 0
    for j in J:
        for b, q in enumerate(j.sides):
            W = [(q.conormal @ (1, .3, .2) + j.points[:, 0], np.einsum("nip,i->np", q.d_conormal, (1, .3, .2)) + j.d_points[:, 0]),
                 (q.normal @ (.1, 1, .4), np.einsum("nip,i->np", q.d_normal, (.1, 1, .4))), (np.sin(q.angle / 2 + .3), np.cos(q.angle / 2 + .3)[:, None] / 2 * q.d_angle)]
            a = np.array([j.d_weights.T @ g + j.weights @ dg for g, dg in W])
            d = d + np.concatenate([a, a * (b > 0)])
    for i, (k, x) in enumerate(p.items()):
        D = [(total(joints(s.rebuild(**{k: x + h}))) - total(joints(s.rebuild(**{k: x - h})))) / (2 * h) for h in (2e-3 * x, 1e-3 * x)]
        assert np.abs(d[:, i] - (4 * D[1] - D[0]) / 3).max() < 2e-6 * max(np.abs(d).max(), size), k


def test_angles_of_joints():
    m = sc.Model(b=1.0)
    s = m.rect(4, 2).fragment(m.polyline([(0, 1, 0), (4, 1, 0)]).extrude((0, 1, m["b"])))      # web leaning towards +y at 45 degrees
    j, = edge_quadrature(splines(s), 4, shared=True)
    c = {tuple(np.sign(q.conormal[0].round(9)) + 0.0): q for q in j.sides}
    a, b, w = c[0, 1, 0], c[0, -1, 0], c[0, -1, -1]         # skin below and above y = 1, and the web: the conormals point out of the faces
    turn = lambda p, q: (q.angle[0] - p.angle[0]) * j.tangents[0, 0] % (2 * np.pi)
    assert abs(turn(a, b) - np.pi) < 1e-12 and abs(turn(b, w) - np.pi / 4) < 1e-12
    assert abs(abs(w.d_angle[0, 0] - a.d_angle[0, 0]) - .5) < 1e-12      # atan(b) for b = 1
    # smooth joints: the two halves of a cylinder
    J = edge_quadrature(splines(m.circle((0, 0, 0), m["b"]).extrude((0, 0, 1))), 4, shared=True)
    assert len(J) == 2 and all(np.abs(q.sides[1].angle - np.pi).max() < 1e-12 for q in J)


def legendre_products(q, x, a, b=None):
    """Products of Legendre polynomials on the box around the points x of one element: total degree a, or degrees a and b."""
    from numpy.polynomial.legendre import legvander
    lo, hi = x.min(0), x.max(0)
    t = 2 * (q - lo) / (hi - lo) - 1
    U, V = legvander(t[:, 0], a), legvander(t[:, 1], a if b is None else b)
    return np.stack([U[:, i] * V[:, j] for i in range(U.shape[1]) for j in range(V.shape[1]) if b is not None or i + j <= a], 1)


@pytest.mark.parametrize("name", ["cone-drilled", "octant", "panel-runout", "grid", "drilled"])
@pytest.mark.parametrize("degree", [3, (4, 4), (2, 6)])
def test_fewer_points(name, degree):
    """At most as many points as polynomials; moments equal to those of the present rule, their derivatives to the integrals along the outline."""
    f, p = CASES[name]
    ab = degree if isinstance(degree, tuple) else (degree,)
    most = (ab[0] + 1) * (ab[1] + 1) if len(ab) == 2 else (degree + 1) * (degree + 2) // 2
    cut = 0
    for s in splines(f(sc.Model(**p)))[:8]:
        u, v = s.grid(5)
        q, r = s.trimmed_quadrature(sum(ab), u, v), s.trimmed_quadrature(degree, u, v, fewer=True)
        assert (q.status == r.status).all() and r.d_weights.shape == (len(r.weights), len(s.names)) and r.weights.min() >= 0
        for k in range(q.status.size):
            i, j, line = slice(q.start[k], q.start[k + 1]), slice(r.start[k], r.start[k + 1]), q.outline_element == k
            if q.start[k] == q.start[k + 1]:
                continue
            if q.status.flat[k] == 2:
                cut += 1
                assert len(r.weights[j]) <= 3 * most
                assert len(r.weights[j]) <= most or not r.weights[j].all()          # more only for slivers, with the weight 0
            box = np.r_[q.points[i], r.points[j], q.outline_points[line]]
            P, Q = (legendre_products(x, box, *ab) for x in (q.points[i], r.points[j]))
            assert np.abs(P.T @ q.weights[i] - Q.T @ r.weights[j]).max() <= 2e-13 * q.weights[i].sum()
            L = legendre_products(q.outline_points[line], box, *ab) if line.any() else np.zeros((0, P.shape[1]))
            flux = L.T @ q.outline_rates[line]
            assert np.abs(Q.T @ r.d_weights[j] - flux).max() <= 1e-10 * max(np.abs(q.outline_rates[line]).sum(), 1e-300)
    assert cut


def test_fewer_points_with_a_matrix():
    """A mass matrix from the fewer points: its derivative against rebuilds of the exact one, and it stays positive definite."""
    from scipy.interpolate import BSpline

    def mass(r, fewer=True):
        m = sc.Model(r=r)
        s = (m.rect(2, 2) - m.disk((1.03, .98, 0), m["r"])).faces[0].spline()
        q = s.trimmed_quadrature((4, 4) if fewer else 8, *s.grid(7), fewer=fewer)
        B = [BSpline.design_matrix(q.points[:, i], np.r_[[k[0]] * 2, k, [k[-1]] * 2], 2).toarray() for i, k in enumerate((q.u, q.v))]
        N = np.einsum("ni,nj->nij", *B).reshape(len(q.weights), -1)
        return N.T * q.weights @ N, N, q
    M, N, q = mass(.55)
    ref = mass(.55, False)[0]
    assert np.abs(M - ref).max() < 1e-14 * np.abs(ref).max() * 10
    dM = N.T * q.d_weights[:, 0] @ N
    assert np.abs(q.derivative(np.zeros((len(N), 1)), F=np.ones(len(N))) - dM.sum()).max() < 1e-12
    h = 1e-3
    fd = [(mass(.55 + z, False)[0] - mass(.55 - z, False)[0]) / (2 * z) for z in (h, h / 2)]
    assert np.abs(dM - (4 * fd[1] - fd[0]) / 3).max() < 1e-7 * np.abs(dM).max()
    on = np.diag(ref) > 1e-9 * np.abs(ref).max()
    assert np.linalg.eigvalsh(M[np.ix_(on, on)]).min() > 0


def test_refusals():
    m = sc.Model()
    s = m.disk((0, 0, 0), 1).faces[0].spline()
    with pytest.raises(ValueError, match="contain the 2 knots"):
        s.elements([0, .5], [0, 1])
    with pytest.raises(ValueError, match="degree"):
        s.trimmed_quadrature(31)
    with pytest.raises(ValueError, match="fewer=True only"):
        s.trimmed_quadrature((2, 2))
    for bad in ((16, 15), (-1, 2), (2, -1), 31):
        with pytest.raises(ValueError, match="degree"):
            s.trimmed_quadrature(bad, fewer=True)
    q = s.trimmed_quadrature(2)
    with pytest.raises(ValueError, match="have derivatives only"):
        q.derivative(np.zeros((len(q.weights), 0)), F=q.weights)
    with pytest.raises(ValueError, match="is needed"):
        q.derivative(np.zeros((len(q.weights), 0)))
    with pytest.raises(ValueError, match="outside the patch"):
        s.evaluate([[2., 0]])
    with pytest.raises(ValueError, match="1 grids for 2 faces"):
        edge_quadrature([s, s], 3, [s.grid()])
    with pytest.raises(ValueError, match="different models"):
        edge_quadrature([s, sc.Model().disk((0, 0, 0), 1).faces[0].spline()], 3)
    assert s.d_points.shape == (2, 2, 3, 0) and s.trimmed_quadrature(2).outline_rates.shape == (0, 0)
