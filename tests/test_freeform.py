"""Control points: the splines against Bernstein polynomials, volumes as integrals of det F, derivatives, fixed sides, meshes and an analysis driven by them."""
from math import comb
import numpy as np
import pytest
import structcad as sc
from test_deformed import cantilever, rule, traction

RNG = np.random.default_rng(4)


def bernstein(n, i, x):
    return comb(n, i) * x**i * (1 - x)**(n - i)


def bernstein_rate(n, i, x):
    return n * ((bernstein(n - 1, i - 1, x) if i else 0) - (bernstein(n - 1, i, x) if i < n else 0))


def det_f(q, X, size):
    """det(I + grad u) for the Bernstein form of Sederberg and Parry, written from the definition; q (l, m, n, 3)."""
    z, G = np.asarray(X) / size, np.zeros((len(X), 3, 3)) + np.eye(3)
    d = [k - 1 for k in q.shape[:3]]
    for i in np.ndindex(*q.shape[:3]):
        for a in range(3):
            f = np.prod([(bernstein_rate if k == a else bernstein)(d[k], i[k], z[:, k]) for k in range(3)], axis=0) / size[a]
            G[:, :, a] += f[:, None] * q[i]
    return np.linalg.det(G)


@pytest.mark.parametrize("scale", [1e-3, 1., 1e3])
def test_volume_is_the_integral_of_det_f(scale):
    size = np.array([4., 2., 1.]) * scale
    q = .08 * scale * RNG.normal(size=(4, 3, 2, 3))
    s = sc.Model().box(*size)
    f = s.free_form((4, 3, 2), q.reshape(-1, 3))
    X, w = rule((0, size[0]), (0, size[1]), (0, size[2]), n=10)
    assert np.isclose(f.volume, w @ det_f(q, X, size), rtol=1e-8)
    assert not f.check() and f.info["kind"] == "spline"


def test_linear_displacements_are_reproduced():
    s = sc.Model().cylinder(1, 3)
    A, b = np.array([[.1, .2, 0], [0, -.1, .1], [.05, 0, .2]]), np.array([1, 2, 3.])
    for kw in (dict(counts=(2, 3, 5)), dict(counts=(7, 2, 6), degree=(3, 1, 2)), dict(counts=(3, 3, 3), origin=(-.5, -3, -1), size=(5, 6, 6), xdir=(1, 1, 0), normal=(0, 0, 1))):
        c = s.control_points(**kw)
        f = s.free_form(c, c.points @ A.T + b)
        assert f.info["kind"] == "affine" and np.isclose(f.volume, 3 * np.pi * np.linalg.det(np.eye(3) + A), rtol=1e-9)
    assert s.free_form((2, 2, 2), None).info["kind"] == "unchanged"


def test_matrix_field_and_shape_agree():
    m = sc.Model()
    s = m.box(4, 2, 1) - m.cylinder(.4, 3, origin=(1.5, 1, -1))
    c = s.control_points((5, 3, 2), degree=(3, 2, 1))
    q = .1 * RNG.normal(size=(len(c), 3))
    M, f = s.mesh(.4, order=2), s.free_form(c, q)
    T = c.matrix(M)
    X = M.nodes + (T @ q.ravel()).reshape(-1, 3)
    u = c.field(q)
    assert np.abs(X - M.nodes - u(M.nodes)).max() < 1e-14 and np.abs(np.asarray(c.matrix(M, 1).sum(1)) - 1).max() < 1e-13
    skin = np.unique(np.concatenate([v.ravel() for v in M.surface_cells.values()]))
    assert np.abs(f.distances(X[skin], signed=False).value).max() < 1e-7
    P, h = RNG.random((50, 3)) * [4, 2, 1], 1e-5
    fd = np.stack([(u(P + h * e) - u(P - h * e)) / (2 * h) for e in np.eye(3)], 2)
    assert np.abs(u.gradient(P) - fd).max() < 1e-8
    g = f.free_form((2, 2, 3), .05 * RNG.normal(size=(12, 3)))   # again on top of the result
    assert g.volume > 0 and not g.check()


def test_derivatives_of_the_field():
    """Displacements, corner, lengths and direction of the box as expressions; and the box that follows the shape."""
    m = sc.Model(a=.2, w=5., t=.1, L=4., r=.5)
    s = m.box(m["L"], 2, 1) + m.cylinder(m["r"], 2, origin=(1, 1, .5))
    kw = [dict(origin=(-1, -1, -m["a"]), size=(m["w"], 5, 4), xdir=(sc.cos(m["t"]), sc.sin(m["t"]), 0), normal=(0, 0, 1)), dict(), dict(xdir=(sc.cos(m["t"]), sc.sin(m["t"]), 0), normal=(0, 0, 1))]
    P, h = RNG.random((30, 3)) * [3, 2, 1] + [.4, 0, 0], 1e-5
    for k in kw:
        moves = [(m["a"] * x, .1 * y, m["a"]**2 * z) for x, y, z in RNG.normal(size=(12, 3)).tolist()]
        f = s.control_points((3, 2, 2), **k)

        def value(**p):
            n = m.at(**p)
            g = n._replay(s)
            return g.control_points(*n._tr(f._spec)).field(n._tr(moves))(P)
        D = f.field(moves).rate(P)
        for i, (n, v) in enumerate(m.values.items()):
            fd = (value(**{n: v + h}) - value(**{n: v - h})) / (2 * h)
            assert np.abs(D[:, :, i] - fd).max() < 1e-7, (n, k)


def test_rebuild_and_first_derivatives_of_the_volume():
    m = sc.Model(L=4., r=.4)
    s = m.box(m["L"], 2, 1) - m.cylinder(m["r"], 3, origin=(1.5, 1, -1))
    c = s.control_points((3, 1, 2))
    f = s.free_form(c, c.variables("q", rule=lambda x: x[0] > 1, directions="xz"))
    assert m.names == ["L", "r"] + [f"q{i}_0_{k}{d}" for i in (1, 2) for k in (0, 1) for d in "xz"]
    d = dict(zip(m.names, np.array(f._props()[1])[0]))
    h = 1e-3
    for n in ("L", "r", "q1_0_1z", "q2_0_0x"):
        fd = (f.rebuild(**{n: m.values[n] + h}).volume - f.rebuild(**{n: m.values[n] - h}).volume) / (2 * h)
        assert abs(d[n] - fd) < 1e-5
    M = f.mesh(.5)
    J = M.jacobian()[:, :, m.names.index("q2_0_1z")]
    assert np.abs(J - c.matrix(M, 1).toarray()[:, [5]] * [0, 0, 1]).max() < 1e-8 if len(M.solid_cells) == 0 else np.abs(J[M.nodes_of("xmin")]).max() < 1e-8


def test_fixed_sides():
    """Beyond a fixed side nothing moves, and the tangent planes stay continuous."""
    s = sc.Model().box(6, 1, 1)
    c = s.control_points((6, 1, 1), degree=3, origin=(1, 0, 0), size=(4, 1, 1), fixed=("xmin", "xmax"))
    q = np.zeros((6, 3))
    q[:, 2] = .3
    u, x = c.field(q), np.linspace(0, 6, 601)
    P = np.c_[x, 0 * x + .5, 0 * x + .5]
    v, g = u(P)[:, 2], u.gradient(P)[:, 2, 0]
    assert not v[(x <= 1) | (x >= 5)].any() and abs(v.max() - .3) < 1e-12
    assert np.abs(np.diff(g)).max() < .02 and np.abs(np.diff(v) - .01 * g[1:]).max() < 1e-3
    f = s.free_form(c, q)
    assert np.isclose(f.volume, 6, rtol=1e-8)                # every section only slides
    assert {tuple(np.round(w.point, 9)) for w in f.vertices} == {tuple(np.round(w.point, 9)) for w in s.vertices}
    with pytest.raises(ValueError, match="outside the box of the control points, at its side xmax.*fixed="):
        s.free_form(s.control_points((6, 1, 1), degree=3, origin=(1, 0, 0), size=(4, 1, 1), fixed="xmin"), q)


def test_moving_box_on_curved_faces():
    """The rate of the nodes against the rebuilt shape: X + h dX/dp lies on it up to h^2, also where the knots of the box wander through a cylinder."""
    m = sc.Model(x=1., a=.3)
    s = m.circle((0, 0, 0), .7, normal=(1, 0, 0)).extrude((6, 0, 0))
    c = s.control_points((7, 2, 1), origin=(m["x"], -2, -2), size=(4, 4, 4), fixed=("xmin", "xmax"))
    f = s.free_form(c, {(2, 0, 0): (0, 0, m["a"]), (4, 1, 0): (.1, .2, m["a"])})
    M = f.mesh(.5)
    J = M.jacobian()
    for i, n in enumerate(m.names):
        far = [np.abs(f.rebuild(**{n: m.values[n] + h}).distances(M.nodes + h * J[:, :, i], signed=False).value).max() for h in (4e-3, 2e-3)]
        assert far[0] < 1e-4 and far[1] < .3 * far[0] + 1e-8, n
    with pytest.raises(ValueError, match="degree 1 along the axis x makes kinks that move"):
        s.free_form(s.control_points((5, 1, 1), degree=1, origin=(-m["x"], -1, -1), size=(9, 2, 2)), {(1, 0, 0): (0, 0, 1)})


def test_patch_on_a_sheet():
    m = sc.Model(h=.3)
    s = m.rect(3, 2)
    f = s.free_form((3, 3, 1), {(1, 1, 0): (0, 0, m["h"])})
    X, w = rule((0, 3), (0, 2), n=30)
    x, y = X[:, 0] / 3, X[:, 1] / 2
    b, db = lambda z: 2 * z * (1 - z), lambda z: 2 - 4 * z
    assert np.isclose(f._props()[0][0], w @ np.sqrt(1 + (.3 * db(x) * b(y) / 3)**2 + (.3 * b(x) * db(y) / 2)**2), rtol=1e-8)
    with pytest.raises(ValueError, match="no extent along the axis z"):
        s.control_points((3, 3, 2))


def test_refused_input():
    m = sc.Model()
    s = m.box(1, 1, 1)
    for kw, text in ((dict(counts=(0, 1, 1)), "whole numbers"), (dict(counts=(2, 2)), "counts needs three"), (dict(counts=(2, 2, 2), degree=2), "at least 3 control points"), (dict(counts=(8, 2, 2), degree=(6, 1, 1)), "1 to 5"),
                     (dict(counts=(2, 2, 2), fixed="top"), "unknown side 'top'"), (dict(counts=(2, 2, 2), origin=(0, 0, 0)), "both origin and size"), (dict(counts=(2, 2, 2), origin=(0, 0, 0), size=(1, 0, 1)), "must be positive")):
        with pytest.raises(ValueError, match=text):
            s.control_points(**kw)
    c = s.control_points((2, 2, 2))
    for q, text in ((np.zeros((7, 3)), "shape .8, 3."), ({(2, 0, 0): (0, 0, 1)}, "no control point .2, 0, 0."), ([(0, 0, 0)] * 3, "3 displacements for 8"), ({(0, 0, 0): (0, 1)}, "three values")):
        with pytest.raises(ValueError, match=text):
            s.free_form(c, q)
    with pytest.raises(ValueError, match="folds the part"):
        s.free_form(c, {(1, j, k): (-2, .1 * k, 0) for j in (0, 1) for k in (0, 1)})
    with pytest.raises(ValueError, match="surrounds another shape"):
        m.box(2, 1, 1).free_form(c, None)
    with pytest.raises(ValueError, match="different models|another model"):
        s.free_form(c, {(0, 0, 0): (sc.Model(a=1.)["a"], 0, 0)})
    c.variables("q")
    with pytest.raises(ValueError, match="already exists"):
        c.variables("q")
    with pytest.raises(ValueError, match="selects no control point"):
        c.variables("p", rule=lambda x: False)


# ------------------------------------------------------------------------------------------------ control points as unknowns
def test_analysis_with_control_points_as_unknowns():
    """(T'KT) q = T'f on a cantilever: the energy stays below that of all nodes and approaches it, and the shape follows from q."""
    spl, sp = pytest.importorskip("scipy.sparse.linalg"), pytest.importorskip("scipy.sparse")
    s, mesh, U = cantilever(sc.Model(), size=1.)
    from structcad.deformed import _gauss
    E, n = 1000., 3 * len(mesh.nodes)
    I, J, K = [], [], []
    for c, _, dN, Q, w in _gauss(mesh.nodes, mesh.cells):    # nu = 0
        G, D = np.einsum("qak,eqki->eqai", dN, np.linalg.inv(Q)), np.linalg.det(Q) * w
        k = E / 2 * (np.einsum("eq,eqaj,eqbi->eaibj", D, G, G) + np.einsum("eq,eqak,eqbk,ij->eaibj", D, G, G, np.eye(3)))
        d = (c[:, :, None] * 3 + np.arange(3)).reshape(len(c), -1)
        I.append(np.repeat(d, d.shape[1], 1).ravel()), J.append(np.tile(d, d.shape[1]).ravel()), K.append(k.ravel())
    K = sp.csr_matrix((np.concatenate(K), (np.concatenate(I), np.concatenate(J))), (n, n))
    end = next(f for f in s.faces if abs(f.center[0] - 8) < 1e-9)
    F = traction(mesh, end, lambda X: np.zeros_like(X) + [0, 0, -1.]).ravel()
    full, last = F @ U.ravel(), 0.
    for m in (3, 4, 6):
        c = s.control_points((m, 1, 2), degree=(min(m - 1, 3), 0, 1))
        T = c.matrix(mesh)
        free = np.flatnonzero(np.repeat(c.points[:, 0] > 1e-9, 3))  # only the first layer moves the clamped end
        A = (T.T @ K @ T).tocsc()[free][:, free].toarray()
        q = np.zeros(T.shape[1])
        q[free] = np.linalg.lstsq(A, (T.T @ F)[free], rcond=1e-12)[0]
        w = F @ (T @ q)
        assert last < w <= full * (1 + 1e-10) and np.abs((T @ q).reshape(-1, 3)[mesh.nodes[:, 0] < 1e-9]).max() < 1e-12
        last = w
    assert .97 < last / full
    f = s.free_form(c, q)
    X = mesh.nodes + (T @ q).reshape(-1, 3)
    skin = np.unique(np.concatenate([v.ravel() for v in mesh.surface_cells.values()]))
    assert np.abs(f.distances(X[skin], signed=False).value).max() < 1e-7
