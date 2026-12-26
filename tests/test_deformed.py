"""Nodal fields, moved meshes and deformed shapes: patch tests, convergence, an own small finite element solver, integrals of det F, rebuilds, refusals."""
import warnings
import numpy as np
import pytest
import structcad as sc
from structcad.deformed import DeformedMesh, _gauss, jig_shape, measure_gradient
from structcad.elements import measure

RNG = np.random.default_rng(3)
A = np.array([[0.1, 0.2, 0.0], [0.0, -0.1, 0.1], [0.05, 0.0, 0.2]])


def bend(X, s=1.0):
    """Smooth displacement that changes the volume, for a part of size s."""
    x, y, z = np.asarray(X).T / s
    return s * np.c_[0.05 * np.sin(z + 0.3 * y), 0.06 * np.cos(x - 0.2 * z), 0.04 * x * x - 0.03 * y * z]


def bend_det(X):
    """Determinant of I + grad(bend), written out."""
    x, y, z = np.asarray(X).T
    c, s = 0.05 * np.cos(z + 0.3 * y), 0.06 * np.sin(x - 0.2 * z)
    F = np.array([[1 + 0 * x, 0.3 * c, c], [-s, 1 + 0 * x, 0.2 * s], [0.08 * x, -0.03 * z, 1 - 0.03 * y]])
    return np.linalg.det(F.transpose(2, 0, 1))


def rotation(axis, angle):
    k = np.asarray(axis, float) / np.linalg.norm(axis)
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * K @ K


def rule(*ranges, n=24):
    """Points and weights of a product Gauss rule."""
    x, w = np.polynomial.legendre.leggauss(n)
    G = np.meshgrid(*[0.5 * (b - a) * x + 0.5 * (a + b) for a, b in ranges], indexing="ij")
    W = np.meshgrid(*[0.5 * (b - a) * w for a, b in ranges], indexing="ij")
    return np.stack(G, -1).reshape(-1, len(ranges)), np.prod(W, axis=0).ravel()


def drilled(r=0.4, t=0.5):
    m = sc.Model(r=r, t=t)
    return m.box(2, 2, m["t"]) - m.cylinder(m["r"], 3, origin=(1, 1, -1))


def differences(f, m, h=1e-3):
    """Central differences of f(**params) for all parameters."""
    p = dict(zip(m._m.param_names, m._m.param_values))
    return np.array([(f(**{k: v + h}) - f(**{k: v - h})) / (2 * h) for k, v in p.items()])


# ------------------------------------------------------------------------------------------------ small solver
def solve_elastic(mesh, E, nu, load, fixed):
    """Linear elastic solid: nodal loads (n, 3) and a mask of fixed components (n, 3) -> displacements."""
    sp, spl = pytest.importorskip("scipy.sparse"), pytest.importorskip("scipy.sparse.linalg")
    la, mu, I, J, K = E * nu / (1 + nu) / (1 - 2 * nu), E / 2 / (1 + nu), [], [], []
    for c, _, dN, Q, w in _gauss(mesh.nodes, {k: v for k, v in mesh.cells.items()}):
        G = np.einsum("qak,eqki->eqai", dN, np.linalg.inv(Q))
        D = np.abs(np.linalg.det(Q)) * w
        k = la * np.einsum("eq,eqai,eqbj->eaibj", D, G, G) + mu * np.einsum("eq,eqaj,eqbi->eaibj", D, G, G)
        k += mu * np.einsum("eq,eqak,eqbk,ij->eaibj", D, G, G, np.eye(3))
        d = (c[:, :, None] * 3 + np.arange(3)).reshape(len(c), -1)
        I.append(np.repeat(d, d.shape[1], 1).ravel()), J.append(np.tile(d, d.shape[1]).ravel()), K.append(k.ravel())
    n = 3 * len(mesh.nodes)
    M = sp.csr_matrix((np.concatenate(K), (np.concatenate(I), np.concatenate(J))), (n, n))
    f = np.flatnonzero(~fixed.ravel())
    U = np.zeros(n)
    U[f] = spl.spsolve(M[f][:, f].tocsc(), load.ravel()[f])
    return U.reshape(-1, 3)


def traction(mesh, face, q):
    """Nodal loads of a load per area q(X) -> (n, 3) on a face."""
    F = np.zeros_like(mesh.nodes)
    for c, N, _, Q, w in _gauss(mesh.nodes, mesh.cells_of(face)):
        x = np.einsum("qa,eai->eqi", N, mesh.nodes[c])
        dA = np.linalg.norm(np.cross(Q[..., 0], Q[..., 1]), axis=-1) * w
        np.add.at(F, c, np.einsum("eq,qa,eqi->eai", dA, N, q(x.reshape(-1, 3)).reshape(x.shape)))
    return F


def cantilever(m, L=8.0, h=1.0, P=1.0, E=1000.0, size=0.5):
    s = m.box(L, 1.0, h)
    mesh = s.mesh(size, element="hex", order=2)
    end = next(f for f in s.faces if abs(f.centroid[0] - L) < 1e-9)
    F = traction(mesh, end, lambda X: np.zeros_like(X) + [0, 0, -P / h])
    fixed = np.repeat(np.abs(mesh.nodes[:, :1]) < 1e-9, 3, 1)
    return s, mesh, solve_elastic(mesh, E, 0.0, F, fixed)


# ------------------------------------------------------------------------------------------------ fields
@pytest.mark.parametrize("element,order", [("tet", 1), ("tet", 2), ("hex", 1), ("hex", 2)])
def test_field_patch(element, order):
    """Linear functions are exact in all elements, quadratic ones in elements of second order with straight sides; gradients too."""
    M = sc.Model().box(4, 2, 1).mesh(0.7, element=element, order=order)
    X = RNG.random((300, 3)) * [4, 2, 1]
    f = M.field(M.nodes @ A.T + [1, 2, 3])
    assert np.abs(f(X) - X @ A.T - [1, 2, 3]).max() < 1e-12 and np.abs(f.gradient(X) - A).max() < 1e-11
    if order == 2 and element == "tet":                      # bricks with 20 nodes do it only as parallelepipeds
        q = M.field(M.nodes[:, 0] * M.nodes[:, 1] - M.nodes[:, 2]**2)
        assert np.abs(q(X) - X[:, 0] * X[:, 1] + X[:, 2]**2).max() < 1e-12
        assert np.abs(q.gradient(X) - np.c_[X[:, 1], X[:, 0], -2 * X[:, 2]]).max() < 1e-11
    T = M.field(np.einsum("ni,jk->njk", M.nodes, np.eye(3)[:1]))
    assert T(X[:5]).shape == (5, 1, 3) and T.gradient(X[:5]).shape == (5, 1, 3, 3)
    r, c, v = f.matrix(X)
    S = np.zeros((len(X), 3))
    np.add.at(S, r, v[:, None] * f.values[c])
    g = RNG.normal(size=(len(X), 3))
    assert np.abs(S - f(X)).max() < 1e-12
    assert np.isclose((f.vjp(X, g) * f.values).sum(), (g * f(X)).sum(), rtol=1e-12)


@pytest.mark.parametrize("element,order", [("tri", 1), ("tri", 2), ("quad", 1), ("quad", 2)])
def test_field_on_sheets(element, order):
    m = sc.Model()
    M = (m.rect(3, 2) - m.disk(0.4, (1.5, 1, 0))).mesh(0.4, element=element, order=order)
    X = np.c_[RNG.random((200, 2)) * [3, 2], np.zeros(200)]
    X = X[np.hypot(X[:, 0] - 1.5, X[:, 1] - 1) > 0.45]
    f = M.field(M.nodes @ A.T)
    assert np.abs(f(X) - X @ A.T).max() < 1e-12
    t = A.copy()
    t[:, 2] = 0                                              # only the tangential part is known
    assert np.abs(f.gradient(X) - t).max() < 1e-11


def test_field_outside():
    """Points of the exact geometry beyond the facets count, others follow the chosen rule."""
    s = sc.Model().cylinder(1, 2)
    M = s.mesh(0.5)
    f = M.field(M.nodes[:, 0])
    assert abs(f([(1 - 1e-9, 0, 1.0)])[0] - 1) < 0.05
    with pytest.raises(ValueError, match="outside the mesh, the farthest at .3, 0, 1. by 2"):
        f([(3, 0, 1), (0, 0, 1)])
    assert np.isnan(f([(3, 0, 1)], outside="nan")[0]) and abs(f([(3, 0, 1)], outside="nearest")[0] - 1) < 1e-9


def test_field_on_exact_faces_and_edges():
    """Quadratic elements on a cylinder: values at points of the exact surface, order at least 3."""
    m = sc.Model()
    s = m.cylinder(1, 2)
    e = []
    for h in (0.25, 0.125):
        M = s.mesh(h, order=2)
        f = M.field(np.sin(M.nodes[:, 0]) * M.nodes[:, 2])
        side = next(q for q in s.faces if q.type == "cylinder")
        u0, u1, v0, v1 = f.chart(side)
        uv = RNG.random((300, 2)) * [u1 - u0, v1 - v0] + [u0, v0]
        X = np.array([side.at(*q) for q in uv]) if hasattr(side, "at") else sc._core.surface_at(m._m, side.index, uv, plain=True)[0]
        assert np.abs(np.hypot(X[:, 0], X[:, 1]) - 1).max() < 1e-12
        e.append(np.abs(f.on_face(side, uv) - np.sin(X[:, 0]) * X[:, 2]).max())
    assert e[1] < e[0] / 6 and e[1] < 1e-4
    c = max(s.edges, key=lambda q: q.length)
    t = np.linspace(0, 1, 9)
    X = np.array([c.point_at(q) for q in t])
    assert np.abs(f.on_edge(c, t) - np.sin(X[:, 0]) * X[:, 2]).max() < 1e-3


def test_field_convergence():
    """Error of value and gradient of a smooth field: orders 2 and 1 for linear, 3 and 2 for quadratic elements."""
    s, X = sc.Model().box(1, 1, 1), RNG.random((2000, 3))
    f = lambda X: np.sin(2 * X[:, 0]) * np.exp(X[:, 1]) * np.cos(X[:, 2])
    g = lambda X: np.stack([2 * np.cos(2 * X[:, 0]) * np.exp(X[:, 1]) * np.cos(X[:, 2]), f(X), -np.sin(2 * X[:, 0]) * np.exp(X[:, 1]) * np.sin(X[:, 2])], 1)
    for order in (1, 2):
        E, size = [], []
        for h in (0.25, 0.1):
            M = s.mesh(h, element="hex", order=order)
            u = M.field(f(M.nodes))
            size.append(len(M.cells[next(iter(M.cells))])**(-1 / 3))
            E.append([np.sqrt(((u(X) - f(X))**2).mean()), np.sqrt(((u.gradient(X) - g(X))**2).mean())])
        p = np.log(np.array(E[0]) / E[1]) / np.log(size[0] / size[1])
        assert p[0] > order + 0.8 and p[1] > order - 0.2, (order, p)


def test_transfer():
    s = drilled()
    a, b = s.mesh(0.3, order=2), s.mesh(0.25, element="tet", order=1)
    f = a.field(bend(a.nodes))
    i, p = f.to(b), f.to(b, "project")
    assert np.abs(i.values - bend(b.nodes)).max() < 1e-3 and np.abs(p.values - bend(b.nodes)).max() < 5e-3
    one = a.field(np.ones(len(a.nodes))).integral(), b.field(np.ones(len(b.nodes))).integral()
    assert np.allclose(p.integral() / one[1], f.integral() / one[0], rtol=1e-12)
    c = sc.Model().box(1, 1, 1).mesh(0.5)
    with pytest.raises(ValueError, match="outside the mesh"):
        c.field(c.nodes[:, 0]).to(b)
    with pytest.raises(ValueError, match="same mesh"):
        f + i
    assert np.allclose((2 * f - f / 2).values, 1.5 * f.values)


def test_smooth_field():
    """A map that does not follow the kinks of linear elements, and no oscillation inside the part."""
    s = sc.Model().box(1, 2, 1)
    M = s.mesh(0.3, order=2)
    u = M.field(bend(M.nodes)).smooth()
    X = RNG.random((500, 3)) * [1, 2, 1]
    assert u.error <= u.tol and np.abs(u(X) - bend(X)).max() < 1e-4
    G = np.stack([(bend(X + 1e-5 * e) - bend(X - 1e-5 * e)) / 2e-5 for e in np.eye(3)], 2)
    assert np.abs(u.gradient(X) - G).max() < 2e-3
    noise = np.where(M.nodes[:, :1] > 0.5, 1.0, 0.0) * [0, 0, 0.1]                # a step cannot be followed: said, with the place
    with pytest.warns(UserWarning, match="away from the nodal values, at"):
        w = M.field(noise).smooth()
    assert w.error > w.tol and np.abs(w(X)).max() < 0.15


def test_field_refusals():
    M = sc.Model().box(1, 1, 1).mesh(0.5)
    with pytest.raises(ValueError, match="one value for each"):
        M.field(np.zeros(3))
    v = np.zeros(len(M.nodes))
    v[4] = np.nan
    with pytest.raises(ValueError, match="no finite value at 1 nodes, the first is node 4"):
        M.field(v)
    with pytest.raises(ValueError, match="dvalues must have shape"):
        M.field(np.zeros(len(M.nodes)), np.zeros((len(M.nodes), 7)))


# ------------------------------------------------------------------------------------------------ moved meshes
def test_moved_mesh_and_steps():
    s = drilled()
    M = s.mesh(0.4, order=2)
    U = bend(M.nodes)
    d = M.deformed(U, scale=0.5)
    e = d.deformed(U, scale=0.5)
    assert isinstance(e, DeformedMesh) and np.abs(e.nodes - M.nodes - U).max() < 1e-14 and e.reference is M
    det = sum((np.linalg.det(Q) * np.linalg.det(np.eye(3) + np.einsum("eak,qal,eqlj->eqkj", U[c], dN, np.linalg.inv(Q))) * w).sum() for c, _, dN, Q, w in _gauss(M.nodes, M.cells))
    assert np.isclose(e.measure(), det, rtol=1e-12)          # volume = integral of det F
    f = s.faces[0]
    assert all((e.cells_of(f)[k] == v).all() for k, v in M.cells_of(f).items())
    with pytest.raises(ValueError, match="must have shape"):
        M.deformed(np.zeros((3, 3)))


@pytest.mark.parametrize("inner", ["harmonic", "elastic"])
def test_inner_nodes(inner):
    """Boundary displacements only: linear ones are continued exactly, others without elements inside out."""
    M = sc.Model().box(1, 1, 1).mesh(0.25)
    on = ((np.abs(M.nodes) < 1e-9) | (np.abs(M.nodes - 1) < 1e-9)).any(1)
    U = np.where(on[:, None], M.nodes @ A.T, np.nan)
    d = M.deformed(U, inner=inner)
    assert np.abs(d.nodes - M.nodes - M.nodes @ A.T).max() < 1e-10
    top = np.where(on[:, None], M.nodes[:, 2:]**2 * [0.0, 0, -0.45], np.nan)
    assert len(M.deformed(top, inner=inner).inverted) == 0
    with pytest.warns(UserWarning, match="turned inside out"):
        assert len(M.deformed(np.nan_to_num(top)).inverted)
    assert len(M.deformed(top, inner=inner, steps=3).inverted) == 0
    with pytest.raises(ValueError, match="nodes have no displacement, the first is node"):
        M.deformed(U)
    g, V = RNG.normal(size=U.shape), RNG.normal(size=U.shape)                     # transposed map
    V[~on] = 0
    x = M.deformed(V * 1e-3, inner=inner).nodes - M.nodes
    assert np.isclose((g * x).sum(), (d.load(g) * V).sum() * 1e-3, rtol=1e-9)


def test_moved_mesh_derivatives():
    """Total derivatives of nodes and volume against new nodes; adjoint form; derivatives with respect to U."""
    s = drilled()
    M = s.mesh(0.4, order=2)
    u = lambda X, p: bend(X) * (1 + p[0] * p[1])
    G = np.stack([(bend(M.nodes + 1e-5 * e) - bend(M.nodes - 1e-5 * e)) / 2e-5 for e in np.eye(3)], 2)
    p, dX = np.array(M.p), M.jacobian()
    dU = (1 + p[0] * p[1]) * np.einsum("nij,njp->nip", G, dX) + bend(M.nodes)[:, :, None] * p[::-1]
    d = M.deformed(u(M.nodes, p), dU=dU, scale=0.7)
    g = measure_gradient(d.nodes, d.cells)
    total = np.einsum("ni,nip->p", g, d.jacobian())

    def volume(**k):
        q = [k.get(n, v) for n, v in zip(M.names, p)]
        X = M.morph(**k)
        return measure(X + 0.7 * u(X, q), M.cells)
    assert np.allclose(total, [(volume(**{n: v + 1e-5}) - volume(**{n: v - 1e-5})) / 2e-5 for n, v in zip(M.names, p)], rtol=1e-7)
    assert np.allclose(d.vjp(g), total, rtol=1e-10)
    a = M.deformed(u(M.nodes, p), scale=0.7)
    assert np.allclose(a.vjp(g, lambda v: np.einsum("ni,nip->p", v, dU)), total, rtol=1e-10)
    with pytest.raises(ValueError, match="count it twice"):
        d.vjp(g, lambda v: v)


def test_node_numbers(tmp_path):
    """Results in the numbers of the written files come back to the right nodes."""
    M = drilled().mesh(0.5)
    M.export(str(tmp_path / "a.inp")) if hasattr(M, "export") else M.write(str(tmp_path / "a.inp"))
    rows, on = [], False
    for l in open(tmp_path / "a.inp"):
        if l.startswith("*"):
            on = l.upper().startswith("*NODE")
        elif on:
            rows.append([float(q) for q in l.split(",")])
    rows = np.array(rows)
    k = RNG.permutation(len(rows))
    U = M.reorder(bend(rows[k, 1:4]), rows[k, 0])
    assert np.abs(U - bend(M.nodes)).max() < 1e-6
    assert np.abs(M.reorder(bend(rows[:, 1:4])) - U).max() < 1e-12
    for bad, msg in (([1, 1], "twice"), ([0, 1], "node 0 does not exist"), ([1, 10**6], "node 1000000 does not exist")):
        with pytest.raises(ValueError, match=msg):
            M.reorder(np.zeros((2, 3)), bad)
    with pytest.raises(ValueError, match="give their node numbers"):
        M.reorder(np.zeros((2, 3)))


def test_imperfection():
    M = sc.Model().rect(2, 1).mesh(0.2, order=2)
    x, y, _ = M.nodes.T
    a, b = (np.c_[0 * x, 0 * x, k * np.sin(k * np.pi * x / 2) * np.sin(np.pi * y)] for k in (1, 2))
    U = M.imperfection([a, b], [0.01, -0.002])
    assert np.abs(U - 0.01 * a / a.max() + 0.002 * b / np.abs(b).max()).max() < 1e-15
    d = M.shape.deformed(M.field(U))
    assert d.faces[0].type == "nurbs" and 2 < d.area < 2.001
    with pytest.raises(ValueError, match="2 modes, but 1 amplitudes"):
        M.imperfection([a, b], 0.1)
    with pytest.raises(ValueError, match="mode 0 has no displacements"):
        M.imperfection(0 * a, 0.1)


def test_view_with_displacements():
    M = sc.Model().box(4, 1, 1).mesh(0.5)
    U = bend(M.nodes)
    v = M.show(displacements=U, factor=2.0)
    assert '"move":{"scale":2.0}' in v.html and v.html.count('"u":') == 3 and '"move":' not in M.show().html
    with pytest.raises(ValueError, match="displacements must have shape"):
        M.show(displacements=U[:, 0])
    with pytest.raises(ValueError, match="factor must be a positive number"):
        M.show(displacements=U, factor=-1)


# ------------------------------------------------------------------------------------------------ deformed shapes
def volume_references(m):
    """Shapes, and the integral of det F over them by product rules in their own coordinates."""
    X, w = rule((0, 1), (0, 2), (0, 1))
    yield "box", m.box(1, 2, 1), (bend_det(X) * w).sum()
    q, w = rule((0, 0.5), (0, 2 * np.pi), (0, 1), n=32)
    X = np.c_[q[:, 0] * np.cos(q[:, 1]), q[:, 0] * np.sin(q[:, 1]), q[:, 2]]
    yield "cylinder", m.cylinder(0.5, 1), (bend_det(X) * q[:, 0] * w).sum()
    r = 0.6 * (1 - q[:, 2])                                  # cone with a tip
    s = q[:, 0] / 0.5
    X = np.c_[r * s * np.cos(q[:, 1]), r * s * np.sin(q[:, 1]), q[:, 2]]
    yield "tip", m.cone(0.6, 0, 1), (bend_det(X) * r * r * s * w * 2).sum()
    q, w = rule((0, 0.3), (0, 2 * np.pi), (0, 2 * np.pi), n=32)
    R = 1 + q[:, 0] * np.cos(q[:, 1])
    X = np.c_[R * np.cos(q[:, 2]), R * np.sin(q[:, 2]), q[:, 0] * np.sin(q[:, 1])]
    yield "torus", m.torus(1, 0.3), (bend_det(X) * R * q[:, 0] * w).sum()
    q, w = rule((0, 1), (-1, 1), (0, 2 * np.pi), n=32)
    k = np.sqrt(1 - q[:, 1]**2)
    X = q[:, :1] * np.c_[k * np.cos(q[:, 2]), k * np.sin(q[:, 2]), q[:, 1]]
    yield "sphere", m.sphere(1.0), (bend_det(X) * q[:, 0]**2 * w).sum()


@pytest.mark.parametrize("k", range(5))
def test_deformed_volume(k):
    """Volume of the deformed solid = integral of det F over the original one."""
    name, s, V = list(volume_references(sc.Model()))[k]
    d = s.deformed(bend)
    assert d.info["kind"] == "spline" and d.info["surface_error"] < 2e-8 and d.info["edge_gap"] < 2e-8
    assert (len(d.faces), len(d.edges), len(d.vertices)) == (len(s.faces), len(s.edges), len(s.vertices))
    assert abs(d.volume / V - 1) < 2e-8, (name, d.volume, V)
    P, Q = (np.array([v.point for v in b.vertices] + [e.point_at(0.5) for e in b.edges]) for b in (s, d))
    n = len(s.vertices)                                      # vertex i and edge i belong to vertex i and edge i of the original
    assert np.abs(P[:n] + bend(P[:n]) - Q[:n]).max() < 1e-7 and (np.linalg.norm(P[n:] + bend(P[n:]) - Q[n:], axis=1) < 0.05).all()


def test_rigid_and_linear():
    """Motions are exact: kinds of surfaces, area and volume; linear maps give the determinant."""
    m = sc.Model()
    s = (m.box(2, 2, 1) - m.cone(0.5, 0.3, 1, origin=(1, 1, 0))) + m.sphere(0.4).translate(3, 0, 0)
    s.faces[0].tag("mark")
    M = s.mesh(0.4, order=2)
    R, t = rotation((1, 2, 3), 2.0), np.array([5.0, -3, 1])
    d = s.deformed(M.field(M.nodes @ (R - np.eye(3)).T + t))
    assert d.info["kind"] == "rigid" and [f.type for f in d.faces] == [f.type for f in s.faces]
    assert np.isclose(d.volume, s.volume, rtol=1e-12) and np.isclose(d.area, s.area, rtol=1e-12)
    assert np.allclose(d.centroid, R @ s.centroid + t, atol=1e-11)
    assert [f.tags for f in d.faces] == [f.tags for f in s.faces]
    d = s.deformed(lambda X: X @ A.T)
    assert d.info["kind"] == "affine" and np.isclose(d.volume, s.volume * np.linalg.det(np.eye(3) + A), rtol=1e-10)
    d = s.deformed(M.field(M.nodes), scale=0.5)
    assert d.info["kind"] == "similarity" and [f.type for f in d.faces] == [f.type for f in s.faces] and np.isclose(d.volume, 1.5**3 * s.volume, rtol=1e-12)
    e = m.torus(1, 0.3).deformed(lambda X: 0.2 * X)
    assert e.info["kind"] == "similarity" and np.isclose(e.volume, 1.2**3 * 2 * np.pi**2 * 0.09, rtol=1e-12)
    o = m.box(1, 1, 1).fillet(0.2).deformed(bend).offset(0.05)                    # surfaces at a distance from splines
    assert np.isclose(o.deformed(lambda X: X).volume, 8 * o.volume, rtol=1e-9)
    x = m.sphere(1.0).deformed(lambda X: X * [1, 0, -0.5])   # ellipsoid
    assert np.isclose(x.volume, 4 / 3 * np.pi, rtol=1e-10)


@pytest.mark.parametrize("size", [1e-3, 1.0, 1e3])
def test_shape_from_mesh(size):
    """A field of a mesh on a drilled plate in all scales; the result is meshed, cut and joined."""
    m = sc.Model()
    s = m.box(2 * size, 2 * size, 0.5 * size) - m.cylinder(0.4 * size, 3 * size, origin=(size, size, -size))
    M = s.mesh(0.4 * size, order=2)
    d = s.deformed(M.field(bend(M.nodes, size)))
    X, w = rule((0, 2), (0, 2), (0, 0.5))
    q, v = rule((0, 0.4), (0, 2 * np.pi), (0, 0.5), n=32)
    H = np.c_[1 + q[:, 0] * np.cos(q[:, 1]), 1 + q[:, 0] * np.sin(q[:, 1]), q[:, 2]]
    V = (bend_det(X) * w).sum() - (bend_det(H) * q[:, 0] * v).sum()
    assert d.info["field_error"] <= d.info["tolerance"] < 1e-4 * size and abs(d.volume / size**3 / V - 1) < 1e-5
    N = d.mesh(0.4 * size, order=2)
    assert np.isclose(N.measure(), d.volume, rtol=1e-3) and all(q["inverted"] == 0 for q in N.quality().values())
    c = m.cylinder(0.1 * size, 3 * size, origin=(0.3 * size, 0.3 * size, -size))
    assert np.isclose((d - c).volume + (d & c).volume, d.volume, rtol=1e-9)


def test_sheets_and_wires():
    m = sc.Model()
    skin, web = m.rect(1, 0.6), m.face(m.polyline([(0, 0.3, 0), (1, 0.3, 0), (1, 0.3, 0.1), (0, 0.3, 0.1)], closed=True))
    s = skin + web
    M = s.mesh(0.1, order=2)
    d = s.deformed(M.field(bend(M.nodes)))
    assert len(d.edges) == len(s.edges) and np.isclose(d.mesh(0.1, order=2).measure(), d.area, rtol=1e-8)
    r = 0.3                                                  # rolled up: no stretch
    t = skin.deformed(lambda X: np.c_[r * np.sin(X[:, 0] / r) - X[:, 0], 0 * X[:, 0], r - r * np.cos(X[:, 0] / r)])
    assert abs(t.area - 0.6) < 1e-8
    w = m.polyline([(0, 0, 0), (1, 0, 0), (1, 1, 0)])
    assert np.isclose(w.deformed(lambda X: X).length, 4.0)


def test_fillets():
    """Tangent faces: their edges are fitted, and stay on both faces."""
    s = sc.Model().box(1, 2, 1).fillet(0.2)
    d = s.deformed(bend)
    assert len(d.faces) == 26 and d.info["edge_gap"] < 1e-8 and np.isclose(d.mesh(0.25, order=2).measure(), d.volume, rtol=2e-3)


def test_step_round_trip(tmp_path):
    s = drilled()
    d = s.deformed(bend)
    d.export(str(tmp_path / "d.step"))
    r = sc.Model().read_step(str(tmp_path / "d.step"))
    assert np.isclose(r.volume, d.volume, rtol=1e-8) and len(r.faces) == len(d.faces)


@pytest.mark.parametrize("field", ["function", "linear", "analysis"])
def test_shape_derivatives(field):
    """Exact derivatives of the volume against rebuilds; with dU the total ones, against new displacements."""
    m = sc.Model(r=0.4, t=0.5)
    s = m.box(2, 1 + m["r"], m["t"]) if field == "analysis" else drilled() if field == "linear" else m.rect(2, 1 + m["t"]) - m.disk(m["r"], (1, 0.7, 0))
    size = "volume" if s.dim == 3 else "area"
    if field == "analysis":
        M = s.mesh(0.4, order=2)
        G = np.stack([(bend(M.nodes + 1e-5 * e) - bend(M.nodes - 1e-5 * e)) / 2e-5 for e in np.eye(3)], 2)
        p = np.array(M.p)
        dU = (1 + p[0] * p[1]) * np.einsum("nij,njp->nip", G, M.jacobian()) + bend(M.nodes)[:, :, None] * p[::-1]
        d = s.deformed(M.field(bend(M.nodes) * (1 + p[0] * p[1]), dU))
        new = lambda r=0.4, t=0.5: s.rebuild(r=r, t=t).deformed(lambda X: bend(X) * (1 + r * t)).volume
        assert np.isclose(d.rebuild(r=0.401).volume, new(r=0.401), rtol=1e-5)
        tol = 1e-4
    else:
        d = s.deformed(bend if field == "function" else lambda X: X @ A.T, scale=2 * s.model["r"])
        new, tol = lambda **k: getattr(d.rebuild(**k), size), 1e-5
    assert np.allclose(d.measure()["d_measure"], differences(new, s.model), rtol=tol)


def test_refusals():
    s = sc.Model().box(1, 2, 1)
    M = s.mesh(0.3)
    with pytest.raises(ValueError, match="folds the part: the determinant of its gradient is .* on face"):
        s.deformed(lambda X: np.c_[0 * X[:, :2], -1.5 * X[:, 2]**2])
    with pytest.raises(ValueError, match="folds the part: the determinant of its gradient is -1 everywhere"):
        s.deformed(lambda X: X * [0, 0, -2])
    U = np.zeros_like(M.nodes)
    U[np.argmin(np.linalg.norm(M.nodes - [0.5, 1, 0.5], axis=1))] = [1, 0, 0]
    with pytest.raises(ValueError, match="elements are turned inside out, one at"):
        s.deformed(M.field(U))
    with pytest.raises(ValueError, match="no finite value at"):
        s.deformed(lambda X: X * np.nan)
    with pytest.raises(ValueError, match="three components"):
        s.deformed(M.field(M.nodes[:, 0]))
    with pytest.raises(ValueError, match="must come from mesh.field"):
        s.deformed(3)
    m = sc.Model()                                           # a slit opens
    s = m.box(2, 1, 1) - m.box(1, 1, 0.02, origin=(0, 0, 0.49))
    M = s.mesh(0.25, order=2)
    X = M.nodes
    U = np.c_[0 * X[:, :2], np.where(X[:, 2] > 0.5, 0.1, -0.1) * np.clip(1 - X[:, 0], 0, 1)**2]
    with pytest.warns(UserWarning), pytest.raises(ValueError, match="no smooth map can follow the displacements"):
        s.deformed(M.field(U))


def test_self_contact_is_reported():
    s = sc.Model().polyline([(0, 0, 0), (1, 0, 0), (1, 0, 0.2), (0, 0, 0.2)]).extrude((0, 1, 0))
    with pytest.warns(UserWarning, match="pass through each other at"):
        s.deformed(lambda X: np.c_[0 * X[:, :2], np.where(X[:, 2] > 0.1, -0.3, 0.0) * (1 - X[:, 0]) * (X[:, 2] / 0.2)**2])


def test_twice_and_rebuild():
    """Two deformations one after the other are one; the recipe works for far parameter values."""
    m = sc.Model(r=0.3)
    s = m.rect(2, 2) - m.disk(m["r"], (1, 1, 0))
    d = s.deformed(bend)
    e, g = d.deformed(bend), s.deformed(lambda X: bend(X) + bend(X + bend(X)))
    assert np.isclose(e.area, g.area, rtol=1e-8)
    n = sc.Model()
    h = (n.rect(2, 2) - n.disk(0.9, (1, 1, 0))).deformed(bend)
    assert np.isclose(d.rebuild(r=0.9).area, h.area, rtol=1e-9)


# ------------------------------------------------------------------------------------------------ analyses
def test_cantilever():
    """Tip load: deflection of beam theory with shear, and the deformed solid has it."""
    s, M, U = cantilever(sc.Model())
    L, E, I = 8.0, 1000.0, 1 / 12
    w = L**3 / 3 / E / I + 1.2 * L / (E / 2)
    tip = M.field(U)([(L, 0.5, 0.5)])[0]
    assert abs(-tip[2] / w - 1) < 2e-3
    d = s.deformed(M.field(U))
    assert np.isclose(min(v.point[2] for v in d.vertices), U[:, 2].min(), rtol=1e-3) and d.info["field_error"] < 2e-3 * w


def test_plate():
    """Simply supported square plate under a sine load: Kirchhoff's deflection with the shear correction of Reissner."""
    a, t, E, nu = 1.0, 0.05, 1e4, 0.3
    s = sc.Model().box(a, a, t)
    M = s.mesh(0.125, element="hex", order=2)
    top = next(f for f in s.faces if abs(f.centroid[2] - t) < 1e-9)
    F = traction(M, top, lambda X: np.c_[0 * X[:, :2], -np.sin(np.pi * X[:, 0]) * np.sin(np.pi * X[:, 1])])
    on = [(np.abs(M.nodes[:, k]) < 1e-9) | (np.abs(M.nodes[:, k] - a) < 1e-9) for k in (0, 1)]
    U = solve_elastic(M, E, nu, F, np.c_[on[1], on[0], on[0] | on[1]])
    D = E * t**3 / 12 / (1 - nu**2)
    w = 1 / (4 * np.pi**4 * D) * (1 + 2 * np.pi**2 * D / (5 / 6 * E / 2 / (1 + nu) * t))
    assert abs(-M.field(U)([(0.5, 0.5, t / 2)])[0, 2] / w - 1) < 1e-2


def test_jig_shape():
    """Unloaded shape of a cantilever that is straight under load, on a fixed mesh and with a new shape in every step."""
    s, M, U = cantilever(sc.Model(), size=1.0)
    end = next(f for f in s.faces if abs(f.centroid[0] - 8) < 1e-9)
    fixed = np.repeat(np.abs(M.nodes[:, :1]) < 1e-9, 3, 1)

    def solve(mesh):
        return solve_elastic(mesh, 1000.0, 0.0, traction(mesh, end, lambda X: np.zeros_like(X) + [0, 0, -1.0]), fixed)
    j = jig_shape(M, solve, tol=1e-8)
    x = j.unloaded
    assert np.abs(x.nodes + solve(x) - M.nodes).max() < 1e-7 and len(j.history) < 16
    b = sc.Model().box(1.1, 2.2, 1.1)
    q = jig_shape(b, lambda shape: (lambda X: 0.1 * X), size=0.5)
    assert np.isclose(q.unloaded.volume, 2.0, rtol=1e-5)
    with pytest.raises(ValueError, match="element size"):
        jig_shape(b, lambda shape: None)
    with pytest.raises(RuntimeError, match="did not converge"):
        jig_shape(M, lambda mesh: mesh.nodes + RNG.normal(size=mesh.nodes.shape), max_iterations=5)
