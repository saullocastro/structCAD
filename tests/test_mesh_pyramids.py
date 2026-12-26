"""Pyramids between hexahedra and tetrahedra: conforming sides, patch tests with assembled matrices, shape functions against closed formulas."""
from collections import Counter
import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spl
import structcad as sc
from structcad.elements import _dN, _N, _rule

SIDES = {"hex": ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)), "tet": ((0, 1, 2), (0, 1, 3), (1, 2, 3), (2, 0, 3)),
         "pyramid": ((0, 1, 2, 3), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4))}


def kind(k):
    return k.rstrip("0123456789")


def conforming(M):
    """Each side in one or two elements; the outer ones lie on the surface: their corners belong to one free face of the shape."""
    c = Counter(tuple(sorted(e[list(s)].tolist())) for k, E in M.solid_cells.items() for e in E for s in SIDES[kind(k)])
    assert set(c.values()) == {1, 2}
    n = {i: 0 for i in range(len(M.shape.solids))}
    used = Counter(g.index for q in M.shape.solids for g in q.faces)
    on = {tuple(sorted(e[:k].tolist())) for f in M.shape.faces if used[f.index] == 1 for t, E in M.cells_of(f).items() for k in (3 if t.startswith("tri") else 4,) for e in E}
    assert {s for s, k in c.items() if k == 1} == on
    return n


def closed_forms(P):
    """Bedrosian's functions of the pyramid with 5 nodes."""
    x, y, z = P.T
    r = np.where(z < 1, x * y * z / np.where(z < 1, 1 - z, 1), 0)
    return np.stack([((1 + a * x) * (1 + b * y) - z + a * b * r) / 4 for a, b in ((-1, -1), (1, -1), (1, 1), (-1, 1))] + [z], 1)


def test_shape_functions():
    rng = np.random.default_rng(0)
    z = rng.uniform(0, .95, 40)
    P = np.c_[rng.uniform(-1, 1, (40, 2)) * (1 - z)[:, None], z]
    assert np.allclose(_N("pyramid5", P), closed_forms(P), atol=1e-12)
    corners = np.array([(-1, -1, 0), (1, -1, 0), (1, 1, 0), (-1, 1, 0), (0, 0, 1.)])
    X = np.vstack([corners, [(corners[a] + corners[b]) / 2 for a, b in ((0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4))]])
    N = _N("pyramid13", P)
    for e in np.ndindex(3, 3, 3):                                           # all quadratic polynomials
        if sum(e) < 3:
            assert np.allclose(N @ np.prod(X**e, 1), np.prod(P**e, 1), atol=1e-11)
    for name, n in (("pyramid5", 5), ("pyramid13", 13)):
        D, h = _dN(name, P), 1e-6
        for k in range(3):
            assert np.allclose(D[:, :, k], (_N(name, P + h * np.eye(3)[k]) - _N(name, P - h * np.eye(3)[k])) / 2 / h, atol=1e-6)
    x, w = _rule("pyramid")
    assert w.sum() == pytest.approx(4 / 3) and (w @ x[:, 2]) == pytest.approx(1 / 3) and (w @ (x[:, 0]**2 * x[:, 1]**2)) == pytest.approx(4 / 9 / 7)


def gradients(M, k, C):
    p, w = _rule(kind(k))
    D, X = _dN(k, p), M.nodes[C]
    J = np.einsum("qnk,eni->eqik", D, X)
    return np.einsum("qnk,eqki->eqni", D, np.linalg.inv(J)), np.linalg.det(J) * w, np.einsum("qn,eni->eqi", _N(k, p), X), _N(k, p)


def elastic(M):
    """Stiffness matrix of an isotropic solid from strain energies."""
    lam, mu, n, K = 1.2, .8, len(M.nodes), 0
    for k, C in M.solid_cells.items():
        G, w, *_ = gradients(M, k, C)
        a = C.shape[1]
        KE = lam * np.einsum("eq,eqai,eqbj->eaibj", w, G, G) + mu * np.einsum("eq,eqaj,eqbi->eaibj", w, G, G) + mu * np.einsum("eq,eqak,eqbk,ij->eaibj", w, G, G, np.eye(3))
        d = (3 * C[:, :, None] + np.arange(3)).reshape(len(C), 3 * a)
        K = K + sp.coo_matrix((KE.reshape(len(C), 3 * a, 3 * a).ravel(), (np.repeat(d, 3 * a, 1).ravel(), np.tile(d, (1, 3 * a)).ravel())), (3 * n, 3 * n)).tocsr()
    return K


def assembly(m):
    """A block with hexahedra, and beside and on it blocks with holes that only tetrahedra fill well."""
    t = m["t"]
    a = m.box(2, 1.5, t)
    return m.fragment([a, m.box(2, 1.5, 1, origin=(0, 0, t)) - m.sphere(.3, center=(1.3, .7, t + .55)), m.box(1, 1.5, t, origin=(2, 0, 0))])


@pytest.mark.parametrize("order", [1, 2])
def test_patch(order):
    m = sc.Model(t=.6)
    s = assembly(m)
    M = s.mesh(.4, element={0: "hex"}, order=order)
    assert {kind(k) for k in M.solid_cells} == {"hex", "pyramid", "tet"}
    conforming(M)
    assert M.n_inverted() == 0
    assert M.measure() == pytest.approx(s.volume, rel=1e-2)
    X = M.nodes
    outer = np.unique(np.concatenate([M.nodes_of(f) for f in s.faces if sum(f.index in [g.index for g in q.faces] for q in s.solids) == 1]))
    inner = np.setdiff1d(np.unique(np.concatenate([c.ravel() for c in M.solid_cells.values()])), outer)
    assert len(inner) > 20
    rng = np.random.default_rng(1)
    A = rng.normal(size=(3, 3))
    U = X @ A.T + rng.normal(size=3)                                            # constant strain
    K, d = elastic(M), (3 * inner[:, None] + np.arange(3)).ravel()
    fix = np.setdiff1d((3 * np.unique(np.concatenate([inner, outer]))[:, None] + np.arange(3)).ravel(), d)
    u = spl.spsolve(K[d][:, d].tocsc(), -K[d][:, fix] @ U.ravel()[fix])
    assert np.abs(u - U.ravel()[d]).max() < 1e-10
    if order == 1:
        return
    # a quadratic solution of the Poisson equation, on a part with plane faces: exact for quadratic elements with straight sides
    s = m.fragment([m.box(1, 1, .5), m.box(1, 1, .8, origin=(0, 0, .5))])
    M = s.mesh(.4, element={0: "hex", 1: "tet"}, order=2)
    X, H = M.nodes, rng.normal(size=(3, 3))
    H = H + H.T
    exact = .5 * np.einsum("ni,ij,nj->n", X, H, X) + X @ A[0]
    K, F = 0, np.zeros(len(X))
    for k, C in M.solid_cells.items():
        G, w, _, N = gradients(M, k, C)
        a = C.shape[1]
        K = K + sp.coo_matrix((np.einsum("eq,eqak,eqbk->eab", w, G, G).ravel(), (np.repeat(C, a, 1).ravel(), np.tile(C, (1, a)).ravel())), (len(X),) * 2).tocsr()
        np.add.at(F, C, -np.trace(H) * np.einsum("eq,qa->ea", w, N))
    out = (np.abs(X - .5).max(1) > .5 - 1e-9) & ((np.abs(X[:, :2] - .5).max(1) > .5 - 1e-9) | (X[:, 2] < 1e-9) | (X[:, 2] > 1.3 - 1e-9))
    i, o = np.where(~out)[0], np.where(out)[0]
    u = spl.spsolve(K[i][:, i].tocsc(), F[i] - K[i][:, o] @ exact[o])
    assert len(i) > 30 and np.abs(u - exact[i]).max() < 1e-10


@pytest.mark.parametrize("order", [1, 2])
def test_gradients_and_files(order, tmp_path):
    m = sc.Model(t=.6)
    M = assembly(m).mesh(.5, element={0: "hex", 2: "hex"}, order=order)
    J, e = M.sensitivity("t"), 1e-5
    assert np.allclose((M.morph(t=.6 + e) - M.morph(t=.6 - e)) / 2 / e, J, atol=1e-7)
    assert "tri" in "".join(M.surface_cells)
    name = "pyramid5" if order == 1 else "pyramid13"
    n = len(M.cells[name])
    M.export(str(tmp_path / "a.vtk"))
    types = (tmp_path / "a.vtk").read_text().split("CELL_TYPES")[1].split()
    assert types.count("14" if order == 1 else "27") == n
    M.export(str(tmp_path / "a.bdf"))
    assert (tmp_path / "a.bdf").read_text().count("CPYRAM") == n
    if order == 1:
        M.export(str(tmp_path / "a.inp"))
        assert "C3D5" in (tmp_path / "a.inp").read_text()
    else:
        with pytest.raises(ValueError, match="no Abaqus element for pyramid13"):
            M.export(str(tmp_path / "a.inp"))
    with pytest.raises(ValueError, match="pyramids are not supported"):
        M.field(M.nodes[:, 0])


def test_choice_by_solid_refused():
    m = sc.Model(t=.6)
    s = assembly(m)
    for q in ({9: "hex"}, {0: "tet"}, {0: "brick"}):
        with pytest.raises(ValueError, match="number of a solid"):
            s.mesh(.5, element=q)
    with pytest.raises(ValueError, match="cannot"):
        s.mesh(.5, element={1: "hex"})
