"""Size fields, elements through a wall and the warning of morph, checked with the coordinates only."""
import os
import sys
import warnings

import numpy as np
import pytest

R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path[:0] = [os.path.join(R, "python"), os.path.join(R, "verification", "robust"), os.path.join(R, "verification", "mesh_quality")]
import structcad as sc
from fresh_solids import problems, volumes
from tets import angles


def crossed(M, P, d):
    """Number of tetrahedra that the lines P + s d cut over a length, from the barycentric coordinates along them."""
    x = np.array(M.nodes)
    t = M.solid_cells["tet4"][:, :4]
    A = np.linalg.inv(np.stack([x[t[:, k]] - x[t[:, 0]] for k in (1, 2, 3)], 2))
    n = []
    for p in P:
        a, b = np.einsum("eij,ej->ei", A, p - x[t[:, 0]]), A @ d
        a, b = np.column_stack([1 - a.sum(1), a]), np.column_stack([-b.sum(1), b])
        with np.errstate(divide="ignore", invalid="ignore"):
            s = -a / b
        lo, hi = np.where(b > 0, s, -np.inf).max(1), np.where(b < 0, s, np.inf).min(1)
        n.append(int((hi - lo > 1e-9).sum()))
    return np.array(n)


@pytest.mark.parametrize("n", [1, 2, 4])
def test_through_a_plate(n):
    m = sc.Model()
    A = m.box(10, 8, .5)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        M = A.mesh(2., through=n)
    assert not problems(M, A, 1)[0]
    P = np.random.default_rng(1).uniform([.5, .5, 0], [9.5, 7.5, 0], (200, 3))
    assert crossed(M, P, np.array([0, 0, 1.])).min() >= n
    x = np.array(M.nodes)                                   # the elements on the wall are not larger than asked for, on average
    f = np.concatenate([c for c in M.surface_cells.values()])
    f = f[(x[f][:, :, 2] == 0).all(1)]
    assert np.linalg.norm(x[f[:, 0]] - x[f[:, 1]], axis=1).mean() < 1.15 * .5 / n


def layers(M, a, b, inside):
    """Fewest sides of elements on a way from each node of the tag a with inside(x) to the nodes of the tag b."""
    x, t = np.array(M.nodes), np.concatenate([c[:, :4] for c in M.solid_cells.values()])
    i, j = np.triu_indices(4, 1)
    e = np.column_stack([t[:, i].ravel(), t[:, j].ravel()])
    away = np.full(len(x), 99)
    away[np.unique(np.concatenate(list(M.cells_of(b).values())))] = 0
    for _ in range(8):
        for p, q in (e.T, e.T[::-1]):
            np.minimum.at(away, p, away[q] + 1)
    k = np.unique(np.concatenate(list(M.cells_of(a).values())))
    return away[k[inside(x[k])]]


@pytest.mark.parametrize("n", [2, 3])
@pytest.mark.parametrize("wall", ["plate", "tube"])
def test_layers_over_a_wall(wall, n):
    """`through=2` gave elements of half of the thickness, but most sides still joined both faces of the wall: 60 % of a plate had one layer. Next to the rim the triangles of the narrow faces count."""
    m = sc.Model()
    if wall == "plate":
        A, inside, h = m.box(30, 20, 2), lambda x: (np.abs(x[:, :2] - [15, 10]) < [12, 7]).all(1), 8.
        a, b = (min(A.faces, key=lambda f: abs(f.centroid[2] - z)) for z in (0, 2))
    else:
        A, inside, h = m.cylinder(12, 20) - m.cylinder(10, 20), lambda x: np.abs(x[:, 2] - 10) < 7, 10.
        r = sorted((f for f in A.faces if f.type == "cylinder"), key=lambda f: f.area)
        a, b = r[0], r[-1]
    M = A.mesh(h, through=n)
    assert not problems(M, A, 1)[0]
    k = layers(M, a, b, inside)
    assert len(k) > 100 and (k >= n).mean() > .9 and k.min() >= n - 1 and np.median(k) == n
    t = np.concatenate(list(M.solid_cells.values()))
    assert angles(np.array(M.nodes), t).min() > 8                          # 16 to 26 here; one value can be far below the usual one on another computer


def test_layers_with_a_smallest_size():
    """`min_size` goes before the layers: no flat elements are put into a wall that is thinner than the elements may be."""
    A = sc.Model().box(30, 20, 1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        M, N = A.mesh(4., through=4, min_size=1.5), A.mesh(4., through=1, min_size=1.5)
    x, y = (angles(np.array(q.nodes), q.solid_cells["tet4"]).min() for q in (M, N))
    assert x > .7 * y and len(M.nodes) < 1.5 * len(N.nodes)


@pytest.mark.parametrize("dim", [2, 3])
def test_field(dim):
    m = sc.Model()
    A = m.box(10, 10, 4) if dim == 3 else m.rect(10, 10)
    c = np.asarray(A.bbox, float).mean(0)
    size = lambda x: .25 + .25 * np.linalg.norm(x - c, axis=1)
    M = A.mesh(2., field=size)
    x = np.array(M.nodes)
    t = np.concatenate(list((M.solid_cells if dim == 3 else M.surface_cells).values()))
    i, j = np.triu_indices(t.shape[1], 1)
    e = np.unique(np.sort(np.column_stack([t[:, i].ravel(), t[:, j].ravel()]), axis=1), axis=0)
    r = np.linalg.norm(x[e[:, 0]] - x[e[:, 1]], axis=1) / size((x[e[:, 0]] + x[e[:, 1]]) / 2)
    assert np.percentile(r, 99) < 2 and r.max() < 3.5 and .6 < np.median(r) < 1.3      # the longest edge follows the last digits: 2.1 to 2.8 in 60 variants, the 99 % value 1.77 to 1.85
    if dim == 3:
        assert not problems(M, A, 1)[0]
    # the same sizes given as a grid
    lo, hi = np.asarray(A.bbox, float)
    g = [np.linspace(a, b + (b == a), 81) for a, b in zip(lo, hi)]
    v = size(np.stack(np.meshgrid(*g, indexing="ij"), -1).reshape(-1, 3)).reshape(81, 81, 81)
    N = A.mesh(2., field=(lo, [q[1] - q[0] for q in g], v))
    assert abs(len(N.nodes) / len(M.nodes) - 1) < .1


def test_field_refused():
    A = sc.Model().box(1, 1, 1)
    for f in (lambda x: np.zeros(len(x)), lambda x: np.ones(3), ((0, 0, 0), 1, np.ones((1, 2, 2)))):
        with pytest.raises(ValueError, match="field"):
            A.mesh(.5, field=f)
    for k in (dict(through=0), dict(through=2, thin=None)):
        with pytest.raises(ValueError, match="through"):
            A.mesh(.5, **k)


@pytest.mark.parametrize("element", ["tet", "hex", "wedge"])
def test_morph_warns(element):
    m = sc.Model()
    r = m.param("r", 1.)
    A = m.box(10, 10, 2) - m.cylinder(r, 2, origin=(5, 5, 0)) if element == "tet" else m.box(10, 10, r)
    M = A.mesh(1., element=element)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        X = M.morph(r=1.3)
    if element == "tet":
        assert (volumes(X, M.solid_cells["tet4"]) > 0).all()
    with pytest.warns(UserWarning, match="no positive volume"):
        X = M.morph(r=4.9 if element == "tet" else -1.)
    if element == "tet":
        assert (volumes(X, M.solid_cells["tet4"]) <= 0).any()
