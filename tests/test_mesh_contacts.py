"""Meshes of solids whose edges or faces touch: every one gets a mesh, on the exact geometry."""
import os
import sys
import warnings
import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "python"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "verification", "robust"))
import structcad as sc  # noqa: E402
import solid_meshes  # noqa: E402


def watertight(M):
    """Every triangle of the tetrahedra is used once or twice; the ones used once enclose the volume."""
    T = np.asarray(M.cells["tet4"])
    F = np.concatenate([T[:, [1, 2, 3]], T[:, [0, 3, 2]], T[:, [0, 1, 3]], T[:, [0, 2, 1]]])
    _, first, n = np.unique(np.sort(F, axis=1), axis=0, return_index=True, return_counts=True)
    X, F = np.asarray(M.nodes) - np.mean(M.nodes, axis=0), F[first[n == 1]]      # a small part far from the origin loses digits
    v = np.einsum("ij,ij->", X[F[:, 0]], np.cross(X[F[:, 1]], X[F[:, 2]])) / 6
    return n.max() == 2 and abs(v / M.measure() - 1) < 1e-12


@pytest.mark.parametrize("seed", [26008, 26112, 23314, 24633, 11051, 4007, 30000, 30401, 40207, 50015, 50441])
def test_random_chains(seed):
    """26008 to 4007: edges that touch in the chart of a face; 30000, 30401: a vertex inside another face; 40207: two curved faces that touch;
    50015, 50441: a plane and a cylinder that touch along a line without an edge."""
    A, s, why = solid_meshes.solid(seed)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        M = A.mesh(.5 * s)
    assert M.n_inverted() == 0 and watertight(M)
    assert abs(M.measure() / A.volume - 1) < .03


@pytest.mark.parametrize("order", [1, 2])
def test_ball_in_ball(order):
    """A hollow that touches the outer surface at (1.2, 1.28, .96), inside a face of both."""
    m = sc.Model(r=1.)
    r, p = m["r"], (1.2, 1.28, .96)
    s = m.sphere(2 * r, center=(0, 0, 0)) - m.sphere(r, center=(.6 * r, .64 * r, .48 * r))
    if order == 1:
        M = s.mesh(.6)
        assert watertight(M)
    else:
        with pytest.warns(UserWarning, match="got straight sides.*off the surface"):
            M = s.mesh(.6, order=2)
        with pytest.warns(UserWarning, match=r"touches itself at \(1.2, 1.28, 0.96\)"):
            K = s.mesh(.6, order=2, straight=False)
        assert K.n_inverted() > 0
        x = np.linalg.norm(K.nodes[np.unique(np.concatenate([c.ravel() for c in K.surface_cells.values()]))], axis=1)
        y = np.linalg.norm(K.nodes[np.unique(np.concatenate([c.ravel() for c in K.surface_cells.values()]))] - (.6, .64, .48), axis=1)
        assert np.minimum(abs(x - 2), abs(y - 1)).max() < 1e-9             # all on one of the balls
    assert M.n_inverted() == 0
    assert (np.linalg.norm(M.nodes - p, axis=1) < 1e-9).sum() == 1         # one node for both faces
    J, w, e = np.asarray(M.jacobian()).reshape(len(M.nodes), 3), np.random.default_rng(1).normal(size=(len(M.nodes), 3)), 1e-5
    assert np.abs((M.morph(r=1 + e) - M.morph(r=1 - e)) / (2 * e) - J).max() < 1e-8
    assert abs(np.ravel(M.vjp(w))[0] - (w * J).sum()) < 1e-10 * max(1, abs((w * J).sum()))


def test_ball_in_ball_variants():
    """The contact is found whatever the last digits: with small triangles beside it the point could stay unseen, and the faces had no common node."""
    r = np.random.default_rng(1)
    for q in 1 + 1e-15 * r.integers(-2, 3, size=(24, 6)):
        m = sc.Model()
        M = (m.sphere(2 * q[0]) - m.sphere(q[1], center=(.6 * q[2], .64 * q[3], .48 * q[4]))).mesh(.6 * q[5])
        assert (np.linalg.norm(M.nodes - (1.2, 1.28, .96), axis=1) < 1e-9).sum() == 1


def test_threads():
    """The same mesh for any number of threads: solids that share faces, linear and quadratic."""
    here = os.path.join(os.path.dirname(__file__), "..", "verification", "speed")
    sys.path.insert(0, here)
    import threads
    s, old, R = threads.stack(sc.Model(r=.2), 2), os.environ.get("OMP_NUM_THREADS"), {1: set(), 2: set()}
    try:
        for n in "1", "2", "4":
            os.environ["OMP_NUM_THREADS"] = n
            for o in R:
                R[o].add(threads.digest(s.mesh(.3, order=o)))
    finally:
        os.environ.pop("OMP_NUM_THREADS") if old is None else os.environ.update(OMP_NUM_THREADS=old)
    assert [len(r) for r in R.values()] == [1, 1]
