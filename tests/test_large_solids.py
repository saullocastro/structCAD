"""Solids with so many elements that several threads share one of them, the motion of their nodes, and faces with long rows of corners."""
import os
import sys
import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "python"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "verification", "speed"))
import structcad as sc  # noqa: E402
import threads  # noqa: E402


def bored(m, x=0.):
    """block with a hole and a ball inside; x moves the hole"""
    return m.box(2, 1, 1) - m.cylinder(m["r"], 1, origin=(.5 + x, .5, 0)) - m.sphere(.25, center=(1.4, .5, .5))


def with_threads(n, f):
    old = os.environ.get("OMP_NUM_THREADS")
    os.environ["OMP_NUM_THREADS"] = str(n)
    try:
        return f()
    finally:
        os.environ.pop("OMP_NUM_THREADS") if old is None else os.environ.update(OMP_NUM_THREADS=old)


def test_one_solid_on_threads():
    """More than 100 000 tetrahedra are improved in parts with fixed borders: the same mesh and motion of the nodes for 1, 2 and 8 threads, closed, good, with the volume of its surface."""
    m = sc.Model(r=.2)
    s = bored(m)
    R = [with_threads(n, lambda: s.mesh(.038)) for n in (1, 2, 8)]
    M = R[0]
    T, q = np.asarray(M.cells["tet4"]), M.quality()["tet4"]
    assert len(T) > 120000
    assert len({threads.digest(x) for x in R}) == 1
    F = np.sort(np.concatenate([T[:, [1, 2, 3]], T[:, [0, 2, 3]], T[:, [0, 1, 3]], T[:, [0, 1, 2]]]), axis=1)
    assert np.unique(F, axis=0, return_counts=True)[1].max() == 2
    assert M.n_inverted() == 0 and M.measure() == pytest.approx(s.volume, rel=2e-3)
    assert q["min_dihedral"] > 12
    J, e = np.asarray(M.jacobian()).reshape(-1, 3), 1e-5      # against differences, and the adjoint product
    assert np.abs((M.morph(r=.2 + e) - M.morph(r=.2 - e)) / (2 * e) - J).max() < 1e-7
    w = np.random.default_rng(1).normal(size=J.shape)
    assert np.ravel(M.vjp(w))[0] == pytest.approx((w * J).sum(), rel=1e-9)


def test_quality_under_rounding():
    """The limits of the quality hold for 50 inputs that differ by 1e-13."""
    q = [bored(sc.Model(r=.2 + k * 1e-13), (k % 7) * 1e-13).mesh(.12).quality()["tet4"] for k in range(50)]
    assert min(x["min_dihedral"] for x in q) > 12 and max(x["max_dihedral"] for x in q) < 162


def comb(m, n):
    """teeth along one side: n corners each on three parallel lines"""
    p = [x for k in range(n) for x in ((k, 0, 0), (k + .5, 0, 0), (k + .5, 1, 0), (k + 1, 1, 0))]
    return m.face(m.polyline([*p, (n, 2, 0), (0, 2, 0)], closed=True)).extrude(1)


@pytest.mark.parametrize("n", [5, 40, 1500])
def test_long_rows_of_corners(n):
    s = comb(sc.Model(), n)
    F = s.tessellate()
    X = np.asarray(F.nodes)[np.asarray(F.triangles)]
    assert np.einsum("ij,ij->", X[:, 0], np.cross(X[:, 1], X[:, 2])) / 6 == pytest.approx(1.5 * n, rel=1e-12)
    assert s.check() == []


def test_check_finds_crossing_faces_that_share_an_edge():
    """A lid that is joined to a tube and a plate that cuts the tube: only the plate crosses; a fold back through a neighbour is found although the faces share a corner."""
    m = sc.Model()
    can = m.collect([m.circle(1).extrude(2), m.disk(1), m.disk(1, (0, 0, 2))]).heal()
    assert can.check() == []
    cut = m.collect([can, m.rect(4, 4, origin=(-2, -2, 1))]).check()
    assert {q.kind for q in cut} == {"faces cross"} and all(abs(q.point[2] - 1) < 1e-9 for q in cut)
    fold = m.wire(m.polyline([(0, 0, 0), (2, 0, 0), (2, 1, 0), (1, 1, 0), (1, -.5, 0)])).extrude(1).check()
    assert [q.kind for q in fold] == ["faces cross"] and fold[0].point[:2] == pytest.approx((1, 0), abs=1e-9)
