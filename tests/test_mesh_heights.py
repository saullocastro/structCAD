"""Smallest heights of elements: mesh.heights() against the definition, and mesh(effort=2) for beams with a row of holes."""
import itertools
import numpy as np
import pytest
import structcad as sc
from structcad.elements import heights
from test_mesh_quads import scaled


def beam(m, r, pitch, long=600., high=100.):
    s = m.rect(long, high)
    for x in np.arange(pitch / 2 + 3, long - r - 5, pitch):
        s = s - m.disk(r, (float(x), high / 2, 0))
    return s


@pytest.mark.parametrize("c", [1e-3, 1., 1e3])
@pytest.mark.parametrize("element, order", [("tet", 1), ("tet", 2), ("hex", 1), ("hex", 2), ("wedge", 1)])
def test_heights_of_solids(element, order, c):
    """A brick of straight elements: the height of a tetrahedron is 3 V / the largest face, that of a box its smallest side."""
    M = sc.Model().box(4 * c, 3 * c, 2 * c).mesh(1.7 * c, element=element, order=order)
    for k, h in M.heights().items():
        P = M.nodes[M.cells[k]]
        if k.startswith("tet"):
            V = np.abs(np.linalg.det(P[:, 1:4] - P[:, :1])) / 6
            A = np.max([np.linalg.norm(np.cross(P[:, b] - P[:, a], P[:, d] - P[:, a]), axis=1) / 2 for a, b, d in itertools.combinations(range(4), 3)], axis=0)
            assert np.allclose(h, 3 * V / A, rtol=1e-9)
        elif k.startswith("hex"):
            assert np.allclose(h, np.min([np.linalg.norm(P[:, i] - P[:, 0], axis=1) for i in (1, 3, 4)], axis=0), rtol=1e-9)
        else:
            t = [np.linalg.norm(np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]), axis=1) / np.linalg.norm(P[:, (i + 1) % 3] - P[:, i], axis=1) for i in range(3)]
            assert np.allclose(h, np.minimum(np.min(t, axis=0), np.linalg.norm(P[:, 3] - P[:, 0], axis=1)), rtol=1e-9)


def test_heights_of_a_pyramid_and_a_line():
    X = np.array([(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0), (1, 1, 1)], float)
    h = heights(X, {"pyramid5": np.array([range(5)]), "line2": np.array([(0, 2)])})
    assert h["pyramid5"][0] == pytest.approx(1.) and h["line2"][0] == pytest.approx(8**.5)


def test_effort():
    """Over 18 beams: higher elements and better corners in the mean, no triangles, never a smaller smallest height; the default is effort=1."""
    H, J, Q = ({1: [], 2: []} for _ in range(3))
    for r in (15., 20., 25., 30., 35., 40.):
        for pitch in (100., 150., 200.):
            s = beam(sc.Model(), r, pitch)
            for k in (1, 2):
                M = s.mesh(15., element="quad", effort=k)
                assert "tri3" not in M.cells and M.n_inverted == 0
                H[k].append(M.heights()["quad4"].min())
                J[k].append(scaled(M).min())
                Q[k].append(scaled(M).mean())
    assert (np.array(H[2]) >= np.array(H[1]) * (1 - 1e-9)).all()
    assert np.mean(H[2]) > 1.04 * np.mean(H[1]) and np.mean(J[2]) > np.mean(J[1]) and np.mean(Q[2]) > np.mean(Q[1])
    a, b = s.mesh(15., element="quad"), s.mesh(15., element="quad", effort=1)
    assert np.array_equal(a.nodes, b.nodes) and np.array_equal(a.cells["quad4"], b.cells["quad4"])
    with pytest.raises(ValueError, match="effort"):
        s.mesh(15., effort=3)
