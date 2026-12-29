"""Quadrilaterals of flat sheets: the time does not depend on the unit of length and grows with the number of elements, rows between two parallel lines, copies of equal faces."""
from collections import Counter
import time
import numpy as np
import pytest
import structcad as sc
from test_mesh_quads import closed, scaled


def ring(m, r=1600., w=55.):
    return m.disk(r) - m.disk(r - w)


def ribs(m, places, away, h=10.):
    """Plates that stand on the sheet z = 0 outside of its border and divide its edges at the places."""
    return [m.line((*p, 0), (p[0] + d[0], p[1] + d[1], 0)).extrude((0, 0, h)) for p, d in zip(places, away)]


def quickest(s, h, n=3):
    """Processor time of one mesh and its number of elements. Each of the n measurements takes .2 s at least, as the clock of Windows goes in steps of .016 s."""
    t = []
    for _ in range(n):
        t0, k = time.process_time(), 0
        while k == 0 or time.process_time() - t0 < .2:
            M = s.mesh(h, element="quad")
            k += 1
        t.append((time.process_time() - t0) / k)
    return min(t), sum(len(c) for k, c in M.cells.items() if k in ("quad4", "tri3"))


def pentagon(m, c):
    return m.polygon([(0, 0, 0), (200 * c, 0, 0), (230 * c, 90 * c, 0), (120 * c, 170 * c, 0), (-20 * c, 120 * c, 0)])


def test_time_does_not_depend_on_the_unit():
    """The same face in units 1000 times smaller. Auxiliary nodes with the size 1 made the cells of a search far too small where elements are larger than that: about ten times slower."""
    (a, n), (b, k) = (quickest(pentagon(sc.Model(), c), 10 * c) for c in (1., 1e-3))
    assert n == pytest.approx(k, rel=.05) and a < 4 * b


@pytest.mark.parametrize("face", ["polygon", "holes", "ring"])
def test_time_grows_with_the_number_of_elements(face):
    """16 times the elements: the time for one is not much larger."""
    m = sc.Model()
    s = {"polygon": lambda: pentagon(m, 1.), "ring": lambda: ring(m), "holes": lambda: pentagon(m, 1.) - m.disk(20, (50, 50, 0)) - m.disk(12, (120, 90, 0))}[face]()
    h = 12. if face == "ring" else 4.
    (a, n), (b, k) = quickest(s, h), quickest(s, h / 4)
    assert k > 10 * n and b / k < 4 * a / n


@pytest.mark.parametrize("c", [1e-3, 1., 1e3])
@pytest.mark.parametrize("h", [30., 12., 5.])
def test_ring_in_rows(c, h):
    """Every node of a ring lies on circles at equal distances, on common rays; right angles; the area is that of two regular polygons."""
    s = ring(sc.Model(), 1600 * c, 55 * c)
    M = s.mesh(h * c, element="quad")
    assert "tri3" not in M.cells and scaled(M).min() > .999
    r, rows = np.hypot(*M.nodes[:, :2].T) / c, int(np.ceil(55 / h - .15))
    k = np.rint((r - 1545) / (55 / rows))
    n = len(M.nodes) // (rows + 1)
    assert (np.bincount(k.astype(int)) == n).all() and np.allclose(r, 1545 + k * 55 / rows, atol=1e-6)
    a = np.exp(1j * np.arctan2(M.nodes[:, 1], M.nodes[:, 0]) * n)
    assert np.allclose(a, a[0], atol=1e-5)
    assert M.measure() == pytest.approx(n / 2 * np.sin(2 * np.pi / n) * (1600**2 - 1545**2) * c**2, rel=1e-9)
    assert len(M.cells["quad4"]) == n * rows


def test_frame_with_flanges():
    """A web between two flanges: common nodes, and rows in all three."""
    m = sc.Model(w=55.)
    s = (m.disk(1600.) - m.disk(1600. - m["w"])).fragment(m.circle(1600.).extrude((0, 0, 25.)), m.circle(1600. - m["w"]).extrude((0, 0, 25.)))
    M = s.mesh(15., element="quad")
    assert scaled(M).min() > .99 and "tri3" not in M.cells
    closed(M, 2 * np.pi * (1600 + 1545))
    e = 1e-3
    assert np.allclose((M.morph(w=55 + e) - M.morph(w=55 - e)) / 2 / e, M.sensitivity("w"), atol=1e-6)


@pytest.mark.parametrize("both", [False, True])
def test_strips_with_divided_edges(both):
    """Ribs divide one long side of a plate and of a ring, or both: still a grid, joined to the ribs."""
    m = sc.Model()
    x = [120., 310., 480., 700.]
    s = m.rect(800, 55).fragment(*ribs(m, [(a, 0) for a in x], [(0, -30)] * 4), *(ribs(m, [(a + 7, 55) for a in x[:2]], [(0, 30)] * 2) if both else []))
    t = 2 * np.pi * (np.arange(7) + np.array([0, .1, -.2, .15, 0, .2, .1])) / 7
    u = np.stack([np.cos(t), np.sin(t)], 1)
    r = ring(m).fragment(*ribs(m, 1600 * u, 30 * u), *(ribs(m, 1545 * u, -30 * u) if both else []))
    for q in (s, r):
        M = q.mesh(12., element="quad")
        assert "tri3" not in M.cells and scaled(M).min() > .9 and scaled(M).mean() > .99
        assert M.measure() == pytest.approx(q.area, rel=1e-4)
        c = Counter(tuple(sorted(e)) for k in M.cells["quad4"] for e in zip(k.tolist(), np.roll(k, -1).tolist()))
        assert max(c.values()) == 2
        base = np.abs(M.nodes[:, 2]) < 1e-9                                # no node hangs: sides with one element lie on the border
        one = np.array([e for e, n in c.items() if n == 1])
        one = M.nodes[one[base[one].all(1)]]
        z = np.hypot(*one.mean(1)[:, :2].T) - 1545 if q is r else one.mean(1)[:, 1]
        assert np.sum((z > .5) & (z < 54.5)) == (0 if q is r else 10)       # the two short sides of the plate


def test_where_no_rows_fit():
    """Lines that are not parallel, and a wide ring whose sides differ much in length, get a free mesh without triangles; one with a much finer border too."""
    m = sc.Model()
    for s, h in ((m.disk(2) - m.disk(.9, (.7, 0, 0)), .2), (m.disk(2) - m.disk(.9), .2), (m.rect(300, 40) - m.disk(8, (100, 20, 0)), 8.)):
        M = s.mesh(h, element="quad")
        assert "tri3" not in M.cells and scaled(M).min() > .4 and M.measure() == pytest.approx(s.area, rel=.02)


def clip(m, w):
    return m.polygon([(0, 0, 0), (w, 0, 0), (40, 25, 0), (25, 40, 0), (0, 40, 0)]) - m.disk(5., (15, 15, 0))


def test_copies():
    """Copies of a face, turned in space, have the same mesh: distances between the nodes and elements. Derivatives against differences, and the same result again."""
    m = sc.Model(w=40.)
    s = clip(m, m["w"]).rotate(.7, axis=(1, .3, .2)).repeat(6, (55., 8., 3.))
    M = s.mesh(3., element="quad")
    Q = M.cells["quad4"].reshape(6, -1, 4)
    side = np.linalg.norm(M.nodes[Q] - M.nodes[np.roll(Q, -1, 2)], axis=3)
    assert np.allclose(side, side[0], rtol=1e-9) and len(np.unique(Q)) == len(M.nodes)
    assert scaled(M).min() > .5 and M.measure() == pytest.approx(s.area, rel=.01)
    e = 1e-4
    assert np.allclose((M.morph(w=40 + e) - M.morph(w=40 - e)) / 2 / e, M.sensitivity("w"), atol=1e-6)
    N = s.mesh(3., element="quad")
    assert np.array_equal(M.nodes, N.nodes) and np.array_equal(M.cells["quad4"], N.cells["quad4"])


def test_a_copy_with_another_neighbour():
    """A rib on one of three copies divides an edge of it: that face gets a mesh of its own, joined to the rib. A mirrored face is no copy."""
    m = sc.Model()
    s = clip(m, 40.).repeat(3, (60., 0, 0))
    s = s.fragment(*ribs(m, [(77.3, 0)], [(0, -10)]))
    M = s.mesh(3., element="quad")
    X = M.nodes
    foot = X[(abs(X[:, 0] - 77.3) < 1e-9) & (abs(X[:, 1]) < 1e-9) & (abs(X[:, 2]) < 1e-9)]
    assert len(foot) == 1 and M.measure() == pytest.approx(s.area, rel=.01) and scaled(M).min() > .3
    both = sc.Model()
    p = [(0, 0, 0), (40, 0, 0), (40, 25, 0), (25, 40, 0), (0, 40, 0)]
    two = both.polygon(p).fragment(both.polygon([(-x - 5, y, z) for x, y, z in p]))
    N = two.mesh(3., element="quad")
    assert N.measure() == pytest.approx(two.area, rel=1e-9) and scaled(N).min() > .3
