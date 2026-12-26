"""Quadrilateral meshes and rows of elements, checked with formulas and with measures written here."""
from collections import Counter
import warnings
import numpy as np
import pytest
import structcad as sc


def corners(X, Q):
    """Sines at the corners of quadrilaterals or triangles, signed with the normal of the element: (element, corner)."""
    P, k = X[Q], Q.shape[1]
    n = np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 1]) if k == 4 else np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
    n /= np.linalg.norm(n, axis=1)[:, None]
    out = []
    for i in range(k):
        a, b = P[:, (i + 1) % k] - P[:, i], P[:, i - 1] - P[:, i]
        out.append(np.einsum("ij,ij->i", np.cross(a, b), n) / np.linalg.norm(a, axis=1) / np.linalg.norm(b, axis=1))
    return np.array(out).T


def scaled(M):
    return corners(M.nodes, M.cells["quad4"]).min(1)


def closed(M, free_length):
    """Every side has one element or more; those with one add up to the length of the free edges."""
    c = Counter(tuple(sorted(e)) for k in ("quad4", "tri3") if k in M.cells for t in M.cells[k] for e in zip(t.tolist(), np.roll(t, -1).tolist()))
    s = np.array([e for e, n in c.items() if n == 1])
    assert np.linalg.norm(M.nodes[s[:, 0]] - M.nodes[s[:, 1]], axis=1).sum() == pytest.approx(free_length, rel=.01)


def on(edge, x, y, r):
    return abs(np.hypot(edge.midpoint[0] - x, edge.midpoint[1] - y) - r) < 1e-6


def plate(m, r=.5):
    return m.rect(4, 3) - m.disk(r, (1.5, 1.5, 0))


FACES = {
    "rectangle": (lambda m: m.rect(4, 2.3), .2, .999, .999, 12.6),
    "hole": (lambda m: plate(m), .2, .6, .94, 14 + np.pi),
    "L": (lambda m: m.polygon([(0, 0, 0), (3, 0, 0), (3, 1, 0), (1, 1, 0), (1, 3, 0), (0, 3, 0)]), .2, .8, .97, 12),
    "triangle": (lambda m: m.polygon([(0, 0, 0), (3, 0, 0), (1, 2.5, 0)]), .2, .45, .88, 3 + np.hypot(1, 2.5) + np.hypot(2, 2.5)),
    "disk": (lambda m: m.disk(1.5), .2, .55, .92, 3 * np.pi),
    "tube": (lambda m: m.cylinder(1, 4).sheet("side") - m.cylinder(.5, 1.5, origin=(0, 0, 2), axis=(1, 0, 0)), .25, .55, .94, None),
}


@pytest.mark.parametrize("name", FACES)
def test_quality(name):
    """No triangle, closed, the area of the shape, and the scaled Jacobians of 1 + 8 sizes that differ in the last digits and by a percent."""
    make, h, worst, mean, free = FACES[name]
    s = make(sc.Model())
    J = []
    for k in range(9):
        M = s.mesh(h * (1 + 1e-13 * k if k < 5 else 1 + .01 * k), element="quad")
        assert list(k for k in M.cells if not k.startswith("line")) == ["quad4"]
        assert M.measure() == pytest.approx(s.area, rel=.01)
        J.append(scaled(M))
        if free:
            closed(M, free)
    assert min(j.min() for j in J) > worst and min(j.mean() for j in J) > mean


@pytest.mark.parametrize("order", [1, 2])
def test_rows_around_a_hole(order):
    """The nodes of the rows lie on circles with the radii given, one above the other, also after a change of the parameter; derivatives against differences."""
    m = sc.Model(r=.5)
    s = plate(m, m["r"])
    rim = {e: (3, .05, 1.5) for e in s.edges if on(e, 1.5, 1.5, .5)}
    M = s.mesh(.3, element="quad", order=order, rows=rim)
    n = len(np.unique(np.concatenate([M.cells_of(e)["line%d" % (order + 1)][:, :2].ravel() for e in rim])))
    X = M.nodes[np.unique(np.concatenate([v[:, :4].ravel() for k, v in M.cells.items() if k.startswith("quad")]))] - (1.5, 1.5, 0)
    d = np.hypot(X[:, 0], X[:, 1])
    for r in np.cumsum([.5, .05, .075, .1125]):
        a = np.sort(np.arctan2(*X[abs(d - r) < 1e-9, :2].T))
        assert len(a) == n
        assert np.allclose(np.diff(a), 2 * np.pi / n, rtol=.01)
        first = a if r == .5 else first
        assert np.allclose(np.exp(1j * a), np.exp(1j * first), atol=1e-6)      # one above the other
    J, e = M.sensitivity("r"), 1e-5
    assert np.allclose((M.morph(r=.5 + e) - M.morph(r=.5 - e)) / 2 / e, J, atol=1e-8)
    rim = M.nodes_of(next(iter(rim)))
    Y = M.morph(r=.6)[rim]
    assert np.allclose(np.hypot(Y[:, 0] - 1.5, Y[:, 1] - 1.5), .6)


@pytest.mark.parametrize("element", ["quad", "tri"])
def test_rows_at_corners(element):
    """All corners of an L and of a plate: right angles, the re-entrant corner, ends at an edge without rows; every combination of the edges."""
    m = sc.Model()
    L = m.polygon([(0, 0, 0), (3, 0, 0), (3, 1.2, 0), (1.2, 1.2, 0), (1.2, 3, 0), (0, 3, 0)])
    for k in range(1, 64):
        E = [e for i, e in enumerate(L.edges) if k >> i & 1]
        M = L.mesh(.3, element=element, rows={e: (2, .1) for e in E})
        assert M.measure() == pytest.approx(L.area, rel=1e-12)
        closed(M, 12)
        if element == "quad":
            assert "tri3" not in M.cells and scaled(M).min() > .4
        for e in E:                                                       # nodes of the first row opposite to those of the edge
            a, b = M.nodes[M.cells_of(e)["line2"][0, 0]], M.nodes[M.cells_of(e)["line2"][-1, -1]]
            t = (b - a) / np.linalg.norm(b - a)
            x = M.nodes - a
            along, off = x @ t, np.linalg.norm(x - np.outer(x @ t, t), axis=1)
            base = np.sort(along[off < 1e-9])
            base = base[(base > -1e-9) & (base < np.linalg.norm(b - a) + 1e-9)]
            row = along[abs(off - .1) < 1e-9]
            assert all(abs(row - z).min() < 1e-6 for z in base[1:-1])


def test_rows_refused():
    m = sc.Model()
    s = plate(m)
    rim = [e for e in s.edges if on(e, 1.5, 1.5, .5)]
    for rows, err, text in (({e: (3, .6) for e in rim}, ValueError, "rows.*fewer or lower"), ({rim[0]: 0}, ValueError, "at least one row"), ({rim[0]: (2, -1.)}, ValueError, "positive first"),
                            ({rim[0]: (2, .1, 0.)}, ValueError, "positive ratio"), ({3: 2}, TypeError, "Edge, a Face or a tag"), ({"nothing": 2}, KeyError, "nothing")):
        with pytest.raises(err, match=text):
            s.mesh(.3, element="quad", rows=rows)
    side = next(e for e in s.edges if abs(e.midpoint[0]) < 1e-9)
    bottom = next(e for e in s.edges if abs(e.midpoint[1]) < 1e-9)
    with pytest.raises(ValueError, match="has no room"):
        s.mesh(.3, element="quad", rows={side: (2, 2.)})
    with pytest.raises(ValueError, match="more than the 2 elements given"):
        s.mesh(.3, element="quad", rows={side: (2, .1)}, counts={bottom: 2})


def test_numbers_on_edges():
    """Odd numbers are kept; the others make the sum around the face even. Where all are given and the sum is odd, one triangle and a warning."""
    m = sc.Model()
    s = m.rect(4, 3) - m.disk(.6, (2, 1.5, 0))
    E = [e for e in s.edges if not on(e, 2, 1.5, .6)]
    M = s.mesh(.4, element="quad", counts={E[0]: 5, E[1]: 7, E[2]: 9})
    assert [len(M.cells_of(e)["line2"]) for e in E[:3]] == [5, 7, 9] and "tri3" not in M.cells
    with pytest.warns(UserWarning, match="odd sum"):
        M = s.mesh(.4, element="quad", counts={e: 5 if e.index == E[0].index else 6 for e in s.edges})
    assert len(M.cells["tri3"]) == 1 and scaled(M).min() > .3


def test_joints_and_fields():
    """A stiffened panel with holes: common nodes at the joints, no triangle, sizes of a field and of an edge."""
    m = sc.Model()
    skin = m.rect(5, 3) - m.disk(.25, (1.2, .5, 0)) - m.disk(.25, (3.4, 2.5, 0))
    s = skin.fragment(*(m.line((0, y, 0), (5, y, 0)).extrude((0, 0, .8)) for y in (1, 2)))
    M = s.mesh(.25, element="quad")
    c = Counter(tuple(sorted(e)) for t in M.cells["quad4"] for e in zip(t.tolist(), np.roll(t, -1).tolist()))
    j = np.array([e for e, n in c.items() if n == 3])
    assert np.linalg.norm(M.nodes[j[:, 0]] - M.nodes[j[:, 1]], axis=1).sum() == pytest.approx(10)
    assert "tri3" not in M.cells and np.quantile(scaled(M), .05) > .75
    p = m.rect(4, 4)
    M = p.mesh(1., element="quad", field=lambda x: .1 + .1 * x[:, 0])
    P = M.nodes[M.cells["quad4"]]
    side = np.sqrt(.5 * np.linalg.norm(np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 1]), axis=1))
    r = side / (.1 + .1 * P[:, :, 0].mean(1))
    assert .6 < np.quantile(r, .02) and np.quantile(r, .98) < 1.35 and .8 < np.median(r) < 1.15


def test_where_no_quadrilateral_fits():
    """Two arcs that end in a cusp: a quadrilateral there would be concave or flat, so triangles take its place."""
    m = sc.Model()
    s = m.disk(1) - m.disk(.6, (.4, 0, 0))
    M = s.mesh(.2, element="quad")
    assert scaled(M).min() > 0 and M.measure() == pytest.approx(s.area, rel=.02)
    assert corners(M.nodes, M.cells["tri3"]).min() > 0 and len(M.cells["tri3"]) <= 4


def test_no_flat_elements_at_a_divided_side():
    """A straight side with a short piece in it: four nodes on the side were closed to an element without area, in 52 of 100 of these faces. Found as a singular matrix of the wing box."""
    for i in range(60):
        g = np.random.default_rng(i)
        m, h = sc.Model(), g.uniform(.06, .14)
        a = g.uniform(.1, .85)
        P = [(0, 0, 0), (1.2, 0, 0), (1.2, h * a, 0), (1.2, h * (a + g.choice([.003, .01, .05])), 0), (1.2, h, 0), (0, h * g.uniform(1, 2), 0)]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            M = m.polygon(P).mesh(g.uniform(.13, .5), element="quad", angle=.55, min_size=.02)
        p = np.array(M.nodes)[M.cells.get("tri3", np.zeros((0, 3), int))]
        area = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])[:, 2]
        long = np.linalg.norm(p - np.roll(p, 1, 1), axis=2).max(1)
        assert M.n_inverted == 0 and (area > 1e-4 * long**2).all() and M.measure() == pytest.approx(m.polygon(P).area, rel=1e-9), i
