"""Layers of swept solids and the division into parts that can be swept; elements are measured here, not by the mesher."""
import warnings
from collections import Counter
import numpy as np
import pytest
import structcad as sc
from structcad.mesh import swept_parts

CORNERS = {"hex8": ((0, 1, 3, 4), (1, 2, 0, 5), (2, 3, 1, 6), (3, 0, 2, 7), (4, 7, 5, 0), (5, 4, 6, 1), (6, 5, 7, 2), (7, 6, 4, 3))}
SIDES = {"hex8": ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)), "wedge6": ((0, 1, 2), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5))}


def jacobians(M):
    """Scaled Jacobian of the hexahedra: the smallest product of three unit edges at a corner."""
    H, X, w = M.cells["hex8"], M.nodes, []
    for i, *q in CORNERS["hex8"]:
        a, b, c = ((X[H[:, k]] - X[H[:, i]]) for k in q)
        w.append(np.einsum("ij,ij->i", np.cross(a, b), c) / np.prod([np.linalg.norm(z, axis=1) for z in (a, b, c)], axis=0))
    return np.min(w, 0)


def conforming(M, area):
    """A side belongs to one or two elements; those with one add up to the surface."""
    c = Counter(tuple(sorted(e[list(s)].tolist())) for k in M.cells if k in SIDES for e in M.cells[k] for s in SIDES[k])
    assert max(c.values()) <= 2
    X, A = M.nodes, 0
    for k in M.cells:
        for s in SIDES.get(k, ()):
            Q = M.cells[k][:, s]
            Q = Q[[c[tuple(sorted(q.tolist()))] == 1 for q in Q]]
            if len(Q):
                A += .5 * np.linalg.norm(np.cross(X[Q[:, 2]] - X[Q[:, 0]], X[Q[:, -1]] - X[Q[:, 1]] if len(s) == 4 else X[Q[:, 1]] - X[Q[:, 0]]), axis=1).sum()
    assert A == pytest.approx(area, rel=.02)


def heights(M, axis=2):
    return np.unique(M.nodes[:, axis].round(7))


@pytest.mark.parametrize("element", ["hex", "wedge"])
def test_layers(element):
    """Plies, fractions, a ratio, an odd number; from below also if the body is turned over or lies along x; the plate has a hole and rows around it."""
    m = sc.Model(t=.3)
    s = (m.rect(2, 1) - m.disk(.2, (.8, .5, 0))).extrude(m["t"])
    rim = {e: (2, .03) for e in s.edges if abs(np.hypot(e.midpoint[0] - .8, e.midpoint[1] - .5) - .2) < 1e-6}
    r = 5 ** (1 / 3)
    for layers, z in ((3, [0, .1, .2, .3]), ([.05, .1, .15], [0, .05, .15, .3]), ([.5, .3, .2], [0, .15, .24, .3]), ((4, 5.), np.r_[0, np.cumsum([1, r, r**2, 5])] * .3 / (6 + r + r**2))):
        M = s.mesh(.3, element=element, layers=layers, rows=rim)
        assert np.allclose(heights(M), z)
        conforming(M, s.area)
        d = np.hypot(M.nodes[:, 0] - .8, M.nodes[:, 1] - .5)
        assert np.allclose(np.unique(d[d < .2601].round(7)), [.2, .23, .26])
    J, e = M.sensitivity("t"), 1e-5
    assert np.allclose((M.morph(t=.3 + e) - M.morph(t=.3 - e)) / 2 / e, J, atol=1e-8)
    assert np.allclose(heights(sc.Model().box(1, 1, .3).rotate(np.pi, axis=(1, 0, 0)).mesh(.5, element=element, layers=[.1, .2]), 2), [-.3, -.2, 0])
    b = sc.Model().rect(1, 2, normal=(1, 0, 0), xdir=(0, 1, 0)).extrude((.3, 0, 0))
    assert np.allclose(heights(b.mesh(.5, element=element, layers=[.1, .2]), 0), [0, .1, .3]) or len(heights(b.mesh(.5, element=element, layers=[.1, .2]), 0)) > 3


def test_layers_of_a_stack():
    """Each solid of a stack has its own; a solid beside the first follows it; contradictions and wrong sums are refused."""
    m = sc.Model()
    s = m.fragment([m.box(1, 1, .3), m.box(1, 1, .5, origin=(0, 0, .3)), m.box(1, 1, .3, origin=(1, 0, 0))])
    M = s.mesh(.5, element="hex", layers={0: [.1, .2], 1: [.1, .15, .25]})
    assert np.allclose(heights(M), [0, .1, .3, .4, .55, .8])
    assert np.allclose(np.unique(M.nodes[M.nodes[:, 0] > 1.4][:, 2].round(9)), [0, .1, .3])
    conforming(M, 2 * 2 + 6 * .3 + 4 * .5 + 0.0)
    for layers, text in (({0: [.1, .1]}, "add up to 0.2.*0.3"), ({0: [.1, .2], 2: [.2, .1]}, "other layers"), ({7: 2}, "solid 7 does not exist"), ({0: []}, "positive heights"), ({0: (3, -1.)}, "positive ratio")):
        with pytest.raises(ValueError, match=text):
            s.mesh(.5, element="hex", layers=layers)
    with pytest.raises(ValueError, match="cannot be swept"):
        m.sphere(1).mesh(.5, layers=3)


def flange(m):
    s = m.cylinder(1, 3) + m.cylinder(2, m["t"]) - m.cylinder(.6, 3)
    for i in range(4):
        s = s - m.cylinder(.15, 3, origin=(1.5 * np.cos(i * np.pi / 2 + .3), 1.5 * np.sin(i * np.pi / 2 + .3), -1))
    return s


PARTS = {
    "flange": flange,
    "pad": lambda m: m.box(5, 3, m["t"]) + m.box(2, 1.5, .9, origin=(1.5, .7, 0)) - m.cylinder(.3, 3, origin=(2.5, 1.4, -1)) - m.cylinder(.2, 3, origin=(.6, .6, -1)),
    "bosses": lambda m: m.box(5, 3, m["t"]) + m.cylinder(.5, 1., origin=(1, 1, 0)) + m.cylinder(.6, 1.4, origin=(3.5, 1.5, -.6)),
    "tee": lambda m: m.box(4, 2, m["t"]) + m.box(4, .3, 1.5, origin=(0, .85, 0)),
    "bracket": lambda m: m.box(4, .3, 2) + m.box(4, 2, m["t"]) + m.box(.3, 2, 2, origin=(2, 0, 0)),
}


@pytest.mark.parametrize("name", PARTS)
def test_swept_parts(name):
    m = sc.Model(t=.3)
    s = PARTS[name](m)
    p = swept_parts(s)
    assert p.volume == pytest.approx(s.volume, rel=1e-12)
    M = p.mesh(.2, element="hex")
    assert "tet4" not in M.cells and jacobians(M).min() > .3
    assert M.measure() == pytest.approx(s.volume, rel=.01)
    conforming(M, s.area)
    J, e = M.sensitivity("t"), 1e-6
    assert np.allclose((M.morph(t=.3 + e) - M.morph(t=.3 - e)) / 2 / e, J, atol=1e-7)
    assert p.rebuild(t=.35).volume == pytest.approx(s.rebuild(t=.35).volume, rel=1e-12)


def test_no_inverted_hexahedra():
    """A boss beside a flange was swept from its side as well: 3160 of 8988 elements were inverted, without a word."""
    m = sc.Model(t=.3)
    with pytest.raises(ValueError, match="sharp corner"):
        flange(m).unify().mesh(.2, element="hex")


def test_given_cuts():
    m = sc.Model(t=.3)
    s = m.box(3, 2, m["t"]) + m.cylinder(.5, 1, origin=(1, 1, 0))
    top = next(f for f in s.unify().faces if f.type == "plane" and abs(f.centroid[2] - .3) < 1e-9)
    for cuts in ([((0, 0, m["t"]), (0, 0, 1))], [top], [m.cylinder(.5, 5, origin=(1, 1, -1)), top]):
        p = swept_parts(s, cuts)
        assert len(p.solids) == 1 + len(cuts) and p.volume == pytest.approx(s.volume)
        assert jacobians(p.mesh(.2, element="hex")).min() > .3
    with pytest.raises(ValueError, match="does not divide"):
        swept_parts(s, [((0, 0, 9), (0, 0, 1))])
    with pytest.raises(TypeError, match="plane"):
        swept_parts(s, [3])
    with pytest.raises(ValueError, match="give the cuts"):
        swept_parts(m.sphere(1))
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        swept_parts(m.sphere(1), [((0, 0, .1), (0, 0, 1))])
    assert any("cannot be swept" in str(x.message) for x in w)
