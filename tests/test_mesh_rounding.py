"""mesh(rounding="nearest"): the number of elements on an edge is the nearest to length / size; curvature, neighbours and fields as with "up"."""
from collections import Counter
import numpy as np
import pytest
import structcad as sc
from test_mesh_quads_flat_elements import ribbed

SOLID = ("tet4", "hex8", "wedge6", "pyramid5")


@pytest.mark.parametrize("c", [1e-3, 1., 1e3])
@pytest.mark.parametrize("length, up, nearest", [(20, 2, 1), (22, 2, 1), (22.5, 2, 2), (23, 2, 2), (37, 3, 2), (38, 3, 3), (15, 1, 1), (17, 1, 1), (4, 1, 1), (100, 7, 7), (97, 7, 6)])
def test_numbers_on_a_straight_edge(length, up, nearest, c):
    """Strip of one edge length against size 15: 15 % over a whole number stay as they are with "up"."""
    s = sc.Model().rect(length * c, 30 * c)
    for how, n in (("up", up), ("nearest", nearest)):
        M = s.mesh(15 * c, element="quad", rounding=how)
        x, y = M.nodes[:, 0] / c, M.nodes[:, 1] / c
        assert np.sum(np.abs(y) < 1e-6) == n + 1 == len(np.unique(x.round(6)))


def test_default_is_up():
    m = sc.Model()
    s = ribbed(m, [37.9, 86.3], [(86.2, 96.1)], 12.)
    for k in ("tri", "quad"):
        a, b = s.mesh(9.3, element=k), s.mesh(9.3, element=k, rounding="up")
        assert np.array_equal(a.nodes, b.nodes) and all(np.array_equal(a.cells[q], b.cells[q]) for q in a.cells)
    with pytest.raises(ValueError, match="rounding"):
        s.mesh(9.3, rounding="down")


@pytest.mark.parametrize("element", ["tri", "quad"])
def test_sheets_with_ribs(element):
    """Joined sheets: no node hangs, the area is right, and over many models the number of elements comes nearer to area / size^2."""
    n = {"up": 0., "nearest": 0.}
    ideal = 0.
    for i in range(40):
        g = np.random.default_rng(i)
        s = ribbed(sc.Model(), sorted(float(v) for v in g.uniform(15, 105, 2)), [(float(a), float(b)) for a, b in zip(g.uniform(20, 280, 3), g.uniform(20, 100, 3))], float(g.uniform(15, 40)))
        ideal += s.area / 15**2 * (1 if element == "quad" else 4 / 3**.5)
        for how in n:
            M = s.mesh(15., element=element, rounding=how)
            c = [q for k in ("tri3", "quad4") if k in M.cells for q in M.cells[k]]
            n[how] += len(c)
            assert M.n_inverted == 0 and M.measure() == pytest.approx(s.area, rel=1e-9)
            sides = Counter(tuple(sorted(e)) for q in c for e in zip(q.tolist(), np.roll(q, -1).tolist()))
            free = sum(np.linalg.norm(M.nodes[a] - M.nodes[b]) for (a, b), k in sides.items() if k == 1)
            assert free == pytest.approx(sum(e.length for e in s.edges if len(e.faces) == 1), rel=1e-9)
    assert abs(n["nearest"] - ideal) < abs(n["up"] - ideal) and (element == "tri" or n["nearest"] < .97 * n["up"])


@pytest.mark.parametrize("element", ["tet", "hex", "wedge"])
def test_solids(element):
    """Two boxes with a common face and a cylinder: volume, common nodes, edges of 20, 35 and 37 at size 15 with 1, 2 and 2 elements. The number of tetrahedra follows the size inside, not the edges."""
    m = sc.Model()
    s = m.box(50, 35, 20).fragment(m.box(37, 35, 20, origin=(50, 0, 0)))
    n = {}
    for how in ("up", "nearest"):
        M = s.mesh(15., element=element, rounding=how)
        assert M.n_inverted == 0 and M.measure() == pytest.approx(s.volume, rel=1e-9)
        n[how] = sum(len(M.cells[k]) for k in M.cells if k in SOLID)
        X = M.nodes[np.abs(M.nodes[:, 0] - 50) < 1e-9]
        assert len(np.unique(X.round(9), axis=0)) == len(X)
        assert [len({*M.nodes[np.abs(np.delete(M.nodes, k, 1)).max(1) < 1e-9][:, k].round(9)}) - 1 for k in (1, 2)] == ([3, 2] if how == "up" else [2, 1])
    assert element == "tet" or n["nearest"] < n["up"]
    c = m.cylinder(20, 63)
    M = c.mesh(15., element=element, rounding="nearest")
    assert M.n_inverted == 0 and M.measure() == pytest.approx(c.volume, rel=.04)


@pytest.mark.parametrize("r", [3., 8., 20., 41.])
@pytest.mark.parametrize("element", ["tri", "quad"])
def test_curvature_is_kept(r, element):
    """Around a hole no element turns further than with "up" and the default limit, 0.35 with the 15 % that both leave."""
    m = sc.Model()
    s = m.rect(200, 200) - m.disk(r, (100, 100, 0))
    turn = {}
    for how in ("up", "nearest"):
        X = s.mesh(14., element=element, rounding=how).nodes[:, :2] - 100
        t = np.sort(np.arctan2(*X[np.abs(np.hypot(*X.T) - r) < 1e-6 * r].T))
        turn[how] = np.diff(np.append(t, t[0] + 2 * np.pi)).max()
    assert turn["nearest"] < 1.5 * min(14 / r, .35) and turn["nearest"] * r < 1.5 * 14
    if 14 / r > .4:
        assert turn["nearest"] == pytest.approx(turn["up"], rel=1e-9)


@pytest.mark.parametrize("element", ["tri", "quad"])
def test_size_field(element):
    """The sum of 1 / size along an edge decides; sizes that change along it keep their ratio."""
    s = sc.Model().rect(200, 100)
    f = lambda x: 5 + np.asarray(x)[..., 0] * .06
    n = {}
    for how in ("up", "nearest"):
        M = s.mesh(20., element=element, field=f, rounding=how)
        x = np.sort(M.nodes[np.abs(M.nodes[:, 1]) < 1e-9, 0])
        n[how] = len(x) - 1
        assert M.n_inverted == 0 and M.measure() == pytest.approx(s.area, rel=1e-9) and np.diff(x)[-1] > 2 * np.diff(x)[0]
    exact = np.log(17 / 5) / .06
    assert abs(n["nearest"] - exact) <= 1.6 and n["nearest"] <= n["up"]


def test_derivatives():
    m = sc.Model(w=50.)
    s = m.rect(m["w"], 35.) - m.disk(8., (20., 17., 0))
    M = s.mesh(15., element="quad", rounding="nearest")
    e = 1e-4
    assert np.allclose((M.morph(w=50 + e) - M.morph(w=50 - e)) / 2 / e, M.sensitivity("w"), atol=1e-6)
