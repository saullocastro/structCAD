"""Fillets and chamfers at corners where no single ball touches all faces."""
import math
import os
import sys

import pytest

import structcad as sc
from test_mesh import gradcheck

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "verification", "blends"))
import corners  # noqa: E402


def tip_edges(s, p=(0, 0, 0), tol=1e-9):
    return [e for e in s.edges if any(math.dist([float(c) for c in v.point], p) < tol for v in e.vertices)]


def pyramid(m, k=1.0, z=0.0):
    return m.polyhedron([(0, 0, z), (k, k * .8, -k), (-k, k, -k), (-.9 * k, -1.1 * k, -k), (1.2 * k, -k, -k)], [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 1), (4, 3, 2, 1)])


def difference(f, name, x, h=1e-5, **v):
    a, b = (f(sc.Model(**{**v, name: x + i * h})).volume for i in (1, -1))
    return (a - b) / (2 * h)


@pytest.mark.parametrize("seed", [1, 4, 10, 74, 77, 6, 9, 24, 57, 26, 124, 140, 145])      # the usual patch would fold in the last four
def test_part_and_complement(seed):
    """The same edges are convex in the part and concave in its complement in a box: the two blends are the same surface."""
    p = corners.part(seed)
    a, b = (corners.sc_volume(*p[k], p["op"], p["r"]) for k in ("low", "high"))
    assert a["v"] + b["v"] == pytest.approx(24, abs=1e-9)
    if p["op"] == "fillet" and p["n"] > 3:
        assert max(a["angle"], b["angle"], a["inner_angle"]) < 1e-6


@pytest.mark.parametrize("op", ["fillet", "chamfer"])
@pytest.mark.parametrize("k", [1.0, 1e-3, 1e3])
def test_irregular_tip(op, k):
    """Four edges without a common ball, at several scales; derivatives against differences."""
    f = lambda m: getattr(pyramid(m, k, k * m["z"]), op)(k * m["r"], lambda e: abs(e.midpoint[2]) < .9 * k)
    s = f(sc.Model(r=.1, z=0.))
    assert not s.check()
    assert s.volume / k**3 == pytest.approx({"fillet": 1.3259, "chamfer": 1.301162634}[op], abs=1e-4 if op == "fillet" else 1e-9)
    d = s.measure()["d_measure"]
    assert d[0] == pytest.approx(difference(f, "r", .1, z=0.), rel=1e-6)
    assert d[1] == pytest.approx(difference(f, "z", 0., r=.1), rel=1e-6)


def test_ball_and_patch_are_close():
    """One ball touches all four faces of a regular tip only for one angle of the first face: a patch, which has nearly the shape of the sphere."""
    from test_fillet import tip
    m = sc.Model(e=0.0)
    ball, patch, uneven = tip(m, 4).fillet(.1), tip(m, 4, m["e"]).fillet(.1), tip(m, 4, .05).fillet(.1)
    assert not ball.info and patch.info["angle"] < 1e-7 and uneven.info["angle"] < 1e-7
    assert patch.volume == pytest.approx(ball.volume, abs=1e-3)                                      # less than r^3


def test_varying_radius():
    f = lambda m: pyramid(m).fillet((m["r"], m["q"]), lambda e: e.midpoint[2] > -.9, between=((0, 0, 0), (0, 0, -1)))
    s = f(sc.Model(r=.1, q=.15))
    assert not s.check() and s.info["angle"] < 1e-7
    assert s.measure()["d_measure"] == pytest.approx([difference(f, "r", .1, q=.15), difference(f, "q", .15, r=.1)], rel=1e-6)


@pytest.mark.parametrize("tool", ["cylinder", "hollow", "sphere"])
def test_curved_faces(tool):
    """Two of the edges lie on a cylinder or a sphere through the tip."""
    def f(m):
        R, s = m["R"], pyramid(m)
        c = m.sphere(R, (-R, 0, 0)) if tool == "sphere" else m.cylinder(R, 4, origin=(0, 0, -2)).rotate(1.).translate(-R if tool == "cylinder" else R, 0, 0)
        s = s.cut(c) if tool == "hollow" else s.common(c)
        return s.fillet(m["r"], tip_edges(s, tol=1e-7))
    s = f(sc.Model(r=.05, R=2.))
    assert not s.check() and s.info["angle"] < 1e-6
    assert s.measure()["d_measure"] == pytest.approx([difference(f, "r", .05, R=2.), difference(f, "R", 2., r=.05)], rel=1e-5)


def test_antisymmetric_saddle():
    """Two convex and two concave edges; half a turn about an axis in the top maps the part to its complement."""
    m, h = sc.Model(r=.1), .4
    P = [(0, 0, 0), (1, 0, h), (1, 1, 0), (0, 1, -h), (-1, 1, 0), (-1, 0, h), (-1, -1, 0), (0, -1, -h), (1, -1, 0), (1, 1, -1), (-1, 1, -1), (-1, -1, -1), (1, -1, -1)]
    s = m.polyhedron(P, [(0, 1, 2, 3), (0, 3, 4, 5), (0, 5, 6, 7), (0, 7, 8, 1), (1, 8, 12, 9, 2), (3, 2, 9, 10, 4), (5, 4, 10, 11, 6), (7, 6, 11, 12, 8), (9, 10, 11, 12)])
    for t in (s.fillet(m["r"], tip_edges(s)), s.chamfer(m["r"], tip_edges(s))):
        assert t.volume == pytest.approx(4, abs=1e-12) and t.measure()["d_measure"][0] == pytest.approx(0, abs=1e-10)


def test_convex_goes_on_as_concave():
    """Six edges, of which each goes on as an edge of the other kind."""
    m = sc.Model(r=.1)
    s = sum((m.box(1, 1, 1, origin=o) for o in ((0, -1, -1), (-1, 0, -1), (-1, -1, 0))), m.box(1, 1, 1, origin=(-1, -1, -1))).unify()
    for t in (s.fillet(m["r"], tip_edges(s)), s.chamfer(m["r"], tip_edges(s))):
        assert not t.check() and t.volume == pytest.approx(4, abs=1e-12)


def test_mixed_chamfer_of_three_edges():
    """A step: two convex edges and a concave one. The corner is the plane through the crossings of the chamfer lines, (-d, -d, 0), (d, 0, -d), (0, d, -d)."""
    m = sc.Model(d=.1)
    s = sum((m.box(1, 1, 1, origin=o) for o in ((0, -1, -1), (-1, 0, -1))), m.box(1, 1, 1, origin=(-1, -1, -1))).unify()
    t = s.chamfer(m["d"], tip_edges(s))
    assert t.volume == pytest.approx(3 - .01 / 2 - 2 / 3 * .001, abs=1e-14)
    assert t.measure()["d_measure"][0] == pytest.approx(-.1 - 2 * .01, abs=1e-12)


def test_mesh_of_a_corner():
    """Quadratic mesh of the patch: volume, elements, and the derivatives of the nodes."""
    s = pyramid(m := sc.Model(r=.1)).fillet(m["r"], lambda e: e.midpoint[2] > -.9)
    g = s.mesh(.2, order=2)
    assert g.n_inverted() == 0 and g.measure() == pytest.approx(s.volume, rel=1e-6)
    gradcheck(g, tol=1e-5)


def test_refused():
    m = sc.Model()
    with pytest.raises(ValueError, match="radius is too large"):
        pyramid(m).fillet(.8, lambda e: e.midpoint[2] > -.9)


@pytest.mark.parametrize("seed", [11, 20])
def test_patch_that_folds_or_has_a_crease_is_refused(seed):
    """Shorter derivatives turn the fold of 11 into a crease, a thousandth of the blend wide; 20 folds with all of them."""
    p = corners.part(seed)
    with pytest.raises(ValueError, match=r"no smooth patch at the corner \(0, 0, 0\).*fold near"):
        corners.sc_volume(*p["low"], p["op"], p["r"])
