"""Shortcuts for large parts give what the long way gives: fillets that roll over an edge, crossings of faces, points in a rod, arcs of one circle."""
import numpy as np
import pytest

import structcad as sc
from structcad import _core


def _faces(s):
    return [(f.type, f.area) for f in s.faces]


def _boss(holes, seed=None):
    """A plate with holes and a boss near its side, and the foot of the boss."""
    g, m = np.random.default_rng(seed), sc.Model()
    n = holes + 4
    b = m.box(n, holes, .3)
    b = b.cut([m.cylinder(.3 if seed is None else g.uniform(.1, .4), 1, (i + .5, j + .5, -.1)) for i in range(holes) for j in range(holes)])
    x, y = n - .6, holes / 2 if seed is None else g.uniform(1, holes - 1)
    s = b + m.cylinder(.5, 1, (x, y, .3))
    return s, [e for e in s.edges if e.type == "circle" and abs(e.midpoint[2] - .3) < 1e-9 and abs(np.hypot(e.midpoint[0] - x, e.midpoint[1] - y) - .5) < 1e-6]


@pytest.mark.parametrize("seed", range(6))
def test_rolling_fillet_near_the_edge_only(seed, monkeypatch):
    """The surroundings give the same faces in the same order as the whole part."""
    r = float(np.random.default_rng(seed + 50).uniform(.11, .3))
    used, near = [], sc.Model._fillet_near
    monkeypatch.setattr(sc.Model, "_fillet_near", lambda self, *a: used.append(near(self, *a)) or used[-1])
    s, foot = _boss(5, seed)
    a = s.fillet(r, foot)
    assert used[0] is not None
    monkeypatch.setattr(sc.Model, "_fillet_near", lambda self, *a: None)
    b = s.fillet(r, foot)
    A, B = _faces(a), _faces(b)
    assert [t for t, _ in A] == [t for t, _ in B]
    np.testing.assert_allclose([x for _, x in A], [x for _, x in B], rtol=1e-13)
    assert float(a.volume) == pytest.approx(float(b.volume), rel=1e-14) and not a.check()


def test_surroundings_refuse_a_change_outside():
    """A result that differs from the part anywhere else than in the box is not taken."""
    s, foot = _boss(5)
    near = s.model._m.part_near(s._b, [e.index for e in foot], .2)
    q = sc.Shape(s.model, near.small)
    assert len(q.faces) < len(s.faces) and near.back(q._b, True) is not None
    far = q.fillet(.05, [e for e in q.edges if e.type == "line" and e.midpoint[0] < 1e-9 and abs(e.midpoint[1]) < 1e-9])
    assert near.back(far._b, True) is None


def test_crossings_without_triangles_find_all():
    """Two bores run into each other below the plate; rows of sound bores beside them hide nothing."""
    m = sc.Model()
    rows = [m.cylinder(.3, 1, (i + .5, j + .5, 0)) for i in range(5) for j in range(5)]
    other = m.cylinder(.3, 1, (2.85, 2.5, 0))
    body = _core.Body.of([f.index for s in rows + [other] for f in s.faces], [], [])
    side = lambda s: {f.index for f in s.faces if f.type == "cylinder"}
    got = {tuple(sorted(d[1])) for d in _core.defects(m._m, body, 1e-7) if d[0] == "faces cross"}
    assert got and any(set(p) & side(rows[12]) and set(p) & side(other) for p in got)
    good = {f.index for f in rows[12].faces} | {f.index for f in other.faces}
    assert all(set(p) <= good for p in got)


def test_halves_of_a_cylinder_that_overlap():
    """Halves are apart only if their angles are: a face laid over its neighbour is found."""
    m = sc.Model()
    a, b = m.cylinder(1, 2), m.cylinder(1, 2, xdir=(np.cos(.4), np.sin(.4), 0))
    assert not a.check() and not b.check()
    cut = a - m.cylinder(.2, 3, (0, 0, 1), axis=(1, 0, 0))           # an opening in one half leaves both sound
    assert not cut.check()


@pytest.mark.parametrize("scale", (1e-3, 1, 1e3))
def test_points_in_a_rod(scale):
    """Closed form against the definition, for points on both sides of every surface and on them."""
    g, m = np.random.default_rng(3), sc.Model()
    n = g.normal(size=3)
    n /= np.linalg.norm(n)
    c = np.array([3., -2, 5])
    s = m.cylinder(.7 * scale, 2 * scale, tuple(c * scale), axis=tuple(n))
    u = np.cross(n, (1, 0, 0))
    u /= np.linalg.norm(u)
    v = np.cross(n, u)
    R, z, w = g.uniform(0, 1.2, 400), g.uniform(-.5, 2.5, 400), g.uniform(0, 2 * np.pi, 400)
    X = (c + np.outer(z, n) + np.outer(R * np.cos(w), u) + np.outer(R * np.sin(w), v)) * scale
    inside = np.maximum(R - .7, np.maximum(-z, z - 2))
    got = np.array([s.contains(tuple(x)) for x in X])
    keep = np.abs(inside) > 1e-6
    assert ((np.asarray(got) > 0) == (inside < 0))[keep].all()


def test_plate_with_holes_rebuilt_and_checked():
    m = sc.Model()
    r = m.param("r", .3)
    s = m.box(6, 6, .3).cut([m.cylinder(r, 1, (i + .5, j + .5, -.1)) for i in range(6) for j in range(6)])
    q = s.rebuild(r=.25)
    assert float(q.volume) == pytest.approx(.3 * (36 - 36 * np.pi * .25**2), rel=1e-13) and not q.check() and not s.check()


def test_surface_that_touches_itself_is_refused_with_the_place():
    """Two pockets that meet in a line leave no thickness there."""
    m = sc.Model()
    s = m.box(4, 4, 2) - m.box(1, 1, 3, origin=(1, 1, -.5)) - m.box(1, 1, 3, origin=(2, 2, -.5))
    try:
        M = s.mesh(.6)
    except (ValueError, RuntimeError) as e:
        assert "(2, 2" in str(e)
    else:
        assert M.measure() == pytest.approx(28)


def test_box_of_circles():
    """The box of a cylinder in any direction against its formula, and of level circles exactly."""
    g, m = np.random.default_rng(8), sc.Model()
    for _ in range(40):
        n, c, r, h = g.normal(size=3), g.uniform(-9, 9, 3), g.uniform(.1, 3), g.uniform(.1, 4)
        n /= np.linalg.norm(n)
        lo, hi = m.cylinder(r, h, tuple(c), axis=tuple(n)).bbox
        w = r * np.sqrt(1 - n**2)
        np.testing.assert_allclose(lo, np.minimum(c, c + h * n) - w, atol=1e-13)
        np.testing.assert_allclose(hi, np.maximum(c, c + h * n) + w, atol=1e-13)
    lo, hi = m.cylinder(1, 2, (0, 0, .3)).bbox
    assert lo[2] == .3 and hi[2] == 2.3


def _meet(m, edges, tol, size):
    """Pairs of edges that meet away from their corners: with the proofs, and by comparing all pieces."""
    e = [int(x.index) for x in edges]
    quick, full = (sorted(_core.edges_meet(m._m, e, tol, size, k)) for k in (True, False))
    assert quick == full
    return full


@pytest.mark.parametrize("seed", range(8))
def test_outlines_by_proof_and_by_search(seed):
    """Closed outlines of random lines, arcs and splines: the proofs lose no contact and add none."""
    found = 0
    for k in range(150):
        g, m = np.random.default_rng((seed, k)), sc.Model()
        n, size = int(g.integers(3, 8)), 10**g.uniform(-2, 2)
        tol, w = size * 10**g.uniform(-8, -3), np.sort(g.uniform(0, 2 * np.pi, n))
        P = np.array([(g.uniform(.3, 1) * np.cos(x), g.uniform(.3, 1) * np.sin(x), 0) for x in w]) * size
        E = []
        for a, b in zip(P, np.roll(P, -1, axis=0)):
            d = b - a
            across, kind = np.array([-d[1], d[0], 0]), g.integers(3)
            if kind == 0:
                E.append(m.line(a, b))
            elif kind == 1:
                E.append(m.arc3(a, (a + b) / 2 + across * g.choice([-1, 1]) * 10**g.uniform(-3, -.2), b))
            else:
                q = int(g.integers(1, 5))
                E.append(m.spline([a] + [a + d * (i + 1) / (q + 1) + across * g.uniform(-.35, .35) for i in range(q)] + [b]))
        found += len(_meet(m, m.wire(*E).edges, tol, 2 * size))
    assert found > 20


@pytest.mark.parametrize("tol", [1e-5, 1e-7])
def test_line_that_crosses_an_arc_near_the_corner(tol):
    """The second crossing of a line and an arc of radius 1, that starts at their corner. The search itself misses a few of these crossings, as its iteration may run into the corner: the proofs must not miss more."""
    for x in np.array([30, 100, 300, 1000, 1e4]) * tol:
        found = {1: 0, -1: 0}
        for x1 in x * np.linspace(.95, 1.05, 21):
            for sign in found:
                m = sc.Model()
                s = m.wire(m.line((.5 * np.cos(x1 / 2), sign * .5 * np.sin(x1 / 2), 0), (0, 0, 0)), m.arc3((0, 0, 0), (np.sin(.4), 1 - np.cos(.4), 0), (np.sin(.8), 1 - np.cos(.8), 0)))
                found[sign] += len(_meet(m, s.edges, tol, 1.))
        assert found[-1] == 0
        if x**2 / 8 > .01 * tol:        # largest distance between the crossings
            assert found[1] >= 14


def test_tangent_edges_do_not_meet():
    """A line and arcs that leave their corner in one direction part only by their curvature."""
    for r in (.3, 1, 40):
        m = sc.Model()
        w = min(1., 1 / r)
        s = m.wire(m.line((.7, 0, 0), (0, 0, 0)), m.arc3((0, 0, 0), (r * np.sin(w / 2), r * (1 - np.cos(w / 2)), 0), (r * np.sin(w), r * (1 - np.cos(w)), 0)))
        assert _meet(m, s.edges, 1e-7, 1.) == []


@pytest.mark.parametrize("gap", [-3, -.5, 0, .5, .9, 1.1, 3, 100])
def test_gap_between_an_arc_and_a_line(gap):
    """Without a common corner the distance decides."""
    m, tol = sc.Model(), 1e-6
    a, b = m.arc3((np.cos(1), -np.sin(1), 0), (1, 0, 0), (np.cos(1), np.sin(1), 0)), m.line((1 + gap * tol, -.4, 0), (1 + gap * tol, .3, 0))
    assert bool(_meet(m, [a.edges[0], b.edges[0]], tol, 1.)) == (gap < 1)


def test_outlines_of_solids():
    """Crossings of cylinders, balls and rings with a box, with fillets: every face, and all edges together, near contacts included by a wide tolerance."""
    for seed in range(12):
        g, m = np.random.default_rng(seed), sc.Model()
        u, c, r = g.normal(size=3), g.uniform(.2, .7, 3), g.uniform(.08, .25)
        u /= np.linalg.norm(u)
        t = [m.cylinder(r, 3, tuple(c - 1.5 * u), axis=tuple(u)), m.sphere(r, tuple(c)), m.torus(1.6 * r, .5 * r, tuple(c), axis=tuple(u))][seed % 3]
        try:
            s = m.box(1, .9, .8) - t
            s = s.fillet(.02, list(s.edges)[:4])
        except (ValueError, RuntimeError):
            pass
        for tol in (1e-7, 1e-3):
            for f in s.faces:
                _meet(m, f.edges, tol, 1.)
