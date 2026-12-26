"""Faster ways of the kernel next to closed formulas: common circles of coaxial surfaces, blends of two sections along straight edges, drafts that are proved free of crossings, weighted sums."""
from math import pi, sqrt, tan

import numpy as np
import pytest
import structcad as sc
from test_mesh import gradcheck

RNG = np.random.default_rng(7)
Z = (0, 0, 1)


def slab(f, lo, hi, n=60):
    """Integral of pi f(z)^2 between two heights, f squared being smooth there."""
    x, w = np.polynomial.legendre.leggauss(n)
    z = lo + (hi - lo) * (x + 1) / 2
    return pi * float(np.sum(w * np.array([f(q) for q in z]))) * (hi - lo) / 2


@pytest.mark.parametrize("size", [1e-3, 1, 1e3])
@pytest.mark.parametrize("turn", [0, .7])
def test_speed_coaxial_circles(size, turn):
    """Solids of revolution about one axis cut each other in circles; volumes by formulas, in any place and size."""
    k, m = size, sc.Model()
    put = lambda s: s.rotate(turn, (1, 2, 3)).translate((.3 * k, -.2 * k, .1 * k)) if turn else s
    ball, ring = put(m.sphere(2 * k)), put(m.torus(3 * k, k))
    drill = put(m.cylinder(1.2 * k, 6 * k, origin=(0, 0, -3 * k)))
    assert (ball - drill).volume == pytest.approx(4 / 3 * pi * (4 - 1.44)**1.5 * k**3, rel=1e-11)
    # torus: the part inside of a cylinder through the centres of its circles, and the part above a plane
    inside = ring & put(m.cylinder(3 * k, 4 * k, origin=(0, 0, -2 * k)))
    assert inside.volume == pytest.approx((3 * pi**2 - 4 / 3 * pi) * k**3, rel=1e-11)                 # Pappus: half a circle, its centroid 4 / (3 pi) inwards
    h = .3
    top = ring & put(m.box(10 * k, 10 * k, 5 * k, origin=(-5 * k, -5 * k, h * k)))
    assert top.volume == pytest.approx(2 * pi * 3 * (pi / 2 - h * sqrt(1 - h * h) - np.arcsin(h)) * k**3, rel=1e-11)
    # sphere and torus, and a cone
    ball = put(m.sphere(2.5 * k))
    x = (6.25 + 9 - 1) / 6
    z = sqrt(6.25 - x * x)
    V = 2 * slab(lambda q: 6.25 - q * q - (3 - sqrt(1 - q * q))**2, 0, z)
    assert (ball & ring).volume == pytest.approx(V * k**3, rel=1e-9)
    cone = put(m.cone(2 * k, k, 2 * k))                                                             # radius 2 - z / 2
    r2 = 3.3                                                                                        # (2 - z / 2)^2 + z^2 = r2 in two heights
    ball = put(m.sphere(sqrt(r2) * k))
    q = [t for t in np.roots([1.25, -2, 4 - r2]) if 0 < t < 2]
    f = lambda t: min((2 - t / 2)**2, r2 - t * t)
    cuts = [0, *sorted(q), min(2, sqrt(r2))]
    assert len(q) == 2 and (cone & ball).volume == pytest.approx(sum(slab(f, u, v) for u, v in zip(cuts, cuts[1:])) * k**3, rel=1e-10)


def test_speed_coaxial_last_digits():
    """A plane across a torus and a cylinder at 50 heights that differ in the last digits, also near the contact with the top."""
    for h in (.3, .999, 0.):
        for i in range(17):
            m, x = sc.Model(), h + (i - 8) * 1.1e-16
            s = m.torus(3, 1) & m.box(10, 10, 5, origin=(-5, -5, x))
            assert s.volume == pytest.approx(6 * pi * (pi / 2 - x * sqrt(1 - x * x) - np.arcsin(x)), rel=1e-9) and not s.check()


def test_speed_coaxial_not_whole():
    """Circles that leave a face, meet its edges or run along them take the general way with the same result."""
    m = sc.Model(h=.3)
    ring = m.torus(3, 1)
    piece = ring & m.box(10, 10, 5, origin=(0, -5, m["h"]))
    assert 2 * piece.volume == pytest.approx((ring & m.box(10, 10, 5, origin=(-5, -5, .3))).volume, rel=1e-11)
    assert piece.measure()["d_measure"][0] == pytest.approx(-6 * pi * sqrt(1 - .09), rel=1e-9)        # the area of half the section
    step = m.cylinder(1, 2) + m.cylinder(1, 1, origin=(0, 0, 2)) + m.cylinder(.5, 4)                  # common and coplanar circles
    assert step.volume == pytest.approx(3 * pi + .25 * pi, rel=1e-13)


def test_speed_straight_blends():
    """Blends of straight edges: two sections are exact for all parameters, also with a patch at a corner; the same part made anew has the same volume."""
    m = sc.Model(r=.3, a=4.)
    b = m.box(m["a"], 3, 2)
    e = lambda q: abs(q.point_at(.5)[1]) < 1e-9 and abs(q.point_at(.5)[2] - 2) < 1e-9
    s = b.fillet(m["r"], e)
    V = lambda r, a: a * 6 - a * r * r * (1 - pi / 4)
    assert s.volume == pytest.approx(V(.3, 4), rel=1e-14)
    np.testing.assert_allclose(s.measure()["d_measure"], [-2 * 4 * .3 * (1 - pi / 4), 6 - .09 * (1 - pi / 4)], rtol=1e-11)
    M = s.mesh(.5)
    gradcheck(M)
    assert s.rebuild(r=.9, a=2.5).volume == pytest.approx(V(.9, 2.5), rel=1e-14)

    def corner(k, **p):
        m = sc.Model(**{"a": .5, "b": .3, "c": .2, **p})
        b = m.box(3 * k, 2.5 * k, 2 * k)
        at = lambda *x: min(b.edges, key=lambda q: np.linalg.norm(np.array(q.point_at(.5)) / k - x))
        return b.fillet({(at(1.5, 2.5, 2),): m["a"] * k, (at(3, 1.25, 2),): m["b"] * k, (at(3, 2.5, 1),): m["c"] * k})
    s = corner(1)
    g, h = s.measure()["d_measure"], 1e-5
    for i, (n, x) in enumerate(dict(a=.5, b=.3, c=.2).items()):
        assert g[i] == pytest.approx((corner(1, **{n: x + h}).volume - corner(1, **{n: x - h}).volume) / 2 / h, rel=1e-6)
    for k in (1e-3, 1e3):
        assert corner(k).volume == pytest.approx(s.volume * k**3, rel=1e-10)


def cones(d, a):
    """Two bosses on a plate, d apart, with walls that lean outwards by a."""
    m = sc.Model()
    s = m.box(12, 6, 1) + m.cylinder(1, 2, origin=(4, 3, 1)) + m.cylinder(1, 2, origin=(4 + d, 3, 1))
    return s.draft(a, [f for f in s.faces if f.type != "plane"], ((0, 0, 1), Z))


def test_speed_drafts_apart():
    """Bosses that lean outwards are refused exactly from the angle at which they run into each other."""
    d = 2.5
    grow = lambda t: pi * ((1 + 2 * t)**3 - 1) / (3 * t)                                            # a frustum of height 2
    limit = np.arctan(.25 / 2)
    for a in (.3 * limit, .97 * limit):
        s = cones(d, -a)
        assert s.volume == pytest.approx(72 + 2 * grow(tan(a)), rel=1e-12) and not s.check()
    with pytest.raises(ValueError):
        cones(d, -1.3 * limit)
    assert cones(d, .3).volume == pytest.approx(72 + 2 * grow(-tan(.3)), rel=1e-12)


def test_speed_weighted_sums():
    """Splines through points with expressions: values, derivatives and a rebuild of sums that are one node of the graph."""
    p = RNG.normal(size=(9, 3)) * .2 + np.linspace(0, 6, 9)[:, None] * (1, .3, 0)
    m = sc.Model(q=.7)
    e = m.wire(m.spline([(x * m["q"], y, z + m["q"]) for x, y, z in p])).extrude((0, 0, 1))
    area = lambda q: m.wire(m.spline([(x * q, y, z + q) for x, y, z in p])).extrude((0, 0, 1)).area
    assert e.area == pytest.approx(area(.7), rel=1e-13)
    assert e.measure()["d_measure"][0] == pytest.approx((area(.7 + 1e-5) - area(.7 - 1e-5)) / 2e-5, rel=1e-8)
    assert e.rebuild(q=.8).area == pytest.approx(area(.8), rel=1e-12)


def test_speed_drafts_grow_with_their_number():
    """256 bosses on one plate take about 16 times as long as 16; the volume is that of the formula."""
    from time import perf_counter

    def run(c):
        m = sc.Model()
        s = m.box(4 * c, 4 * c, 1) + m.fuse(*[m.cylinder(1, 2, origin=(4 * i + 2, 4 * j + 2, 1)) for i in range(c) for j in range(c)])
        walls, t = [f for f in s.faces if f.type != "plane"], []
        for _ in range(4):
            a = perf_counter()
            d = s.draft(.05, walls, ((0, 0, 1), Z))
            t.append(perf_counter() - a)
        k = tan(.05)
        assert d.volume == pytest.approx(16 * c * c + c * c * pi * (1 - (1 - 2 * k)**3) / (3 * k), rel=1e-12)
        return min(t)
    assert run(16) < 60 * run(4)


@pytest.mark.parametrize("k", [1e-3, 1, 1e3])
def test_speed_tubes_along_splines(k):
    """Tubes along splines in space: Pappus gives volume and area from the length of the path; derivatives next to rebuilt parts, with a straight piece in front as well."""
    p = np.array([(0, 0, 0), (1, .4, .2), (1.7, 1.5, -.3), (2.9, 1.8, .6), (3.5, 3.1, .4), (4.8, 3.3, 1.2)]) * k

    def tube(r, h, ahead):
        m = sc.Model(r=r * k, h=h * k)
        q = [tuple(x) for x in p]
        q[3] = (q[3][0], q[3][1], q[3][2] + m["h"])
        e = m.wire(m.spline(q))
        a, b = (np.array(e.edges[0].point_at(t)) for t in (0, 1e-7))
        if ahead:
            a, e = p[0] - (0, 0, k), m.wire(m.line(tuple(p[0] - (0, 0, k)), q[0]), m.spline(q))
            b = a + (0, 0, k)
        return m.sweep(m.face(m.circle(m["r"], tuple(a), normal=tuple((b - a) / np.linalg.norm(b - a)))), e), e
    s, e = tube(.1, .3, False)
    assert s.volume == pytest.approx(pi * .01 * k * k * e.length, rel=1e-10) and not s.check()
    assert s.area == pytest.approx(2 * pi * .1 * k * e.length + 2 * pi * .01 * k * k, rel=1e-10)
    for ahead in (False, True):
        g, d = tube(.1, .3, ahead)[0].measure()["d_measure"], 1e-4
        for i, (x, y) in enumerate((((.1 + d, .3), (.1 - d, .3)), ((.1, .3 + d), (.1, .3 - d)))):
            assert g[i] == pytest.approx((tube(*x, ahead)[0].volume - tube(*y, ahead)[0].volume) / (2 * d * k), rel=1e-5)


def test_speed_quarter_turns():
    """Points of a circle at and next to quarter turns, where sine and cosine are found from the distance to the quarter turn."""
    c = sc.Model().circle(1)
    e = c.edges[0] if hasattr(c, "edges") else c
    a = np.array(e.point_at(0)), np.array(e.point_at(1))
    turn = 2 * pi if np.allclose(*a) else None
    for q in range(1, 4):
        for d in (0, 1e-16, 1e-12, 1e-8, 1.5e-7, 1.7e-7, 1e-6):
            x = np.array(e.point_at(q / 4 + d))
            assert np.linalg.norm(x) == pytest.approx(1, abs=4e-16)
            if turn:
                assert np.abs(x).min() == pytest.approx(2 * pi * d, abs=3e-16)
