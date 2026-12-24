"""Lofts between sections with different numbers of edges, to points and lines, closed, with slopes, holes and along a spine."""
import pytest
import structcad as sc
from math import cos, pi, sin, sqrt
from test_fillet import rebuild_check
from test_mesh import gradcheck

X, Z = (1, 0, 0), (0, 0, 1)


def ngon(m, n, r, z, t0=0.):
    return m.polygon([(r * cos(t0 + 2 * pi * k / n), r * sin(t0 + 2 * pi * k / n), z) for k in range(n)])


def ring(m, n, R, r):
    return [m.disk((R * cos(2 * pi * k / n), R * sin(2 * pi * k / n), 0), r, normal=(-sin(2 * pi * k / n), cos(2 * pi * k / n), 0)) for k in range(n)]


def ruled_ring(n, R, r):
    """Ruled loft of n discs on a ring: every wall joins points at the same place of two discs, so each part between two discs is a
    prismatoid whose middle section is the disc squeezed by cos(pi/n)."""
    h, c = 2 * R * sin(pi / n), cos(pi / n)
    return n * h / 6 * (2 * pi * r * r * c + 4 * pi * r * r * c)


LOFTS = {
    "pyramid": (lambda m: m.loft([m.rect(m["a"], 2), m.point((.3, .4, 3))]), lambda a: 2 * a),
    "oblique cone": (lambda m: m.loft([m.disk((0, 0, 0), m["a"]), m.point((.5, 0, 3))]), lambda a: pi * a * a),
    "right cone": (lambda m: m.loft([m.disk((0, 0, 0), m["a"]), m.point((0, 0, 3))]), lambda a: pi * a * a),
    "wedge": (lambda m: m.loft([m.rect(m["a"], 2), m.line((.2, 0, 3), (.2, 2, 3))]), lambda a: 3 * a),
    "roof": (lambda m: m.loft([m.rect(m["a"], 2), m.line((.2, .5, 3), (.2, 1.5, 3))]), lambda a: a * 3 / 6 * (2 * 2 + 1)),
    "spindle": (lambda m: m.loft([m.point((0, 0, 0)), m.disk((0, 0, 1), m["a"]), m.point((0, 0, 3))], ruled=True), lambda a: pi * a * a),
    "smooth spindle": (lambda m: m.loft([m.point((0, 0, 0)), m.rect(m["a"], 1, origin=(-.35, -.5, 1)), m.point((0, 0, 3))]), None),
    "slope at a point": (lambda m: m.loft([m.point((0, 0, 0)), m.disk((0, 0, 1), m["a"]), m.point((0, 0, 3))], tangents=((0, 0, 3), (0, 0, 1))), None),
    "disc to line": (lambda m: m.loft([m.disk((0, 0, 0), m["a"]), m.line((-.7, 0, 2), (.7, 0, 2))]), None),
    "square to hexagon": (lambda m: m.loft([m.rect(m["a"], 1, origin=(-.35, -.5, 0)), ngon(m, 6, 1, 2)]), None),
    "three kinds": (lambda m: m.loft([m.rect(m["a"], 1, origin=(-.35, -.5, 0)), ngon(m, 6, 1, 2), ngon(m, 3, .5, 4)]), None),
    "rectangle to disc": (lambda m: m.loft([m.rect(m["a"], 1, origin=(-.35, -.5, 0)), m.disk((0, 0, 2), .6)]), None),
    "hole": (lambda m: m.loft([m.disk((0, 0, z), R) - m.disk((0, 0, z), r) for z, R, r in ((0, 2, m["a"]), (3, 1.5, .5))]), lambda a: pi * (4 + 3 + 2.25 - a * a - .5 * a - .25)),
    "two holes": (lambda m: m.loft([ngon(m, 6, 2, 0) - m.disk((1, 0, 0), .3) - m.disk((-1, 0, 0), .4 * m["a"]), m.disk((0, 0, 4), 2) - m.disk((-1, 0, 4), .3) - m.disk((1, 0, 4), .2)]), None),
    "ring": (lambda m: m.loft(ring(m, 8, 2, m["a"] / 2), closed=True), None),
    "ruled ring": (lambda m: m.loft(ring(m, 8, 2, m["a"] / 2), closed=True, ruled=True), lambda a: ruled_ring(8, 2, a / 2)),
    "slopes": (lambda m: m.loft([m.disk((0, 0, 0), m["a"]), m.disk((1, 0, 3), 1)], tangents=("normal", ("normal", .5))), None),
    "slope as vector": (lambda m: m.loft([m.disk((0, 0, 0), .5), m.disk((1, 0, 3), .5)], tangents=((0, 0, 4 * m["a"]), None)), lambda a: pi * .25 * 3),
    "tangent to a box": (lambda m: m.loft([m.rect(m["a"], 1), m.rect(m["a"], 1, origin=(0, 0, 2))], tangents=(m.box(m["a"], 1, 1, origin=(0, 0, -1)), "normal")), lambda a: 2 * a),
    "tangent to a cone": (lambda m: m.loft([m.disk((0, 0, 0), m["a"]), m.disk((0, 0, 2), .4)], tangents=(m.cone(m["a"] + .4, m["a"], 1, origin=(0, 0, -1)), None)), None),
    "along an arc": (lambda m: m.loft([m.disk((0, 0, 0), m["a"]), m.disk((3, 0, 3), m["a"], normal=X)], spine=m.arc3((0, 0, 0), (3 - 3 * cos(pi / 4), 0, 3 * sin(pi / 4)), (3, 0, 3))), lambda a: pi * a * a * 1.5 * pi),
}


@pytest.mark.parametrize("name", LOFTS)
def test_loft(name):
    f, V = LOFTS[name]
    m = sc.Model(a=.7)
    s = f(m)
    assert len(s.solids) == 1
    if V:
        assert s.volume == pytest.approx(V(.7), rel=1e-11)
    rebuild_check(s, rel=2e-7)
    gradcheck(s.mesh(.6))


def test_tangent_to_neighbour():
    """The loft leaves a cone along its lines: slope dr/dz = -0.4 at the common circle."""
    m = sc.Model(a=.7)
    s = LOFTS["tangent to a cone"][0](m)
    for e in s.edges:
        if e.type not in ("line", "circle"):
            p, q = e.at(0.), e.at(1e-6)
            assert (sqrt(q[0]**2 + q[1]**2) - .7) / (q[2] - p[2]) == pytest.approx(-.4, abs=1e-4)


def test_first_point_of_circles():
    """The first points of two circles do not matter; the first corner of a polygon is where its description starts."""
    m = sc.Model()
    V = [m.loft([m.disk((0, 0, 0), 1), m.disk((3, 0, 3), 1, normal=(1, 0, 1), xdir=x)], ruled=True).volume for x in ((0, 1, 0), (1, 0, -1), (1, 1, -1))]
    assert V == pytest.approx([V[0]] * 3, rel=1e-12)
    # a half circle is on the cut of atan2: sections of different numbers of pieces divide it
    m = sc.Model(a=.7)
    rebuild_check(m.loft([m.rect(m["a"], 1), m.rect(1, 1, origin=(.3, 0, 2)), m.disk((.5, .5, 4), .4)], ruled=True))


def test_sheet():
    m = sc.Model(a=.7)
    s = m.loft([m.circle((0, 0, 0), 1), m.circle((0, 0, 3), m["a"])], solid=False)
    assert not s.solids and s.area == pytest.approx(pi * 1.7 * sqrt(9.09), rel=1e-9)


@pytest.mark.parametrize("k", [1e-3, 1e3])
def test_scale_of_the_model(k):
    V = lambda k: (lambda m: m.loft([m.rect(.7 * k, k), m.disk((0, 0, 2 * k), .6 * k), ngon(m, 3, .5 * k, 4 * k)], tangents=("normal", None)).volume / k**3)(sc.Model())
    assert V(k) == pytest.approx(V(1.), rel=1e-11)


def test_refused():
    m = sc.Model(a=.7)
    d = lambda z=0: m.disk((0, 0, z), 1)
    for text, f in {
        "at least two": lambda: m.loft([d()]),
        "not a point": lambda: m.loft([m.point((0, 0, 0)), m.point((0, 0, 1))]),
        "first and the last": lambda: m.loft([d(), m.point((0, 0, 1)), d(2)]),
        "closed or all open": lambda: m.loft([d(), m.line((0, 0, 3), (1, 0, 3)), d(5)]),
        "number of holes": lambda: m.loft([d() - m.disk((0, 0, 0), .5), d(2)]),
        "coincide": lambda: m.loft([d(), d()]),
        "at least three": lambda: m.loft([d(), d(2)], closed=True, ruled=True),
        "no face of the neighbour": lambda: m.loft([d(), d(2)], tangents=(m.box(1, 1, 1, origin=(5, 5, 5)), None)),
        "smooth, open": lambda: m.loft([d(), d(2)], ruled=True, tangents=("normal", None)),
        "spine": lambda: m.loft([d(), d(3)], closed=True, spine=m.line((0, 0, 0), (0, 0, 3))),
        "does not meet": lambda: m.loft([d(), d(9)], spine=m.line((0, 0, 0), (0, 0, 3))),
    }.items():
        with pytest.raises(ValueError, match=text):
            f()
