"""Polyhedra and wedges, extrusions up to a face or a body, holes, ribs and grooves: volumes in closed form, derivatives, refusals."""
import pytest
import structcad as sc
from math import asin, pi, sqrt, tan
from test_fillet import rebuild_check
from test_mesh import gradcheck

X, Z = (1, 0, 0), (0, 0, 1)
kind = lambda t: lambda f: f.type == t
block = lambda m: m.box(2, 2, 1)
corner = lambda m: m.box(3, 1, .2) + m.box(.2, 1, 2)
slab = lambda m: m.box(4, 4, 1, origin=(-2, -2, 2)).rotate(.3, axis=X, origin=(0, 0, 2))
under = lambda f: "zmin" in f.tags
capped = lambda a: 3 * pi * a * a - 2 * pi / 3 * (1 - (1 - a * a)**1.5)             # disc of radius a up to the unit sphere centred 3 above it

CASES = {
    "wedge to an edge": (lambda m: m.wedge(m["a"], 2, 3), lambda a: 3 * a),
    "wedge": (lambda m: m.wedge(m["a"], 2, 3, top=.2), lambda a: 3 * (a + .2)),
    "wedge general": (lambda m: m.wedge(m["a"], 2, 3, top=(.1, .4, .5, 1.5)), lambda a: .5 * (4 * a + a + .6 + .6)),
    "wedge to a point": (lambda m: m.wedge(m["a"], 2, 3, top=(.1, .1, .5, .5)), lambda a: 2 * a),
    "polyhedron": (lambda m: m.polyhedron([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (.5, .5, m["a"])], [[0, 1, 2, 3], [0, 4, 1], [1, 2, 4], [2, 3, 4], [3, 4, 0]]), lambda a: a / 3),
    "hole": (lambda m: block(m).hole(m["a"] / 2, (1, 1, 1)), lambda a: 4 - pi * a * a / 4),
    "hole blind": (lambda m: block(m).hole(.2, (1, 1, 1), depth=m["a"]), lambda a: 4 - pi * .04 * a),
    "hole with tip": (lambda m: block(m).hole(m["a"] / 2, (1, 1, 1), depth=.3, tip=2.), lambda a: 4 - pi * a * a / 4 * (.3 + a / 6 / tan(1.))),
    "counterbore": (lambda m: block(m).hole(.2, (1, 1, 1), counterbore=(m["a"], .3)), lambda a: 4 - pi * (.04 * .7 + a * a * .3)),
    "countersink": (lambda m: block(m).hole(.2, (1, 1, 1), countersink=(m["a"], pi / 2)), lambda a: 4 - pi * .04 * (1 - (a - .2)) - pi * (a - .2) / 3 * (a * a + .2 * a + .04)),
    "hole across a cylinder": (lambda m: m.cylinder(1, 3).hole(m["a"] / 4, (1, 0, 1.5), axis=(-1, 0, 0)), None),
    "to a plane": (lambda m: m.disk((0, 0, 0), m["a"]).extrude_to(under, Z, of=slab(m)), lambda a: 2 * pi * a * a),
    "to a plane, oblique, hole": (lambda m: (m.rect(2, 2, origin=(-1, -1, 0)) - m.disk((0, 0, 0), m["a"])).extrude_to(under, (.1, 0, 1), of=slab(m)), lambda a: 2 * (4 - pi * a * a)),
    "to a cylinder": (lambda m: m.rect(m["a"], .5, origin=(-m["a"] / 2, -.25, 0)).extrude_to(kind("cylinder"), Z, of=m.cylinder(2, 4, origin=(-2, 0, 3), axis=X)),
                      lambda a: a * (1.5 - .25 * sqrt(4 - .0625) - 4 * asin(.125))),
    "to a sphere": (lambda m: m.disk((0, 0, 0), m["a"]).extrude_to(kind("sphere"), of=m.sphere(1, (0, 0, 3))), capped),
    "to a sphere from inside": (lambda m: m.disk((0, 0, 3), .5).extrude_to(kind("sphere"), Z, of=m.sphere(m["a"], (0, 0, 3))), lambda a: 2 * pi / 3 * (a**3 - (a * a - .25)**1.5)),
    "to a torus": (lambda m: m.disk((2, 0, 0), .3).extrude_to(kind("torus"), Z, of=m.torus(2, m["a"], (0, 0, 3))), None),
    "to a spline surface": (lambda m: m.disk((1.5, 1.5, -1), m["a"]).extrude_to(lambda f: True, Z, of=m.nurbs_face([[(x, y, .5 if 0 < x < 3 and 0 < y < 3 else 0) for y in range(4)] for x in range(4)])), None),
    "until": (lambda m: m.disk((0, 0, 0), m["a"]).extrude(9).until(m.sphere(1, (0, 0, 3))), capped),
    "until, through": (lambda m: m.disk((0, 0, 0), m["a"]).extrude(9).until(m.sphere(1, (0, 0, 3)), through=True), lambda a: 6 * pi * a * a - capped(a)),
    "until, revolved": (lambda m: m.rect(.4, .4, origin=(2, -.2, 0)).revolve(pi, axis=(0, 1, 0)).until(m.box(4, 4, 2, origin=(-4 - m["a"], -2, -1))), None),
    "rib": (lambda m: corner(m).rib(m.line((.2, .5, 1.2), (1.7, .5, .2)), m["a"] / 3, (-1, 0, -1)), lambda a: .96 + a / 4),
    "rib with a corner": (lambda m: corner(m).rib(m.polyline([(.2, .5, 1.2), (m["a"], .5, 1), (1.7, .5, .2)]), .1, (-1, 0, -1)), lambda a: .96 + .1 * ((a - .2) * .9 + (1.7 - a) * .4)),
    "rib on a cylinder": (lambda m: (m.cylinder(1, 3) + m.cylinder(3, .2)).rib(m.line((.9, 0, 2), (2.5, 0, .1)), m["a"] / 4, (-1, 0, -1)), None),
    "groove": (lambda m: m.box(3, 1, 1).groove(m.line((-1, .5, 1), (4, .5, 1)), m["a"] / 3, (0, 0, -.2)), lambda a: 3 - .2 * a),
}


@pytest.mark.parametrize("name", CASES)
def test_feature(name):
    f, V = CASES[name]
    m = sc.Model(a=.7)
    s = f(m)
    assert len(s.solids) == 1
    if V:
        assert s.volume == pytest.approx(V(.7), rel=1e-11)
    rebuild_check(s)
    gradcheck(s.mesh(.4))


@pytest.mark.parametrize("k", [1e-3, 1e3])
def test_scale_of_the_model(k):
    def V(k):
        m, p = sc.Model(a=.7 * k), lambda *x: tuple(k * q for q in x)
        s = m.box(3 * k, k, .2 * k) + m.box(.2 * k, k, 2 * k)
        s = s.rib(m.line(p(.2, .5, 1.2), p(1.7, .5, .2)), m["a"] / 3, (-1, 0, -1)).hole(.2 * k, p(2.5, .5, .2), counterbore=(.3 * k, .1 * k))
        return s.volume / k**3, m.disk((0, 0, 0), m["a"]).extrude_to(kind("sphere"), of=m.sphere(k, p(0, 0, 3))).volume / k**3
    assert V(k) == pytest.approx(V(1.), rel=1e-11)


def test_refused():
    m = sc.Model(a=.7)
    d, ball = m.disk((0, 0, 0), .5), m.sphere(1, (0, 0, 3))
    for text, f in {
        "radius must be positive": lambda: block(m).hole(-.2, (1, 1, 1)),
        "depth must be positive": lambda: block(m).hole(.2, (1, 1, 1), depth=0.),
        "does not meet the body": lambda: block(m).hole(.2, (5, 1, 1)),
        "not as deep": lambda: block(m).hole(.2, (1, 1, 1), depth=.2, counterbore=(.4, .3)),
        "counterbore must be wider": lambda: block(m).hole(.2, (1, 1, 1), counterbore=(.1, .3)),
        "either a counterbore": lambda: block(m).hole(.2, (1, 1, 1), counterbore=(.3, .3), countersink=(.4, 1)),
        "of given depth": lambda: block(m).hole(.2, (1, 1, 1), tip=2),
        "xmin <= xmax": lambda: m.wedge(1, 2, 3, top=(.5, .1, 0, 1)),
        "sides of a wedge": lambda: m.wedge(1, 2, -3),
        "same expression": lambda: m.wedge(1, 2, 3, top=m["a"] - .7),
        "not plane": lambda: m.polyhedron([(0, 0, 0), (1, 0, 0), (1, 1, .1), (0, 1, 0), (.5, .5, 1)], [[0, 1, 2, 3], [0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]]),
        "at least four faces": lambda: m.polyhedron([(0, 0, 0), (1, 0, 0)], [[0, 1]]),
        "must not be zero": lambda: block(m).hole(.2, (1, 1, 1), axis=(0, 0, 0)),
        "ends at a solid": lambda: block(m).until(d),
        "names point 7": lambda: m.polyhedron([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)], [[0, 1, 7], [0, 1, 3], [1, 2, 3], [2, 0, 3]]),
        r"\(1.2, 0, 0\) does not reach": lambda: m.disk((0, 0, 0), 1.2).extrude_to(kind("sphere"), Z, of=ball),
        "does not reach the surface": lambda: d.extrude_to(kind("sphere"), (0, 0, -1), of=ball),
        "tip of the cone": lambda: m.rect(.3, .3, origin=(1, -.15, 0)).extrude_to(kind("cone"), (-.2, 0, 1), of=m.cone(2, .7, 3, (0, 0, 1))),
        "no face selected": lambda: d.extrude_to(lambda f: False, of=ball),
        "needs the shape": lambda: d.extrude_to("top"),
        "starts inside": lambda: m.disk((1, 1, .5), .3).extrude(3).until(block(m)),
        "needs a solid with a start": lambda: m.sphere(.5).until(ball),
        "does not pass through": lambda: m.disk((0, 0, 0), .3).extrude(1).until(ball, through=True),
        "ends of the rib": lambda: corner(m).rib(m.line((.5, .5, 1.2), (1.7, .5, .2)), .1, (-1, 0, -1)),
        "given direction": lambda: corner(m).rib(m.line((.2, .5, 1.2), (1.7, .5, .2)), .1, (1, 0, 1)),
        "must be open": lambda: block(m).rib(m.polyline([(0, .5, 1), (1, .5, 2), (2, .5, 1)], closed=True), .1, (0, 0, -1)),
        "thickness of a rib": lambda: block(m).rib(m.line((0, .5, 1), (1, .5, 1)), 0., (0, 0, -1)),
        "in one plane": lambda: block(m).groove(m.arc3((.5, 1, 1), (1, 1.4, 1), (1.5, 1, 1)), .1, (0, 0, -.2)),
        "groove does not meet": lambda: block(m).groove(m.line((0, 5, 1), (2, 5, 1)), .1, (0, 0, -.2)),
    }.items():
        with pytest.raises(ValueError, match=text):
            f()
    s = d.extrude_to(ball.faces[0], Z)                                  # a face object cannot be found again in the new model
    with pytest.raises(ValueError, match="rebuild"):
        s.rebuild(a=.8)
