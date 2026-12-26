"""Offsets and shells of solids against closed-form volumes and derivatives."""
import math
import numpy as np
import pytest
import structcad as sc
from math import acos, pi, sqrt
from test_shapes import check
from test_mesh import gradcheck


def top(f):
    """Rule for the face at z = 3."""
    return all(abs(e.midpoint[2] - 3) < 1e-9 for e in f.edges)


def test_offset_box():
    """Box with every face moved outwards: a box larger by twice the distance."""
    m = sc.Model(d=0.2, a=2.0)
    check(m.box(m["a"], 3, 4).offset(m["d"]), 2.4 * 3.4 * 4.4, a=3.4 * 4.4, d=2 * (3.4 * 4.4 + 2.4 * 4.4 + 2.4 * 3.4))


def test_open_box():
    """Box open at the top: outer minus inner box, with derivatives; gradient of the mesh; rebuilt with another thickness."""
    m = sc.Model(a=4.0, t=0.1)
    s = m.box(m["a"], 5, 3).shell(m["t"], top)
    check(s, 60 - 3.8 * 4.8 * 2.9, a=15 - 4.8 * 2.9, t=2 * 4.8 * 2.9 + 2 * 3.8 * 2.9 + 3.8 * 4.8)
    assert len(s.solids) == 1 and len(s.faces) == 11
    gradcheck(s.mesh(0.6))
    check(s.rebuild(t=0.2), 60 - 3.6 * 4.6 * 2.8)


def test_closed_cavity():
    """Sphere and torus with a closed cavity: difference of two concentric shapes."""
    m = sc.Model(r=1.0, t=0.1)
    check(m.sphere(m["r"]).shell(m["t"]), 4 / 3 * pi * (1 - 0.9**3), r=4 * pi * (1 - 0.81), t=4 * pi * 0.81)
    check(m.torus(3, m["r"]).shell(m["t"]), 6 * pi**2 * (1 - 0.81), t=6 * pi**2 * 1.8)


def test_tube_and_cup():
    """Cylinder open at both ends, open at the top, and with the wall outside."""
    m = sc.Model(r=1.0, h=3.0, t=0.1)
    c = m.cylinder(m["r"], m["h"])
    check(c.shell(m["t"], lambda f: f.type == "plane"), pi * 3 * (1 - 0.81), r=2 * pi * 3 * 0.1, h=pi * 0.19, t=2 * pi * 3 * 0.9)
    check(c.shell(m["t"], top), 3 * pi - pi * 0.81 * 2.9, h=pi * 0.19, t=2 * pi * 0.9 * 2.9 + pi * 0.81)
    check(c.shell(m["t"], top, outward=True), pi * 1.21 * 3.1 - 3 * pi, h=pi * 0.21)


def test_cones():
    """Frustum open at both ends, and a full cone whose cavity is a similar cone with a lower apex."""
    m = sc.Model(t=0.1)
    k = m.cone(2, 1, 3)
    q = 0.1 * sqrt(1 + 1 / 9)                              # radial wall thickness
    V = lambda r, R, h: pi * h / 3 * (r * r + r * R + R * R)
    check(k.shell(m["t"], lambda f: f.type == "plane"), V(1, 2, 3) - V(1 - q, 2 - q, 3))
    s = sqrt(1 + 4 / 9)                                    # full cone: the inner cone is similar, with its apex lower
    h = 3 - 0.1 - 0.1 * s / (2 / 3)
    check(m.cone(2, 0, 3).shell(m["t"]), 4 * pi - pi / 3 * (2 / 3 * h)**2 * h)


def test_after_fillet_and_boolean():
    """Shells of rounded and of drilled boxes: radii change by the thickness, convex ones shrink and holes grow."""
    m = sc.Model(r=0.5, t=0.1)
    s = m.box(4, 5, 3).fillet(m["r"], lambda e: abs(e.midpoint[2] - 1.5) < 1e-9)
    A = lambda a, b, r: a * b - (4 - pi) * r * r
    check(s.shell(m["t"], top), 3 * A(4, 5, 0.5) - 2.9 * A(3.8, 4.8, 0.4), r=-(4 - pi) * 2 * (3 * 0.5 - 2.9 * 0.4))
    p = m.box(4, 5, 3) - m.cylinder(m["r"], 3, origin=(2, 2, 0))
    check(p.shell(m["t"], top), 3 * (20 - pi * 0.25) - 2.9 * (3.8 * 4.8 - pi * 0.36), r=-pi * 3 + 2.9 * 2 * pi * 0.6)
    f = m.box(4, 5, 3).fillet(m["r"])
    U = lambda a, b, c, r: a * b * c + 2 * r * (a * b + b * c + c * a) + pi * r * r * (a + b + c) + 4 / 3 * pi * r**3
    check(f.shell(m["t"]), U(3, 4, 2, 0.5) - U(3, 4, 2, 0.4), t=(U(3, 4, 2, 0.4 + 1e-5) - U(3, 4, 2, 0.4 - 1e-5)) / 2e-5)


@pytest.mark.parametrize("make", [
    lambda m: m.box(4, 5, 3).shell(2.1),                                                        # box inverts
    lambda m: m.cylinder(1, 3).shell(1.1),                                                      # radius vanishes
])
def test_too_thick_is_refused(make):
    """Thicknesses that leave no cavity are refused."""
    with pytest.raises(ValueError, match="offset"):
        make(sc.Model())


@pytest.mark.parametrize("lid", [False, True])
def test_walls_meet(lid):
    """The wall around a hole and the outer wall meet: the cavity is cut open there. A closing slot: test_offset.py."""
    m = sc.Model(t=0.2, x=0.8)
    s = (m.box(4, 5, 3) - m.cylinder(0.5, 3, origin=(m["x"], 2, 0))).shell(m["t"], top if lid else None)

    def V(t, x):
        R, h = 0.5 + t, x - t
        return 60 - 0.75 * pi - ((4 - 2 * t) * (5 - 2 * t) - pi * R * R + R * R * acos(h / R) - h * sqrt(R * R - h * h)) * (3 - (1 if lid else 2) * t)
    e = 1e-5
    check(s, V(0.2, 0.8), t=(V(0.2 + e, 0.8) - V(0.2 - e, 0.8)) / 2 / e, x=(V(0.2, 0.8 + e) - V(0.2, 0.8 - e)) / 2 / e)


CLOSED = [(0, 0, 0), (2, -0.5, 0), (3, 1, 0), (1, 2, 0), (0, 1, 0)]


@pytest.mark.parametrize("sign", [1, -1])
def test_nurbs_prism(sign):
    """Extruded smooth section: area A + L t + pi t^2 at the distance t. The sides are continued past the ends for t > 0."""
    m = sc.Model(t=0.05, h=1.0)
    b = m.face(m.spline(CLOSED, closed=True))
    A, L, t = b.area, sum(e.length for e in b.edges), 0.05 * sign
    s = b.extrude(m["h"])
    At, dA = A + L * t + pi * t * t, L + 2 * pi * t
    q = s.offset(m["t"] * sign)
    assert q.volume == pytest.approx(At * (1 + 2 * t), rel=1e-8)
    assert q.measure()["d_measure"] == pytest.approx([sign * (dA * (1 + 2 * t) + 2 * At), At], rel=1e-7)
    top = lambda f: all(abs(e.midpoint[2] - 1) < 1e-9 for e in f.edges)
    w = s.shell(m["t"], open=top, outward=sign > 0)
    assert w.volume == pytest.approx(sign * (At * (1 + t) - A), rel=1e-7)
    tube = s.shell(m["t"], open=lambda f: f.type == "plane", outward=sign > 0)
    assert tube.volume == pytest.approx(sign * (At - A), rel=1e-7) and len(tube.faces) == 2 * (len(s.faces) - 2) + 2
    gradcheck(tube.mesh(0.5))


def test_wing_shell():
    """Tapered wing with a blunt trailing edge, open at both ends, walls of 0.1 to 0.2 % of the chord."""
    def sec(c, x, z):
        return m.wire(m.spline([(x + c, .01, z), (x + .6 * c, .07, z), (x + .2 * c, .08, z), (x, 0, z)], tangents=((-.6 * c, .1, 0), (0, -.25, 0))),
                      m.spline([(x, 0, z), (x + .2 * c, -.06, z), (x + .6 * c, -.04, z), (x + c, -.01, z)], tangents=((0, -.25, 0), (.6 * c, .06, 0))),
                      m.line((x + c, -.01, z), (x + c, .01, z)))

    m = sc.Model(c=1.0, t=0.001)
    w = m.loft([sec(m["c"], 0, 0), sec(.8, .1, 1), sec(.5, .4, 3)])
    side = sum(f.area for f in w.faces if f.type != "plane")
    s = w.shell(m["t"], open=lambda f: f.type == "plane")
    assert s.volume == pytest.approx(.001 * side, rel=5e-3)
    d = s.measure()["d_measure"]
    for i, (n, x) in enumerate((("c", 1.0), ("t", 1e-3))):
        assert d[i] == pytest.approx((s.rebuild(**{n: x * 1.002}).volume - s.rebuild(**{n: x * .998}).volume) / x / 4e-3, abs=1e-6 * d[1])


@pytest.mark.parametrize("t", [.004, .02, .1, .3])
@pytest.mark.parametrize("up", [True, False])
def test_outward_wall_of_a_cone_open_at_one_end(t, up):
    """The open end grows with the wall although it does not move; this was taken for a collision."""
    m = sc.Model()
    w = t * math.hypot(1, .3)
    frustum = lambda a, b, h: math.pi * h * (a * a + a * b + b * b) / 3
    R = lambda z: 1 - .3 * z + w
    a, b = (-t, 2) if up else (0, 2 + t)
    s = m.cone(1, .4, 2).shell(t, open=lambda f: f.normal[2] * (1 if up else -1) > .9, outward=True)
    assert s.volume == pytest.approx(frustum(R(a), R(b), b - a) - frustum(1, .4, 2), rel=1e-12)


def test_normals_point_out_of_the_solid():
    m = sc.Model()
    box = m.box(4, 3, 2)
    for s in (box, m.cylinder(1, 3) - m.cylinder(.5, 3), m.cone(1, .4, 2), box - m.sphere(.3, center=(2, 1.5, 1)), m.torus(2, .5) - m.cylinder(.3, 6, origin=(-3, 0, 0), axis=(1, .1, .05))):
        for f in s.faces:
            out, into = ([x + h * n for x, n in zip(f.point, f.normal)] for h in (1e-4, -1e-4))
            assert s.contains(out) == -1 and s.contains(into) == 1


def cone_side(R, h, t, outward, box=None):
    """Wall of a cone, or of one on a block, with one half of its side open: the wall ends at the plane through the axis, and at the neighbour of the side, moved or not."""
    k = R / h
    V = lambda z0, top: pi / 3 * k * k * (top - z0)**3      # cone with the tip at `top` above the height z0
    s = t * sqrt(1 + k * k) / k                             # way of the tip
    a, b, c = box or (0, 0, 0)
    if outward:
        full = V(-t, h + s) - V(0, h) if box is None else (a + 2 * t) * (b + 2 * t) * (c + 2 * t) + V(t, h + s) - a * b * c - V(0, h)
        return full - (V(0, h + s) - V(0, h)) / 2
    full = V(0, h) - V(t, h - s) if box is None else a * b * c + V(0, h) - (a - 2 * t) * (b - 2 * t) * (c - 2 * t) - V(-t, h - s)
    z = t if box is None else -t
    return full - (V(z, h) - V(z, h - s)) / 2


@pytest.mark.parametrize("outward", [False, True])
@pytest.mark.parametrize("box", [None, (30., 25., 10.)])
def test_open_side_of_a_cone(outward, box):
    q = dict(R=8., h=20., t=1.)

    def make(m, q):
        s = m.cone(q["R"], 0, q["h"]) if box is None else m.box(*box) + m.cone(q["R"], 0, q["h"], origin=(15, 12.5, 10))
        return s.shell(q["t"], open=[max(s.faces, key=lambda f: f.centroid[2])], outward=outward)
    m = sc.Model(**q)
    r = make(m, m)
    assert not r.check() and len(r.solids) == 1
    f = lambda **p: cone_side(outward=outward, box=box, **dict(q, **p))
    assert r.volume == pytest.approx(f(), rel=1e-9)
    for g, n in zip(r.measure()["d_measure"], q):
        assert g == pytest.approx((f(**{n: q[n] + 1e-4}) - f(**{n: q[n] - 1e-4})) / 2e-4, rel=1e-6)
    assert r.mesh(1.).measure() == pytest.approx(r.volume, rel=1e-2)
    for k in (1e-3, 1e3):
        s = sc.Model().cone(8 * k, 0, 20 * k)
        assert s.shell(k, open=[s.faces_with("side")[0] if s.faces_with("side") else max(s.faces, key=lambda f: f.centroid[2])], outward=outward).volume / k**3 == pytest.approx(cone_side(8, 20, 1, outward), rel=1e-8)


@pytest.mark.parametrize("outward", [False, True])
def test_open_side_of_a_slanted_cylinder(outward):
    """One half of the side of a cylinder with a sloping top; by points inside and outside of the wall."""
    m = sc.Model()
    s = m.cylinder(8, 20) - m.polyhedron([(-20, -20, 12), (20, -20, 20), (20, 20, 20), (-20, 20, 12), (-20, -20, 50), (20, -20, 50), (20, 20, 50), (-20, 20, 50)], [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)])
    f = next(f for f in s.faces if f.type == "cylinder")
    r = s.shell(1., open=[f], outward=outward)
    n = np.array(f.normal) * [1, 1, 0]
    c = np.array([0, 0, 8.])
    R = 8.5 if outward else 7.5
    assert not r.check() and (r.distances([c + R * n, c - R * n, [0, 0, -.5 if outward else .5]]).value < 0).tolist() == [False, True, True]


def test_opening_beside_a_cylinder_has_no_slivers():
    """The walls of the opening lie on the surfaces of the neighbours; as splines they once missed them by rounding, and the wall was invalid without a message."""
    m = sc.Model()
    a, b, h = 26.7997829, 26.89026429, 13.7933
    s = m.box(a, b, h) + m.cylinder(b / 2, h, origin=(0, b / 2, 0))
    top = [f for f in s.faces if f.type == "plane" and f.normal[2] > .9]
    for f in top:
        for t in (1.6166566505307849, 2.2):
            assert not s.shell(t, open=[f]).check()
