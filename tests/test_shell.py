import pytest
import structcad as sc
from math import pi, sqrt
from test_shapes import check
from test_mesh import gradcheck


def top(f):
    return all(abs(e.midpoint[2] - 3) < 1e-9 for e in f.edges)


def test_offset_box():
    m = sc.Model(d=0.2, a=2.0)
    check(m.box(m["a"], 3, 4).offset(m["d"]), 2.4 * 3.4 * 4.4, a=3.4 * 4.4, d=2 * (3.4 * 4.4 + 2.4 * 4.4 + 2.4 * 3.4))


def test_open_box():
    m = sc.Model(a=4.0, t=0.1)
    s = m.box(m["a"], 5, 3).shell(m["t"], top)
    check(s, 60 - 3.8 * 4.8 * 2.9, a=15 - 4.8 * 2.9, t=2 * 4.8 * 2.9 + 2 * 3.8 * 2.9 + 3.8 * 4.8)
    assert len(s.solids) == 1 and len(s.faces) == 11
    gradcheck(s.mesh(0.6))
    check(s.rebuild(t=0.2), 60 - 3.6 * 4.6 * 2.8)


def test_closed_cavity():
    m = sc.Model(r=1.0, t=0.1)
    check(m.sphere(m["r"]).shell(m["t"]), 4 / 3 * pi * (1 - 0.9**3), r=4 * pi * (1 - 0.81), t=4 * pi * 0.81)
    check(m.torus(3, m["r"]).shell(m["t"]), 6 * pi**2 * (1 - 0.81), t=6 * pi**2 * 1.8)


def test_tube_and_cup():
    m = sc.Model(r=1.0, h=3.0, t=0.1)
    c = m.cylinder(m["r"], m["h"])
    check(c.shell(m["t"], lambda f: f.type == "plane"), pi * 3 * (1 - 0.81), r=2 * pi * 3 * 0.1, h=pi * 0.19, t=2 * pi * 3 * 0.9)
    check(c.shell(m["t"], top), 3 * pi - pi * 0.81 * 2.9, h=pi * 0.19, t=2 * pi * 0.9 * 2.9 + pi * 0.81)
    check(c.shell(m["t"], top, outward=True), pi * 1.21 * 3.1 - 3 * pi, h=pi * 0.21)


def test_cones():
    m = sc.Model(t=0.1)
    k = m.cone(2, 1, 3)
    q = 0.1 * sqrt(1 + 1 / 9)                              # radial wall thickness
    V = lambda r, R, h: pi * h / 3 * (r * r + r * R + R * R)
    check(k.shell(m["t"], lambda f: f.type == "plane"), V(1, 2, 3) - V(1 - q, 2 - q, 3))
    s = sqrt(1 + 4 / 9)                                    # full cone: the inner cone is similar, with its apex lower
    h = 3 - 0.1 - 0.1 * s / (2 / 3)
    check(m.cone(2, 0, 3).shell(m["t"]), 4 * pi - pi / 3 * (2 / 3 * h)**2 * h)


def test_after_fillet_and_boolean():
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
    lambda m: (m.box(4, 5, 3) - m.cylinder(0.5, 3, origin=(0.8, 2, 0))).shell(0.2),             # hole wall meets the outer wall
    lambda m: (m.box(4, 5, 3) - m.cylinder(0.5, 3, origin=(0.8, 2, 0))).shell(0.2, top),
    lambda m: (m.box(8, 5, 3) - m.box(0.3, 4, 3, origin=(4, 0, 0))).offset(0.2),                # slot closes
])
def test_too_thick_is_refused(make):
    with pytest.raises(ValueError, match="offset"):
        make(sc.Model())
