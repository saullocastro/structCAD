"""Sections close to an end, joints of lofts between closed splines, smooth edges, sheets from faces, elliptical arcs, trimmed closed wires, stringers, reading files."""
import math
import numpy as np
import pytest
import structcad as sc
from structcad.structural import cut_section, rib_spar_grid

NEAR = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7]


def slope(shape, name, h=1e-6):
    """Exact derivative of the measure with respect to a parameter, and the central difference of rebuilt shapes."""
    m, k = shape.model, shape.model.names.index(name)
    x = m.values[name]
    f = [float(shape.rebuild(**{name: x + s * h}).measure()["measure"]) for s in (1, -1)]
    return float(shape.measure()["d_measure"][k]), (f[0] - f[1]) / (2 * h)


# ---------------------------------------------------------------------------------------------------- sections close to an end
def foil(m, z, c):
    t = np.linspace(0, 1, 9)
    up, low = ([(c * s, k * c * np.sqrt(s) * (1 - s) * 1.5, z) for s in q] for k, q in ((.12, t), (-.08, t[::-1])))
    return m.face(m.wire(m.spline(up), m.spline(low)))


@pytest.mark.parametrize("d", NEAR)
@pytest.mark.parametrize("cut", [cut_section, lambda s, p, n: s.section((p, n))])
def test_a_section_next_to_an_end(cut, d):
    m = sc.Model()
    s = m.loft([foil(m, 0, 50), foil(m, 55, 45), foil(m, 110, 40)])
    for z, end in ((d, "start"), (110 - d, "end")):
        a = s.faces_with(end)[0].area
        assert cut(s, (0, 0, z), (0, 0, 1)).area == pytest.approx(a, rel=5e-3 * d + 1e-6)            # the area changes by 0.4 % per unit of length
    c = m.cylinder(5, 110)
    assert cut(c, (5 - d, 0, 0), (1, 0, 0)).area == pytest.approx(2 * math.sqrt(10 * d - d * d) * 110, rel=1e-5)
    assert cut(m.sphere(50), (50 - d, 0, 0), (1, 0, 0)).area == pytest.approx(math.pi * (100 * d - d * d), rel=1e-5)
    assert cut(m.box(3, 4, 110), (3 - d, 0, 0), (1, 0, 0)).area == pytest.approx(440)


def test_a_section_next_to_an_end_has_derivatives():
    m = sc.Model(d=1e-5)
    s = cut_section(m.sphere(50), (50 - m["d"], 0, 0), (1, 0, 0))
    assert float(s.measure()["d_measure"][0]) == pytest.approx(math.pi * (100 - 2e-5), rel=1e-6)


def test_a_plane_beside_the_solid_is_refused():
    m = sc.Model()
    for x in (5, 5 + 1e-6, 7):
        with pytest.raises(ValueError):
            cut_section(m.cylinder(5, 110), (x, 0, 0), (1, 0, 0))
    assert m._m.tol == 1e-7


# ---------------------------------------------------------------------------------------------------- closed splines
def ring(m, z, c, a=1.0):
    t = np.linspace(0, 2 * np.pi, 12)[:-1]
    return m.face(m.spline([(c * a * (1 + .25 * np.cos(x) + .12 * z * np.sin(2 * x)) * np.cos(x - .3 * z), .5 * c * (1 + .25 * np.cos(x) + .12 * np.sin(2 * x)) * np.sin(x), z) for x in t], closed=True))


@pytest.mark.parametrize("ruled", [False, True])
@pytest.mark.parametrize("moving", [False, True])
def test_a_loft_between_closed_splines_is_smooth_at_its_joints(ruled, moving):
    m = sc.Model(a=1.0)
    a = m["a"] if moving else 1.0
    s = m.loft([ring(m, 0, 1, a), ring(m, 1, 1.5, a), ring(m, 2.2, 1.1, a)], ruled=ruled)
    if not ruled:
        joints = [e for e in s.edges if abs(e.at(0)[2] - e.at(1)[2]) > .1]
        assert joints and max(e.angle for e in joints) < 1e-9 and all(e.smooth for e in joints)
    f = s.fillet(.03, lambda e: not e.smooth and abs(e.midpoint[2] - 2.2) < 1e-6)
    assert 0 < s.volume - f.volume < .01


def test_a_closed_spline_goes_through_its_points():
    m = sc.Model(y=2.0)
    P = [(0, 0, 0), (2, -.5, 0), (3, m["y"], 0), (1, 3, 0), (0, 1, 0)]
    w = m.spline(P, closed=True)
    for p in P:
        assert w.distance(tuple(float(getattr(c, "value", c)) for c in p)).value < 1e-9
    exact, fd = slope(m.face(w), "y")
    assert exact == pytest.approx(fd, rel=1e-7)


# ---------------------------------------------------------------------------------------------------- edges and faces
def test_angles_at_edges():
    m = sc.Model()
    b = m.box(2, 1, 1)
    assert all(e.angle == pytest.approx(math.pi / 2) and not e.smooth for e in b.edges)
    w = m.wedge(2, 1, 1, top=1)                                           # one inclined face
    assert sorted({round(e.angle, 6) for e in w.edges}) == sorted({round(x, 6) for x in (math.pi / 2, math.atan2(1, 1), math.pi - math.atan2(1, 1))})
    L = b.fuse(m.box(1, 1, 1, origin=(0, 0, 1)))                          # a concave edge counts like a convex one
    assert max(abs(e.angle - math.pi / 2) for e in L.edges if e.angle > 1e-9) < 1e-12
    assert all(e.smooth == (abs(e.tangent()[2]) > .5) for e in m.cylinder(1, 2).edges)
    assert [e.angle for e in m.rect(1, 1).edges] == [None] * 4 and not m.rect(1, 1).edges[0].smooth
    with pytest.raises(ValueError, match="Shape.edges"):
        b.faces[0].edges[0].smooth


def test_faces_as_a_sheet():
    m = sc.Model(r=2.0)
    hollow = m.box(6, 6, 6).cut(m.cylinder(m["r"], 6, origin=(3, 3, 0)))
    wall = hollow.sheet(lambda f: f.type == "cylinder")
    assert wall.dim == 2 and wall.area == pytest.approx(4 * math.pi * 6)
    for f in wall.faces:                                                  # out of the material: towards the axis
        assert np.dot(f.normal, np.subtract((3, 3, 0), f.center)[:3] * (1, 1, 0)) > 0
    exact, fd = slope(wall, "r")
    assert exact == pytest.approx(12 * math.pi) and fd == pytest.approx(exact, rel=1e-7)
    assert hollow.sheet().area == pytest.approx(hollow.area)
    with pytest.raises(ValueError, match="no faces selected"):
        hollow.sheet("nothing")


def test_tags_of_the_user_come_first():
    m = sc.Model()
    s = m.rect(1, 1).extrude(2).tag("web")
    assert all(f.tags[0] == "web" for f in s.faces)
    s.faces_with("end")[0].tag("cap")
    assert s.faces_with("end")[0].tags[:2] == ["web", "cap"]


# ---------------------------------------------------------------------------------------------------- ellipses
@pytest.mark.parametrize("a, b", [(2, 1), (1, 3), (1e-3, 4e-3), (2e3, 1e3)])
def test_elliptical_arc(a, b):
    m = sc.Model(a=float(a), b=float(b), s=.3, t=2.0)
    for t0, t1 in ((.3, 2.0), (2.0, .3), (-1.0, 4.0)):
        w = m.ellipse_arc((0, 0, 0), a, b, t0, t1)
        P = [q.point for q in w.vertices]
        for t in (t0, t1):
            assert min(math.dist(p, (a * math.cos(t), b * math.sin(t), 0)) for p in P) < 1e-12 * (a + b)
        from scipy.integrate import quad
        assert w.length == pytest.approx(quad(lambda t: math.hypot(a * math.sin(t), b * math.cos(t)), min(t0, t1), max(t0, t1), epsabs=0, epsrel=1e-12)[0], rel=1e-9)
    w = m.ellipse_arc((0, 0, 0), m["a"], m["b"], m["s"], m["t"])
    f = m.face(m.wire(w, m.polyline([w.vertices[-1].expr, (0, 0, 0), w.vertices[0].expr])))
    v = f.measure()                                                       # sector: a b (t - s) / 2
    assert float(v["measure"]) == pytest.approx(a * b * .85) and np.allclose(v["d_measure"], [b * .85, a * .85, -a * b / 2, a * b / 2], rtol=1e-9)
    for th in (.4, 1.7, -2.0, 3.1):
        p = m.ellipse_arc((0, 0, 0), a, b, th, th + 1, polar=True).vertices[0].point
        assert math.remainder(math.atan2(p[1], p[0]) - th, 2 * math.pi) == pytest.approx(0, abs=1e-12)
    assert w.rebuild(t=1.0).length < w.length


def test_elliptical_arcs_that_are_refused():
    m = sc.Model()
    for q in ((1, 2, 0, 0), (1, 2, 0, 7), (0, 1, 0, 1), (1, -1, 0, 1)):
        with pytest.raises(ValueError):
            m.ellipse_arc((0, 0, 0), *q)


def test_trim_a_closed_wire():
    m = sc.Model(y=.5)
    e = m.ellipse((0, 0, 0), 2, 1)
    w = e.trim(end=m.line((-3, m["y"], 0), (0, m["y"], 0)))                # up to the crossing at the left
    t = math.pi - math.asin(.5)
    assert w.length == pytest.approx(m.ellipse_arc((0, 0, 0), 2, 1, 0, t).length, rel=1e-9)
    assert float(w.measure()["d_measure"][0]) == pytest.approx(-math.hypot(2 * math.sin(t), math.cos(t)) / math.sqrt(1 - .25), rel=1e-7)
    assert m.circle((0, 0, 0), 1).trim(start=1, end=1).length == pytest.approx(2 * math.pi - 2)
    assert e.trim(start=1).length == pytest.approx(e.length - 1)          # e itself is unchanged
    with pytest.raises(ValueError, match="corner at its first point"):
        m.polyline([(0, 0, 0), (4, 0, 0), (4, 2, 0), (0, 2, 0)], closed=True).trim(start=1)
    assert m.circle((0, 0, 0), 1).trim(end=m.line((-2, 0, 0), (-.5, 0, 0))).rebuild(y=.2).length == pytest.approx(math.pi)


# ---------------------------------------------------------------------------------------------------- stringers
def test_stringers():
    m = sc.Model(h=.1, x=.5)
    box = m.box(4, 2, .5)
    top = lambda f: abs(f.normal[2]) > .5
    s = rib_spar_grid(box, ribs=[((1, 0, 0), (1, 0, 0))], stringers=[((0, m["x"], 0), (0, 1, 0), m["h"]), ((0, 1.5, 0), (0, 1, 0), {"zmin": .2})], skin=top)
    area = lambda t: sum(f.area for f in s.faces_with(t))
    assert area("stringer:0") == pytest.approx(.8) and area("stringer:1") == pytest.approx(.8) and area("stringer") == pytest.approx(1.6)
    assert area("skin") == pytest.approx(16)
    exact, fd = slope(s, "h")
    assert exact == pytest.approx(8) and fd == pytest.approx(8, rel=1e-6)
    core = m.box(4, 2, .3, origin=(0, 0, .1))
    assert sum(f.area for f in rib_spar_grid(box, stringers=[((0, 1, 0), (0, 1, 0), core)], skin=top).faces_with("stringer")) == pytest.approx(.8)
    for h, text in ((0, "must be positive"), (.3, "run into each other"), (.7, "reaches through"), ({"no": .1}, "does not meet the skin on a face with the tag 'no'")):
        with pytest.raises(ValueError, match=text):
            rib_spar_grid(box, stringers=[((0, 1, 0), (0, 1, 0), h)], skin=top)


def test_read_functions(tmp_path):
    s = sc.Model().cylinder(1, 2)
    for ext, read in (("step", sc.read_step), ("igs", sc.read_iges)):
        s.export(tmp_path / f"a.{ext}")
        assert read(tmp_path / f"a.{ext}").volume == pytest.approx(s.volume)
    assert sc.read_step(tmp_path / "a.step", units="cm").volume == pytest.approx(s.volume / 1000)
    with pytest.raises(ValueError):
        sc.read_step(tmp_path / "a.step", units="mile")


@pytest.mark.parametrize("ruled", [False, True])
@pytest.mark.parametrize("a", [1.0, 1.07])
def test_derivatives_of_a_loft_whose_joints_are_moved(a, ruled):
    """At a = 1 the shares of the two parts of both splines are equal, but only there."""
    m = sc.Model(a=a)
    P = [(2, 0), (0, 1), (-2, 0), (0, -1), (1.5, -.8)]
    low = [(x * (m["a"] if i == 1 else 1) + (0 if i != 1 else m["a"] - 1), y * (m["a"] if i == 1 else 1), 0) for i, (x, y) in enumerate(P)]
    s = m.loft([m.face(m.spline(q, closed=True)) for q in (low, [(1.2 * x, 1.2 * y, 1.5) for x, y in P], [(x, y, 3) for x, y in P])], ruled=ruled)
    exact, fd = slope(s, "a", h=1e-4)
    assert exact == pytest.approx(fd, rel=1e-6)
    assert ruled or max(e.angle for e in s.edges if abs(e.at(0)[2] - e.at(1)[2]) > .1) < 1e-9


def test_circles_and_closed_splines_in_one_loft():
    m = sc.Model(r=1.0)
    s = m.loft([m.disk((0, 0, 0), m["r"]), ring(m, 1, 1.5), m.disk((0, 0, 2), .8)])
    exact, fd = slope(s, "r", h=1e-4)                                     # the joints are not smooth here: the weights of the circle
    assert exact == pytest.approx(fd, rel=1e-6)


@pytest.mark.parametrize("d", NEAR[:-1])
def test_a_section_beside_an_end_is_not_the_end_itself(d):
    """Within the tolerance of the Boolean operation the edges of the end took the place of those of the section, with their derivatives. A cone shows it."""
    m = sc.Model(d=d)
    c = cut_section(m.cone(20, 10, 110), (0, 0, 110 - m["d"]), (0, 0, 1)).measure()
    r = 10 + d / 11
    assert abs(float(c["measure"]) / (math.pi * r * r) - 1) < 1e-12
    assert abs(float(c["d_measure"][0]) / (2 * math.pi * r / 11) - 1) < 1e-9
