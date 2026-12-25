"""Volumes, areas and their derivatives against closed forms, and topology checks."""
import numpy as np
import pytest
import structcad as sc
from math import pi, sqrt

R = 1e-9


def dvol(s):
    """Volume and its derivatives by parameter name."""
    m = s.measure()
    return m["measure"], dict(zip(s.model.names, m["d_measure"]))


def check(s, vol, **d):
    """Compare the volume (1e-9) and the given derivatives (1e-8) with closed-form values."""
    v, g = dvol(s)
    assert v == pytest.approx(vol, rel=R)
    for k, x in d.items():
        assert g[k] == pytest.approx(x, rel=1e-8, abs=1e-8 * abs(vol)), k


def euler(s):
    """V - E + F: 2 for a solid without through holes, 0 for a torus."""
    e = s._ent()
    return len(e[2]) - len(e[1]) + len(e[0])


def test_box():
    """Volume abc, area, centroid, inertia abc (b^2 + c^2)/12, tags and Euler's formula of a box."""
    m = sc.Model(a=2, b=3, c=5)
    s = m.box(m["a"], m["b"], m["c"], origin=(1, 1, 1))
    check(s, 30, a=15, b=10, c=6)
    assert s.area == pytest.approx(62, rel=R)
    assert np.allclose(s.centroid, [2, 2.5, 3.5])
    assert len(s.faces) == 6 and euler(s) == 2
    assert {t for f in s.faces for t in f.tags} >= {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"}
    assert np.allclose(s.inertia, np.diag([30 * (9 + 25), 30 * (4 + 25), 30 * (4 + 9)]) / 12)


def test_cylinder():
    """Volume pi r^2 h, its derivatives and the area, with an oblique axis."""
    m = sc.Model(r=2, h=5)
    s = m.cylinder(m["r"], m["h"], axis=(1, 1, 0))
    check(s, 20 * pi, r=2 * pi * 2 * 5, h=4 * pi)
    assert s.area == pytest.approx(2 * pi * 4 + 2 * pi * 10, rel=R)


def test_cone_and_frustum():
    """Volume pi h (r^2 + r q + q^2)/3 and its derivatives, with the apex at either end and without it."""
    m = sc.Model(r=2, q=1, h=5)
    check(m.cone(m["r"], 0, m["h"]), pi * 4 * 5 / 3, r=2 * pi * 2 * 5 / 3, h=4 * pi / 3)
    check(m.cone(0, m["r"], m["h"]), pi * 4 * 5 / 3, r=2 * pi * 2 * 5 / 3, h=4 * pi / 3)
    check(m.cone(m["r"], m["q"], m["h"]), pi * 5 / 3 * (4 + 2 + 1), r=pi * 5 / 3 * 5, q=pi * 5 / 3 * 4, h=pi * 7 / 3)


def test_sphere():
    """Volume and area of a sphere away from the origin; the derivative of the volume is the area."""
    m = sc.Model(r=1.5)
    s = m.sphere(m["r"], (1, 2, 3))
    check(s, 4 / 3 * pi * 1.5**3, r=4 * pi * 1.5**2)
    assert s.area == pytest.approx(4 * pi * 1.5**2, rel=R)


def test_torus():
    """Volume 2 pi^2 R r^2 and its derivatives; the Euler characteristic of a torus is 0."""
    m = sc.Model(R=5, r=1)
    s = m.torus(m["R"], m["r"])
    check(s, 2 * pi**2 * 5, R=2 * pi**2, r=4 * pi**2 * 5)
    assert euler(s) == 0


def test_partial_revolve():
    """Rectangle revolved by less and by more than half a turn: Pappus's theorem, with the angle as a parameter."""
    m = sc.Model(a=1.0, r=3.0)
    s = m.rect(1, 2, origin=(m["r"], 0, 0), normal=(0, -1, 0), xdir=(1, 0, 0)).revolve(m["a"])
    check(s, 2 * 3.5, a=7, r=2)
    s = m.rect(1, 2, origin=(m["r"], 0, 0), normal=(0, -1, 0), xdir=(1, 0, 0)).revolve(m["a"] * 4)
    check(s, 2 * 3.5 * 4, a=28, r=8)


def test_revolved_spline():
    """Spline through collinear points: the revolved face has the volume of a tube."""
    m = sc.Model(r=2.0)
    p = m.spline([(m["r"], 0, 0), (m["r"], 0, 1), (m["r"], 0, 2), (m["r"], 0, 3)])
    w = m.wire(p, m.polyline([(m["r"], 0, 3), (m["r"] + 1, 0, 3), (m["r"] + 1, 0, 0), (m["r"], 0, 0)]))
    check(m.face(w).revolve(), pi * 3 * (9 - 4), r=6 * pi)


def test_loft():
    """Ruled and smooth lofts of two rectangles, and a smooth loft of four equal circles, which is a cylinder."""
    m = sc.Model(c=2.0, t=1.0, L=6.0)
    A, B = m.rect(m["c"], 1), m.rect(m["t"], 1, origin=(0, 0, m["L"]))
    check(m.loft([A, B], ruled=True), 9, c=3, t=3, L=1.5)
    check(m.loft([A, B]), 9, c=3, t=3, L=1.5)
    s = m.loft([m.disk((0, 0, 0), m["c"]), m.disk((0, 0, 1), m["c"]), m.disk((0, 0, 2), m["c"]), m.disk((0, 0, 3), m["c"])])
    check(s, 12 * pi, c=12 * pi)


def test_sweep():
    """Disk along a quarter circle: volume and its derivative by Pappus's theorem."""
    m = sc.Model(r=0.5, R=10.0)
    path = m.arc((0, 0, 0), m["R"], 0, pi / 2)
    s = m.sweep(m.disk((m["R"], 0, 0), m["r"], normal=(0, 1, 0)), path)
    v, d = dvol(s)
    assert v == pytest.approx(pi * 0.25 * 10 * pi / 2, rel=1e-5)
    assert d["r"] == pytest.approx(2 * pi * 0.5 * 10 * pi / 2, rel=1e-4)


def test_arc3_and_face():
    """Half a disk from an arc through three points: area, and volume of the prism."""
    m = sc.Model(r=1.0)
    w = m.wire(m.arc3((m["r"], 0, 0), (0, m["r"], 0), (-m["r"], 0, 0)), m.line((-m["r"], 0, 0), (m["r"], 0, 0)))
    f = m.face(w)
    assert f.area == pytest.approx(pi / 2, rel=R)
    check(f.extrude(2), pi, r=2 * pi)


def test_transforms():
    """A rotation and a reflection keep the volume of a drilled box; a scale factor k multiplies it by k^3."""
    m = sc.Model(a=0.3, k=2.0)
    b = m.box(1, 2, 3) - m.cylinder(0.3, 3, origin=(0.5, 0.5, 0))
    v = 6 - pi * 0.09 * 3
    check(b.rotate(m["a"], axis=(1, 1, 1)), v, a=0)
    check(b.mirror((1, 0, 0)), v)
    check(b.scale(m["k"]), 8 * v, k=12 * v)


def test_rebuild():
    """A rebuilt shape has the closed-form volume of the new parameters, and the original one is unchanged."""
    m = sc.Model(a=2, r=0.5)
    s = m.box(m["a"], 2, 1) - m.cylinder(m["r"], 1, origin=(m["a"] / 2, 1, 0))
    t = s.rebuild(a=4, r=0.25)
    assert s.volume == pytest.approx(4 - pi * 0.25, rel=R)
    assert t.volume == pytest.approx(8 - pi * 0.0625, rel=R)
    assert t.model.values == {"a": 4.0, "r": 0.25}


def test_errors():
    """Invalid input raises an error: negative radius, open wire, extrusion by zero, outline that is not planar."""
    m = sc.Model()
    for f in (lambda: m.circle((0, 0, 0), -1), lambda: m.face(m.line((0, 0, 0), (1, 0, 0))), lambda: m.rect(1, 1).extrude(0),
              lambda: m.face(m.polyline([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 1)], True))):
        with pytest.raises((ValueError, RuntimeError)):
            f()


def test_expressions_of_points():
    """Coordinates of vertices and of points on edges define further geometry, with the right derivatives."""
    m = sc.Model(a=2.0, r=0.5)
    b = m.box(m["a"], 3, 1) - m.cylinder(m["r"], 1, origin=(m["a"] / 2, 0, 0))
    v = max(b.vertices, key=lambda v: (v.point[2], -v.point[1], v.point[0])).expr                 # (a, 0, 1)
    e = [e for e in b.edges if e.type == "circle" and e.midpoint[2] > 0.5][0].expr(0.5)          # (a/2, r, 1)
    s = m.line(v, e)
    L = sqrt(1.0 + 0.25)
    assert s.length == pytest.approx(L, rel=1e-12)
    assert s.measure()["d_measure"] == pytest.approx([0.5 / L, 0.5 / L], rel=1e-9)


@pytest.mark.parametrize("far", [1e2, 1e4, 1e6])
def test_measures_far_from_the_origin(far):
    """The inertia about the centroid keeps its digits, up to the rounding of the coordinates."""
    m = sc.Model()
    a, h = m.param("a", .7), m.param("h", 3.)
    d = (far, -.4 * far, .3 * far)
    I = np.diag([a.value**2 / 4 + h.value**2 / 12] * 2 + [a.value**2 / 2]) * np.pi * a.value**2 * h.value
    s = m.cylinder(a, h, origin=d)
    assert s.volume == pytest.approx(np.pi * a.value**2 * h.value, rel=1e-15 * far + 1e-14)
    assert s.inertia == pytest.approx(I, abs=1e-14 * far + 1e-13)
    q = s.measure()
    assert q["centroid"] == pytest.approx(np.array(d) + (0, 0, 1.5), rel=1e-15)
    assert q["moments"] == pytest.approx(np.outer(q["centroid"], q["centroid"]) * s.volume + np.trace(I) / 2 * np.eye(3) - I, rel=1e-14)
    assert q["d_measure"] == pytest.approx([2 * np.pi * a.value * h.value, np.pi * a.value**2], rel=1e-15 * far + 1e-13)
    assert q["d_centroid"] == pytest.approx(np.array([[0, 0], [0, 0], [0, .5]]), abs=1e-14 * far)


def test_area_of_a_sharp_nose():
    """Panels are divided only where the integrand is difficult: this skin was wrong by 4e-9. Reference: Gauss rules on the spline patch, see test_splines.py."""
    from test_splines import skin, wing
    m = sc.Model(c=1., t=.08)
    for f in skin(m, wing(m)).faces:
        s = f.spline()
        assert f.area == pytest.approx(s.measure(20, *s.grid((12, 1)))[0][0], rel=2e-14)


def test_booleans_with_an_empty_shape():
    m = sc.Model(a=1.)
    b = m.box(1, 1, m["a"])
    e = b & m.box(1, 1, 1, origin=(5, 0, 0))
    assert e.volume == 0 and not e.faces
    for s in (b & e, e & b, e - b, e + e, e - e):
        assert s.volume == 0 and not s.faces
    for s in (b - e, b + e, e + b, b.fragment(e), e.fragment(b)):
        assert s.volume == pytest.approx(1, abs=1e-15) and len(s.faces) == 6
        assert s.measure()["d_measure"] == pytest.approx([1.])
    with pytest.raises(ValueError, match="the shape is empty"):
        e.bbox


def test_crossing_thin_notches():
    """A notch as wide as the step that looks where an intersection line begins: a line was drawn through the gap. Reference: inclusion and exclusion."""
    from itertools import combinations
    for cuts in ([(.027, 1.0376, -.2992, 4.9619), (.0188, .7448, .0091, 3.615), (.0032, .9353, .186, 5.1665)], [(.004, .6, .1 * k - .2, 1.3 * k) for k in range(5)]):
        m = sc.Model()
        c = m.cylinder(.7, 1.4).translate(0, 0, -.7)
        T = [m.polygon([(-w, 0, 0), (w, 0, 0), (0, 0, d)]).extrude((0, 3, 0)).translate(0, -1.5, -.71).rotate(a, axis=(0, 1, 0)).rotate(b) for w, d, a, b in cuts]
        s, v = c, c.volume
        for t in T:
            s = s - t
        for k in range(1, len(T) + 1):
            for q in combinations(T, k):
                x = c
                for t in q:
                    x = x & t
                v += (-1)**k * x.volume
        assert s.volume == pytest.approx(v, abs=1e-12)


def test_boxes_contain_the_faces_and_touch_them():
    """Turned primitives and their cuts: points of fine triangles lie in the box of each face, and come near all its sides."""
    from structcad import _core
    g = np.random.default_rng(3)
    for i in range(12):
        m = sc.Model()
        ax = tuple(g.normal(size=3))
        for s in (m.sphere(1.), m.torus(1.2, .4, axis=ax), m.cylinder(.6, 1.4, axis=ax), m.cone(.9, .2, 1.3, axis=ax), m.cone(.9, 0, 1.1, axis=ax)):
            for q in (s, s - m.box(2, 2, 2, origin=tuple(g.uniform(-.6, .2, 3)))):
                T = q.tessellate(1e-4)
                for f, t, v, _ in T.faces:
                    lo, hi = (np.array(x) for x in m._m.bbox(_core.Body.of([f], [], [])))
                    X = T.nodes[v]
                    assert (X >= lo - 1e-9).all() and (X <= hi + 1e-9).all()
                    assert max(np.abs(X.min(0) - lo).max(), np.abs(X.max(0) - hi).max()) < 6e-3


def test_cone_with_a_radius_that_is_zero_now():
    """The tip becomes a face for any other value: the derivative is not valid, and this is said."""
    m = sc.Model(r=0.)
    with pytest.warns(sc.DegenerateTopologyWarning, match="tip"):
        s = m.cone(1, m["r"], 2)
    assert abs(s.volume - np.pi * 2 / 3) < 1e-12
