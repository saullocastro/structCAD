"""Chamfers. Volumes from the definition without a CAD kernel: verification/reference/chamfers.py; OCCT: verification/occt/chamfer_occ.py."""
import numpy as np
import pytest
import structcad as sc
from math import cos, pi, sin, tan
from test_fillet import LOOP, drafted, rebuild_check
from test_mesh import gradcheck

curved = lambda e: e.type not in ("line", "circle")
near = lambda a, b: abs(a - b) < 1e-9
at = lambda z: lambda e: near(e.midpoint[2], z) and near(e.point_at(0.)[2], z)
flat = lambda f: abs(f.normal[2]) > .99


def test_corners_of_a_box():
    """Edges only, rim (chamfers meet in pairs) and all edges (three meet: the plane through the contact points cuts the corner)."""
    m = sc.Model(d=0.3)
    b = m.box(2, 3, 4)
    d = 0.3
    s = b.chamfer(m["d"], at(4))
    assert len(s.faces) == 10 and s.volume == pytest.approx(24 - 5 * d * d + 4 * d**3 / 3, rel=1e-13)
    s = b.chamfer(m["d"])                         # a corner cube keeps d^3 / 6; the straight parts end d before the corners
    assert len(s.faces) == 26 and s.volume == pytest.approx(24 - 18 * d * d + 8 * 2 / 3 * d**3, rel=1e-13)
    assert s.measure()["d_measure"][0] == pytest.approx(-36 * d + 16 * d * d, rel=1e-12)
    assert all(f.type == "plane" for f in s.faces) and len(s.faces_with("chamfer")) == 20
    M = s.mesh(0.7)
    assert M.measure() == pytest.approx(s.volume, rel=1e-12)
    gradcheck(M)


def test_two_distances_and_angle():
    m = sc.Model(a=0.3, b=0.2, w=0.5)
    s = m.box(2, 3, 4)
    e = lambda e: near(e.midpoint[1], 0) and near(e.midpoint[2], 4)
    p, q = s.chamfer(m["a"], e, length2=m["b"], on=flat), s.chamfer(m["a"], e, angle=m["w"], on="zmax")
    assert p.volume == pytest.approx(24 - .3 * .2, rel=1e-13) and q.volume == pytest.approx(24 - .09 * tan(.5), rel=1e-13)
    # measured on the top: the new edge there lies at y = a
    for t, y, z in ((p, .3, .2), (q, .3, .3 * tan(.5))):
        c = [v.point for v in t.faces_with("chamfer")[0].edges[0].vertices + t.faces_with("chamfer")[0].edges[2].vertices]
        assert any(near(x[1], y) and near(x[2], 4) for x in c) and any(near(x[1], 0) and near(x[2], 4 - z) for x in c)
    rebuild_check(p), rebuild_check(q)
    r = s.chamfer(m["a"], at(4), length2=m["b"], on=flat)
    assert r.volume == pytest.approx(24 - .06 * 5 + 4 * .3 * .3 * .2 / 3, rel=1e-13)


def test_rim_with_an_inner_corner():
    """The section d - t below the top is the L moved inwards by t: area A - L t + (5 - 1) t^2."""
    m = sc.Model(d=0.2, w=.6)
    b = m.polygon([(0, 0, 0), (4, 0, 0), (4, m["w"], 0), (1.5, m["w"], 0), (1.5, 3, 0), (0, 3, 0)]).extrude(1)
    s = b.chamfer(m["d"], at(1))
    assert len(s.faces) == 14 and s.volume == pytest.approx(b.volume - 14 * .04 / 2 + 4 * .008 / 3, rel=1e-13)
    rebuild_check(s)


def test_circles_are_exact():
    """Cones and planes, Pappus: the area d1 d2 / 2 turns with its centroid."""
    m = sc.Model(d=0.2, R=1.0)
    b = m.box(4, 4, 1, origin=(-2, -2, 0)) + m.cylinder(m["R"], 2, origin=(0, 0, 1))
    c = b.chamfer(m["d"], lambda e: e.type == "circle" and near(e.midpoint[2], 1), length2=.1, on=lambda f: f.type == "plane")
    assert [f.type for f in c.faces_with("chamfer")] == ["cone", "cone"]
    assert c.volume - b.volume == pytest.approx(2 * pi * (1 + .2 / 3) * .01, rel=1e-9)
    rebuild_check(c)
    # the exact cone is only used if the axes agree for all parameter values
    m = sc.Model(e=0.0, d=.2)
    s = m.cylinder(1, 3, origin=(0, 0, -1)) - m.box(4, 4, 4, origin=(-2, -2, 1)).rotate(m["e"], axis=(1, 0, 0), origin=(0, 0, 1))
    c = s.chamfer(m["d"], lambda e: e.midpoint[2] > .9 and e.point_at(0.)[2] > .9)
    assert {f.type for f in c.faces_with("chamfer")} == {"nurbs"}
    assert s.volume - c.volume == pytest.approx(2 * pi * (1 - .2 / 3) * .02, rel=1e-7)


def tee(m, xdir=None):
    return m.cylinder(1, 6, origin=(0, 0, -3), xdir=xdir) + m.cylinder(m["R"], 3, axis=(1, 0, 0))


@pytest.mark.parametrize("turn", [0., .3])
def test_definition_on_curved_faces(turn):
    """The contact points lie in the plane normal to the edge, at the given distance; the seam of the shaft can be anywhere."""
    m = sc.Model(d=0.15, R=0.6)
    s = tee(m, (cos(turn), sin(turn), 0)).chamfer(m["d"], curved)
    F = s.faces_with("chamfer")
    w = np.linspace(0, 2 * pi, 4001)
    G = np.c_[np.sqrt(1 - .36 * np.cos(w)**2), .6 * np.cos(w), .6 * np.sin(w)]
    for f in F:
        for e in f.edges:
            if e.type != "nurbs":
                continue
            for x in (0., .2, .45, .8):
                P = np.array(e.point_at(x))
                assert min(abs(np.hypot(P[0], P[1]) - 1), abs(np.hypot(P[1], P[2]) - .6)) < 1e-9        # on one of the pipes
                a = w[np.linalg.norm(G - P, axis=1).argmin()]
                for _ in range(20):               # nearest point of the edge: there the distance is stationary, so P lies in the normal plane
                    g = lambda a: np.array([np.sqrt(1 - .36 * np.cos(a)**2), .6 * np.cos(a), .6 * np.sin(a)])
                    h = 1e-4
                    r = lambda a: np.sum((g(a) - P)**2)
                    a -= (r(a + h) - r(a - h)) / 2 * h / (r(a + h) - 2 * r(a) + r(a - h))
                assert np.linalg.norm(g(a) - P) == pytest.approx(.15, abs=1e-8)
    rebuild_check(s)
    gradcheck(s.mesh(0.4))


def test_curvature_jump_at_a_seam():
    """A pipe across the line where a flat side passes into a rounded corner: the contact curve bends there."""
    m = sc.Model(d=0.1, y=.9)
    b = m.box(4, 3, 3).fillet(1., lambda e: near(e.midpoint[2], 1.5) and near(e.midpoint[0] + e.midpoint[1], 0))
    s = b + m.cylinder(.4, 2, axis=(-1, -.2, .1), origin=(1.4, m["y"], 1.5))
    c = s.chamfer(m["d"], lambda e: curved(e) and e.midpoint[0] < 1.3)
    assert c.volume > s.volume
    rebuild_check(c, rel=2e-6)
    gradcheck(c.mesh(.4), tol=1e-5)


def test_smooth_chain():
    """Rim of a box with rounded corners: planes and cones."""
    m = sc.Model(d=0.1)
    s = m.box(4, 3, 2).fillet(0.5, lambda e: near(e.midpoint[2], 1))
    c = s.chamfer(m["d"], lambda e: near(e.midpoint[1], 0) and near(e.midpoint[2], 2))
    assert sorted(f.type for f in c.faces_with("chamfer")) == ["cone"] * 4 + ["plane"] * 4
    assert s.volume - c.volume == pytest.approx(.005 * (2 * 5 + 2 * pi * (.5 - .1 / 3)), rel=1e-9)


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
def test_spline_faces_and_scale(k):
    """Rim of a convex spline plate: d^2 / 2 per length less the turning, V = L d^2 / 2 - 2 pi d^3 / 6."""
    m = sc.Model(d=.15 * k)
    b = m.face(m.spline([tuple(k * x for x in p) for p in LOOP], closed=True))
    L = sum(e.length for e in b.edges)
    s = b.extrude(k).chamfer(m["d"], lambda e: e.midpoint[2] > .9 * k and e.point_at(0.)[2] > .9 * k)
    d = .15 * k
    assert (b.area * k - s.volume) / k**3 == pytest.approx((L * d * d / 2 - pi * d**3 / 3) / k**3, abs=2e-9)
    assert s.measure()["d_measure"][0] == pytest.approx(-L * d + pi * d * d, rel=1e-7)


@pytest.mark.parametrize("a", [0.2, 0.0, -0.2])
@pytest.mark.parametrize("rim", [True, False])
def test_drafted_corners(rim, a):
    """Rim and foot of a drafted boss: the chamfers reach the sharp edges at different points unless a = 0."""
    def make(a, d=.05):
        m = sc.Model(d=d, a=a)
        s = drafted(m, m["a"]) if rim else m.box(4, 4, 1, origin=(-2, -2, -1)) + drafted(m, m["a"])
        z = 1 if rim else 0
        return s.chamfer(m["d"], lambda e: at(z)(e) and -.1 < e.midpoint[0] < 1.3 and -.1 < e.midpoint[1] < .9)
    s = make(a)
    assert len(s.faces) == (10 if rim else 15)
    d = s.measure()["d_measure"]
    assert d[1] == pytest.approx((make(a + 4e-3).volume - make(a - 4e-3).volume) / 8e-3, rel=1e-6)
    assert d[0] == pytest.approx((make(a, 0.0502).volume - make(a, 0.0498).volume) / 4e-4, rel=2e-6)


def test_corners_between_curved_faces():
    """Half a disk with all edges chamfered: planes, cones and cylinders' lines meet in four corners."""
    m = sc.Model(R=2.0, d=0.2)
    R = m["R"]
    s = m.face(m.wire(m.arc(R, 0, pi, (0, 0, 0)), m.line((-R, 0, 0), (R, 0, 0)))).extrude(1).chamfer(m["d"])
    assert len(s.faces) == 14
    rebuild_check(s)
    gradcheck(s.mesh(.5))


def test_refused():
    m = sc.Model()
    b = m.box(4, 3, 1)
    e = lambda e: near(e.midpoint[1], 0) and near(e.midpoint[2], 1)
    for match, f in {
        "positive": lambda: b.chamfer(-.1, e),
        "not both": lambda: b.chamfer(.1, e, length2=.1, angle=.1, on=flat),
        "on=": lambda: b.chamfer(.1, e, length2=.2),
        "exactly one": lambda: b.chamfer(.1, e, length2=.2, on=lambda f: f.normal[0]**2 > .9),
        "too large": lambda: b.chamfer(1.5, e),
        "does not reach": lambda: b.chamfer(.1, e, angle=1.6, on=flat),
        "already tangent": lambda: (lambda s: s.chamfer(.05, [e for e in s.edges if near(e.midpoint[1], .2)]))(b.fillet(.2, e)),
        "convex and concave": lambda: m.polygon([(0, 0, 0), (4, 0, 0), (4, 1, 0), (1, 1, 0), (1, 3, 0), (0, 3, 0)]).extrude(1).chamfer(.1, lambda e: near(e.midpoint[0], 1) and (near(e.midpoint[1], 1) or near(e.midpoint[2], 1))),
        "too large|path": lambda: tee(sc.Model(R=.6)).chamfer(2.5, curved),
    }.items():
        with pytest.raises(ValueError, match=match):
            f()
