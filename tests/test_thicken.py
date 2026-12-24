"""Sheets thickened to solids, against closed-form volumes and derivatives."""
import numpy as np
import pytest
import structcad as sc
from math import pi, sin, cos, sqrt
from test_shapes import check
from test_mesh import gradcheck


@pytest.mark.parametrize("side", ["mid", "above", "below"])
def test_plate_with_hole(side):
    """Flat plate with a hole: volume = area times thickness, position of the solid for each side, tags of the walls."""
    m = sc.Model(a=4.0, r=0.5, t=0.1)
    s = (m.rect(m["a"], 3) - m.disk((2, 1.5, 0), m["r"])).thicken(m["t"], side)
    check(s, 0.1 * (12 - pi / 4), a=0.3, r=-0.1 * pi, t=12 - pi / 4)
    z = [e.midpoint[2] for e in s.edges]
    assert (min(z), max(z)) == pytest.approx({"mid": (-0.05, 0.05), "above": (0, 0.1), "below": (-0.1, 0)}[side], abs=1e-9)
    assert len(s.faces_with("side")) == 6


def test_tube():
    """Cylinder surface: exact for the mid-surface, difference of two cylinders for the other sides; gradient of the mesh."""
    m = sc.Model(r=1.0, h=3.0, t=0.1)
    c = m.circle((0, 0, 0), m["r"]).extrude(m["h"])
    s = c.thicken(m["t"])
    check(s, 2 * pi * 3 * 0.1, r=2 * pi * 0.3, h=2 * pi * 0.1, t=6 * pi)
    gradcheck(s.mesh(0.5))
    v = sorted(c.thicken(m["t"], k).volume for k in ("above", "below"))
    assert v == pytest.approx([3 * pi * (1 - 0.81), 3 * pi * (1.21 - 1)])


def test_folded_strip():
    """L, Z and oblique folds: constant thickness with sharp mitres."""
    m = sc.Model(a=2.0, b=1.5, t=0.1)
    L = m.polyline([(0, 0, 0), (m["a"], 0, 0), (m["a"], m["b"], 0)]).extrude(3)
    check(L.thicken(m["t"]), 3 * 0.1 * 3.5, a=0.3, b=0.3, t=10.5)
    v = sorted(L.thicken(m["t"], k).volume for k in ("above", "below"))
    assert v == pytest.approx([3 * (0.35 - 0.01), 3 * (0.35 + 0.01)])
    Z = m.polyline([(0, 0, 0), (m["a"], 0, 0), (m["a"], m["b"], 0), (4, m["b"], 0)]).extrude(3)
    s = Z.thicken(m["t"])
    check(s, 3 * 0.1 * 5.5, b=0.3, t=16.5)
    gradcheck(s.mesh(0.5))
    check(s.rebuild(b=1.0, t=0.2), 3 * 0.2 * 5)
    O = m.polyline([(0, 0, 0), (m["a"], 0, 0), (3, m["b"], 0)]).extrude(3)
    check(O.thicken(m["t"]), 3 * 0.1 * (2 + sqrt(1 + 2.25)), t=3 * (2 + sqrt(3.25)))


def test_smooth_profile():
    """Flat, quarter circle, flat: the corners follow the sheet normal."""
    m = sc.Model(r=1.0, t=0.1)
    r = m["r"]
    w = m.wire(m.polyline([(-2, 0, 0), (0, 0, 0)]), m.arc((0, r, 0), r, -pi / 2, 0), m.polyline([(r, r, 0), (r, 3, 0)]))
    s = w.extrude(2)
    check(s.thicken(m["t"]), 0.2 * (2 + pi / 2 + 2), r=0.2 * (pi / 2 - 1), t=2 * (4 + pi / 2))
    gradcheck(s.thicken(m["t"]).mesh(0.4))


def test_box_corner():
    """Three faces of a box without the others: an interior vertex, folds, and free fold ends."""
    m = sc.Model(t=0.1)
    s = m.rect(2, 3) | m.rect(3, 4, normal=(1, 0, 0), xdir=(0, 1, 0)) | m.rect(2, 4, normal=(0, 1, 0), xdir=(-1, 0, 0)).translate(2, 0, 0)
    v = sorted(s.thicken(m["t"], k).volume for k in ("above", "below"))
    assert v == pytest.approx([24 - 1.9 * 2.9 * 3.9, 2.1 * 3.1 * 4.1 - 24])


def test_conical_and_curved():
    """Frustum surface by Pappus's theorem, and an elliptic plate."""
    m = sc.Model(t=0.1)
    c = m.polyline([(2, 0, 0), (1, 0, 3)]).revolve()       # frustum surface: walls along the normals
    l = sqrt(10)
    s = c.thicken(m["t"])
    check(s, 2 * pi * 1.5 * l * 0.1, t=2 * pi * 1.5 * l)       # Pappus: the centroid of the section stays at r = 1.5
    p = m.face(m.ellipse((0, 0, 0), 2, 1)).thicken(m["t"])
    check(p, 2 * pi * 0.1, t=2 * pi)


def test_refused():
    """Three faces at an edge, too large thickness, a solid, and walls that would meet are refused with a message."""
    m = sc.Model()
    T = m.rect(2, 2) | m.rect(2, 1, normal=(0, 1, 0), xdir=(1, 0, 0), origin=(0, 1, 0))
    with pytest.raises(ValueError, match="more than two faces"):
        T.thicken(0.1)
    with pytest.raises(ValueError, match="radius of curvature"):
        m.circle((0, 0, 0), 1).extrude(1).thicken(2.5)
    with pytest.raises(ValueError, match="sheet is needed"):
        m.box(1, 1, 1).thicken(0.1)
    with pytest.raises(ValueError, match="edge vanishes"):      # channel narrower than the wall
        m.polyline([(0, 0, 0), (2, 0, 0), (2, 0.2, 0), (0, 0.2, 0)]).extrude(1).thicken(0.25)
    H = m.polyline([(0, 0, 0), (3, 0, 0), (3, 1, 0), (1, 1, 0), (1, 0.1, 0), (2, 0.1, 0)]).extrude(1)
    assert H.thicken(0.08).volume == pytest.approx(0.08 * 7.9)
    with pytest.raises(ValueError, match="run into"):           # the returning flange is 0.1 away
        H.thicken(0.15)


def bump(m, h):
    """Graph z = h (B1 + B2)(x/3) (B1 + B2)(y/3) over a square of side 3."""
    return m.nurbs_face([[(x, y, h if 0 < x < 3 and 0 < y < 3 else 0) for y in range(4)] for x in range(4)])


def bump_integrals(h):
    """Area and integrals of the mean and Gauss curvature of bump(), by an independent quadrature."""
    x, w = np.polynomial.legendre.leggauss(60)
    x, w = (x + 1) / 2, w / 2
    f, d, dd = 3 * x * (1 - x), 3 - 6 * x, -6 + 0 * x
    hx, hy = h * np.outer(d, f) / 3, h * np.outer(f, d) / 3
    xx, yy, xy = h * np.outer(dd, f) / 9, h * np.outer(f, dd) / 9, h * np.outer(d, d) / 9
    W = 1 + hx**2 + hy**2
    q = lambda z: 9 * w @ z @ w
    return q(np.sqrt(W)), q(((1 + hy**2) * xx - 2 * hx * hy * xy + (1 + hx**2) * yy) / (2 * W)), q((xx * yy - xy**2) / W**1.5)


def test_nurbs_patch():
    """Double curvature: Steiner's formula V = t A -+ t^2 M + t^3/3 K; the walls consist of normals."""
    m = sc.Model(h=1.0, t=0.1)
    f, t = bump(m, m["h"]), 0.1
    A, M, K = bump_integrals(1.0)
    e = 1e-4
    a, b = bump_integrals(1 + e), bump_integrals(1 - e)
    check(f.thicken(m["t"]), t * A + t**3 / 12 * K, t=A + t**2 / 4 * K, h=(t * (a[0] - b[0]) + t**3 / 12 * (a[2] - b[2])) / 2 / e)
    v = sorted(f.thicken(m["t"], k).volume for k in ("above", "below"))
    assert v == pytest.approx(sorted(t * A + g * t**2 * M + t**3 / 3 * K for g in (1, -1)), rel=1e-9)
    s = f.thicken(m["t"])
    gradcheck(s.mesh(0.6))
    assert s.mesh(0.6, order=2).n_inverted() == 0


def test_nurbs_strip():
    """Cylinder over a spline: the thickness on both sides cancels, V = t w length."""
    m = sc.Model(h=0.5, t=0.1)
    e = m.spline([(0, 0, 0), (1, m["h"], 0), (2, 0, 0), (3, 1, 0)])
    L = e.length
    check(e.extrude(2).thicken(m["t"]), 0.2 * L, t=2 * L)


def test_nurbs_hole():
    """Trimmed by an intersection edge: a hole in a bump and in a cylinder."""
    m = sc.Model(h=1.0, t=0.1, r=0.5)
    f = bump(m, m["h"]) - m.cylinder(m["r"], 4, origin=(1.5, 1.4, -1))
    s = f.thicken(m["t"])
    assert len(s.faces) == 8
    d = s.measure()["d_measure"]
    for i, (n, x) in enumerate((("h", 1.0), ("t", 0.1), ("r", 0.5))):
        assert d[i] == pytest.approx((s.rebuild(**{n: x + 1e-4}).volume - s.rebuild(**{n: x - 1e-4}).volume) / 2e-4, rel=1e-6)
    gradcheck(s.mesh(0.6))
    c = m.circle((0, 0, 0), 1).extrude(3) - m.cylinder(m["r"], 4, origin=(-2, 0, 1.5), axis=(1, 0, 0))
    assert c.thicken(m["t"]).volume == pytest.approx(0.1 * c.area, rel=1e-9)            # a cylinder has no Gauss curvature


def test_wing_skin():
    """Loft of spline sections with a blunt, open trailing edge, 0.3 % thick: thinner than the error of coarse facets."""
    m = sc.Model(c=1.0, t=0.003)

    def section(c, x, z, h):
        return m.wire(m.spline([(x + c, h, z), (x + .6 * c, .07, z), (x + .2 * c, .08, z), (x, 0, z)], tangents=((-.6 * c, .1, 0), (0, -.25, 0))),
                      m.spline([(x, 0, z), (x + .2 * c, -.06, z), (x + .6 * c, -.04, z), (x + c, -h, z)], tangents=((0, -.25, 0), (.6 * c, .06, 0))))

    f = m.loft([section(m["c"], 0, 0, .01), section(.9 * m["c"], .1, 1, .01), section(.6 * m["c"], .4, 3, .01)], solid=False)
    v = [f.thicken(m["t"], k).volume for k in ("above", "below")]
    s = f.thicken(m["t"])
    assert min(v) > 0 and sum(v) / 2 == pytest.approx(.003 * f.area, rel=1e-4) and s.volume == pytest.approx(.003 * f.area, rel=1e-4)
    fd = (s.rebuild(c=1 + 1e-3).volume - s.rebuild(c=1 - 1e-3).volume) / 2e-3
    assert s.measure()["d_measure"][0] == pytest.approx(fd, rel=1e-6)


def test_nurbs_refused():
    """A thickness above the radius of curvature, and a curved fold that does not end at a right angle, are refused."""
    m = sc.Model()
    with pytest.raises(ValueError, match="radius of curvature"):
        bump(m, 3).thicken(1.5)
    p = lambda c, z: m.wire(m.spline([(0, 0, z), (1, .8, z), (2, .8, z), (3, 0, z)]), m.line((3, 0, z), (3 + c, 2, z)))
    with pytest.raises(ValueError, match="offset:"):                                  # the fold does not end at a right angle
        m.loft([p(0, 0), p(2, 2)], solid=False).thicken(.05)


def fold_area(h, t, side, n=20001):
    """Area between the section of test_nurbs_fold and its offset, in two dimensions: the last cubic of the spline is continued."""
    from scipy.interpolate import CubicSpline
    from scipy.optimize import fsolve
    P = np.array([(0, 0), (1, h), (2, 0.8), (3, 0)], float)
    u = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    C = CubicSpline(u, P)                                                             # not-a-knot, as m.spline()
    normal = lambda T: side * np.stack([-T[..., 1], T[..., 0]], -1) / np.linalg.norm(T, axis=-1)[..., None]
    A, d = np.array([3.0, 0.0]), np.array([1.0, 2.0])
    off = lambda x: C(x) + t * normal(C(x, 1))
    x, k = fsolve(lambda z: off(z[0]) - (A + t * normal(d) + z[1] * d), [u[-1], 0], xtol=1e-14)
    X = np.vstack([C(np.linspace(0, u[-1], n)), A + d, A + d + t * normal(d), off(np.linspace(x, 0, n))])
    return abs(np.sum(X[:, 0] * np.roll(X[:, 1], -1) - X[:, 1] * np.roll(X[:, 0], -1))) / 2


def test_nurbs_fold():
    """A spline and a straight flange meet at a sharp fold: on one side the spline face is continued, on the other cut back."""
    m = sc.Model(h=0.8, t=0.1)
    e = m.wire(m.spline([(0, 0, 0), (1, m["h"], 0), (2, 0.8, 0), (3, 0, 0)]), m.line((3, 0, 0), (4, 2, 0)))
    f = e.extrude(2)
    v = []
    for k in ("above", "below"):
        s = f.thicken(m["t"], k)
        assert len(s.faces) == 10
        v.append(s.volume)
        for n, x in (("h", 0.8), ("t", 0.1)):
            i = m.names.index(n)
            assert s.measure()["d_measure"][i] == pytest.approx((s.rebuild(**{n: x + 1e-4}).volume - s.rebuild(**{n: x - 1e-4}).volume) / 2e-4, rel=1e-6)
    assert sorted(v) == pytest.approx(sorted(2 * fold_area(0.8, 0.1, k) for k in (1, -1)), rel=1e-7)
    gradcheck(f.thicken(m["t"]).mesh(0.6))
