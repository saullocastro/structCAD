"""Sheets thickened to solids, against closed-form volumes and derivatives."""
import subprocess
import sys
from pathlib import Path
import numpy as np
import pytest
import structcad as sc
from math import atan2, cos, pi, sin, sqrt, tan
from test_shapes import check
from test_mesh import gradcheck


@pytest.mark.parametrize("side", ["mid", "above", "below"])
def test_plate_with_hole(side):
    """Flat plate with a hole: volume = area times thickness, position of the solid for each side, tags of the walls."""
    m = sc.Model(a=4.0, r=0.5, t=0.1)
    s = (m.rect(m["a"], 3) - m.disk(m["r"], (2, 1.5, 0))).thicken(m["t"], side)
    check(s, 0.1 * (12 - pi / 4), a=0.3, r=-0.1 * pi, t=12 - pi / 4)
    z = [e.midpoint[2] for e in s.edges]
    assert (min(z), max(z)) == pytest.approx({"mid": (-0.05, 0.05), "above": (0, 0.1), "below": (-0.1, 0)}[side], abs=1e-9)
    assert len(s.faces_with("side")) == 6


def test_tube():
    """Cylinder surface: exact for the mid-surface, difference of two cylinders for the other sides; gradient of the mesh."""
    m = sc.Model(r=1.0, h=3.0, t=0.1)
    c = m.circle(m["r"]).extrude(m["h"])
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
    w = m.wire(m.polyline([(-2, 0, 0), (0, 0, 0)]), m.arc(r, -pi / 2, 0, (0, r, 0)), m.polyline([(r, r, 0), (r, 3, 0)]))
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
    p = m.face(m.ellipse(2, 1, (0, 0, 0))).thicken(m["t"])
    check(p, 2 * pi * 0.1, t=2 * pi)


def test_refused():
    """Too large thickness, a solid, and walls that would meet are refused with a message."""
    m = sc.Model()
    with pytest.raises(ValueError, match="radius of curvature"):
        m.circle(1).extrude(1).thicken(2.5)
    with pytest.raises(ValueError, match="sheet is needed"):
        m.box(1, 1, 1).thicken(0.1)
    # a channel narrower than the wall becomes one block
    assert m.polyline([(0, 0, 0), (2, 0, 0), (2, 0.2, 0), (0, 0.2, 0)]).extrude(1).thicken(0.25).volume == pytest.approx(2.125 * 0.45, abs=1e-9)
    H = m.polyline([(0, 0, 0), (3, 0, 0), (3, 1, 0), (1, 1, 0), (1, 0.1, 0), (2, 0.1, 0)]).extrude(1)
    assert H.thicken(0.08).volume == pytest.approx(0.08 * 7.9)
    assert H.thicken(0.15).volume == pytest.approx(0.15 * 7.9 - 0.05 * 1.075, abs=1e-9)     # the returning flange is 0.1 away
    # one-sided walls that point away from each other may be closer than the thickness
    U = m.polyline([(0, 0, 0), (3, 0, 0), (3, 0.2, 0), (0, 0.2, 0)]).extrude(1)
    v = []
    for k in ("above", "below"):
        try:
            v.append(U.thicken(0.15, k).volume)
        except ValueError as e:
            assert "vanishes" in str(e) or "run into" in str(e)
    assert v == [pytest.approx(3.15 * 0.5 - 3 * 0.2)]


PLATE = lambda m: m.rect(2, 2)
WEB = lambda m, h, l=2, x=0: m.rect(l, h, normal=(0, -1, 0), xdir=(1, 0, 0), origin=(x, 1, 0))


@pytest.mark.parametrize("side, web", [("mid", 0.95), ("above", 0.9), ("below", 1.0)])
def test_tee(side, web):
    """T joint: a plate with a web; three pairs of sides at one edge. The web stands on the plate as it is after thickening."""
    m = sc.Model(t=0.1, h=1.0)
    s = (PLATE(m) | WEB(m, m["h"])).thicken(m["t"], side)
    c = {"mid": 0.5, "above": 1, "below": 0}[side]
    check(s, 0.4 + 0.2 * web, t=4 + 2 * (1 - 2 * c * 0.1), h=0.2)
    assert len(s.solids) == 1 and len(s.faces_with("side")) == 9
    gradcheck(s.mesh(0.4))


def test_web_ends_inside():
    """A web shorter than the plate: its end walls stand on the plate."""
    m = sc.Model(t=0.1, l=1.0)
    s = (PLATE(m) | WEB(m, 1, m["l"], 0.5)).thicken(m["t"])
    check(s, 0.4 + 0.095, t=4 + 1 - 0.1, l=0.095)
    gradcheck(s.mesh(0.4))


def test_cross_and_star():
    """Four plates at an edge, three at equal angles (the overlap is three kites), and a tube with a bulkhead."""
    m = sc.Model(t=0.1, h=2.0)
    X = PLATE(m) | m.rect(2, 2, normal=(0, -1, 0), xdir=(1, 0, 0), origin=(0, 1, -1))
    check(X.thicken(m["t"]), 0.8 - 2 * 0.01, t=8 - 4 * 0.1)
    arms = [m.polyline([(0, 0, 0), (cos(w), sin(w), 0)]).extrude((0, 0, m["h"])) for w in (0.1, 0.1 + 2 * pi / 3, 0.1 + 4 * pi / 3)]
    k = 0.75 / sqrt(3)
    s = (arms[0] | arms[1] | arms[2]).thicken(m["t"])
    check(s, 2 * (0.3 - k * 0.01), t=2 * (3 - 2 * k * 0.1), h=0.3 - k * 0.01)
    gradcheck(s.mesh(0.4))
    m = sc.Model(t=0.1, r=1.0)
    s = (m.circle(m["r"]).extrude(3) | m.disk(m["r"], (0, 0, 1.5))).thicken(m["t"])
    check(s, 0.6 * pi + pi * 0.95**2 * 0.1, r=0.6 * pi + 2 * pi * 0.095, t=6 * pi + pi * (0.95**2 - 0.95 * 0.1))


def test_grid():
    """Two crossing stiffeners on a plate."""
    m = sc.Model(t=0.1, x=1.5)
    g = m.rect(3, 3) | m.rect(3, 1, normal=(0, -1, 0), xdir=(1, 0, 0), origin=(0, 1, 0)) | m.rect(3, 1, normal=(1, 0, 0), xdir=(0, 1, 0), origin=(m["x"], 0, 0))
    s = g.thicken(m["t"])
    check(s, 0.9 + 0.95 * 0.59, x=0, t=9 + 0.95 * (6 - 0.2) - 0.5 * 0.59)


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
    assert s.mesh(0.6, order=2).n_inverted == 0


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
    c = m.circle(1).extrude(3) - m.cylinder(m["r"], 4, origin=(-2, 0, 1.5), axis=(1, 0, 0))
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


@pytest.mark.skipif(sys.platform in ("emscripten", "win32"), reason="needs another process and its peak of memory")
def test_wing_skin_memory():
    """The test for crossing walls compared all triangles of both sides: 2.1 GB and 22 s instead of 0.2 GB and 0.8 s."""
    code = """
import resource, sys, time
sys.path.insert(0, sys.argv[1])
import structcad as sc
m = sc.Model()
def section(c, x, z, h):
    return m.wire(m.spline([(x + c, h, z), (x + .6 * c, .07, z), (x + .2 * c, .08, z), (x, 0, z)], tangents=((-.6 * c, .1, 0), (0, -.25, 0))),
                  m.spline([(x, 0, z), (x + .2 * c, -.06, z), (x + .6 * c, -.04, z), (x + c, -h, z)], tangents=((0, -.25, 0), (.6 * c, .06, 0))))
f = m.loft([section(1, 0, 0, .01), section(.9, .1, 1, .01), section(.6, .4, 3, .01)], solid=False)
def peak():
    if sys.platform == "linux":                                         # getrusage() would count what the calling process had
        return next(int(q.split()[1]) for q in open("/proc/self/status") if q.startswith("VmHWM")) / 1024
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2
before = peak()
f.thicken(.003)
print(peak() - before)
"""
    r = subprocess.run([sys.executable, "-c", code, str(Path(sc.__file__).parents[1])], capture_output=True, text=True, timeout=150)
    assert r.returncode == 0, r.stderr
    assert float(r.stdout) < 400                                        # MB; about 100 here


def test_nurbs_refused():
    """A thickness above the radius of curvature is refused."""
    m = sc.Model()
    with pytest.raises(ValueError, match="radius of curvature"):
        bump(m, 3).thicken(1.5)


def test_oblique_folds():
    """Folds that do not meet the free edge at a right angle: the side walls end at different points of the fold, and a triangle closes the step."""
    m = sc.Model(t=.05)
    p = lambda c, z: m.wire(m.spline([(0, 0, z), (1, .8, z), (2, .8, z), (3, 0, z)]), m.line((3, 0, z), (3 + c, 2, z)))
    f = m.loft([p(0, 0), p(2, 2)], solid=False)
    v = {k: f.thicken(m["t"], k) for k in ("mid", "above", "below")}
    for s in v.values():
        h = 1e-4
        assert s.measure()["d_measure"][0] == pytest.approx((s.rebuild(t=.05 + h).volume - s.rebuild(t=.05 - h).volume) / 2 / h, rel=1e-6)
        gradcheck(s.mesh(.6))
    # Flat faces, exactly: at the height z over the sheet both faces reach s = z tan(w / 2) beyond the fold, w being its angle. The first has
    # free edges normal to the fold (length 2), the second is a trapezium of the height r whose length grows by 2 over r.
    m = sc.Model(t=0.1, k=0.5)
    g = m.polygon([(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0)]) | m.polygon([(2, 0, 0), (2 + m["k"], -1, 1), (2 + m["k"], 3, 1), (2, 2, 0)])

    def V(lo, hi, k):
        r, T = sqrt(1 + k * k), tan(atan2(1, k) / 2)
        F = lambda z: (4 + 3 * r) * z + 2 * T * z * z - T * T * z**3 / 3 / r
        return F(hi) - F(lo)
    e = 1e-5
    check(g.thicken(m["t"]), V(-.05, .05, .5), t=(V(-.05 - e, .05 + e, .5) - V(-.05 + e, .05 - e, .5)) / 4 / e, k=(V(-.05, .05, .5 + e) - V(-.05, .05, .5 - e)) / 2 / e)
    v = sorted(g.thicken(m["t"], k).volume for k in ("above", "below"))
    assert v == pytest.approx([V(-.1, 0, .5), V(0, .1, .5)], rel=1e-12)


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
