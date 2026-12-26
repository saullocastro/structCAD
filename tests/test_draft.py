"""Draft angles: sections move in proportion to the height, which gives closed formulas; OCCT: verification/occt/draft_occ.py."""
import numpy as np
import pytest
import structcad as sc
from math import atan, hypot, pi, sqrt, tan
from test_fillet import LOOP, rebuild_check
from test_mesh import gradcheck
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verification", "blends"))
import drafts  # noqa: E402

Z = (0, 0, 1)
near = lambda a, b: abs(a - b) < 1e-9
side = lambda f: abs(f.normal[2]) < .5


def volume(A, P, lo, hi, t, k=pi):
    """Walls between the heights lo and hi over the neutral plane, section A - P h t + k (h t)^2 (k = pi for smooth outlines, 4 for rectangles)."""
    g = lambda h: A * h - P * t * h * h / 2 + k * t * t * h**3 / 3
    return g(hi) - g(lo)


def both(s, a, V):
    """Volume and its derivative with respect to the angle, the first parameter."""
    assert s.volume == pytest.approx(V(tan(a)), rel=1e-9)
    h = 1e-4
    assert s.measure()["d_measure"][0] == pytest.approx((V(tan(a + h)) - V(tan(a - h))) / 2 / h, rel=1e-7)


@pytest.mark.parametrize("a", [.1, 0., -.1])
def test_planes(a):
    m = sc.Model(a=a, z=1.)
    b = m.box(2, 3, 4)
    both(b.draft(m["a"], "xmax", ((0, 0, 0), Z)), a, lambda t: 24 - 24 * t)
    s = b.draft(m["a"], side, ((0, 0, m["z"]), Z))
    both(s, a, lambda t: volume(6, 10, -1, 3, t, 4))
    assert len(s.faces_with("xmax")) == 1
    rebuild_check(s)
    gradcheck(s.mesh(1.))
    # inclined pull direction: the angle counts from it
    both(b.draft(m["a"], "xmax", ((0, 0, 0), Z), direction=(.2, 0, 1)), a, lambda t: 24 + 24 * tan(atan(.2) - atan(t)))


@pytest.mark.parametrize("a", [.1, 0., -.1])
def test_cylinders(a):
    """Shaft, hole and boss; a drafted cylinder is a cone, and a second draft replaces the first."""
    m = sc.Model(a=a)
    c = m.cylinder(1, 2)
    V = lambda t: volume(pi, 2 * pi, 0, 2, t)
    both(c.draft(m["a"], side, ((0, 0, 0), Z)), a, V)
    both(c.draft(.3, side, ((0, 0, 0), Z)).draft(m["a"], side, ((0, 0, 0), Z)), a, V)
    both(m.cone(1, .5, 2).draft(m["a"], side, ((0, 0, 0), Z)), a, V)
    both(c.draft(m["a"], side, ((0, 0, 0), Z), direction=(0, 0, -1)), a, lambda t: V(-t))
    both((m.box(4, 4, 1, origin=(-2, -2, 0)) - m.cylinder(1, 3, origin=(0, 0, -1))).draft(m["a"], lambda f: f.type == "cylinder", ((0, 0, 0), Z)), a, lambda t: 16 - volume(pi, 2 * pi, 0, 1, -t))
    both((m.box(4, 4, 1, origin=(-2, -2, -1)) + m.cylinder(1, 1)).draft(m["a"], lambda f: f.type == "cylinder", ((0, 0, 1), Z)), a, lambda t: 16 + volume(pi, 2 * pi, -1, 0, t))


@pytest.mark.parametrize("a", [.1, 0., -.1])
def test_tangent_walls(a):
    """One wall is picked, those that join it smoothly follow; their common edges stay straight."""
    m = sc.Model(a=a)
    s = m.box(2, 3, 1).fillet(.5, lambda e: near(e.midpoint[2], .5)).draft(m["a"], "ymin", ((0, 0, .3), Z))
    both(s, a, lambda t: volume(6 - .25 * (4 - pi), 6 + pi, -.3, .7, t))
    assert sorted({f.type for f in s.faces}) == ["cone", "plane"]
    gradcheck(s.mesh(.6))


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
@pytest.mark.parametrize("a", [.1, 0., -.1])
def test_spline_walls(a, k):
    m = sc.Model(a=a)
    b = m.face(m.spline([tuple(k * x for x in p) for p in LOOP], closed=True))
    A, P = b.area / k**2, sum(e.length for e in b.edges) / k
    s = b.extrude(k).draft(m["a"], side, ((0, 0, .3 * k), Z))
    V, t = lambda t: volume(A, P, -.3, .7, t), tan(a)
    assert s.volume / k**3 == pytest.approx(V(t), rel=1e-8)
    assert s.measure()["d_measure"][0] / k**3 == pytest.approx((V(t + 1e-4) - V(t - 1e-4)) / 2e-4 * (1 + t * t), rel=1e-7)


@pytest.mark.parametrize("a", [.1, 0., -.1])
@pytest.mark.parametrize("all_", [True, False])
def test_spline_and_plane(a, all_):
    """The walls meet at sharp edges, so the spline wall is needed beyond its old ends. Checked at the walls: normal and neutral curve."""
    m = sc.Model(a=a, h=.8)
    b = m.face(m.wire(m.spline([(0, 0, 0), (1, m["h"], 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1)
    s = b.draft(m["a"], side if all_ else lambda f: f.type == "nurbs", ((0, 0, .3), Z))
    rebuild_check(s)
    gradcheck(s.mesh(.4))
    f = [f for f in s.faces if f.type == "nurbs"][0]
    assert f.normal[2] * (1 if f.normal[1] > 0 else -1) == pytest.approx(np.sin(a), abs=1e-9)


def swept(c, lo, hi, t, nz=16):
    """Volume between two heights of the solid whose walls have the slope t (tangent of the angle) and go through the smooth closed curve c, given
    by points at equal steps of its parameter. Independent of the kernel: sections by Fourier series."""
    k = np.fft.fftfreq(len(c), 1 / len(c))[:, None] * 1j
    diff = lambda x: np.real(np.fft.ifft(np.fft.fft(x, axis=0) * k, axis=0))
    T = diff(c)
    n = np.hypot(T[:, 0], T[:, 1])
    e, q = T[:, :2] / n[:, None], -t * T[:, 2] / n
    M = e * q[:, None] + np.stack([e[:, 1], -e[:, 0]], 1) * np.sqrt(1 - q * q)[:, None]
    V = 0
    for a, w in zip(*np.polynomial.legendre.leggauss(nz)):
        P = c[:, :2] - (((lo + hi) / 2 + (hi - lo) / 2 * a - c[:, 2]) * t)[:, None] * M
        D = diff(P)
        V += w * (hi - lo) / 2 * np.mean(P[:, 0] * D[:, 1] - P[:, 1] * D[:, 0]) * pi
    return V


U = np.arange(512) * 2 * pi / 512
slab = lambda m, lo, hi: m.box(8, 8, hi - lo, origin=(-4, -4, lo))
curved = lambda f: f.type != "plane"


def circle(n, h, r):
    """Points of the circle in which the plane n.x = h |n| cuts a sphere around the origin."""
    n = np.array(n, float) / np.linalg.norm(n)
    e = np.array([1, 0, -n[0] / n[2]]) / hypot(1, n[0] / n[2])
    return n * h + np.sqrt(r * r - h * h) * (np.outer(np.cos(U), e) + np.outer(np.sin(U), np.cross(n, e)))


def frustum(r, lo, hi, t):
    return volume(pi * r * r, 2 * pi * r, lo, hi, t)


CASES = {
    # zones of a sphere and of a torus become cones; the seams at the equators stay at their height
    "sphere": (dict(a=.1, r=1., z=.2), lambda m: (m.sphere(m["r"]) & slab(m, -.3, .5)).draft(m["a"], curved, ((0, 0, m["z"]), Z)),
               lambda a, r, z: frustum(sqrt(r * r - z * z), -.3 - z, .5 - z, tan(a)), {"cone", "plane"}),
    "torus": (dict(a=.1, R=2., r=.5), lambda m: (m.torus(m["R"], m["r"]) & slab(m, -.1, .3)).draft(m["a"], curved, ((0, 0, .1), Z)),
              lambda a, R, r: frustum(R + sqrt(r * r - .01), -.2, .2, tan(a)) - frustum(R - sqrt(r * r - .01), -.2, .2, -tan(a)), {"cone", "plane"}),
    # neutral plane at an angle to the direction: the neutral curve is an ellipse or a circle that is not level
    "cylinder, oblique plane": (dict(a=.1, r=1., s=.3), lambda m: m.cylinder(m["r"], 2).draft(m["a"], side, ((0, 0, 1), (m["s"], 0, 1)), direction=Z),
                                lambda a, r, s: swept(np.stack([r * np.cos(U), r * np.sin(U), 1 - s * r * np.cos(U)], 1), 0, 2, tan(a)), {"nurbs", "plane"}),
    "sphere, oblique plane": (dict(a=.1, s=.1), lambda m: (m.sphere(1) & slab(m, .1, .6)).draft(m["a"], curved, ((0, 0, .3), (m["s"], 0, 1)), direction=Z),
                              lambda a, s: swept(circle((s, 0, 1), .3 / hypot(s, 1), 1), .1, .6, tan(a)), {"nurbs", "plane"}),
    # the neutral plane crosses the seam at the equator
    "sphere, plane across the seam": (dict(a=.1, s=.2), lambda m: (m.sphere(1) & slab(m, -.4, .5)).draft(m["a"], curved, ((0, 0, .1), (m["s"], 0, 1)), direction=Z),
                                      lambda a, s: swept(circle((s, 0, 1), .1 / hypot(s, 1), 1), -.4, .5, tan(a)), {"nurbs", "plane"}),
    # inclined and lying cylinders
    "inclined cylinder": (dict(a=.1, s=.2), lambda m: (m.cylinder(1, 8, origin=(-4 * m["s"], 0, -4), axis=(m["s"], 0, 1)) & slab(m, -.5, .6)).draft(m["a"], curved, ((0, 0, 0), Z)),
                          lambda a, s: swept(np.stack([np.cos(U) * hypot(s, 1), np.sin(U), 0 * U], 1), -.5, .6, tan(a)), {"nurbs", "plane"}),
    "lying cylinder": (dict(a=.1, z=.1), lambda m: (m.cylinder(1, 4, axis=(1, 0, 0)) & m.box(2, 4, .6, origin=(1, -2, -.3))).draft(m["a"], curved, ((0, 0, m["z"]), Z)),
                       lambda a, z: 4 * (.6 * sqrt(1 - z * z) - tan(a) * ((.3 - z)**2 - (.3 + z)**2) / 2), {"nurbs", "plane"}),
}


@pytest.mark.parametrize("name", CASES)
def test_general_walls(name):
    p, make, V, types = CASES[name]
    m = sc.Model(**p)
    s = make(m)
    assert s.volume == pytest.approx(V(**p), rel=1e-11)
    for (n, x), g in zip(p.items(), s.measure()["d_measure"]):
        h = 1e-3
        f = [V(**{**p, n: x + k * h}) for k in (-2, -1, 1, 2)]
        assert g == pytest.approx((f[0] - 8 * f[1] + 8 * f[2] - f[3]) / 12 / h, abs=1e-8)
    assert {f.type for f in s.faces} == types
    rebuild_check(s)
    gradcheck(s.mesh(.7))


def loop(m, z=0, k=1):
    return m.wire(m.spline([(k * x, k * y, z) for x, y in [(1, 0), (.6, .8), (-.3, .9), (-1, .1), (-.5, -.8), (.5, -.7)]], closed=True))


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
def test_general_splines(k):
    """A loft and an oblique extrusion get the walls of the upright extrusion of their neutral section."""
    m = sc.Model(a=.1, z=.4 * k, x=.2 * k)
    loop_ = lambda z, c: loop(m, z, c * k)
    level = lambda b: b.draft(m["a"], curved, ((0, 0, m["z"]), Z))
    upright = level(m.face(loop_(0, 1)).extrude(k)).measure()["d_measure"]
    s = level(m.face(loop_(0, 1)).extrude((m["x"], 0, k)))
    assert s.volume == pytest.approx(level(m.face(loop_(0, 1)).extrude(k)).volume, rel=1e-10)
    assert np.allclose(s.measure()["d_measure"] / [k**3, k**2, k**2], upright / [k**3, k**2, k**2], atol=1e-8)
    c = 1 - .2 * .4
    s = level(m.loft([loop_(0, 1), loop_(k, .8)]))
    assert s.volume == pytest.approx(level(m.face(loop_(0, c)).extrude(k)).volume, rel=1e-10)


def test_refused():
    m = sc.Model()
    b, r = m.box(2, 3, 4), ((0, 0, 0), Z)
    for match, f in {
        "parallel to the neutral plane": lambda: b.draft(.1, "zmax", r),
        "sphere": lambda: m.sphere(1).draft(.1, lambda f: True, r),
        "not parallel to the direction": lambda: m.cylinder(1, 2, axis=(1, 0, 0)).draft(.1, lambda f: f.type == "cylinder", r),
        "vanishes|cross itself|run into": lambda: b.draft(.3, side, r),
        "axis of face": lambda: b.fillet(.2, lambda e: near(e.midpoint[2], 4)).draft(.1, "xmax", r),
        "reach its axis": lambda: m.cylinder(1, 2).draft(.5, side, r),
        "run into|cross itself": lambda: (m.box(4, 4, 1, origin=(-2, -2, 0)) - m.cylinder(1, 3, origin=(.9, 0, -1))).draft(.2, lambda f: f.type == "cylinder", r),
        "between -90": lambda: b.draft(2., side, r),
        "lies in the neutral plane": lambda: b.draft(.1, "xmax", r, direction=(1, 0, 0)),
        "no faces": lambda: b.draft(.1, "nothing", r),
        "torus.* is normal to the direction": lambda: (m.torus(2, .6) & slab(m, -1, .3)).draft(.1, curved, r),
        "does not reach": lambda: (m.sphere(1) & slab(m, -.4, .5)).draft(.1, curved, ((0, 0, .8), (.2, 0, 1)), direction=Z),
        "too steep": lambda: m.cylinder(1, 2).draft(.9, side, ((0, 0, 1), (1.5, 0, 1)), direction=Z),
        "tip": lambda: m.cone(1, 0, 2).draft(.1, lambda f: f.type == "cone", r),
    }.items():
        with pytest.raises(ValueError, match=match):
            f()


@pytest.mark.parametrize("i", range(24))
def test_parting_lines(i):
    """Walls divided at a plane or curved parting line, and walls whole through it, against an integration without a kernel (verification/blends/drafts.py)."""
    p = drafts.part(i)
    s = drafts.made(p)[0]
    V, dV = drafts.errors(p, s)
    assert V < 1e-12 and dV < 1e-8
    assert not s.check() and not s.degenerate_parameters()


def arch(m, k=1, z=1., a=pi / 6):
    """Parting surface: part of a cylinder along y, its top at the height z."""
    return m.arc(3 * k, pi / 2 - a, pi / 2 + a, (0, -3 * k, z - 3 * k), normal=(0, -1, 0), xdir=(1, 0, 0)).extrude((0, 6 * k, 0))


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
def test_curved_parting_surface(k):
    m = sc.Model(a=.1, b=.07, z=k)
    b = m.box(2 * k, 3 * k, 2 * k, origin=(-k, -1.5 * k, 0))
    s = b.draft(m["a"], side, arch(m, k, m["z"]), direction=(0, 0, 2), other=m["b"])
    assert s.volume / k**3 == pytest.approx(drafts.box(.1, .07, 3, 1, 1, 1.5, 2), rel=1e-12)
    assert len(s.faces) == 10
    assert b.draft(m["a"], side, arch(m, k, m["z"]), direction=(0, 0, 2)).volume / k**3 == pytest.approx(drafts.box(.1, -.1, 3, 1, 1, 1.5, 2), rel=1e-12)
    # the walls to x are flat and turned about straight lines
    assert sorted(f.type for f in s.faces) == ["nurbs"] * 4 + ["plane"] * 6
    if k == 1:
        rebuild_check(s)
        gradcheck(s.mesh(.7))
        # the other side of the direction
        assert b.draft(m["b"], side, arch(m), direction=(0, 0, -1), other=m["a"]).volume == pytest.approx(s.volume, rel=1e-12)


def test_divided_smooth_walls():
    """Planes and fillets that follow one picked wall, and a spline wall; the parting line has no closed formula there: finite differences, and the parts above."""
    m = sc.Model(a=.1, b=.07, z=1.)
    b = m.box(2, 3, 2, origin=(-1, -1.5, 0)).fillet(.4, lambda e: near(e.midpoint[2], 1))
    level = b.draft(m["a"], "xmax", ((0, 0, m["z"]), Z), other=m["b"])
    A, P = 6 - .16 * (4 - pi), 10 - .8 * (4 - pi)
    assert level.volume == pytest.approx(volume(A, P, 0, 1, tan(.1)) + volume(A, P, 0, 1, tan(.07)), rel=1e-12)
    for s in (b.draft(m["a"], "xmax", arch(m, 1, m["z"]), direction=Z, other=m["b"]), m.face(loop(m)).extrude(2).draft(m["a"], curved, arch(m, 1, m["z"]), direction=Z, other=m["b"])):
        assert not s.check() and not s.degenerate_parameters()
        rebuild_check(s)
        gradcheck(s.mesh(.7))


def test_flat_parting_surfaces():
    """A flat sheet is the same as the plane; walls that meet different flat parts of a stepped sheet have neutral planes of their own."""
    m = sc.Model(a=.1, b=.07)
    b = m.box(2, 3, 2, origin=(-1, -1.5, 0))
    flat = m.polyline([(-3, -3, .7), (3, -3, .7)]).extrude((0, 6, 0))
    assert b.draft(m["a"], side, flat, direction=Z, other=m["b"]).volume == pytest.approx(b.draft(m["a"], side, ((0, 0, .7), Z), other=m["b"]).volume, rel=1e-14)
    step = m.polyline([(-3, -3, .5), (0, -3, .5), (.3, -3, .9), (3, -3, .9)]).extrude((0, 6, 0))
    s = b.draft(m["a"], lambda f: abs(f.normal[0]) > .5, step, direction=Z, other=m["b"])
    assert s.volume == pytest.approx(12 - 1.5 * ((1.5**2 + 1.1**2) * tan(.1) + (.5**2 + .9**2) * tan(.07)), rel=1e-14)
    for match, f in {
        "runs along the direction": lambda: b.draft(.1, side, m.polyline([(-3, -3, .5), (0, -3, .5), (0, -3, .9), (3, -3, .9)]).extrude((0, 6, 0)), direction=Z, other=.1),
        "ends inside face": lambda: b.draft(.1, "ymax", m.arc(3, pi / 3, pi / 2, (0, -3, -2), normal=(0, -1, 0), xdir=(1, 0, 0)).extrude((0, 6, 0)), direction=Z),
        "does not reach the parting surface": lambda: b.draft(.1, side, arch(m, 1, 9.), direction=Z),
        "angle is too large": lambda: b.draft(1.2, side, arch(m), direction=Z, other=.1),
        "must be a sheet": lambda: b.draft(.1, side, b, direction=Z),
        "needs a direction": lambda: b.draft(.1, side, arch(m)),
        "between -90": lambda: b.draft(.1, side, ((0, 0, 1), Z), other=2.),
    }.items():
        with pytest.raises(ValueError, match=match):
            f()


def test_rings_in_one_piece():
    """Zones of a torus, whose seams at the equators are crossed by the parting line."""
    m = sc.Model(a=.1, b=.07)
    s = (m.torus(2, .6) & slab(m, -.3, .4)).draft(m["a"], curved, ((0, 0, .1), Z), other=m["b"])
    V = lambda r, k: volume(pi * r * r, 2 * pi * r, 0, .3, k * tan(.1)) + volume(pi * r * r, 2 * pi * r, 0, .4, k * tan(.07))
    assert s.volume == pytest.approx(V(2 + sqrt(.35), 1) - V(2 - sqrt(.35), -1), rel=1e-13)
    s = (m.torus(2, .6) & slab(m, -.3, .4)).draft(m["a"], curved, arch(m, 5, .2, .3), direction=Z, other=m["b"])
    assert not s.check()
    rebuild_check(s)
