"""Involute splines of DIN 5480 and ISO 4156 against the definition of the involute, published diameters and rebuilt parts."""
import math
import os
import sys
import numpy as np
import pytest
from math import acos, asin, cos, hypot, pi, sin, sqrt, tan
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc
from test_mesh import gradcheck


def area(z, base, half, tip, root, q_tip, q_root):
    """Integral of the angle of a tooth over the radius; `half` is half of it on the base circle."""
    inv = lambda r: tan(acos(min(1, base / r))) - acos(min(1, base / r))
    flank = lambda r: half - inv(r) if r > base else half
    fillets = []
    if q_root:
        o = root + q_root
        L = sqrt(max(o * o - base * base, 0))
        fillets.append((half - inv(o) + q_root / base, o, q_root, -1, hypot(base, L - q_root)) if L > q_root else (half + asin(q_root / o), o, q_root, -1, sqrt(o * o - q_root**2)))
    if q_tip:
        o = tip - q_tip
        fillets.append((half - inv(o) - q_tip / base, o, q_tip, 1, hypot(base, sqrt(o * o - base * base) + q_tip)))

    def angle(r):
        for c, o, q, side, touch in fillets:
            if (r - touch) * side > 0:
                return c + side * acos(max(-1, min(1, (r * r + o * o - q * q) / (2 * r * o))))
        return flank(r)
    cuts = sorted({root, tip, *(f[4] for f in fillets), *((base,) if root < base < tip else ())})
    x, w = np.polynomial.legendre.leggauss(60)
    total = 0.0
    for a, b in zip(cuts, cuts[1:]):                                      # the angle has roots at the ends: r = a + (b - a) sin^2
        s = pi / 4 * (x + 1)
        total += sum(pi / 4 * w * (b - a) * np.sin(2 * s) * [2 * r * angle(r) for r in a + (b - a) * np.sin(s)**2])
    return pi * root**2 + z * total


@pytest.mark.parametrize("d, m, z", [(30, 2, 14), (25, 1.25, 18), (10, .8, 11), (120, 3, 38), (20, 2, 8), (15, 2, 6)])
def test_din_5480(d, m, z):
    M, a = sc.Model(), pi / 6
    x = (d / m - z - 1.1) / 2
    half = (pi / 2 + 2 * x * tan(a)) / z + tan(a) - a
    s, h = M.involute_spline(f"W{d:g}x{m:g}x{z}"), M.involute_spline(f"N{d:g}x{m:g}x30x{z}")
    assert s.area == pytest.approx(area(z, m * z * cos(a) / 2, half, d / 2 - .1 * m, d / 2 - 1.1 * m, 0, .16 * m), rel=1e-9)
    assert h.area == pytest.approx(area(z, m * z * cos(a) / 2, half, d / 2, d / 2 - m, .16 * m, 0), rel=1e-9)
    assert s.check() == h.check() == []


@pytest.mark.parametrize("name, major, tip, minor, root", [("30P", 1.5, 1, 1.5, .2), ("30R", 1.8, 1, 1.8, .4), ("37.5", 1.4, .9, 1.4, .3), ("45", 1.2, .8, 1.2, .25)])
def test_iso_4156(name, major, tip, minor, root):
    M, m, z = sc.Model(), 2.5, 24
    a = math.radians(float(name.rstrip("PR")))
    half = pi / 2 / z + tan(a) - a
    s, h = M.involute_spline(f"EXT {z}z x {m}m x {name}"), M.involute_spline(f"INT {z}z x {m}m x {name}")
    assert s.area == pytest.approx(area(z, m * z * cos(a) / 2, half, m * (z + tip) / 2, m * (z - minor) / 2, 0, root * m), rel=1e-9)
    inner = min(hypot(*v.point[:2]) for v in h.vertices)
    assert h.area == pytest.approx(area(z, m * z * cos(a) / 2, half, m * (z + major) / 2, inner, root * m, 0), rel=1e-9)
    assert m * (z - minor) / 2 < inner < m * z / 2 and s.check() == h.check() == []


@pytest.mark.parametrize("name, q", [("W30x2x14", .32), ("N30x2x14", .32), ("W20x2x8", .32), ("EXT 24z x 1m x 45", .25), ("INT 24z x 1m x 30R", .4)])
def test_fillets_are_tangent_and_have_their_radius(name, q):
    s = sc.Model().involute_spline(name)
    n = 0
    for e in s.edges:
        p = [np.array(e.point_at(f)[:2]) for f in (0, .5, 1)]
        if e.type != "circle" or abs(np.linalg.norm(p[0]) - np.linalg.norm(p[2])) < 1e-9:
            continue
        a, b, c = np.linalg.norm(p[1] - p[2]), np.linalg.norm(p[0] - p[2]), np.linalg.norm(p[0] - p[1])
        assert a * b * c / (2 * abs(np.linalg.det([p[1] - p[0], p[2] - p[0]]))) == pytest.approx(q, rel=1e-9)
        for v, f in zip(e.vertices, (0, 1)):
            o = next(o for o in s.edges if o != e and v in o.vertices)
            t = np.array(o.tangent_at(0 if o.vertices[0] == v else 1))
            assert abs(np.linalg.det([t[:2], np.array(e.tangent_at(f))[:2]])) < 1e-7
        n += 1
    assert n == 2 * len([e for e in s.edges if e.type == "nurbs"]) / 2


def test_shaft_fits_in_its_hub():
    """With a clearance c on the pitch circle the flanks are c / 2 cos(30 degrees) apart all along: parallel involutes."""
    m = sc.Model(c=.1)
    kw = dict(teeth=14, module=2.0, diameter=30.0)
    shaft = m.involute_spline(**kw, allowance=m["c"]).extrude(20)
    hub = m.cylinder(22, 20) - m.involute_spline(**kw, internal=True).extrude(20)
    flanks = lambda f: f.type == "nurbs"
    assert shaft.sheet(flanks).distance(hub.sheet(flanks)).value == pytest.approx(.05 * cos(pi / 6), rel=1e-8)
    assert .98 < shaft.distance(hub).value / (.05 * cos(pi / 6)) < 1                                    # a corner of the hub is nearer to a fillet of the shaft
    assert not (shaft & hub).solids
    W = m.involute_spline("W30x2x14").area
    assert m.involute_spline(**kw).area == pytest.approx(W, rel=1e-13)


def test_derivatives_follow_from_the_scale():
    """The area is homogeneous of the second degree in the three lengths."""
    p = dict(m=2.0, d=30.3, a=.05)
    m = sc.Model(**p)
    for i in (False, True):
        v = m.involute_spline(teeth=14, module=m["m"], diameter=m["d"], internal=i, allowance=m["a"]).measure()
        assert np.dot(v["d_measure"], list(p.values())) == pytest.approx(2 * v["measure"], rel=1e-12)


def test_mesh_step_and_size(tmp_path):
    m = sc.Model(b=8.0, d=30.2)
    s = m.involute_spline(teeth=14, module=2.0, diameter=m["d"]).extrude(m["b"])
    gradcheck(s.mesh(4.0))
    s.export(str(tmp_path / "s.step"))
    assert sc.read_step(str(tmp_path / "s.step")).volume == pytest.approx(s.volume, rel=1e-9)
    for k in (1e-3, 1e3):
        assert m.involute_spline(teeth=14, module=2 * k, diameter=30 * k).area == pytest.approx(k * k * m.involute_spline("W30x2x14").area, rel=1e-11)


def test_refusals_of_splines():
    m = sc.Model()
    for f, words in ((lambda: m.involute_spline("W30x2x15"), "13 or 14 teeth"), (lambda: m.involute_spline("Z30"), "W30x2x14"), (lambda: m.involute_spline("EXT 24z x 2m x 30"), "30P"), (lambda: m.involute_spline("W10x2x4"), "at least 6"),
                     (lambda: m.involute_spline("W30x2x14", allowance=2.9), "end in a point"), (lambda: m.involute_spline("N30x2x14", allowance=3.5), "no tooth is left")):
        with pytest.raises(ValueError, match=words):
            f()
    for kw in ({}, dict(teeth=14), dict(size="W30x2x14", internal=True), dict(size="W30x2x14", teeth=14)):
        with pytest.raises(TypeError):
            m.involute_spline(**kw)
