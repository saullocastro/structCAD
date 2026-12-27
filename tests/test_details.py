"""Keyways, ring grooves, bolt circles and slots."""
import math
import os
import sys
import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc
from structcad import details
from test_mesh import gradcheck


def cap(R, b, t):
    """Area between a circle and a groove of the width b whose bottom lies t below the outermost point."""
    return R**2 * math.asin(b / 2 / R) + b / 2 * math.sqrt(R**2 - b**2 / 4) - b * (R - t)


def test_keyways_have_the_volumes_of_din_6885():
    m = sc.Model()
    hub = m.cylinder(35, 40) - m.cylinder(20, 40).tag("bore")
    cut = hub.volume - hub.keyway("bore").volume                          # 12 wide, 3.3 deep
    under = 20**2 * math.asin(6 / 20) + 6 * math.sqrt(400 - 36)
    assert abs(cut - 40 * (12 * 23.3 - under)) < 1e-8
    shaft = m.cylinder(20, 80)
    s = shaft.keyway("side", 50)
    y, w = np.polynomial.legendre.leggauss(60)                            # strips across the axis; the ends are half circles
    y, w = 6 * y, 6 * w
    exact = float(((50 - 12 + 2 * np.sqrt(36 - y**2)) * (np.sqrt(400 - y**2) - 15)) @ w)
    assert abs((shaft.volume - s.volume) / exact - 1) < 1e-5 and not s.check() and s.faces_with("keyway")
    assert abs(cap(20, 12, 5) * 50 - exact) > 100                         # not the groove from end to end


def test_ring_grooves_follow_the_tables():
    m = sc.Model()
    s = m.cylinder(10, 40)
    assert abs(s.volume - s.ring_groove("side", (0, 0, 30), "DIN 471").volume - math.pi * (100 - 9.5**2) * 1.3) < 1e-8
    hub = m.cylinder(35, 40) - m.cylinder(20, 40).tag("bore")
    assert abs(hub.volume - hub.ring_groove("bore", size="DIN 472").volume - math.pi * (21.25**2 - 400) * 1.85) < 1e-8


def test_bolt_circle_and_slot():
    m = sc.Model()
    p = m.cylinder(55, 10)
    s = p.bolt_circle(4, 40, "M10", (0, 0, 10), start=math.radians(45), counterbore=(18, 6))
    assert abs(p.volume - s.volume - math.pi * 4 * (5.5**2 * 4 + 81 * 6)) < 1e-8 and s.contains((40, 0, 5)) > 0 > s.contains((40 / math.sqrt(2), 40 / math.sqrt(2), 5))
    assert abs(m.slot(30, 10, normal=(1, 2, 3)).area - 200 - 25 * math.pi) < 1e-9


def test_sizes_that_do_not_exist_are_refused():
    m = sc.Model()
    s = m.cylinder(10.5, 40)
    for f, words in ((lambda: s.ring_groove("side", size="DIN 471"), "no size of DIN 471 for the diameter 21"), (lambda: s.ring_groove("side", size="DIN 472"), "is for bores"), (lambda: s.keyway("side"), "needs a length"),
                     (lambda: s.keyway("side", 50), "past the cylinder"), (lambda: m.cylinder(80, 9).keyway("side", 5), "give width and depth"), (lambda: s.bolt_circle(4, 5, "M11"), "is not known"),
                     (lambda: s.bolt_circle(12, 5, "M8"), "run into each other"), (lambda: m.slot(5, 5), "must be larger"), (lambda: m.box(1, 1, 1).keyway("zmax"), "a cylinder is needed")):
        with pytest.raises(ValueError, match=words):
            f()


def test_one_detail_after_the_other_finds_the_shaft():
    """The walls of a keyway carry the names of its tool, but "side" still means the shaft. A hole along a rounded direction is a cylinder, not a cone."""
    m = sc.Model()
    s = m.cylinder(20, 100).keyway("side", 50).ring_groove("side", (0, 0, 92), "DIN 471")
    assert not s.check() and s.faces_with("keyway") and s.faces_with("groove")
    a = 2 * math.pi / 3 + math.pi / 2
    u = (math.cos(a), math.sin(a), 0)
    h = m.cylinder(40, 50).hole(3.4, (40 * u[0], 40 * u[1], 25), tuple(-c for c in u), depth=30)
    assert {f.type for f in h.faces} == {"plane", "cylinder"}


# ---- centre holes, undercuts, O-rings
def turned(P):
    """Volume of a closed outline (distance from the axis, height) that turns round the axis, from its corners."""
    r, z = np.array(P).T
    q, w = np.roll(r, -1), np.roll(z, -1)
    return abs(np.sum((r * w - q * z) * (r + q))) * math.pi / 3


@pytest.mark.parametrize("d", [1, 1.6, 2.5, 4, 6.3, 10])
def test_center_holes(d):
    D, t, D3, flank = details.CENTERS[d]
    m = sc.Model()
    s, h = m.cylinder(20, 40), (D - d) / 2 * math.sqrt(3)
    A = [(0, 0), (D / 2, 0), (d / 2, h), (d / 2, t), (0, t)]
    up = (D3 - D) / 2 / math.sqrt(3)
    B = [(0, 0), (D3 / 2, 0), (D / 2, up), (d / 2, up + h), (d / 2, up + t), (0, up + t)]
    a, b = np.array(A[1]), np.array(A[2])
    c = np.linalg.norm(b - a)
    k = np.array([b[1] - a[1], a[0] - b[0]]) / c                                           # away from the axis: the centre of the arc lies there, so the flank is round towards the axis
    centre = (a + b) / 2 + math.sqrt(flank**2 - c**2 / 4) * k
    w = np.linspace(*(math.atan2(*(p - centre)[::-1]) % (2 * math.pi) for p in (a, b)), 4001)
    R = [A[0], *(centre + flank * np.stack([np.cos(w), np.sin(w)], 1)), *A[3:]]
    for form, P in (("A", A), ("B", B), ("R", R)):
        x = s.center_hole(f"{form}{d:g}", (0, 0, 40))
        assert s.volume - x.volume == pytest.approx(turned(P), rel=1e-6) and x.check() == [] and x.faces_with("center")


def clip(P, a, b):
    """The part of an outline with a x + b y > 0."""
    out, h = [], [a * x + b * y for x, y in P]
    for k, p in enumerate(P):
        q, u, v = P[k - 1], h[k - 1], h[k]
        if u * v < 0:
            out.append(tuple(s + (t - s) * u / (u - v) for s, t in zip(q, p)))
        if v >= 0:
            out.append(p)
    return out


@pytest.mark.parametrize("bore", [False, True])
@pytest.mark.parametrize("form", ["E", "F"])
def test_undercuts(form, bore):
    """The outline drawn anew from r, t1, f, t2 and the angles of 15 and 8 degrees, as a polygon of small steps."""
    m = sc.Model()
    for (r, t), (f, t2, *_) in details.UNDERCUTS.items():
        x0 = r - (t2 if form == "F" else 0)
        a = np.linspace(0, math.pi / 2 + (math.radians(8) if form == "F" else 0), 2001)
        P = [(f, 0), (f - t / math.tan(math.radians(15)), t), *zip(x0 - r * np.sin(a), t - r * (1 - np.cos(a)))]
        if form == "F":
            P.append((0, P[-1][1] + P[-1][0] / math.tan(math.radians(8))))
        P.append((f, P[-1][1]))
        side = 1 if bore else -1
        below, rest = clip(P, 0, 1), clip(clip(P, 0, -1), -1, 0)                            # in the material of the cylinder, and above it in the shoulder; the remainder is air
        inside = sum(turned([(30 + side * y, x) for x, y in q]) for q in (below, rest) if len(q) > 2)
        s = m.cylinder(50, 40) - m.cylinder(30, 30, origin=(0, 0, 10)) if bore else m.cylinder(30, 40) + m.cylinder(50, 10, origin=(0, 0, -10))
        x = s.undercut(lambda e: e.concave, form, f"{r:g}x{t:g}")
        assert s.volume - x.volume == pytest.approx(inside, rel=2e-5) and x.check() == [] and x.faces_with("undercut")


def test_undercut_heights_are_those_of_the_table():
    """Column g of DIN 509, form F, from another column of the source: it follows from r, t2 and 8 degrees."""
    G = {(.2, .1): .9, (.4, .2): 1.1, (.6, .2): 1.4, (.6, .3): 2.1, (.8, .3): 2.3, (1, .4): 3.2, (1.2, .4): 3.4, (1, .2): 1.8, (1.2, .2): 2, (1.6, .3): 3.1, (2.5, .4): 4.8, (4, .5): 6.4}
    w = math.radians(8)
    for (r, t), g in G.items():
        assert abs(r * (1 + math.sin(w)) + (details.UNDERCUTS[r, t][1] - r * (1 - math.cos(w))) / math.tan(w) - g) <= .0501


def test_orings():
    sizes = details.ring_sizes()
    assert len(sizes) == 346 and sizes[4] == pytest.approx((1.778, 1.778)) and sizes[214] == pytest.approx((24.9936, 3.5306)) and sizes[475] == pytest.approx((658.876, 6.985))
    for v in details.AS568.values():                                       # the sizes grow, without a jump from a misprint
        d = np.array(v[1].split(), dtype=float)
        assert (np.diff(d) > 0).all() and np.diff(d).max() <= 1025
    m = sc.Model()
    s = m.cylinder(15, 40)
    x = s.oring_groove("side", "AS568-213", (0, 0, 12), clearance=.1)
    e = .112 * 25.4 - .05
    assert s.volume - x.volume == pytest.approx(math.pi * .1895 * 25.4 * (15**2 - (15 - e)**2), rel=1e-10)
    s = m.box(80, 80, 8)
    for pressure, sign in (("inside", -1), ("outside", 1)):
        d, w = sizes[128]
        x = s.oring_groove("zmax", "AS568-128", (40, 40, 8), pressure=pressure)
        a, b = d / 2 + (w if sign < 0 else 0), d / 2 + (w if sign < 0 else 0) + sign * .139 * 25.4
        assert s.volume - x.volume == pytest.approx(math.pi * abs(a * a - b * b) * .077 * 25.4, rel=1e-10) and x.check() == []


def test_details_mesh_and_step(tmp_path):
    m = sc.Model(r=20.0)
    s = m.cylinder(m["r"], 60) + m.cylinder(30, 20, origin=(0, 0, -20))
    s = s.undercut(lambda e: e.concave).center_hole("B4", (0, 0, 60)).center_hole("R4", (0, 0, -20), (0, 0, 1)).oring_groove(lambda f: f.type == "cylinder" and f.centroid[2] > 25 and abs(math.hypot(*f.point[:2]) - 20) < 1e-6, "AS568-219", (20, 0, 30))
    assert s.check() == []
    gradcheck(s.mesh(9.0))
    s.export(str(tmp_path / "s.step"))
    assert sc.read_step(str(tmp_path / "s.step")).volume == pytest.approx(s.volume, rel=1e-8)


def test_refusals_of_named_details():
    m = sc.Model()
    c = m.cylinder(5, 60)
    step = m.cylinder(20, 50) + m.cylinder(21.5, 20, origin=(0, 0, -20))
    for f, words in ((lambda: c.center_hole("A2.5", (3, 0, 60)), "outline"), (lambda: c.center_hole("A2.5", (0, 0, 50)), "plane face"), (lambda: c.center_hole("A2.5", (0, 0, 60), (0, 0, 1)), "into the material"), (lambda: c.center_hole("C2.5", (0, 0, 60)), "not known"),
                     (lambda: c.center_hole("A2.5x5", (0, 0, 60)), "is 5.3"), (lambda: step.undercut(lambda e: e.concave), "1.98 high|1.979 high"), (lambda: step.undercut(lambda e: e.midpoint[2] == 50), "inner corner"), (lambda: step.undercut(lambda e: e.concave, "E", "0.7x0.3"), "0.8x0.3"),
                     (lambda: m.cylinder(20, 40).oring_groove("side", "AS568-214"), "fit: -219"), (lambda: m.cylinder(20, 40).oring_groove("side", "AS568-060"), "-004 to -050"), (lambda: m.box(80, 80, 8).oring_groove("zmax", "AS568-128"), "centre"),
                     (lambda: m.box(80, 80, 8).oring_groove("zmax", "AS568-128", (10, 40, 8)), "leaves the face"), (lambda: m.box(80, 80, 1.9).oring_groove("zmax", "AS568-128", (40, 40, 1.9)), "leaves the face|falls|through")):
        with pytest.raises(ValueError, match=words):
            f()
