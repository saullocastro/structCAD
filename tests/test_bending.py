"""Flanges, joggles and flat blanks against closed formulas."""
import math
import os
import sys
import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc

trapezoid = getattr(np, "trapezoid", None) or np.trapz
near = lambda v, w: abs(v - w) < 1e-9
right = lambda x, z: lambda e: near(e.midpoint[0], x) and near(e.midpoint[2], z)


@pytest.mark.parametrize("deg", [20, 90, 135, 165])
def test_flange_has_the_volume_and_the_blank_of_the_formula(deg):
    L, b, t, R, h, k = 50, 30, 2.0, 3.0, 60, .42
    m = sc.Model(t=t, R=R, a=math.radians(deg), h=h, k=k)
    s = m.box(L, b, m["t"]).flange(right(L, t), m["h"], m["R"], m["a"])
    a, f = math.radians(deg), h - (R + t) * math.tan(math.radians(deg) / 2)
    assert abs(s.volume / (b * (L * t + f * t + a * t * (R + t / 2))) - 1) < 1e-12 and not s.check()
    u = s.unfold(m["k"])
    assert abs(u.area / (b * (L + f + a * (R + k * t))) - 1) < 1e-12
    q, = u.info["bends"]
    assert abs(abs(q["angle"].value) - a) < 1e-12 and near(q["radius"].value, R) and near(q["allowance"].value, a * (R + k * t))
    assert len(u.edges_with("bend")) == 1 and near(u.edges_with("bend")[0].length, b)
    # derivatives of the length of the blank: t, R, a, h, k
    c = 1 / math.cos(a / 2) ** 2 / 2
    exact = [-math.tan(a / 2) + a * k, -math.tan(a / 2) + a, -(R + t) * c + R + k * t, 1, a * t]
    assert np.allclose(u.measure()["d_measure"], np.multiply(b, exact), atol=1e-8)


def test_tray_has_the_outer_size_and_its_blank():
    m = sc.Model(t=1.5, r=2.0)
    s = m.box(200, 120, m["t"]).flange("zmax", 30, m["r"], inside=True)
    lo, hi = s.bbox
    assert np.allclose(hi - lo, (200, 120, 30)) and len(s.solids) == 1 and not s.check()
    f = 26.5
    bend = math.pi / 2 * 1.5 * 2.75
    assert abs(s.volume - (193 * 113 * 1.5 + 2 * (193 + 113) * (bend + f * 1.5))) < 1e-8
    u = s.unfold()
    assert abs(u.area * 1.5 / s.volume - 1) < 1e-12 and len(u.edges_with("bend")) == 4
    assert np.allclose(np.subtract(*u.bbox[::-1])[:2], (193 + 2 * (f + math.pi / 2 * 2.75), 113 + 2 * (f + math.pi / 2 * 2.75)))


def test_mitred_corners_keep_the_gap_and_take_lips():
    m = sc.Model(g=.5)
    s = m.box(200, 120, 1.5).flange("zmax", 30, 2, inside=True, gap=m["g"])
    c = [f for f in s.faces if f.type == "plane" and near(abs(f.normal[0]), math.sqrt(.5)) and near(abs(f.normal[1]), math.sqrt(.5)) and f.centroid[0] < 10 and f.centroid[1] < 10]
    assert len(c) == 2 and abs(s.sheet([c[0]]).distance(s.sheet([c[1]])).value - .5) < 1e-9
    lips = s.flange("tip", 10, 2, gap=.5)
    assert len(lips.solids) == 1 and not lips.check() and np.allclose(np.subtract(*lips.bbox[::-1]), (200, 120, 30 + 2 + 1.5))
    assert len(lips.unfold().edges_with("bend")) == 8


def test_sheets_bend_like_plates():
    m = sc.Model(R=2.75)
    s = m.rect(193, 113).flange(None, 30, m["R"], gap=.5)
    f = 30 - 2.75
    assert not s.check() and len(s.solids) == 0 and abs(s.unfold().area / s.area - 1) < 1e-9
    down = m.rect(50, 30).flange(lambda e: near(e.midpoint[0], 50), 30, m["R"], -math.pi / 2)
    assert near(down.bbox[0][2], -30) and abs(down.area - 30 * (50 + f + math.pi / 2 * 2.75)) < 1e-9
    assert abs(down.thicken(1.5).volume / (down.area * 1.5) - 1) < 1e-12


def test_trim_relief_and_hem():
    m = sc.Model()
    plate = m.box(100, 60, 2)
    s = plate.flange(right(100, 2), 40, 3, inside=True, trim=(10, 20), relief=(2.5, 4))
    out, f, bend = 5, 35, math.pi / 2 * 2 * 4
    assert abs(s.volume - (100 * 60 * 2 - 30 * out * 2 - 2 * 2.5 * 9 * 2 + 30 * (bend + 2 * f))) < 1e-8
    assert abs(s.unfold().area * 2 / s.volume - 1) < 1e-12
    r = plate.flange("zmax", 40, 3, gap=.5, relief=(4, 4))
    assert len(r.solids) == 1 and not r.check() and len(r.unfold().edges_with("bend")) == 4
    hem = plate.flange(right(100, 2), 8, .5, math.pi, measure="flat")
    assert abs(hem.volume - 60 * 2 * (100 + 8 + math.pi * 1.5)) < 1e-9 and near(hem.bbox[1][2], 5)
    assert abs(hem.unfold().area - 60 * (108 + math.pi * 1.5)) < 1e-9


def test_joggle_keeps_volume_and_can_be_unfolded():
    m = sc.Model(d=2.0, r=3.0)
    s = m.box(100, 20, 2).joggle((0, 0, m["d"]), 12, m["r"], (40, 0, 0), (1, 0, 0))
    assert abs(s.volume - 4000) < 1e-8 and near(s.bbox[1][2], 4) and not s.check()
    w = m.rect(100, 20).joggle((0, 0, m["d"]), 12, m["r"], (40, 0, 0), (1, 0, 0))
    flat = math.sqrt(12**2 + 4 - 4 * 3 * 2)
    a = math.atan2(12, 6 - 2) - math.atan2(flat, 6)
    assert near(12, 6 * math.sin(a) + flat * math.cos(a)) and near(2, 6 * (1 - math.cos(a)) + flat * math.sin(a))
    u = w.unfold()
    assert abs(w.area - 20 * (88 + 6 * a + flat)) < 1e-8 and abs(u.area - w.area) < 1e-8 and not w.check()
    assert [round(q["angle"].value, 9) for q in u.info["bends"]] in ([round(a, 9), round(-a, 9)], [round(-a, 9), round(a, 9)])


def test_hole_in_a_bend_is_developed():
    m = sc.Model()
    s = m.box(100, 60, 2).flange(right(100, 2), 40, 2)
    hole = s - m.cylinder(1.4, 14, origin=(100.5, 30, -10))
    u = hole.unfold(0)                                                   # the inner side keeps its length
    x, th = np.linspace(-.9, 0, 200001), np.linspace(0, math.asin(1.9 / 4), 200001)
    # on the lower side the hole goes over the flat part and the bend of the radius 4, whose strips become 2 / 4 as wide
    area = trapezoid(2 * np.sqrt(np.maximum(1.96 - (x - .5)**2, 0)), x) + trapezoid(2 * np.sqrt(np.maximum(1.96 - (4 * np.sin(th) - .5)**2, 0)) * 2, th)
    below = lambda f: f.type == "plane" and near(f.normal[2], -1) and near(f.centroid[2], 0)
    cut = s.unfold(0, face=below).area - hole.unfold(0, face=below).area
    assert abs(cut / area - 1) < 1e-5
    assert u.info["error"] < 1e-5


@pytest.mark.parametrize("scale", [1e-3, 1e3])
def test_size_does_not_matter(scale):
    m = sc.Model()
    tray = m.box(200 * scale, 120 * scale, 1.5 * scale).flange("zmax", 30 * scale, 2 * scale, inside=True, gap=.5 * scale)
    one = m.box(200, 120, 1.5).flange("zmax", 30, 2, inside=True, gap=.5)
    assert abs(tray.volume / scale**3 / one.volume - 1) < 1e-9 and abs(tray.unfold().area / scale**2 / one.unfold().area - 1) < 1e-9


def test_what_cannot_be_bent_is_refused():
    m = sc.Model()
    plate = m.box(100, 60, 2)
    for a, k, words in (((right(100, 2), 4, 3), {}, "nothing is left behind"), ((right(100, 2), 40, 3), dict(trim=5, inside=True), "give relief"), (("zmax", 40, 3, 2.0), {}, "give the gap"),
                        ((right(100, 2), 40, 3, math.pi), {}, 'measure="flat"'), ((right(100, 2), 40, 3, -1), {}, "must be positive"), ((None, 40, 3), {}, "say which edges")):
        with pytest.raises(ValueError, match=words):
            plate.flange(*a, **k)
    with pytest.raises(ValueError, match="straight edge"):
        m.cylinder(5, 2).flange(lambda e: e.type == "circle", 9, 1)
    with pytest.raises(ValueError, match="do not fit into the length"):
        plate.joggle((0, 0, 2), 3, 3, (40, 0, 0), (1, 0, 0))
    with pytest.raises(ValueError, match="section changes"):
        (plate - m.cylinder(3, 2, origin=(45, 30, 0))).joggle((0, 0, 2), 12, 3, (40, 0, 0), (1, 0, 0))
    with pytest.raises(ValueError, match="without a radius"):
        (m.box(20, 10, 1) + m.box(1, 10, 20)).unfold()
    with pytest.raises(ValueError, match="close a ring"):
        m.box(20, 10, 8).fillet(2, lambda e: abs(e.tangent[2]) > .9).shell(.5, open=lambda f: abs(f.normal[2]) > .9).unfold()
    with pytest.raises(ValueError, match="overlap"):
        m.polygon([(0, 0, 0), (100, 0, 0), (100, 40, 0), (50, 40, 0), (50, 100, 0), (0, 100, 0)]).extrude((0, 0, 2)).flange("end", 20, 2, gap=.5).unfold()


def test_thickened_sheet_with_mitred_bends_has_a_blank():
    """The cut faces in the bends of closed corners are ruled surfaces; asking whether they continue the sheet smoothly was an error."""
    m = sc.Model(t=1.2, k=.42)
    s = m.rect(100, 60).flange(None, 20, 3 + m["t"] / 2, gap=1.8)
    u, w = s.thicken(m["t"]).unfold(m["k"]), s.unfold()
    assert not u.check() and len(u.edges_with("bend")) == 4
    # each side of the blank is shorter than that of the middle by the two bends of a quarter turn
    assert np.allclose(np.subtract(*w.bbox[::-1])[:2] - np.subtract(*u.bbox[::-1])[:2], math.pi * (.5 - .42) * 1.2, atol=1e-9)
