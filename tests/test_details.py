"""Keyways, ring grooves, bolt circles and slots."""
import math
import os
import sys
import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc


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
