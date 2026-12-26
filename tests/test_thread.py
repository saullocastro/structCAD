"""Threads: long ones through the kernel, and the ready ones of Shape.thread()."""
import math
import os
import sys
import time
import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc
from structcad.features import holes


def moment(p):
    """Integral of the radius over a polygon of points (radius, height)."""
    return abs(sum((a[0] * b[1] - b[0] * a[1]) * (a[0] + b[0]) for a, b in zip(p, p[1:] + p[:1]))) / 6


@pytest.mark.parametrize("turns", [20, 41, 80])
def test_long_thread_has_the_volume_of_its_section(turns):
    """A section that stays in the plane of the axis sweeps 2 pi times its moment in every turn. Crossings 20 turns apart were once taken for one, and the test for a body that crosses itself grew with the square of the turns."""
    m = sc.Model(P=1.5)
    P, R = m["P"], 5.0
    tooth = [(R + .05, 0), (R - .9, .35), (R - .9, .5), (R + .05, .85)]
    t = time.perf_counter()
    tool = m.sweep(m.polygon([(r, 0, z * P) for r, z in tooth]), m.helix(R, pitch=P, turns=turns), frame=(0, 0, 1))
    assert time.perf_counter() - t < 20                                 # 0.3 s; it was 57 s for 80 turns
    rod = m.cylinder(R, P * (turns + 2), origin=(0, 0, -P / 2)) - tool
    cut = .05 / .95 * .35
    groove = [(R, cut * 1.5), (R - .9, .35 * 1.5), (R - .9, .5 * 1.5), (R, (.85 - cut) * 1.5)]
    exact = math.pi * R**2 * 1.5 * (turns + 2) - 2 * math.pi * turns * moment(groove)
    assert len(rod.solids) == 1 and abs(rod.volume / exact - 1) < 1e-9
    assert abs(rod.measure()["d_measure"][0] - exact / 1.5) < 1e-7 * exact        # every height is a multiple of the pitch


def groove(R, bottom, P, wb, angle=math.pi / 3):
    """Section of the groove within a cylinder of the radius R."""
    w = wb + abs(R - bottom) * math.tan(angle / 2)
    return [(bottom, -wb), (bottom, wb), (R, w), (R, -w)]


H = math.sqrt(3) / 2


def test_cut_threads_have_the_volumes_of_iso_68():
    """Every plane normal to the axis cuts a thread in the same section, only turned: volume = area * length. A groove that ends at once has the section times its angle, also where it begins at the end face."""
    m = sc.Model()
    P, depth = 1.5, 5 / 8 * H * 1.5
    S = moment(groove(5, 5 - depth, P, P / 8))
    rod = m.cylinder(5, 30).thread("side", "M10", real=True)
    assert abs(rod.volume / (30 * math.pi * (25 - 2 * S / P)) - 1) < 1e-9
    bolt = m.cylinder(5, 30).tag("shank") + m.cylinder(8, 6, origin=(0, 0, 30))
    cut = bolt.thread("shank", "M10", 20, real=True, runout=0)
    assert abs((bolt.volume - cut.volume) / (2 * math.pi * S * 20 / P) - 1) < 1e-9
    assert abs(bolt.thread("shank", "M10", 20, real=True, runout=0, left=True).volume / cut.volume - 1) < 1e-10
    # the run-out: the section moves outwards by the depth and 5 % of the pitch, evenly
    whole, n = bolt.thread("shank", "M10", 20, real=True, runout=3), 4000
    lift = np.array([(k + .5) / n * (depth + .05 * P) for k in range(n)])
    more = sum(moment(groove(5, 5 - depth + u, P, P / 8)) for u in lift if u < depth) / n * 2 * math.pi * 3 / P
    assert abs((cut.volume - whole.volume) / more - 1) < 2e-3               # the section turns by the small slope of the run-out
    Dm = 10 - 2 * depth
    nut = (m.cylinder(9, 9) - m.cylinder(Dm / 2, 9).tag("bore")).thread("bore", "M10", real=True)
    assert abs(nut.volume / (9 * math.pi * (81 - Dm**2 / 4 - 2 * moment(groove(Dm / 2, 5, P, P / 16)) / P)) - 1) < 1e-9
    tr = m.cylinder(10, 24).thread("side", "Tr20x4", real=True)
    t = math.tan(math.radians(15))
    assert abs(tr.volume / (24 * math.pi * (100 - 2 * moment(groove(10, 8, 4, 1 - t, math.radians(30))) / 4)) - 1) < 1e-9
    assert not nut.check() and not whole.check() and not tr.check()
    # shaft and nut of one size have the same basic profile: they touch along the flanks, and the turned nut does not cut the shaft
    assert abs((rod & m.cylinder(5, 9, origin=(0, 0, 6))).volume / 9 - math.pi * (25 - 2 * S / P)) < 1e-7


def test_marks_give_the_name_and_leave_the_shape():
    m = sc.Model(l=12.0, d=8.5)
    s = m.box(60, 30, 20).hole(m["d"] / 2, (15, 15, 20), depth=16, tip=2).hole(m["d"] / 2, (40, 15, 20))
    t = s.thread(lambda f: f.type == "cylinder", "M10", m["l"], start=(0, 0, 20))
    assert abs(t.volume - s.volume) < 1e-9 * s.volume and not t.check()
    assert abs(sum(f.area for f in t.faces_with("thread=M10")) - 2 * math.pi * 8.5 * 12) < 1e-9
    assert [(q["name"], q["major"], q["pitch"]) for q in t.info["threads"]] == [("M10", 10.0, 1.5)] * 2 and abs(t.info["threads"][0]["minor"].value - 8.5) < 1e-12
    b = t.rebuild(l=9.0)
    assert abs(sum(f.area for f in b.faces_with("thread")) - 2 * math.pi * 8.5 * 9) < 1e-9
    assert "M10 (" in sc.Drawing(t).view("top").hole(holes(t)[0]).text
    left = m.cylinder(5, 20).thread("side", "M10x1", left=True)
    assert left.faces_with("thread=M10x1-LH")


@pytest.mark.parametrize("scale", [1e-3, 1.0, 1e3])
def test_threads_by_pitch_at_any_size(scale):
    m = sc.Model(P=1.5 * scale)
    s = m.cylinder(5 * scale, 9 * scale).thread("side", pitch=m["P"], real=True)
    exact = 9 * math.pi * (25 - 2 * moment(groove(5, 5 - 5 / 8 * H * 1.5, 1.5, 1.5 / 8)) / 1.5)
    assert abs(s.volume / scale**3 / exact - 1) < 1e-9 and not s.check()


def test_threads_that_do_not_fit_are_refused():
    m = sc.Model()
    bolt = m.cylinder(5, 30).tag("shank") + m.cylinder(8, 6, origin=(0, 0, 30))
    for a, k, words in ((("shank", "M12"), {}, "M12 does not fit the shaft of the diameter 10"), (("shank", "M9"), {}, "coarse pitch is known"), (("shank", "M10-LH"), {}, "left=True"),
                        (("shank", "M10", 40), {}, "length 40 is more"), (("shank", "M10", 29.5), dict(real=True), "do not fit on the 30"), (("end", "M10"), {}, "is a plane"),
                        (("shank",), dict(pitch=1, profile=(.6, 2.5, .2)), "is only 1"), (("shank", "M10"), dict(start=(0, 0, 30), real=True), "material beyond the end")):
        with pytest.raises(ValueError, match=words):
            bolt.thread(*a, **k)
    with pytest.raises(ValueError, match="both ends"):
        m.cylinder(5, 30).thread("side", "M10", 10)
    with pytest.raises(TypeError, match="not both"):
        bolt.thread("shank", "M10", pitch=1)
