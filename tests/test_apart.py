"""Small tools and blends on a large part: what is far from them is taken off for the operation and comes back (src/apart.cpp)."""
import math
import sys
import time
from pathlib import Path

import pytest
import structcad as sc

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "verification" / "robust"))
from one_by_one import run  # noqa: E402


def plate(m, n, r):
    return m.box(10 * n, 10 * n, 4).cut([m.cylinder(r, 9, origin=(10 * i + 5, 10 * j + 5, -2)) for i in range(n) for j in range(n)])


@pytest.mark.parametrize("d", [k * 1e-13 for k in range(-2, 3)])
def test_holes_one_by_one(d):
    """Volume, derivatives and number of faces of a plate with 36 holes, cut one after the other; then bosses in the same way."""
    m = sc.Model(r=3. + d, h=2.)
    s = m.box(60, 60, 4)
    for i in range(36):
        s = s - m.cylinder(m["r"], 9, origin=(10 * (i % 6) + 5, 10 * (i // 6) + 5, -2))
    q, r = s.measure(), m["r"].value
    assert q["measure"] == pytest.approx(14400 - 36 * 4 * math.pi * r * r, rel=1e-12)
    assert q["d_measure"][m.names.index("r")] == pytest.approx(-36 * 8 * math.pi * r, rel=1e-10)
    assert len(s.faces) == 6 + 72 and not s.check() and not s.degenerate_parameters()
    for i in range(36):
        s = s + m.cylinder(1, m["h"], origin=(10 * (i % 6) + 10, 10 * (i // 6) + 5, 4)) if i % 6 < 5 else s
    assert s.volume == pytest.approx(14400 - 36 * 4 * math.pi * r * r + 30 * 2 * math.pi, rel=1e-12) and not s.check()


def test_tool_inside_of_a_large_hole():
    """The tool touches nothing, stands free, or cuts a bridge in a hole that is larger than itself."""
    m = sc.Model()
    s = plate(m, 6, 2) - m.cylinder(20, 9, origin=(30, 30, -2))
    v = s.volume
    assert (s - m.cylinder(3, 9, origin=(30, 30, -2))).volume == pytest.approx(v, rel=1e-13)
    two = s + m.cylinder(3, 4, origin=(30, 30, 0))
    assert len(two.solids) == 2 and two.volume == pytest.approx(v + 36 * math.pi, rel=1e-12)
    apart = plate(m, 6, 2) - m.box(1, 99, 9, origin=(29.5, -5, -2))
    assert len(apart.solids) == 2 and not apart.check()


@pytest.mark.parametrize("seed", range(4))
def test_random_tools(seed):
    assert run(seed, 40).startswith("right")


@pytest.mark.parametrize("op", ["fillet", "chamfer"])
def test_blend_of_one_rim(op):
    """One rim of a plate with 36 holes: the material that is taken away, by a formula, and its derivative."""
    m = sc.Model(q=.5, r=3.)
    s = plate(m, 6, m["r"])
    b = getattr(s, op)(m["q"], lambda e: e.type == "circle" and abs(e.midpoint[2] - 4) < 1e-9 and math.dist(e.midpoint[:2], (25, 25)) < 3.1)

    def gone(q):                                            # area of the section times the way of its centroid
        area, first = (q * q * (1 - math.pi / 4), q**3 * (5 / 6 - math.pi / 4)) if op == "fillet" else (q * q / 2, q**3 / 6)
        return 2 * math.pi * (3 * area + first)
    q = b.measure()
    assert s.volume - q["measure"] == pytest.approx(gone(.5), rel=1e-8)
    e = 1e-5
    assert -q["d_measure"][m.names.index("q")] == pytest.approx((gone(.5 + e) - gone(.5 - e)) / (2 * e), rel=1e-6)
    assert not b.check() and len(b.faces) == len(s.faces) + 2


def test_time_of_a_cut():
    """The time of one cut hardly depends on the number of holes that are there: 16 times as many may cost 8 times as much (25 times without this)."""
    t = []
    for n in (7, 28):
        m = sc.Model()
        s = plate(m, n, 3)
        s.volume
        best = 1e9
        for k in range(25):                                             # the systems for the tests are busy now and then
            t0 = time.perf_counter()
            s - m.cylinder(.5, 9, origin=(10 * (k % 5) + 10, 10, -2))
            best = min(best, time.perf_counter() - t0)
        t.append(best)
    assert t[1] < 8 * t[0]
