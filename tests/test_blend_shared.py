"""Blends of edges next to faces that two solids share (verification/blends/shared.py has the random parts)."""
import os
import sys
from math import pi
import pytest
import structcad as sc
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verification", "blends"))
import shared  # noqa: E402

A = 1 - pi / 4


@pytest.mark.parametrize("seed", range(1000, 1030))
def test_random(seed):
    """Every solid right by a rule for points, and the volume and its derivative by the blended union."""
    name, what, why, _ = shared.run(seed)
    assert what == "right", (name, why)


def boss(m, n=1.):
    return m.box(6 * n, 4 * n, n).fragment(m.cylinder(m["R"], 2 * n, origin=(3 * n, 2 * n, n)))


def foot(n):
    return lambda e: e.type == "circle" and abs(e.midpoint[2] - n) < 1e-6 * n


@pytest.mark.parametrize("n", [1e-3, 1, 1e3])
def test_boss(n):
    """The boss gets the blend of its foot and the plate stays; theorem of Pappus. The mesh of both parts is conforming."""
    m = sc.Model(R=.8 * n, r=.3 * n)
    s = boss(m, n).fillet(m["r"], foot(n))
    way = .3 * (5 / 6 - pi / 4) / A                          # of the centroid from the wall
    assert [q.volume / n**3 for q in s.solids] == pytest.approx([24, 2 * pi * .64 + 2 * pi * (.8 + way) * A * .09], rel=1e-10)
    d = 4 * pi * .8 + 2 * pi * A * .09, 4 * pi * .8 * A * .3 + 6 * pi * (5 / 6 - pi / 4) * .09
    assert [x / n**2 for x in s.measure()["d_measure"]] == pytest.approx(list(d), rel=1e-9)
    assert not s.check() and not s.degenerate_parameters()
    assert len([f for f in s.faces if sum(f in q.faces for q in s.solids) == 2]) == 1
    if n == 1:
        assert s.mesh(.3).measure() == pytest.approx(s.volume, rel=1e-2)


def test_solids_stay():
    """The upright edge of a boss: the tools of the exact way once joined the plate and the boss."""
    m = sc.Model()
    s = m.box(6, 4, 1).fragment(m.box(2, 2, 2, origin=(2, 1, 1)))
    b = s.fillet(.3, lambda e: abs(e.midpoint[0] - 2) + abs(e.midpoint[1] - 1) + abs(e.midpoint[2] - 2) < 1e-9)
    assert [q.volume for q in b.solids] == pytest.approx([24, 8 - 2 * A * .09])


def test_two_radii():
    m = sc.Model()
    s = m.box(9, 3, 1)
    for x in (1, 5):
        s = s.fragment(m.box(1, 3, 2, origin=(x, 0, 1)))
    at = lambda x: lambda e: abs(e.midpoint[0] - x) + abs(e.midpoint[2] - 1) < 1e-9     # noqa: E731
    b = s.fillet({at(1): .2, at(2): .3, at(5): .4})
    assert [q.volume for q in b.solids] == pytest.approx([27, 6 + 3 * A * .13, 6 + 3 * A * .16], rel=1e-12)


def test_refused():
    m = sc.Model()
    s = m.box(1, 1, 1).fragment(m.box(1, 1, 1, origin=(1, 0, 0)))
    with pytest.raises(ValueError, match=r"continue each other at the edge at \(1, 0\.5, 1\)"):
        s.fillet(.1, lambda e: abs(e.midpoint[0] - 1) + abs(e.midpoint[2] - 1) < 1e-9)
