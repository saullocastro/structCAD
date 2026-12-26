"""Round joints whose pipe runs through itself, walls that fill a part, sheets whose thick parts run into each other."""
import math
import os
import sys
import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verification", "offsets"))
import rule  # noqa: E402
import structcad as sc  # noqa: E402


@pytest.mark.parametrize("seed", [950055, 950686, 950866, 950259, 950568])
def test_round_joints_along_sharply_bent_edges_follow_the_definition(seed):
    assert rule.run(seed, mesh=False)["what"] == "right"


def test_walls_that_fill_the_part_are_named():
    with pytest.raises(ValueError, match="fill the whole part"):
        b = sc.Model().box(20, 12, 8)
        b.shell(6.5, open="zmax")


def _channel(m, gap):
    q = [[(0, 0, z), (4, 0, z), (4, 2, z), (0, 2, z)] for z in (0, gap)]
    return m.fragment(m.polygon(q[0]), m.polygon([(0, 0, 0), (0, 2, 0), (0, 2, gap), (0, 0, gap)]), m.polygon(q[1]))


def test_parts_of_a_sheet_that_run_into_each_other():
    V = [_channel(sc.Model(), g).thicken(.5).volume for g in (.3, .3 + 1e-5, .3 - 1e-5)]
    assert abs(V[0] - 4.25 * 2 * .8) < 1e-9 and abs((V[1] - V[2]) / 2e-5 - 4.25 * 2) < 1e-6


def test_web_that_ends_at_a_fold():
    m = sc.Model()
    a, b = m.polygon([(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0)]), m.polygon([(2, 0, 0), (2, 2, 0), (4, 2, 1), (4, 0, 1)])
    r = m.fragment(a, b, m.polygon([(0, 1, 0), (2, 1, 0), (2, 1, 1), (0, 1, 1)])).thicken(.1)
    k = .05 * math.tan(math.atan(.5) / 2)                      # the web covers the sloping plate in a triangle of this width
    assert not r.check() and abs(r.volume - (.2 * (2 + 5**.5) + .19 - .1 * k * k / 4)) < 1e-9


def test_one_sided_thickness_of_a_moebius_strip_says_what_to_do():
    m, n = sc.Model(), 6
    P = [[(math.cos(u) * (3 + z * math.cos(u / 2)), math.sin(u) * (3 + z * math.cos(u / 2)), z * math.sin(u / 2)) for z in (-1, 1)] for u in np.linspace(0, 2 * math.pi, n + 1)]
    f = [m.polygon(t) for i in range(n) for t in ([P[i][0], P[i + 1][0], P[i + 1][1]], [P[i][0], P[i + 1][1], P[i][1]])]
    with pytest.raises(ValueError, match="fuse them"):
        m.fragment(*f).thicken(.1, "above")
