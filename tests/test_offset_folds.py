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


def test_shallow_fold_between_the_borders():
    """The rim of two cylinders bends 0.7 % more sharply than the pipe allows, at 0.8 of its section only: the fold was overlooked, the pipe ran back through itself, and points were on the wrong side (rule.py 1100199)."""
    m = sc.Model()
    o, R, q, t = np.array([15.535524100202178, 15.621836894283966]), 13.89400634898043, 4.440002303798154, 4.282293923802519
    s = m.cylinder(R, 17.431014768889092, origin=(*o, 0)) + m.cylinder(q, 42.01633257574871, origin=(7.4740476904790745, 17.867870595084703, 7.482214582200348), axis=(1, 0, 0))
    r = s.offset(-t, joints="round")
    assert not r.check()
    F = r.tessellate()                                      # its normals beside a fold came from rounding, and it was refined without end
    assert F.deviation < .1
    y = np.array([28.826, 16.857, 5.146]) + .3 * np.random.default_rng(1).normal(size=(200, 3))
    depth = -np.asarray(s.distances(y).value)               # in the part itself, whose faces are cylinders and planes
    assert (depth > 0).sum() > 150 and ((np.asarray(r.distances(y).value) < 0) == (depth > t))[abs(depth - t) > 1e-3].all()
