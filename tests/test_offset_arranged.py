"""Offsets and shells whose faces vanish, split or meet for the first time: made from the arrangement of the moved surfaces (src/arrange.inl). All were refused before."""
import os
import sys
import numpy as np
import pytest
import structcad as sc
from test_mesh import gradcheck

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verification", "offsets"))
import rule  # noqa: E402
import structural  # noqa: E402
import thin  # noqa: E402


@pytest.mark.parametrize("draw, seed", [(rule, 840002), (rule, 840005), (rule, 840055), (rule, 840074), (rule, 840298), (structural, 24), (structural, 57), (structural, 104), (structural, 222)])
def test_by_the_rule(draw, seed):
    q = rule.run(seed, mesh=True, draw=draw.request)
    assert q["what"] == "right", q


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
def test_boss_beside_a_rib(k):
    """Inwards by 1.2: the boss (radius 1) and the rib (width 2) vanish, the walls of the plate stay: a box is left."""
    m = sc.Model(d=1.2 * k)
    s = m.box(20 * k, 12 * k, 6 * k) + m.cylinder(k, 3 * k, origin=(5 * k, 6 * k, 6 * k)) + m.box(2 * k, 12 * k, 4 * k, origin=(12 * k, 0, 6 * k))
    r = s.offset(-m["d"])
    assert not r.check()
    assert abs(r.volume / k**3 / ((20 - 2.4) * (12 - 2.4) * (6 - 2.4)) - 1) < 1e-10


def test_derivatives():
    m = sc.Model(d=1.2, w=2.)
    s = m.box(20, 12, 6) + m.box(m["w"], 5, 4, origin=(12, 0, 6)) + m.cylinder(1, 3, origin=(5, 6, 6))
    r = s.offset(-m["d"])
    gradcheck(r.mesh(2.))


def test_nothing_left():
    m = sc.Model()
    with pytest.raises(ValueError, match="nothing is left"):
        (m.box(20, 12, 2) + m.box(2, 12, 4, origin=(9, 0, 2))).offset(-1.4)


def test_no_change_of_what_worked():
    m = sc.Model(d=.5)
    r = m.box(4, 3, 2).offset(m["d"])
    assert abs(r.volume - 60) < 1e-10 and np.allclose(r._props()[1][0, 0], 2 * (4 * 3 + 5 * 3 + 5 * 4), atol=1e-9)


@pytest.mark.parametrize("seed", [840066, 840101, 840169, 840188, 840205, 840004, 840016, 840099, 840146, 840115, 840157, 840232])
def test_by_the_rule_offsets2(seed):
    """Smooth edges that end at a step, pointed corners, pockets in an open face, layers past an open plane, tapered cones; the last three with round joints."""
    q = rule.run(seed)
    assert q["what"] == "right", q


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
@pytest.mark.parametrize("r, t", [(.81, .984), (2., 3.), (.3, 5.)])
def test_round_joints_around_a_narrow_hole(r, t, k):
    """A hole narrower than the distance: what stays free above and below it is the space between the arcs that meet on the axis."""
    m = sc.Model()
    s = (m.box(20 * k, 20 * k, 8 * k) - m.cylinder(r * k, 20 * k, origin=(10 * k, 10 * k, -5 * k))).offset(t * k, joints="round")
    a, b = 20., 8.
    whole = a * a * b + 2 * (a * a + 2 * a * b) * t + np.pi * t * t * (2 * a + b) + 4 / 3 * np.pi * t**3
    # integral of q (t - sqrt(t^2 - (r - q)^2)) from 0 to r, with p = r - q
    w = np.sqrt(t * t - r * r)
    free = 4 * np.pi * (t * r * r / 2 - r * (r * w + t * t * np.arcsin(r / t)) / 2 + (t**3 - w**3) / 3)
    assert abs(s.volume / k**3 / (whole - free) - 1) < 1e-10 and not s.check()
    assert abs(s.mesh(4 * k).measure() / s.volume - 1) < .02


@pytest.mark.parametrize("seed", [63, 88, 94, 95, 98, 1011, 1061])
def test_thin_parts(seed):
    """Drafted walls, blends smaller than the thickness, slots that close: corner blends whose moved ring runs through its axis, inclined seams."""
    q = thin.run(seed)
    assert q["what"] == "right", q


def test_refusal_is_one_sentence():
    m = sc.Model()
    s = m.box(30, 24, 20) - m.cylinder(3, 60, origin=(12, 24, -20), axis=(.3, -.3, 1))
    with pytest.raises(ValueError) as e:
        for t in (2., 3.5, 5., 7.):
            s.offset(t, joints="round")
    w = str(e.value)
    assert w.startswith("offset: ") and w.count("offset: ") == 1 and w.count("near (") == 1 and "topology" not in w and w.endswith("may work")


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
@pytest.mark.parametrize("r1", [0., .4])
def test_round_joints_at_a_cone_far_from_a_narrow_hole(r1, k):
    """A hole narrower than the distance changes the topology, a cone with or without a tip far from it does not: what both add to the offset of the plate adds up."""
    def volume(hole, cone):
        m = sc.Model()
        s = m.box(40 * k, 20 * k, 6 * k)
        if cone:
            s = s + m.cone(3 * k, r1 * k, 5 * k, origin=(30 * k, 10 * k, 6 * k))
        if hole:
            s = s - m.cylinder(.8 * k, 20 * k, origin=(8 * k, 10 * k, -5 * k))
        r = s.offset(1.2 * k, joints="round")
        assert not r.check()
        return r.volume
    assert volume(True, True) - volume(True, False) == pytest.approx(volume(False, True) - volume(False, False), rel=1e-7)


@pytest.mark.parametrize("seed", [900561, 901028, 900740, 900965, 950572, 900316, 901351, 900656, 900399, 900609])
def test_by_the_rule_offsets3(seed):
    """Pointed joints that end where no surface is, chosen by cells; round joints at tips of cones; the last one needed the test of the body against the definition."""
    q = rule.run(seed)
    assert q["what"] == "right" or seed == 900609 and q["what"] == "refused", q


def test_a_doubtful_joint_is_refused():
    """The cells close here to a body that lacks a part of the sharp joint: it must not be returned."""
    assert rule.run(950224)["what"] in ("refused", "right")


@pytest.mark.parametrize("seed, made", [(970583, True), (1100010, True), (1100037, True), (1103249, True), (1103685, True), (1100752, True), (1100452, False), (1101108, False), (1102402, False), (1101012, False)])
def test_no_wrong_result_without_a_message(seed, made, monkeypatch):
    """Walls that ended at the plane of an open face far from this face, and joints of the wrong length: once wrong, now right or refused. 1100752 has a cell where both answers are right. The pipes of 1101012 missed their neighbours."""
    monkeypatch.setattr(rule, "DEEP", 5)
    q = rule.run(seed, mesh=False)
    assert q["what"] == "right" or not made and q["what"] == "refused", q


def test_side_beside_the_tip_of_a_fold():
    """The derivative along a pipe vanishes at the tips of its folds: rounding chose the normal, and with it the side of 22 of 500 points there (request 1301795). The normal now comes from the centre line."""
    P, _, _, _, _, t = rule.request(np.random.default_rng(1301795))
    m = rule.sc.Model()
    s = P[0].make(m)
    for p in P[1:]:
        s = s + p.make(m) if p.sign > 0 else s - p.make(m)
    r = s.offset(-t, joints="round")
    x = np.concatenate([np.array(c) + .15 * np.random.default_rng(0).normal(size=(150, 3)) for c in ((11.007, 6.742, 24.81), (10.939, 6.829, 25.002))])
    depth = -np.asarray(s.distances(x).value)
    k = abs(depth - t) > 1e-4
    assert ((np.asarray(r.distances(x).value) < 0) == (depth > t))[k].all()
    assert [r.contains(tuple(p)) > 0 for p in x[k]] == (depth > t)[k].tolist()
