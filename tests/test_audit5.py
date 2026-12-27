"""Faults found by the review audit5: each gave a wrong shape or number without a word."""
import math
import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import structcad as sc


# ---- a common part as thin as the tolerance
def _threads(m):
    """M16 with a nut of one and a half turns, at the angle at which the threads fit."""
    bolt = m.cylinder(8, 30).thread("side", "M16", length=20, start=(0, 0, 30), real=True)
    nut = m.box(24, 24, 3, origin=(-12, -12, 0)).hole(diameter=16 - 5 / 8 * 3**.5 * 2, origin=(0, 0, 3)).thread(lambda f: f.type == "cylinder", "M16", real=True)
    return bolt, nut.rotate(-14 * math.pi).translate(0, 0, 12)


def test_overlap_of_a_nut_moved_by_about_the_tolerance():
    m = sc.Model()
    bolt, nut = _threads(m)
    per_mm = (bolt & nut.translate(0, 0, 1e-3)).volume * 1e3
    for up in (1e-5, 3e-6):                                               # .00025 and .00004 before, instead of .00076 and .00023; a longer nut gave a negative volume
        assert (bolt & nut.translate(0, 0, up)).volume == pytest.approx(per_mm * abs(up), rel=1e-2), up


# ---- thickened spirals
def _spiral(m, pitch, turns=1.7, n=40):
    q = np.linspace(0, 2 * math.pi * turns, n)
    return m.spline([(60 + (3 + pitch * x / (2 * math.pi)) * math.cos(x), (3 + pitch * x / (2 * math.pi)) * math.sin(x), 0) for x in q])


def _band(w, lo, hi, n=4000):
    """Area between the parallels at lo and hi (left of the way) of a plane curve, from its points and tangents: the integral of 1 - k d."""
    e, = w.edges
    p, t = (np.array([g(x) for x in np.linspace(0, 1, n + 1)])[:, :2] for g in (e.point_at, e.tangent_at))
    length, turn = np.linalg.norm(np.diff(p, axis=0), axis=1).sum(), np.diff(np.unwrap(np.arctan2(t[:, 1], t[:, 0]))).sum()
    return length * (hi - lo) - turn * (hi**2 - lo**2) / 2


@pytest.mark.parametrize("t", [.6, 1.0, 1.3])
def test_spiral_thicker_than_half_its_pitch_on_one_side(t):
    """The place on the moved surface was looked for beside the surface it was made from, where the next turn is nearer."""
    m = sc.Model()
    w = _spiral(m, 1.53)
    s = w.extrude((0, 0, 7))
    got = sorted(s.thicken(t, side=side).volume for side in ("above", "below"))
    assert got == pytest.approx(sorted(7 * _band(w, *q) for q in ((0, t), (-t, 0))), rel=1e-6)
    assert all(s.thicken(t, side=side).check() == [] for side in ("above", "below"))


def test_revolved_spiral_that_runs_into_its_own_end_is_refused():
    m = sc.Model()
    s = _spiral(m, 1.0, 1.2, 24).revolve(axis=(0, 1, 0))
    assert s.thicken(.8).check() == []
    with pytest.raises(ValueError, match="comes back to its own end"):              # made with crossing faces before; and the search for a way round it did not end
        s.thicken(1.02)


# ---- the place of a keyway
def test_keyway_lies_beside_the_point_that_is_given():
    m = sc.Model(a=0.3)
    shaft = m.cylinder(20, 100).tag("shaft")
    here = lambda s: np.mean([f.centroid for f in s.faces_with("keyway") if f.type == "plane"], axis=0)
    one = shaft.keyway("shaft", 30, at=(-20, 0, 30))                                # was cut at +x
    assert here(one)[0] < -15 and here(shaft.keyway("shaft", 30, at=(0, 20, 30)))[1] > 15
    assert here(shaft.keyway("shaft", 30, at=(0, 0, 30)))[0] > 15                   # on the axis: the first direction, as before
    assert here(shaft.keyway("shaft", 30, at=(-20, 0, 30), direction=(1, 0, 0)))[0] > 15
    assert one.keyway("shaft", 30, at=(20, 0, 30)).volume == pytest.approx(2 * one.volume - shaft.volume, rel=1e-12)
    s = shaft.keyway("shaft", 30, at=(20 * sc.cos(m["a"]), 20 * sc.sin(m["a"]), 30))
    assert math.atan2(*here(s)[1::-1]) == pytest.approx(.3) and math.atan2(*here(s.rebuild(a=2.0))[1::-1]) == pytest.approx(2.0)


# ---- sheets that touch along a line
def test_sheets_that_touch_do_not_cross():
    m = sc.Model()
    pipe = lambda z: m.cylinder(5, 40, origin=(20, 0, z), axis=(0, 1, 0)).sheet("side")
    r = m.collect(pipe(5), m.rect(40, 40))
    assert {d.kind for d in r.check()} == {"faces touch"}                           # "faces cross" before; there is no common edge, so it is not left out
    assert not m.fragment(pipe(5), m.rect(40, 40)).check()                          # which fragment() makes
    assert {d.kind for d in m.fragment(pipe(5.001), m.rect(40, 40)).check()} == set()
    for tilt in (.02, .5):                                                          # tangent nowhere: they cross
        both = m.collect(m.rect(40, 40), m.rect(40, 40).rotate(tilt, (1, 0, 0), (0, 20, 0)))
        assert "faces cross" in {d.kind for d in both.check()}
