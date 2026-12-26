"""Faults found in the review of 2026-12-27: each gave a wrong shape without a word."""
import math
import sys
import warnings
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import structcad as sc


def _within(s, m, lo, hi, w=60):
    return (s & m.box(w, w, hi - lo, origin=(-w / 2, -w / 2, lo))).volume


@pytest.mark.parametrize("runout", [None, 0])
def test_thread_ends_at_the_shoulder(runout):
    m = sc.Model()
    bolt = m.cylinder(5, 20).tag("shank") + m.cylinder(8, 6, origin=(0, 0, 20))
    cut = bolt.thread("shank", "M10", None if runout is None else 20, runout=runout, real=True)
    assert _within(cut, m, 20, 26) == pytest.approx(math.pi * 64 * 6, rel=1e-10)
    assert cut.check() == []


def test_thread_leaves_the_bottom_of_a_hole():
    m = sc.Model()
    s = m.box(20, 20, 20, origin=(-10, -10, 0)) - m.cylinder(4.25, 12, origin=(0, 0, 8)).tag("bore")
    assert _within(s.thread("bore", "M10", real=True), m, 0, 8) == pytest.approx(3200, rel=1e-10)


@pytest.mark.parametrize("neck", [2, 2.6])
def test_thread_leaves_the_flange_behind_a_neck(neck):
    m = sc.Model()
    s = m.cylinder(5, 20).tag("shank") + m.cylinder(3, neck, origin=(0, 0, 20)) + m.cylinder(8, 6, origin=(0, 0, 20 + neck))
    assert _within(s.thread("shank", "M10", real=True), m, 20 + neck, 30 + neck) == pytest.approx(math.pi * 64 * 6, rel=1e-10)


def test_tools_leave_the_solid_beside_the_shaft():
    m = sc.Model()
    s = m.cylinder(20, 50).tag("shaft").fragment(m.box(10, 60, 50, origin=(20.01, -30, 0)))
    of = lambda f: "shaft" in f.tags and f.type == "cylinder"
    with pytest.raises(ValueError, match="beside the shaft"):
        s.keyway(of, 30, direction=(1, 0, 0))
    with pytest.raises(ValueError, match="beside the shaft"):
        s.ring_groove(of, size="DIN 471")
    with pytest.raises(ValueError, match="beside the shaft"):
        s.thread(of, pitch=3, real=True)
    assert s.keyway(of, 30, direction=(-1, 0, 0)).solids


def test_groove_through_the_wall():
    m = sc.Model()
    with pytest.raises(ValueError, match="falls into pieces"):
        (m.cylinder(20, 50).tag("s") - m.cylinder(18.9, 50)).ring_groove("s", (0, 0, 25), "DIN 471")


def test_counterbores_of_a_bolt_circle_overlap():
    with pytest.raises(ValueError, match="run into each other"):
        sc.Model().cylinder(55, 10).bolt_circle(16, 40, 9, center=(0, 0, 10), counterbore=(18, 5))


def test_flange_through_the_part():
    m = sc.Model()
    at = lambda e: abs(e.midpoint[0] - 50) < 1e-9 and abs(e.midpoint[1] - 15) < 1e-9 and e.midpoint[2] in (0, 2)
    top = lambda e: at(e) and e.midpoint[2] == 2
    with pytest.raises(ValueError, match="runs into"):
        (m.box(50, 30, 2) + m.box(5, 30, 30, origin=(20, 0, 0))).flange(top, 40, 3, sc.rad(170), measure="flat")
    with pytest.raises(ValueError, match="runs into"):
        m.box(50, 30, 2).flange(top, 6, 3, sc.rad(300), measure="flat")
    with pytest.raises(ValueError, match="runs into"):
        m.rect(50, 30).flange(at, 15, 3, sc.rad(300), measure="flat")
