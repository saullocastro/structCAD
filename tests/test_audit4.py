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


def test_flange_at_a_flat_piece_shorter_than_the_sheet_is_thick():
    m = sc.Model()
    s = m.box(60, 40, 2).flange(lambda e: e.type == "line" and e.midpoint[0] == 60 and e.midpoint[2] == 2, 1, 3, measure="flat").flange("tip", 8, 3, measure="flat")
    volume = 40 * 2 * (60 + 1 + 8 + 2 * math.pi / 2 * 4)
    assert s.volume == pytest.approx(volume, rel=1e-12)
    assert s.unfold().area * 2 == pytest.approx(volume, rel=1e-9) and len(s.unfold().info["bends"]) == 2


def test_unfold_names_a_part_that_would_be_missing():
    m = sc.Model()
    s = m.box(100, 100, 2) + m.box(2, 30, 20, origin=(50, 20, 0))
    with pytest.raises(ValueError, match="unfold"):
        s.unfold()


@pytest.mark.parametrize("scale", [1e-3, 1, 1e3])
def test_coil_whose_turns_run_into_each_other(scale):
    m = sc.Model()
    coil = lambda p, h=9: m.sweep(scale, m.helix(5 * scale, pitch=p * scale, height=h * scale))
    with pytest.raises(ValueError, match="crosses itself"):
        coil(1.9)
    assert coil(2.05).check() == [] and coil(1.9, 1).check() == []


def test_path_that_comes_back_to_itself():
    m = sc.Model()
    path = lambda z: m.spline([(0, 0, 0), (10, 0, 0), (12, 6, 0), (6, 10, 0), (2, 5, 0), (5, -6, z)])
    with pytest.raises(ValueError, match="crosses itself"):
        m.sweep(1, path(2))
    assert m.sweep(1, m.circle(5)).volume == pytest.approx(math.pi * 10 * math.pi, rel=1e-9)


def test_joggle_does_not_fill_a_hole():
    m = sc.Model()
    step = lambda s: s.joggle((0, 0, 2), 12, 3, origin=(40, 0, 0), axis=(1, 0, 0))
    for s in (m.rect(100, 20) - m.disk(2, (46, 10, 0)), m.box(100, 20, 2) - m.cylinder(.02, 2, origin=(46, 10, 0))):
        with pytest.raises(ValueError, match="section changes"):
            step(s)
    s = m.rect(100, 20) - m.disk(2, (20, 10, 0))
    assert step(s).area - step(m.rect(100, 20)).area == pytest.approx(-4 * math.pi, rel=1e-9)


@pytest.mark.parametrize("z", [2, -1])
def test_unfold_says_that_a_boss_is_not_in_the_blank(z):
    m = sc.Model()
    s = m.box(60, 40, 2) + m.cylinder(3, 1, origin=(20, 20, z))
    with pytest.warns(UserWarning, match="not in the blank"):
        s.unfold(face="zmax" if z < 0 else "zmin")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m.box(60, 40, 2).flange("zmax", 12, 3).unfold()


def test_strip_that_would_lose_thickness():
    """Radius of the wire below half of the thickness: a piece of the parallel is lost."""
    m = sc.Model()
    w = m.spline([(0, 0, 0), (5, 4, 0), (10, 0, 0), (15, -4, 0), (20, 0, 0)])
    assert w.thicken(4).area == pytest.approx(4 * w.length, rel=1e-9)
    for t in (6, 8):
        with pytest.raises(ValueError, match="more tightly"):
            w.thicken(t)


def test_ball_on_a_joined_plate_is_named():
    m = sc.Model()
    ball = m.sphere(2, center=(5, 5, 12))
    with pytest.warns(UserWarning, match="touches only"):
        pair = m.box(10, 10, 10).fuse(m.box(10, 10, 10, origin=(10, 0, 0)), ball)
    with warnings.catch_warnings():                                     # said once
        warnings.simplefilter("error")
        pair.fuse(m.box(2, 2, 2, origin=(18, 8, 9)))


def test_fillets_too_large_for_a_groove_beside_a_marked_part():
    """Taking the groove away left a face without an outline: the process ended."""
    m = sc.Model()
    s = (m.cylinder(6, 28) - m.cylinder(7, .9, origin=(0, 0, 13.55)) + m.cylinder(5.4, 28)).fragment(m.circle(6, (0, 0, 11.2)))
    with pytest.raises((ValueError, RuntimeError), match="too large"):
        s.fillet(.7074, lambda e: e.concave)


def test_coils_of_other_sections():
    m = sc.Model()
    up = dict(frame=(0, 0, 1))
    path = lambda p: m.helix(5, pitch=p, height=9)
    oval = m.face(m.ellipse(.5, 1.5, (5, 0, 0), (0, 1, 0), (1, 0, 0)))
    bar = m.polygon([(4.5, 0, -1.5), (5.5, 0, -1.5), (5.5, 0, 1.5), (4.5, 0, 1.5)])
    for f in (lambda: m.sweep(oval, path(2), **up), lambda: m.sweep(bar, path(2), **up), lambda: m.sweep(1, path(2.2), scale=[(0, 1), (1, 1.4)]), lambda: m.sweep(m.circle(1, (5, 0, 0), (0, 1, 0)), path(1.9))):
        with pytest.raises(ValueError, match="crosses itself"):
            f()
    assert m.sweep(oval, path(3.2), **up).check() == [] and m.sweep(bar, path(3.1), **up).check() == []


def test_edge_with_the_same_face_on_both_sides_keeps_both():
    """Two cylinders touch the end of a third one from inside; one side of the line of contact got lost, and the shell was open."""
    m = sc.Model()
    a, b, c = m.cylinder(1, 3, (2, 2, 0), axis=(0, 1, 0)), m.cylinder(1.5, 1, (2, 2, 1), axis=(1, 0, 0)), m.cylinder(1, 3, (2, 3, 2), axis=(0, 0, 1))
    s = a.fuse(b, c)
    assert s.check() == [] and s.tessellate(.01) is not None
    assert (s.volume, (a + b + c).volume) == pytest.approx((24.1921533466, 24.1921533466), rel=1e-10)         # 24.190 by counting in 120 layers; it was 24.101
