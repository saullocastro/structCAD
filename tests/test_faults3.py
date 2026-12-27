"""Faults found by the showcase notebooks and the review audit4: sheets that ran into themselves, slow answers, short ways that were missing."""
import math
import sys
import time
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import structcad as sc


def _walls(s, h):
    """Smallest distance between the plane end walls of the flanges above the height h."""
    w = [s.sheet([f]) for f in s.faces if "side" in f.tags and f.type == "plane" and f.point[2] > h and f.area < 60]
    return min(d for i, a in enumerate(w) for b in w[i + 1:] for d in [float(a.distance(b))] if d > 1e-9)


# ---- thickened sheets that run into themselves
@pytest.mark.parametrize("gap", [.4, .6])
def test_flanges_that_meet_when_thick_become_one_body(gap):
    m = sc.Model()
    s = m.rect(100, 60).flange(None, 20, 3.6, gap=gap).thicken(1.2)
    assert s.check() == [] and len(s.solids) == 1
    wide = m.rect(100, 60).flange(None, 20, 3.6, gap=.86).thicken(1.2)          # the walls stay apart above 1.2 / sqrt(2)
    assert wide.check() == [] and wide.volume < s.volume


def test_flanges_that_meet_on_one_side_are_refused_with_the_place():
    m = sc.Model()
    with pytest.raises(ValueError, match=r"thicken: parts of the sheet are nearer.*run into each other \(102\.4, -2\.4, .*thickness="):
        m.rect(100, 60).flange(None, 20, 3.6, gap=.6).thicken(1.2, "above")


def _spiral(m, pitch):
    r = lambda a: 5 + pitch * a / (2 * math.pi)
    return m.spline([(math.cos(a) * r(a), math.sin(a) * r(a), 0) for a in np.arange(40) * .4]).extrude((0, 0, 8))


def test_spiral_with_turns_nearer_than_the_thickness():
    m = sc.Model()
    with pytest.raises(ValueError, match="nearer to each other than the thickness"):
        _spiral(m, .9).thicken(1.0)
    assert _spiral(m, 1.1).thicken(1.0).check() == []


@pytest.mark.parametrize("height", [1., 4.])
def test_waves_of_a_spline_do_not_look_like_a_sheet_that_comes_back(height):
    m = sc.Model()
    w = m.spline([(x, height * math.sin(x), 0) for x in np.linspace(0, 12, 50)])
    s = w.extrude((0, 0, 5)).thicken(.05)
    assert abs(s.volume / (w.length * 5 * .05) - 1) < 1e-6                      # the bends to both sides cancel but for the ends


def test_check_of_mitred_bends_is_fast():
    m = sc.Model()
    s = m.rect(100, 60).flange(None, 20, 3.6, gap=1.).thicken(1.2)
    t = time.perf_counter()
    assert s.check() == []
    assert time.perf_counter() - t < 1.5                                        # 4 s before, 0.1 s now


# ---- the gap of the metal, trim at corners
@pytest.mark.parametrize("angle", [math.pi / 2, 1.2])
def test_gap_of_the_metal(angle):
    m = sc.Model(t=1.2, g=.4)
    s = m.rect(100, 60).flange(None, 20, 3.6, angle, gap=m["g"], thickness=m["t"]).thicken(m["t"])
    assert s.check() == [] and abs(_walls(s, 1) - .4) < 1e-9
    r = s.rebuild(t=1.5, g=.7)
    assert abs(_walls(r, 1) - .7) < 1e-9


def test_gap_of_the_metal_is_refused_where_it_has_no_meaning():
    m = sc.Model()
    with pytest.raises(ValueError, match="give the gap as well"):
        m.rect(100, 60).flange(None, 20, 3, thickness=1)
    with pytest.raises(ValueError, match="that of the metal already"):
        m.box(100, 60, 1).flange("zmax", 20, 3, gap=.5, thickness=1)


def test_trim_where_corners_meet():
    m = sc.Model()
    plate, one = m.box(100, 60, 1.2), math.pi / 2 * 1.2 * 3.6 + (20 - 4.2) * 1.2      # section of a flange
    s = plate.flange("zmax", 20, 3, trim=6)
    assert s.check() == [] and abs(s.volume - (7200 + 2 * (88 + 48) * one)) < 1e-8
    assert abs(plate.flange("zmax", 20, 3, trim=6, gap=.5).volume - s.volume) < 1e-8   # nothing is left to be mitred
    half = plate.flange("zmax", 20, 3, trim=(6, 0))
    assert half.check() == [] and abs(half.volume - (7200 + 2 * (94 + 54) * one)) < 1e-8
    assert plate.flange("zmax", 20, 3, trim=(8, 0), gap=.5, inside=True, relief=(8, 1)).check() == []
    with pytest.raises(ValueError, match="relief"):
        plate.flange("zmax", 20, 3, trim=6, inside=True)


# ---- threads that fit into each other, equal pairs of an assembly
def _bolt_and_nut(m, length=30.):
    """M16 with its nut of 13 mm, at the angle at which the threads fit."""
    bolt = m.cylinder(8, length).thread("side", "M16", length=20, start=(0, 0, length), real=True)
    nut = m.box(24, 24, 13, origin=(-12, -12, 0)).hole(diameter=16 - 5 / 8 * 3**.5 * 2, origin=(0, 0, 13)).thread(lambda f: f.type == "cylinder", "M16", real=True)
    return bolt, nut.rotate(2 * math.pi * ((length - 5 - length) / 2 + .5)).translate(0, 0, length - 18)


def test_overlap_of_threads_that_fit():
    m = sc.Model()
    bolt, nut = _bolt_and_nut(m)
    t = time.perf_counter()
    assert (bolt & nut).volume == 0                                             # 9 s before
    t = time.perf_counter() - t
    assert not bolt.interferes(nut) and bolt.interferes(nut, touching=True) and [c.state for c in m.clearance([bolt, nut], 0)] == ["touch"]
    for up in (1e-2, 1e-3, 1e-4, 1e-5):                                          # flanks that run beside each other in the metal do not cross: a contact, it was said
        assert bolt.interferes(nut.translate(0, 0, up)), up
    assert t < 8


def test_equal_pairs_are_computed_once(monkeypatch):
    m = sc.Model(R=40., a=.3)
    rod, block = m.cylinder(3, 20), m.box(8, 8, 6, origin=(2, -4, 5))
    A = sc.Assembly("ring")
    for k in range(6):
        w = k * math.pi / 3
        x, y = m["R"] * math.cos(w), m["R"] * math.sin(w)
        A.add(rod.rotate(m["a"]).translate(x, y, 0), f"rod {k}")
        A.add(block.rotate(m["a"]).translate(x, y, 0), f"block {k}", at=(0, 0, k * 0.0))
    A.add(block.translate(-60, 0, 0), "other").add(rod.translate(-60.5, 0, 0), "shifted")
    from structcad import near
    calls, real = [], near.clearance
    monkeypatch.setattr(near, "clearance", lambda *q: calls.append(1) or real(*q))
    r = A.interference()
    assert len(r) == 7 and len(calls) == 2
    x = np.linspace(2, 3, 20001)
    v = 6 * 2 * np.trapezoid(np.sqrt(np.maximum(0, 9 - x**2)), x)
    ring = [c for c in r if "rod" in c.a]
    assert len(ring) == 6 and all(abs(c.volume - v) < 1e-4 and np.abs(c.volume_gradient).max() < 1e-9 for c in ring)
    for c in ring:                                                              # the points lie in both parts of this pair
        k = int(c.a[-1])
        at = 40 * np.array([math.cos(k * math.pi / 3), math.sin(k * math.pi / 3)])
        assert c.b[-1] == str(k) and np.linalg.norm(np.subtract(c.points[0][:2], at)) < 12 and all(e.model is m for e in c._d.entities)


def test_pairs_that_move_differently_are_not_equal():
    m = sc.Model(s=1.)
    rod, block = m.cylinder(3, 20), m.box(8, 8, 6, origin=(2, -4, 5))
    A = sc.Assembly("two").add(rod, "a").add(block, "b").add(rod.translate(50, 0, 0), "c").add(block.translate(49 + m["s"], 0, 0), "d")
    r = {c.a: c for c in A.interference()}
    assert abs(r["a"].volume - r["c"].volume) < 1e-9
    assert r["a"].volume_gradient[0] == 0 and abs(r["c"].volume_gradient[0] + 6 * 2 * 5**.5) < 1e-6


# ---- slow answers
def test_chamfer_beside_a_cut_thread():
    """All round edges: the thread is taken away, the rims are cut and it is cut again. Its opening has a side for every turn on one cylinder, which were joined in all orders (13 s for 5 turns, over 100 s for 10)."""
    m = sc.Model()
    s = (m.cylinder(6, 28) + m.cylinder(9.6, 7, origin=(0, 0, 28))).thread(lambda f: f.type == "cylinder" and f.centroid[2] < 28, pitch=1.2, length=8.4, start=(0, 0, 0), real=True)
    t = time.perf_counter()
    c = s.chamfer(.4, lambda e: e.convex and e.type == "circle")
    assert time.perf_counter() - t < 12
    assert c.check() == [] and 0 < s.volume - c.volume < math.pi * .4**2 * (6 + 2 * 9.6) + .1


def test_long_thread_and_overlapping_coil():
    m = sc.Model()
    t = time.perf_counter()
    s = m.cylinder(5, 62).thread("side", pitch=1., length=60., start=(0, 0, 0), real=True)
    assert time.perf_counter() - t < 9 and s.volume < m.cylinder(5, 62).volume
    disk, path = m.disk(1, (10, 0, 0), (0, 1, 0)), m.helix(10, pitch=1.9, height=19)
    coil = sc.Shape(m, m._m.sweep(disk._b, path._b, dict(frame="upright", up=(0, 0, 1))))       # sweep() itself refuses it
    t = time.perf_counter()
    assert any(d.kind == "faces cross" for d in coil.check())
    assert time.perf_counter() - t < 7                                                          # 12 s before for these 10 turns, 1.2 s now
