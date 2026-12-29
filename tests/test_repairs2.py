"""Repairs before the freeze: what the reviews audit8 and ubend1 left. Each test fails without its repair."""
import math
import os
import subprocess
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import structcad as sc  # noqa: E402
from structcad import _core  # noqa: E402


def said(f):
    """Result of f() and its warnings."""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        r = f()
    return r, [str(x.message) for x in w]


def ring(m, r, turn, z):
    """Polygon with the radii r at even angles, turned."""
    return m.polyline([(q * math.cos(2 * math.pi * k / len(r) + turn), q * math.sin(2 * math.pi * k / len(r) + turn), z) for k, q in enumerate(r)], closed=True)


@pytest.mark.parametrize("ruled", [False, True])
@pytest.mark.parametrize("scale", [1e-3, 1., 1e3])
def test_a_loft_that_crosses_itself_is_told(ruled, scale):
    """Every section v = const is plane here: at the place in the message two parts of its outline meet."""
    m = sc.Model(h=2 * scale)
    a, b = (scale, .4 * scale, scale, .4 * scale), (.4 * scale, scale, .5 * scale, scale)
    s, w = said(lambda: m.loft([ring(m, a, 0, 0), ring(m, b, 2.6, m["h"])], ruled=ruled))
    assert len(w) == 1 and "loft: the lofted body crosses itself at" in w[0]
    assert "faces cross" in {d.kind for d in s.check()}
    assert not said(lambda: s.rebuild(h=2.1 * scale))[1]                          # said once


def test_no_alarm_for_sound_lofts():
    """A section and the same one turned and scaled: all between them are similar, so nothing crosses, however narrow the waist, where triangles do cross."""
    m = sc.Model()
    r = (1., .7, 1.1, .8, .9)
    for ruled in (False, True):
        for turn in (.5, 1.5, 2.5, 2.9, 3.0):
            for solid in (True, False):
                s, w = said(lambda: m.loft([ring(m, r, 0, 0), ring(m, [.8 * q for q in r], turn, 2)], ruled=ruled, solid=solid))
                assert not w and not s.check()


def test_walls_of_a_deformed_tube_do_not_cross():
    """The triangles of the inner wall reached through the outer one: a false alarm. One face that crosses itself, which `check` does not see, is still told."""
    m = sc.Model()
    s = m.cylinder(5, 40, axis=(1, 0, 0)).sheet("side").thicken(.5)
    assert not said(lambda: s.deformed(lambda X: np.c_[0 * X[:, 0], 1e-3 * X[:, 0]**2, .1 * np.sin(X[:, 0] / 10)]))[1]

    def loop(X, c):
        a = (X[:, 0] - .5) * 2.6 * math.pi
        return np.c_[c * a - .2 * np.sin(a), X[:, 1], -.2 * np.cos(a)] - X
    for c, crosses in ((.05, True), (.21, False)):
        s, w = said(lambda: m.rect(1, .5).deformed(lambda X: loop(X, c)))
        assert len(s.faces) == 1 and [("pass through each other at" in q) for q in w] == [True] * crosses


def area_of(s, tol=1e-11):
    """Area of the spline faces: 8 x 8 Gauss points in cells between the knots, each divided in four until that changes nothing any more."""
    g, w = np.polynomial.legendre.leggauss(8)
    g, w = (g + 1) / 2, w / 2
    gu, gv = (q.ravel() for q in np.meshgrid(g, g, indexing="ij"))
    w, total = np.outer(w, w).ravel(), 0.0
    for f in s.faces:
        def cells(c):
            h, k = (c[:, 1] - c[:, 0])[:, None], (c[:, 3] - c[:, 2])[:, None]
            _, a, b, _ = _core.surface_at(s.model._m, f.index, np.stack([c[:, :1] + h * gu, c[:, 2:3] + k * gv], -1).reshape(-1, 2))
            return (np.linalg.norm(np.cross(a, b), axis=1).reshape(len(c), -1) * w * h * k).sum(1)
        ku, kv = (sorted({0., 1., *(float(q[0]) for q in k)}) for k in _core.face_chart(s.model._m, f.index)["joints"])
        c = np.array([(a, b, p, q) for a, b in zip(ku, ku[1:]) for p, q in zip(kv, kv[1:])])
        v = cells(c)
        size = v.sum()
        while len(c):
            a, b, p, q = c.T
            x, y = (a + b) / 2, (p + q) / 2
            fine = np.stack([np.c_[a, x, p, y], np.c_[x, b, p, y], np.c_[a, x, y, q], np.c_[x, b, y, q]], 1).reshape(-1, 4)
            parts = cells(fine)
            now = parts.reshape(-1, 4).sum(1)
            ok = np.abs(now - v) < tol * size / len(c)**.5
            total += now[ok].sum()
            c, v = fine[np.repeat(~ok, 4)], parts[np.repeat(~ok, 4)]
    return total


def test_side_area_of_twisted_lofts():
    """The normal nearly vanishes at a point of the side. All panels were halved alike there, which left errors up to 1e-4 in the area and more in its derivative."""
    m = sc.Model(t=2.5)
    P = [[(-1.39, .34), (-.37, 1.24), (.91, .22), (.42, -1.04), (-.77, -1.13)], [(1.02, -.38), (.99, .42), (.05, .79), (-.82, .15), (-.14, -.52)],
         [(-.74, .23), (-.37, -.48), (.74, -.39), (.7, .59), (.08, 1.01)], [(1.04, -.03), (.45, -.98), (-.71, -.49), (-.73, 1.05), (.24, 1.23)]]
    s, _ = said(lambda: m.loft([m.spline([(*p, z) for p in q], closed=True) for q, z in zip(P, (0, .67, 2.94, 5.4))], solid=False))
    assert s.area == pytest.approx(area_of(s), rel=1e-10)                         # was off by 1e-6

    def oval(r, t, z):
        return m.spline([(q * sc.cos(t + 2 * math.pi * k / 5), q * sc.sin(t + 2 * math.pi * k / 5), z) for k, q in enumerate(r)], closed=True)
    s, _ = said(lambda: m.loft([oval((1., .6, 1., .4, .8), 0., 0), oval((1, .7, .4, .9, .5), m["t"], 1.5)], solid=False))
    h = 1e-3
    a = [area_of(s.rebuild(t=2.5 + k * h)) for k in (-2, -1, 1, 2)]
    assert s.area == pytest.approx(area_of(s), rel=1e-10)
    assert s.measure()["d_measure"][0] == pytest.approx((8 * (a[2] - a[1]) - a[3] + a[0]) / (12 * h), abs=1e-6)          # was off by 2e-6


def test_loft_from_a_tangent_spline_body_to_a_circle():
    """Matching the circle moved the joint of the spline section to another place, where the edge ran over two faces of the neighbour: refused, as if no face were there."""
    m = sc.Model(a=1., h=4.)

    def oval(z, first=0):
        return m.spline([(m["a"] * math.cos(2 * math.pi * k / 9), .7 * math.sin(2 * math.pi * k / 9), z) for k in range(first, first + 9)], closed=True)
    B = m.face(oval(0)).extrude((0, 0, 2))
    up = m.loft([oval(2), m.circle(.6, (0, 0, m["h"]))], tangents=(B, None))
    down = m.loft([m.circle(.6, (0, 0, m["h"])), oval(2)], tangents=(None, B))
    assert up.volume == pytest.approx(3.557364432703939, rel=1e-12) == down.volume
    assert (B + up).check() == [] and (B + up).volume == pytest.approx(B.volume + up.volume, rel=1e-12)
    h = 1e-2                                                                       # tangent to the upright walls: a thin slice keeps the area of the section to second order
    assert (up & m.box(4, 4, h, origin=(-2, -2, 2))).volume / h == pytest.approx(B.volume / 2, rel=1e-3)
    for k, name in enumerate(("a", "h")):
        v = {"a": 1., "h": 4.}[name]
        fd = (up.rebuild(**{name: v + 1e-4}).volume - up.rebuild(**{name: v - 1e-4}).volume) / 2e-4
        assert up.measure()["d_measure"][k] == pytest.approx(fd, rel=1e-6)
    with pytest.raises(ValueError, match="runs over several faces of the neighbour: divide the section"):
        m.loft([oval(2, 3), m.circle(.6, (0, 0, 4))], tangents=(B, None))


def damaged(f, s, old, new):
    """File of a shape with one text of it changed."""
    s.export(f)
    text = f.read_text()
    assert old in text
    f.write_text(text.replace(old, new, 1))
    return f


def test_damaged_files_are_refused_with_a_reason(tmp_path):
    m = sc.Model()
    f, box = tmp_path / "d.step", m.box(10, 8, 3).hole(1, origin=(5, 4, 3), axis=(0, 0, -1))
    loft = m.loft([m.circle(2), m.spline([(2, 0, 3), (0, 2.5, 3), (-2, .3, 3), (0, -1.5, 3)], closed=True), m.circle(1, (0, 0, 6))])
    with pytest.raises(ValueError, match="has no direction"):              # the square is infinite, the unit vector 0: axes without a length went on into the kernel, and crashed it for some
        sc.read_step(damaged(f, box, "#9=DIRECTION('',(0.0,0.0,1.0))", "#9=DIRECTION('',(0.0,0.0,1E300))"))
    with pytest.raises(ValueError, match="a spline has 10\d* knots, 15 expected"):                                     # a knot repeated 10^18 times: "Unable to allocate 6.9 EiB"
        sc.read_step(damaged(f, loft, "((5,3,2,5),(3,3)", "((5,1000000000000000000,2,5),(3,3)"))
    with pytest.raises(ValueError, match="STEP: the file is damaged at or near entity #"):   # was a bare IndexError
        sc.read_step(damaged(f, box, "DIRECTION('',(0.0,0.0,1.0))", "DIRECTION('',$)"))


def test_damaged_file_ends_in_time(tmp_path):
    """A corner at 10^18: every point of its edges was searched in vain on the faces, for 11 s and in other files for more than 40 s."""
    m = sc.Model()
    f = damaged(tmp_path / "d.step", m.cone(2, 1, 3).fillet(.3), "(0.0,0.0,2.6999999999999997)", "(0.0,1E18,2.6999999999999997)")
    t = time.process_time()
    said(lambda: sc.read_step(f))
    assert time.process_time() - t < 6                                                       # 0.3 s


@pytest.mark.skipif(sys.platform == "emscripten", reason="needs other processes, which WebAssembly does not have")
def test_damaged_file_does_not_crash(tmp_path):
    """An arc whose centre is moved: a point at the start of the first strip of a face was put before it, outside the memory."""
    m = sc.Model()
    s = m.sweep(.5, m.wire(m.line((0, 0, 0), (5, 0, 0)), m.arc3((5, 0, 0), (5 + math.sqrt(2), 2 - math.sqrt(2), 0), (7, 2, 0))))
    f = damaged(tmp_path / "d.igs", s, "100,0.0,0.0,0.0,1.4999999999999998", "100,0.0,3  ,0.0,1.4999999999999998")
    r = subprocess.run([sys.executable, "-c", "import sys, structcad as sc; print(sc.read_iges(sys.argv[1]))", str(f)], env={**os.environ, "PYTHONPATH": str(Path(sc.__file__).parents[1])}, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-300:]


@pytest.mark.parametrize("wide", [None, 1, 2.5, 5])
@pytest.mark.parametrize("kind", ["counterbore", "countersink", "plain"])
def test_hole_beside_a_side_and_into_a_slot_is_told_once(kind, wide):
    """A counterbore that led into an open slot counted as told, though nothing was said: its small opening at the side beside it stayed silent."""
    m = sc.Model()
    R, k = {"counterbore": (2, {"counterbore": (2, 3)}), "countersink": (2, {"countersink": (2, math.pi / 2)}), "plain": (1, {})}[kind]
    for x, times in ((10, 0), *((R * math.cos(math.radians(w / 2)), 1) for w in (1.5, 20, 60))):
        s = m.box(20, 20, 10)
        if wide:
            s = s - m.box(30, wide, 5, origin=(x, 10 - wide / 2, 5))
        _, w = said(lambda: s.hole(1, origin=(x, 10, 10), axis=(0, 0, -1), **k))
        assert len(w) == times and all("breaks out of the side of the part near (" in q for q in w), (x, w)
