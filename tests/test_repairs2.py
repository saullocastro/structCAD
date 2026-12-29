"""Repairs before the freeze: what the reviews audit8 and ubend1 left. Each test fails without its repair."""
import math
import sys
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


def area_of(s, tol=1e-12):
    """Area of the spline faces: 8 x 8 Gauss points in cells between the knots, each divided in four until that changes nothing any more."""
    g, w = np.polynomial.legendre.leggauss(8)
    g, w = (g + 1) / 2, w / 2
    gu, gv = (q.ravel() for q in np.meshgrid(g, g, indexing="ij"))
    w, total = np.outer(w, w).ravel(), 0.0
    for f in s.faces:
        def cells(c):
            h, k = (c[:, 1] - c[:, 0])[:, None], (c[:, 3] - c[:, 2])[:, None]
            _, a, b, _ = _core.surface_at(s.model, f.index, np.stack([c[:, :1] + h * gu, c[:, 2:3] + k * gv], -1).reshape(-1, 2))
            return (np.linalg.norm(np.cross(a, b), axis=1).reshape(len(c), -1) * w * h * k).sum(1)
        ku, kv = (sorted({0., 1., *(float(q[0]) for q in k)}) for k in _core.face_chart(s.model, f.index)["joints"])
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
    m = sc.Model(t=3.)
    P = [[(-1.39, .34), (-.37, 1.24), (.91, .22), (.42, -1.04), (-.77, -1.13)], [(1.02, -.38), (.99, .42), (.05, .79), (-.82, .15), (-.14, -.52)],
         [(-.74, .23), (-.37, -.48), (.74, -.39), (.7, .59), (.08, 1.01)], [(1.04, -.03), (.45, -.98), (-.71, -.49), (-.73, 1.05), (.24, 1.23)]]
    s, _ = said(lambda: m.loft([m.spline([(*p, z) for p in q], closed=True) for q, z in zip(P, (0, .67, 2.94, 5.4))], solid=False))
    assert s.area == pytest.approx(area_of(s), rel=1e-10)                         # was off by 1e-6

    def oval(r, t, z):
        return m.spline([(q * sc.cos(t + 2 * math.pi * k / 5), q * sc.sin(t + 2 * math.pi * k / 5), z) for k, q in enumerate(r)], closed=True)
    s, _ = said(lambda: m.loft([oval((1., .6, 1., .4, .8), 0., 0), oval((1, .7, .4, .9, .5), m["t"], 1.5)], solid=False))
    h = 1e-3
    a = [area_of(s.rebuild(t=3 + k * h)) for k in (-2, -1, 1, 2)]
    assert s.area == pytest.approx(area_of(s), rel=1e-10)
    assert s.measure()["d_measure"][0] == pytest.approx((8 * (a[2] - a[1]) - a[3] + a[0]) / (12 * h), abs=1e-6)          # was off by 7e-6
