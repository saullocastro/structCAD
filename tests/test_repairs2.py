"""Repairs before the freeze: what the reviews audit8 and ubend1 left. Each test fails without its repair."""
import math
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import structcad as sc  # noqa: E402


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
