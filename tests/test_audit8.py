"""Wrong results without a word: last review before the freeze (audit8)."""
import warnings
import numpy as np
import pytest
import structcad as sc
from math import cos, pi, sin
from test_curves import check


def oval(m, z, n=9, turn=.3):
    """Closed spline whose points move unevenly with a and b, and with no symmetry: the parameters of its points and the places of its joints move too."""
    return m.spline([(m["a"] * cos(2 * pi * i / n + turn), m["b"] * sin(2 * pi * i / n + turn), z) for i in range(n)], closed=True)


@pytest.mark.parametrize("case", ["rectangle", "ruled", "triangle", "circles", "open", "part"])
def test_derivative_of_a_loft_that_divides_a_spline(case):
    """The place where a spline was divided kept the knots of today in its derivative: up to 1 % wrong, for splines with points that move unevenly."""
    m = sc.Model(a=1.3, b=.8)
    row = lambda: m.spline([(-1.2, 0, 2), (-.4, m["a"], 2), (.5, m["b"], 2), (.9, .2, 2), (1.4, .1, 2)])
    s = {"rectangle": lambda: m.loft([m.rect(1, .7, center=(0, 0, 0)).outline(), oval(m, 2)]),
         "ruled": lambda: m.loft([m.rect(1, .7, center=(0, 0, 0)).outline(), oval(m, 2)], ruled=True),
         "triangle": lambda: m.loft([m.polyline([(1, 0, 0), (-.5, .8, 0), (-.5, -.8, 0)], closed=True), oval(m, 2)]),
         "circles": lambda: m.loft([m.circle(1), oval(m, 2), m.circle(1, (0, 0, 4))]),
         "open": lambda: m.loft([m.polyline([(-1, 0, 0), (0, .4, 0), (1.5, 0, 0)]), row()], solid=False),
         "part": lambda: m.loft([m.polyline([(-1, 0, 0), (0, .4, 0), (.8, .1, 0), (1.5, 0, 0)]), row().trim(.17, .23)], solid=False)}[case]()
    check(s, 1e-7)
