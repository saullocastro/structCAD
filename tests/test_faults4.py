"""Faults left before the first release (review faults4)."""
import numpy as np
import pytest
import structcad as sc
from math import cos, pi, sin
from test_curves import check
from test_mesh import conforming, gradcheck


def many_sides(m, n, r, uneven=0., arcs=False):
    """Closed wire of n sides around the origin; uneven: sides of different length; arcs: every second side bulges outwards."""
    a = [2 * pi * (i + uneven * sin(3. * i)) / n for i in range(n)]
    p = [(r * cos(x), r * sin(x), 0) for x in a]
    if not arcs:
        return m.polyline(p, closed=True)
    E = []
    for i in range(n):
        A, B = p[i], p[(i + 1) % n]
        d = .6 / max(n, 4)
        M = ((A[0] + B[0]) / 2 + d * (B[1] - A[1]), (A[1] + B[1]) / 2 - d * (B[0] - A[0]), 0)
        E.append(m.arc3(A, M, B) if i % 2 else m.line(A, B))
    return m.wire(*E)


@pytest.mark.parametrize("n", [3, 4, 7, 10, 11, 12, 13, 16, 17, 24, 40, 64])
@pytest.mark.parametrize("uneven,arcs", [(0., False), (.2, True)])
def test_fill_with_any_number_of_sides(n, uneven, arcs):
    """12 to 16 corners ended in "singular system" with continuity 0, more than 10 were refused with continuity 1."""
    m = sc.Model()
    w = many_sides(m, n, .5, uneven, arcs)
    s = m.fill(w)
    assert len(s.faces) == n and s.area == pytest.approx(m.face(w).area, rel=1e-10)
    hole = m.face(w).extrude(3)
    ball, tube = m.sphere(1).sheet(), m.circle(1).extrude(4)
    for c in (0, 1):
        b = (ball - hole).fill_hole(continuity=c)
        assert len(b.solids) == 1 and (n > 17 or c or not b.check()) and b.volume == pytest.approx(4 * pi / 3, rel=(1.5e-2, 4e-3)[c])
        t = (tube - hole.rotate(pi / 2, (0, 1, 0)).translate(0, 0, 2)).fill_hole(lambda e: .3 < e.midpoint[2] < 3.7, continuity=c)
        assert t.area == pytest.approx(8 * pi, rel=(1.5e-3, 4e-4)[c])
        for q in (b, t):                                    # check() of 64 faces around one point takes 11 s: only up to 17
            assert q.info["position"] < 1e-10 and q.info["inner_angle"] < 1e-5 and (not c or q.info["angle"] < 1e-6)


@pytest.mark.parametrize("n,c", [(12, 0), (16, 1), (24, 1)])
def test_derivatives_of_a_patch_with_many_sides(n, c):
    m = sc.Model(r=.5)
    s = (m.sphere(1).sheet() - m.face(many_sides(m, n, m["r"], .2)).extrude(3)).fill_hole(continuity=c)
    check(s, 1e-8)
    M = s.mesh(.4)
    conforming(M)
    gradcheck(M)


def test_fill_says_what_many_corners_exclude():
    m = sc.Model()
    s = m.sphere(1).sheet() - m.face(many_sides(m, 12, .5)).extrude(3)
    with pytest.raises(ValueError, match="at most 8 are possible with continuity 2, 128 with continuity 1"):
        s.fill_hole(continuity=2)
    with pytest.raises(ValueError, match="inner points are possible for at most 11 corners"):
        m.fill(many_sides(m, 12, .5), points=[(0, 0, .1)])
