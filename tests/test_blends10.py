"""Fillets that cross the seam of a face of revolution, blunt trailing edges, and crossings beside a corner."""
import numpy as np
import pytest

import structcad as sc
from structcad import _core


def _sections(face, n=9):
    """Centre, radius and middle of circular sections of a spline blend, from its poles."""
    from scipy.interpolate import BSpline
    s = face.spline()
    p, w = np.asarray(s.points, float), np.asarray(s.weights, float)
    b, (a, z) = BSpline(s.knots[0], np.concatenate([p * w[..., None], w[..., None]], -1), s.degrees[0]), s.knots[0][[0, -1]]
    for u in a + (z - a) * (np.arange(n) + .37) / n:
        h = b(u)
        q = h[:, :3] / h[:, 3:]
        x = (np.array([.25, .5, .25]) * h[:, 3]) @ q / (np.array([.25, .5, .25]) @ h[:, 3])
        c, d = q[0] - x, q[2] - x
        k = np.cross(c, d)
        yield x + (np.cross(k, c) * (d @ d) + np.cross(d, k) * (c @ c)) / (2 * k @ k), x


def _rolls(part, blend, r, size):
    """The ball of every section has the distance r from the part: no part of it is inside, and it touches."""
    m, seen = part.model, 0
    for f in blend.faces:
        if "fillet" in f.tags and f.type == "nurbs":
            for c, x in _sections(f):
                if blend.distance(m.point([float(q) for q in x])).value < 1e-7 * size:
                    seen += 1
                    assert part.distance(m.point([float(q) for q in c])).value == pytest.approx(r, abs=1e-9 * size)
    assert seen > 5 and not blend.check()


@pytest.mark.parametrize("blades, r", [(1, .8), (1, 1.5), (7, 1.5)])
def test_blade_across_a_hub_fillet(blades, r):
    """The contact line of the blade leaves the hub fillet past the end of its seam, where the plate begins."""
    m = sc.Model(r=r)
    hub = (m.cylinder(60, 4) + m.cylinder(18, 24)).fillet(8, lambda e: e.concave)
    blade = m.arc3((14, 0, 4), (40, 8, 4), (54, 18, 4)).extrude((0, 0, 14)).thicken(3)
    p = m.fuse([hub] + [blade.rotate(2 * np.pi * i / 7) for i in range(blades)])
    s = p.fillet(m["r"], lambda e: e.concave and e.midpoint[2] < 17.9)
    if blades == 1:
        _rolls(p, s, r, 120)
        h = 1e-3
        assert s.measure()["d_measure"][0] == pytest.approx((s.rebuild(r=r + h).volume - s.rebuild(r=r - h).volume) / (2 * h), rel=1e-6)
    else:
        assert not s.check()


@pytest.mark.parametrize("end, r", [("blunt", .6), ("blunt", 2), ("round", .1), ("round", 1), ("round", 1.35), ("round", 1.75), ("round", 2), ("round", 3)])
def test_thick_trailing_edge(end, r):
    """The two sides of one wall go on past a trailing edge and cross each other there: each end needs its own."""
    x = (1 - np.cos(np.linspace(0, np.pi, 14))) / 2
    y = .7 * (.2969 * np.sqrt(x) - .126 * x - .3516 * x**2 + .2843 * x**3 - .1036 * x**4)
    p = [((a - .4) * 30, b * 30, 4) for a, b in zip(x[::-1], y[::-1])][1:] + [((a - .4) * 30, -b * 30, 4) for a, b in zip(x[1:-1], y[1:-1])]
    m = sc.Model(r=r)
    close = m.line(p[-1], p[0]) if end == "blunt" else m.arc3(p[-1], (p[0][0] + .7 * p[0][1], 0, 4), p[0])
    b = m.box(60, 40, 4, origin=(-30, -20, 0)) + m.face(m.wire(m.spline(p), close)).extrude((0, 0, 30))
    s = b.fillet(m["r"], lambda e: e.concave)
    _rolls(b, s, r, 72)
    h = 1e-3
    assert s.measure()["d_measure"][0] == pytest.approx((s.rebuild(r=r + h).volume - s.rebuild(r=r - h).volume) / (2 * h), rel=1e-5)


@pytest.mark.parametrize("tol", [1e-5, 1e-6, 1e-7])
def test_spline_that_crosses_a_line_near_the_corner(tol):
    """The search for the smallest distance could run into the corner; now the side of the way between the edges is followed as well."""
    def arc(t):
        return np.sin(t), 1 - np.cos(t), 0
    for x in np.array([100, 300, 1000, 1e4]) * tol:
        for x1 in x * np.linspace(.95, 1.05, 11) if x**2 / 8 > .01 * tol else []:
            m = sc.Model()
            w = m.wire(m.line((.5 * np.cos(x1 / 2), .5 * np.sin(x1 / 2), 0), (0, 0, 0)), m.spline([arc(t) for t in np.linspace(0, .8, 9)]))
            assert len(_core.edges_meet(m._m, [int(e.index) for e in w.edges], tol, 1., True)) == 1


def test_floor_radius_larger_than_the_corners():
    """The ball does not fit into the rounded corners: the refusal names one of them and the largest radius, and that one works."""
    m = sc.Model()
    s = (m.box(80, 50, 20) - m.box(50, 30, 20, origin=(15, 10, 8))).fillet(3, lambda e: e.concave and abs(e.midpoint[2] - 14) < 1e-9)

    def floor(e):
        return e.concave and abs(e.midpoint[2] - 8) < 1e-9
    with pytest.raises(ValueError, match="radius 12 is larger than the radius 3 of the rounded corner at .* 3 is the largest"):
        s.fillet(12, floor)      # as large as the pocket is deep; smaller ones are made since blends11
    assert not s.fillet(3, floor).check()
