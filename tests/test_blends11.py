"""Corners rounded with a smaller radius than the blend that runs through them: the ball of the corner rolls down to the floor."""
from math import pi, sqrt

import numpy as np
import pytest
from scipy.integrate import quad

import structcad as sc


def _upright(e):
    return abs(e.tangent[2]) > .9


def _pocket(m, w=50.):
    return m.box(80, 50, 20, origin=(-40, -25, 0)) - m.box(w, 30, 20, origin=(-25, -15, 8))


def _floor(e):
    return e.concave and abs(e.midpoint[2] - 8) < 1e-6


def _corner_fill(big, small, n=60):
    """What the ball of the corner leaves in the sharp corner between two floor blends: from the set of its centres, without a kernel."""
    d = big - small
    k = np.concatenate([small + d * (1 - np.cos(np.linspace(0, pi / 2, 4001))), np.linspace(big, big + small, 1500)[1:]])
    c = np.where(k < big, big - np.sqrt(np.maximum(d * d - (big - k)**2, 0)), small)
    x, w = np.polynomial.legendre.leggauss(n)
    x, w, total = (x + 1) / 2, w / 2, 0
    for h, wh in zip(x * big, w * big):
        a = big - sqrt(big * big - (big - h)**2)
        y = a + (big - a) * x**2
        q = small**2 - (h - k)**2 - np.maximum(c - y[:, None], 0)**2
        r = np.maximum(np.where(q >= 0, c - np.sqrt(np.maximum(q, 0)), 1e9).min(1), a)
        total += wh * (np.minimum(r, big) - a) @ (w * 2 * x * (big - a))
    return total


def _volume(big, small):
    void = quad(lambda h: (lambda a: (50 - 2 * a) * (30 - 2 * a))(big - sqrt(big * big - (big - h)**2)), 0, big)[0]
    return 80 * 50 * 20 - void - (12 - big) * (1500 - (4 - pi) * small**2) + 4 * _corner_fill(big, small)


@pytest.mark.parametrize("big", [5., 4.])
def test_floor_radius_above_corner_radius(big):
    m = sc.Model(R=big, c=3., w=50.)
    b = _pocket(m, m["w"])
    first = b.fillet(m["c"], lambda e: _upright(e) and e.concave).fillet(m["R"], _floor)
    last = b.fillet(m["R"], _floor).fillet(m["c"], lambda e: _upright(e) and e.concave)
    once = b.fillet({(lambda e: _upright(e) and e.concave): m["c"], _floor: m["R"]})
    for s in (first, last, once):
        assert float(s.volume) == pytest.approx(_volume(big, 3.), abs=2e-3) and not s.check()
        assert float(s.volume) == pytest.approx(float(last.volume), rel=1e-11)
    # the corners keep their exact cylinders
    assert sum(f.type == "cylinder" for f in first.faces) == 8
    d = first.measure()["d_measure"]
    for i, (k, x) in enumerate((("R", big), ("c", 3.), ("w", 50.))):
        v = [float(first.rebuild(**{k: x + j * 1e-3 * x}).volume) for j in (-2, -1, 1, 2)]
        assert d[i] == pytest.approx((8 * (v[2] - v[1]) - v[3] + v[0]) / (12e-3 * x), rel=1e-7)


def test_part_and_cavity_add_up():
    m = sc.Model()
    block = m.box(50, 30, 20).fillet(3, _upright).fillet(5)
    rest = m.box(90, 70, 60, origin=(-20, -20, -20)) - m.box(50, 30, 20)
    rest = rest.fillet(3, lambda e: _upright(e) and e.concave).fillet(5, lambda e: e.concave)
    assert float(block.volume) + float(rest.volume) == pytest.approx(90 * 70 * 60, rel=1e-12)
    assert not block.check() and not rest.check()


def test_sloping_walls_and_tapered_corners():
    m = sc.Model()
    side = lambda f: abs(f.normal[2]) < .5
    void = m.box(50, 30, 20, origin=(-25, -15, 8))
    slot = lambda q: m.box(80, 50, 20, origin=(-40, -25, 0)) - q.draft(-.1, side, ((0, 0, 8), (0, 0, 1)))
    b, up = slot(void), lambda e: e.concave and e.tangent[2]**2 > .5
    one, two = b.fillet(3, up).fillet(5, _floor), b.fillet(5, _floor).fillet(3, up)
    assert float(one.volume) == pytest.approx(float(two.volume), rel=1e-10)
    cone = slot(void.fillet(3, _upright)).fillet(5, _floor)      # the corner radius grows upwards
    assert float(cone.volume) > float(one.volume) and not cone.check()
    mesh = cone.tessellate(.01, .1)
    a = mesh.nodes[mesh.triangles]
    assert np.einsum("ij,ij->", a[:, 0], np.cross(a[:, 1], a[:, 2])) / 6 == pytest.approx(float(cone.volume), rel=1e-4)



@pytest.mark.parametrize("k", [4, 12, 24])
@pytest.mark.parametrize("seed", [1163, 3209])
def test_balls_that_touch_from_inside(k, seed):
    """Three neighbouring nodes of the seam between two halves were a triangle on both of them, and no solid was between the two."""
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).parents[1] / "verification" / "tess"))
    argv, sys.argv = sys.argv, sys.argv[:1]
    try:
        import random_parts
    finally:
        sys.argv = argv
    s = random_parts.sides(seed)
    h = float(np.linalg.norm(s.bbox[1] - s.bbox[0])) / k
    for order in (1, 2):
        mesh = s.mesh(h, order=order)
        x = mesh.nodes[next(iter(mesh.cells.values()))[:, :4]]
        v = np.einsum("ij,ij->i", x[:, 1] - x[:, 0], np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0])) / 6
        assert v.min() > 0 and v.sum() == pytest.approx(float(s.volume), rel=.4 * h * h)      # chords of balls of radius 1


def test_refusal_names_the_bend():
    """The narrowest bend of a wall along a parabola has the radius a^2 / (2 k) = 6.25; a ball of 9 does not fit there."""
    m = sc.Model()
    void = m.face(m.wire(m.spline([(x, 8 * (x / 10)**2, 8) for x in np.linspace(-10, 10, 41)]), m.line((10, 8, 8), (10, 23, 8)), m.line((10, 23, 8), (-10, 23, 8)), m.line((-10, 23, 8), (-10, 8, 8))))
    b = m.box(60, 60, 20, origin=(-30, -20, 0)) - void.extrude((0, 0, 20))
    with pytest.raises(ValueError, match=r"it bends with the radius 6\.2\d* at .*no larger ball fits there"):
        b.fillet(9, lambda e: _floor(e) and e.midpoint[1] < 4)
