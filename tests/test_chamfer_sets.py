"""chamfer({rule: length}): several distances in one call."""
import itertools
import math
import pytest
import structcad as sc


def on(*p):
    return lambda e: math.dist(e.midpoint, p) < 1e-9


def common(a, b):
    """Common part of two wedges along adjacent edges of a box: integral of (a - z)(b - z) over z from 0 to the smaller distance."""
    z = min(a, b)
    return a * b * z - (a + b) * z**2 / 2 + z**3 / 3


def rebuilt(s, **p):
    d = s.measure()["d_measure"]
    for i, (n, v) in enumerate(p.items()):
        h = 1e-4
        assert d[i] == pytest.approx((s.rebuild(**{n: v + h}).volume - s.rebuild(**{n: v - h}).volume) / (2 * h), rel=1e-7, abs=1e-9)


@pytest.mark.parametrize("scale", [1e-3, 1, 1e3])
def test_corner_with_a_sharp_edge(scale):
    m = sc.Model(a=.3 * scale, b=.2 * scale)
    q = lambda *p: lambda e: math.dist(e.midpoint, [c * scale for c in p]) < 1e-9 * scale      # noqa: E731
    s = m.box(3 * scale, 2 * scale, scale).chamfer({q(1.5, 0, 1): m["a"], q(0, 1, 1): m["b"]})
    assert s.volume / scale**3 == pytest.approx(6 - 3 * .3**2 / 2 - 2 * .2**2 / 2 + common(.3, .2), rel=1e-13)
    assert not s.check() and len(s.faces_with("chamfer")) == 2 and not s.degenerate_parameters()
    if scale == 1:
        rebuilt(s, a=.3, b=.2)


def test_any_order():
    """The four edges of the top have four distances; every order of the rules gives the same solid."""
    m = sc.Model()
    e = [((1.5, 0, 1), .1), ((3, 1, 1), .2), ((1.5, 2, 1), .3), ((0, 1, 1), .25)]
    V = 6 - sum(d * d / 2 * (3 if i % 2 == 0 else 2) for i, (_, d) in enumerate(e)) + sum(common(e[i][1], e[(i + 1) % 4][1]) for i in range(4))
    for p in itertools.permutations(e):
        s = m.box(3, 2, 1).chamfer({on(*x): d for x, d in p})
        assert s.volume == pytest.approx(V, rel=1e-13) and not s.check()


def test_rest_holes_and_foot():
    """Separate groups, also a concave edge and the rim of a hole, and None for the edges that no rule has."""
    m = sc.Model(a=.1, b=.05)
    s = m.box(4, 3, 1) - m.cylinder(.4, 3, origin=(2, 1.5, -1))
    rim = lambda e: e.type != "line" and e.midpoint[2] > .5      # noqa: E731
    t = s.chamfer({rim: m["a"], on(2, 0, 1): m["b"]})
    ring = math.pi * ((.4 + .1 / 3) * .1**2)                 # Pappus: the triangle has its centre at R + a / 3
    assert t.volume == pytest.approx(s.volume - ring - 4 * .05**2 / 2, rel=1e-13)
    rebuilt(t, a=.1, b=.05)
    u = (m.box(4, 3, 1) + m.box(1, 3, 1, origin=(0, 0, 1))).chamfer({on(1, 1.5, 1): .3, on(4, 1.5, 1): .2})
    assert u.volume == pytest.approx(15 + 3 * .3**2 / 2 - 3 * .2**2 / 2, rel=1e-13)
    w = s.chamfer({rim: .1, (lambda e: e.midpoint[2] < .1): .05})      # the bottom with its rim
    assert w.volume == pytest.approx(s.chamfer(.1, rim).chamfer(.05, lambda e: e.midpoint[2] < .1).volume, rel=1e-13) and not w.check()


def test_refusals():
    m = sc.Model()
    b = m.box(3, 2, 1)
    with pytest.raises(ValueError, match="no edge stays sharp"):
        b.chamfer({on(1.5, 0, 1): .1, on(0, 1, 1): .2, on(0, 0, .5): .1})
    with pytest.raises(ValueError, match="concave"):
        (b + m.box(1, 1, 1, origin=(0, 0, 1))).chamfer({on(1, .5, 1): .1, on(.5, 1, 1): .2})
    with pytest.raises(ValueError, match="leave out"):
        b.chamfer({on(1.5, 0, 1): .1}, length2=.2)
    with pytest.raises(ValueError, match="empty"):
        b.chamfer({})
    with pytest.raises(ValueError):
        b.chamfer({on(1.5, 0, 1): .1, on(1.5, 2, 1): 2.})
