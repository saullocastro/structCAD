"""Fillets across the joints of a loft that is not quite smooth (chain_angle)."""
import math
import numpy as np
import pytest
import structcad as sc


def section(m, z, a, b, turn, d, k):
    """Ellipse of k splines whose end tangents are turned by d / 2 each, so that they meet at the angle d."""
    w, c, s = [], math.cos(turn), math.sin(turn)
    P = lambda t: (a * math.cos(t) * c - b * math.sin(t) * s, a * math.cos(t) * s + b * math.sin(t) * c, z)

    def D(t, e, n):
        x = math.atan2(b * math.cos(t), -a * math.sin(t)) + turn + e
        return n * math.cos(x), n * math.sin(x), 0.
    for i in range(k):
        t = np.linspace(2 * math.pi * i / k, 2 * math.pi * (i + 1) / k, 9)
        n = sum(math.dist(P(p), P(q)) for p, q in zip(t, t[1:]))
        w.append(m.spline([P(x) for x in t], tangents=(D(t[0], d / 2, n), D(t[-1], -d / 2, n))))
    return m.face(m.wire(*w))


def loft(m, d, k=2):
    return m.loft([section(m, 0, 10, 6, 0, d, k), section(m, 20, 8, 5, .3, d, k)])


def rim(e):
    return all(abs(e.point_at(t)[2] - 20) < 1e-9 for t in (0, .3, 1))


@pytest.mark.parametrize("k, d", [(2, 6e-5), (2, -1e-3), (2, .05), (3, 1e-7), (3, 1e-2)])
def test_joint(k, d):
    """One edge selects the whole rim. The difference to the rolling ball is about half the angle times the radius, the blend is tangent to its faces but for the angle of the joint,
    and the derivative agrees with rebuilt parts."""
    m = sc.Model(r=1.)
    s = loft(m, d, k)
    b = s.fillet(m["r"], [next(e for e in s.edges if rim(e))], chain_angle=.1)
    f = lambda r: loft(sc.Model(), d, k).fillet(r, rim, chain_angle=.1).volume
    assert len(b.faces) == len(s.faces) + k and not b.check()
    assert abs(d) * .99 <= b.info["angle"] < abs(d) + 5e-4 and .4 * abs(d) < b.info["position"] < .6 * abs(d) + 1e-4
    joints = [e.angle for e in b.edges if e.angle is not None and e.angle < .3]
    assert max(joints) < 1.1 * abs(d) + 1.5e-3
    contact = [e.angle for e in b.edges if e.angle is not None and any("fillet" in x.tags for x in b.faces if e in x.edges) and not all("fillet" in x.tags or e not in x.edges for x in b.faces)]
    assert len(contact) == 2 * k and max(contact) < .3 * abs(d) + 1e-5      # half way along the edge the difference has faded
    assert b.measure()["d_measure"][0] == pytest.approx((f(1.001) - f(.999)) / .002, rel=1e-6)
    assert abs(b.volume - loft(sc.Model(), 0, k).fillet(1., rim, chain_angle=.1).volume) < 3 * abs(d) + 1e-3 + abs(s.volume - loft(sc.Model(), 0, k).volume)


def test_refused():
    m = sc.Model()
    s = loft(m, 1e-2)
    one = [next(e for e in s.edges if rim(e))]
    with pytest.raises(ValueError, match=r"turns by 0\.01 rad: select the next edge too, or give chain_angle"):
        s.fillet(1., one)
    with pytest.raises(ValueError, match="turns by 0.01 rad"):
        s.fillet(1., one, chain_angle=1e-3)
    for kw in (dict(chain_angle=.5), dict(chain_angle=1e-3, method="exact")):
        with pytest.raises(ValueError, match="chain_angle"):
            s.fillet(1., one, **kw)


def kinked(m, d, roof=0., lean=0.):
    """Block 40 x 20 x 10 whose front wall turns by d in the middle and whose top turns by roof there; the third edge on the wall can lean."""
    a, b, h = 20, 20, 10
    z = h - a * math.tan(roof)
    y = (a - (h - z) / h * lean) * math.tan(d)              # the second wall contains the leaning third edge
    lo = [(0, 0, 0), (a + lean, 0, 0), (2 * a, (a - lean) * math.tan(d), 0), (2 * a, b, 0), (a, b, 0), (0, b, 0)]
    hi = [(0, 0, h), (a, 0, h), (2 * a, y, z), (2 * a, b, z), (a, b, h), (0, b, h)]
    n = 6
    return m.polyhedron(lo + hi, [(5, 4, 3, 2, 1, 0)] + [(i, (i + 1) % n, n + (i + 1) % n, n + i) for i in range(n)] + ([tuple(range(n, 2 * n))] if roof == 0 else [(6, 7, 10, 11), (7, 8, 9, 10)]))


def front(e):
    return all(p[2] > 9 and p[1] < 2.1 for p in (e.point_at(0), e.point_at(1)))


REQUESTS = dict(
    chamfer=lambda s, p, **kw: s.chamfer(1.5 * p, front, **kw), two=lambda s, p, **kw: s.chamfer(1.5 * p, front, length2=1. * p, on=lambda f: f.normal[2] > .9, **kw),
    angle=lambda s, p, **kw: s.chamfer(1.5 * p, front, angle=.6, on=lambda f: f.normal[2] > .9, **kw),
    ball=lambda s, p, **kw: s.fillet(2. * p, front, **kw), linear=lambda s, p, **kw: s.fillet((1. * p, 2.5 * p), front, between=((0, 0, 10), (40, 0, 10)), **kw),
    points=lambda s, p, **kw: s.fillet((1. * p, 2.5 * p, 2. * p), front, between=((0, 0, 10), (10, 0, 10), (40, 20 * math.tan(kw["chain_angle"] / 1.5), 10)), **kw))


@pytest.mark.parametrize("what", REQUESTS)
@pytest.mark.parametrize("roof, lean", [(0., 0.), (0., 4.), (.7, 0.), (.7, 3.)])
def test_kinks(what, roof, lean):
    """The blend across a joint of the angle d, also in both faces, departs from that of the smooth part in proportion to d. Volumes: the section times the length at d -> 0."""
    if what == "points" and roof:
        return
    ask, off = REQUESTS[what], []
    for d in (.03, .003):
        s = kinked(sc.Model(), d, roof * d, lean)
        b = ask(s, 1., chain_angle=1.5 * d)
        assert not b.check() and len(b.faces) == len(s.faces) + 2
        assert d * .999 < b.info["angle"] < 1.1 * d and b.info["position"] < 2 * d
        off.append(s.volume - b.volume)
        m = sc.Model(p=1.)
        f = lambda p: ask(kinked(sc.Model(), d, roof * d, lean), p, chain_angle=1.5 * d).volume
        assert ask(kinked(m, d, roof * d, lean), m["p"], chain_angle=1.5 * d).measure()["d_measure"][0] == pytest.approx((f(1.001) - f(.999)) / .002, rel=1e-6)
    # at d = 0: formulas; a linear radius is checked by its balls in test_blend_laws.py
    k, block = 1 - math.pi / 4, sc.Model().box(40, 20, 10)
    exact = dict(chamfer=40 * 1.5**2 / 2, two=40 * 1.5 / 2, angle=40 * 1.5**2 / 2 * math.tan(.6), ball=40 * 4 * k)
    if what == "linear":
        exact["linear"] = block.volume - block.fillet((1., 2.5), front, between=((0, 0, 10), (40, 0, 10))).volume
    if what in exact:                                       # the edge has the length 40 (1 + O(d^2)), the angle between the faces changes the section by O(roof d)
        assert off[1] == pytest.approx(exact[what], rel=3e-3)
        assert abs(off[1] - exact[what]) < .2 * abs(off[0] - exact[what]) + 1e-6


def test_kink_moves():
    """The angle of the joint is itself a parameter; a frame with two sizes; a mesh; sizes."""
    f = lambda p, m=None: REQUESTS["linear"](kinked(m or sc.Model(), p), 1., chain_angle=.05)
    m = sc.Model(d=.02)

    def solid(m, t):
        s = m.polygon([(0, 0, 0), (20, 0, 0), (40, t, 0), (40, 20, 0), (0, 20, 0)]).extrude(10)
        top = lambda e: e.point_at(0)[2] > 9 and e.point_at(1)[2] > 9
        F = lambda e: top(e) and max(e.point_at(0)[1], e.point_at(1)[1]) < 1
        return s.chamfer({F: 1., lambda e: top(e) and min(e.point_at(0)[1], e.point_at(1)[1]) > 19: 2.}, chain_angle=.05)
    b = solid(m, m["d"] * 20)
    g = lambda d: solid(sc.Model(), d * 20).volume
    assert not b.check() and len(b.faces) == 10
    assert b.measure()["d_measure"][0] == pytest.approx((g(.0201) - g(.0199)) / 2e-4, rel=1e-6)
    s = f(.02)
    assert s.mesh(2.).measure() == pytest.approx(s.volume, rel=1e-3)


@pytest.mark.parametrize("ask", [lambda s, r: s.fillet((r, 2 * r), rim, between=((-10, 0, 20), (10, 0, 20)), chain_angle=.1), lambda s, r: s.chamfer(r, rim, chain_angle=.1)])
def test_loft_rim(ask):
    m = sc.Model(r=.7)
    s = ask(loft(m, 1e-2), m["r"])
    f = lambda r: ask(loft(sc.Model(), 1e-2), r).volume
    assert not s.check() and s.info["position"] < .02
    assert s.measure()["d_measure"][0] == pytest.approx((f(.701) - f(.699)) / .002, rel=1e-6)
