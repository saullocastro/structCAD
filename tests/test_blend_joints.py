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
    return all(abs(e.at(t)[2] - 20) < 1e-9 for t in (0, .3, 1))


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
    assert b.measure()["d_measure"][0] == pytest.approx((f(1.001) - f(.999)) / .002, rel=1e-5)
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
