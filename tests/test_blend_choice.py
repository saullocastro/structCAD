"""Blends of a first real part: tangent edges that a rule also selects, messages for blends without room, aerofoils with thin and sharp trailing edges, crossing ribs."""
import numpy as np
import pytest
import structcad as sc
from math import atan2, hypot, pi, tan
from scipy.integrate import quad
from scipy.interpolate import BSpline
from test_fillet import rebuild_check

upright = lambda e: abs(e.tangent()[2]) > .99
upper = lambda e: e.midpoint[2] > .4                                      # also the tangent edges halfway up


# -- min_angle
def test_tangent_edges_are_skipped():
    m = sc.Model(r=.2, q=.05)
    b = m.box(4, 3, 1).fillet(m["r"], upright)
    listed = [e for e in b.edges if upper(e)]                                 # a list is taken literally, a rule means corners
    for how, exact in ((lambda **k: b.fillet(m["q"], upper, **k), lambda **k: b.fillet(m["q"], listed, **k)), (lambda **k: b.chamfer(m["q"], upper, **k), lambda **k: b.chamfer(m["q"], listed, **k)),
                       (lambda **k: b.fillet({upper: m["q"]}, **k), lambda **k: b.fillet({tuple(listed): m["q"]}, **k))):
        with pytest.raises(ValueError, match=r"already tangent at the edge at \(.*min_angle"):
            exact()
        s = how()
        assert s.volume == pytest.approx(how(min_angle=.01).volume, rel=1e-14) and s.volume == pytest.approx(exact(min_angle=.01).volume, rel=1e-14)
        t = (b.chamfer if s.faces_with("chamfer") else b.fillet)(m["q"], lambda e: near(e.midpoint[2], 1))
        assert s.volume == pytest.approx(t.volume, rel=1e-13)
        rebuild_check(s)
    assert b.fillet(m["q"], min_angle=.01).volume == pytest.approx(b.fillet(m["q"]).volume, rel=1e-13)          # the default selection has no tangent edges


def near(a, b):
    return abs(a - b) < 1e-9


def test_seams_are_skipped():
    c = sc.Model(r=.2).cylinder(1, 2)
    s = c.fillet(c.model["r"], lambda e: True, min_angle=.01)
    r = .2                                                                    # two rims: Pappus with the area and centroid of the corner that is cut off
    area, arm = r*r*(1 - pi/4), 1 - r + r*(1/2 - 1/3)/(1 - pi/4)
    assert s.volume == pytest.approx(2*pi - 2*2*pi*arm*area, rel=1e-12)
    with pytest.raises(ValueError, match="none of the .* selected edges"):
        c.fillet(.2, lambda e: e.type == "line", min_angle=.01)
    for a in (0, 4, "x"):
        with pytest.raises(ValueError, match="min_angle must be"):
            c.fillet(.2, min_angle=a)


def test_min_angle_is_evaluated_again():
    """A roof that is flat at first: its ridge is filleted as soon as the angle there is large enough."""
    m = sc.Model(h=.01)
    s = m.polygon([(0, 0, 0), (4, 0, 0), (4, 0, 1), (2, 0, 1 + m["h"]), (0, 0, 1)]).extrude((0, 3, 0))
    s = s.fillet(.1, lambda e: abs(e.tangent()[1]) > .99 and e.midpoint[2] > .5, min_angle=.1)
    assert [len(s.rebuild(h=h).faces_with("fillet")) for h in (.01, .5)] == [2, 3]


# -- messages
def two_ribs(m, gap):
    return m.box(6, 3, 1) + m.box(.4, 3, 1, origin=(1, 0, 1)) + m.box(.4, 3, 1, origin=(1.4 + gap, 0, 1))


@pytest.mark.parametrize("room, message, make", [
    (.5, "fillets of the edges .* overlap: the edges are 1 apart", lambda m, r: m.box(4, 3, 1).fillet(r, lambda e: abs(e.tangent()[0]) > .9)),
    (.5, "fillets of the edges .* overlap: the edges are 1 apart", lambda m, r: m.box(4, 3, 1).fillet(r)),
    (.5, "fillets of the edges .* overlap: the edges are 1 apart", lambda m, r: m.box(4, 3, 1).fillet(r, method="exact")),
    (.5, "chamfers of the edges .* overlap: the edges are 1 apart", lambda m, r: m.box(4, 3, 1).chamfer(r)),
    (.2, "overlap: the edges are 0.4 apart", lambda m, r: two_ribs(m, .4).fillet(r, lambda e: near(e.midpoint[2], 1) and abs(e.tangent()[1]) > .9 and .5 < e.midpoint[0] < 3)),
    (.1, "overlap: the edges are 0.2 apart", lambda m, r: (m.box(4, 3, 1) - m.cylinder(.5, 1, origin=(.8, 1.5, 0)) - m.cylinder(.5, 1, origin=(2., 1.5, 0))).fillet(r, lambda e: e.type == "circle" and near(e.midpoint[2], 1))),
    (.3, "runs over the edge at .* only 0.3 away", lambda m, r: (m.box(4, 3, 1) - m.cylinder(.5, 1, origin=(.8, 1.5, 0))).fillet(r, lambda e: e.type == "circle" and near(e.midpoint[2], 1))),
])
def test_blends_without_room(room, message, make):
    """The message names both edges and the size for which there is room: a little less works, a little more does not."""
    m = sc.Model()
    make(m, .97*room)
    with pytest.raises(ValueError, match=f"too large: .*{message}.*room for about {room:g}"):
        make(m, 1.2*room)


# -- aerofoils
def section(edge, thick=.6, chord=10.):
    """Control points of the upper side of a convex aerofoil from the trailing edge to the nose. The first four lie on a line, so the side is straight
    there: the blend goes on past the trailing edge as the side does, and the formula below is for straight continuations."""
    x = chord*(np.array([1, .8, .55, .3, .1, 0, 0]) - .4)
    return np.c_[x, thick*np.array([0, .36, .81, 1.26, 1.1, .5, 0]) + edge/2*np.array([1, .8, .55, .3, 0, 0, 0])]


def foot(m, r, edge):
    P = section(edge)
    up, lo = [tuple(p) + (0,) for p in P], [(x, -y, 0) for x, y in P[::-1]]
    w = m.wire(*([m.bspline(up), m.bspline(lo)] + ([m.line(lo[-1], up[0])] if edge else [])))
    s = m.box(24, 8, 1, origin=(-6, -4, -1)) + m.face(w).extrude(2)
    return s, s.fillet(r, lambda e: near(e.midpoint[2], 0) and abs(e.midpoint[1]) < 3.9 and -5.9 < e.midpoint[0] < 17)


@pytest.mark.parametrize("edge", [0., .04, .1, .5])
@pytest.mark.parametrize("r", [.02, .1, .25])
def test_fillet_around_aerofoil(edge, r):
    """The section of the fillet at the distance d from a convex outline is as high as z(d) everywhere. The curve at that distance is longer than the outline by d for each
    radian of a smooth turn and by 2 d tan(a / 2) at a corner that turns by a, so the volume is known: the integrals of z and z d over 0 < d < r are r^2 (1 - pi/4) and r^3 (5/6 - pi/4)."""
    m = sc.Model(r=r)
    s, f = foot(m, m["r"], edge)
    P = section(edge)
    c = BSpline(np.r_[[0]*4, np.arange(1, 4)/4, [1]*4], P, 3)
    length = 2*sum(quad(lambda t: hypot(*c(t, 1)), a, a + .25, epsabs=1e-13, epsrel=1e-13)[0] for a in (0, .25, .5, .75)) + edge
    slope = atan2(P[1, 1] - P[0, 1], P[0, 0] - P[1, 0])                       # of the upper side at the trailing edge
    turns = [pi/2 - slope]*2 if edge else [pi - 2*slope]
    corners = 2*pi - sum(turns) + sum(2*tan(a/2) for a in turns)
    A, B = 1 - pi/4, 5/6 - pi/4
    assert f.volume - s.volume == pytest.approx(length*A*r**2 + corners*B*r**3, rel=1e-8, abs=1e-10)
    assert f.measure()["d_measure"][0] == pytest.approx(2*length*A*r + 3*corners*B*r**2, rel=1e-6)
    assert not f.check()


def test_fillet_of_swept_blade_turns_outwards():
    """The faces of blends whose sections are crowded at one end (the nose) were once turned the wrong way, and the volume was too small."""
    m = sc.Model(r=.3, lean=0.)
    P = section(.5)

    def at(k, z, o):
        q = [(k*x, k*y + o, z) for x, y in P]
        u = [(k*x, -k*y + o, z) for x, y in P[::-1]]
        return m.wire(m.bspline(q), m.bspline(u), m.line(u[-1], q[0]))
    s = m.box(24, 8, 1, origin=(-6, -4, -.5)) + m.loft([at(1, 0, 0), at(.8, 8, m["lean"])])
    f = s.fillet(m["r"], lambda e: near(e.midpoint[2], .5) and abs(e.midpoint[1]) < 3.9 and -5.9 < e.midpoint[0] < 17)
    assert not f.check()
    assert .3 < f.volume - s.volume < .5
    rebuild_check(f, rel=2e-6)


# -- draft of crossing ribs
X = lambda f: abs(f.normal[0]) > .99 and f.point[2] > .5 and .1 < f.point[0] < 3.9
Y = lambda f: abs(f.normal[1]) > .99 and f.point[2] > .5 and .1 < f.point[1] < 3.9


@pytest.mark.parametrize("low", [1., .7])
@pytest.mark.parametrize("a", [0., .05, -.04])
def test_draft_of_crossing_ribs(low, a):
    m = sc.Model(a=a, w=.4, x=1.8)
    s = m.box(4, 4, .5) + m.box(4, .4, 1, origin=(0, 1.8, .5)) + m.box(m["w"], 4, low, origin=(m["x"], 0, .5))
    plane = ((0, 0, .5), (0, 0, 1))
    width = lambda z: .4 - 2*z*tan(a)
    area = lambda z: 4*width(z) + ((4 - width(z))*width(z) if z < low else 0)
    exact = 8 + quad(area, 0, low)[0] + quad(area, low, 1)[0]
    one = s.draft(m["a"], lambda f: X(f) or Y(f), plane)
    assert one.volume == pytest.approx(exact, rel=1e-13)
    assert not one.check()
    rebuild_check(one)
    if a:
        two = s.draft(m["a"], X, plane).draft(m["a"], Y, plane)
        assert two.volume == pytest.approx(exact, rel=1e-13)


def test_draft_of_a_grid_with_fillets():
    """Three ribs across two, drafted in one call, and then the edges at the foot."""
    m = sc.Model(a=.05, r=.05)
    s = m.box(4, 4, .5)
    for x in (.6, 1.8, 3.):
        s = s + m.box(.4, 4, 1, origin=(x, 0, .5))
    for y in (1., 2.6):
        s = s + m.box(4, .4, 1, origin=(0, y, .5))
    d = s.draft(m["a"], lambda f: X(f) or Y(f), ((0, 0, .5), (0, 0, 1)))
    w = lambda z: .4 - 2*z*tan(.05)
    assert d.volume == pytest.approx(8 + quad(lambda z: 16 - (4 - 3*w(z))*(4 - 2*w(z)), 0, 1)[0], rel=1e-13)
    f = d.fillet(m["r"], lambda e: near(e.midpoint[2], .5) and .01 < e.midpoint[0] < 3.99 and .01 < e.midpoint[1] < 3.99)
    assert not f.check()
    rebuild_check(f)
