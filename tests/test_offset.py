"""Offsets with round joints, corners that open and faces that vanish, against Steiner's formula, sections and half spaces."""
import numpy as np
import pytest
import structcad as sc
from math import acos, asin, atan2, hypot, pi, sqrt
from scipy.spatial import ConvexHull, HalfspaceIntersection
from test_mesh import gradcheck


def steiner(V, A, M, d):
    """Volume of all points within d of a convex body; M is the integral of the mean curvature."""
    return V + A * d + M * d * d + 4 / 3 * pi * d**3


def against(s, V, tol=1e-9, **p):
    """Volume and all its derivatives against a function of the parameters."""
    assert s.volume == pytest.approx(V(**p), rel=tol)
    for (n, x), g in zip(p.items(), s.measure()["d_measure"]):
        h = 1e-5 * max(abs(x), 1)
        assert g == pytest.approx((V(**{**p, n: x + h}) - V(**{**p, n: x - h})) / 2 / h, rel=1e-6, abs=1e-6 * s.volume)


ARCH = [(0, 0, 0), (1, .8, 0), (2, .8, 0), (3, 0, 0)]
arch = lambda m: m.face(m.wire(m.spline(ARCH), m.line((3, 0, 0), (0, 0, 0))))
TET = [(0, 0, 0), (2, 0, 0), (.3, 2, 0), (.4, .5, 1.5)]


def tet(d, a):
    P = np.array(TET, float)
    P[1, 0] = a
    N, A = [], 0
    for i in range(4):
        q = np.delete(P, i, 0)
        n = np.cross(q[1] - q[0], q[2] - q[0])
        A += np.linalg.norm(n) / 2
        N.append(-n / np.linalg.norm(n) * np.sign(n @ (P[i] - q[0])))
    M = sum(np.linalg.norm(P[i] - P[j]) * acos(N[k] @ N[l]) / 2 for i, j, k, l in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2), (1, 2, 0, 3), (1, 3, 0, 2), (2, 3, 0, 1)))
    return steiner(abs(np.linalg.det(P[1:] - P[0])) / 6, A, M, d)


@pytest.mark.parametrize("make, V, p, faces", [
    (lambda m: m.box(m["a"], 2, 1), lambda d, a: steiner(2 * a, 4 + 6 * a, pi * (a + 3), d), dict(d=.3, a=3.), 26),
    (lambda m: m.cylinder(m["r"], 2), lambda d, r: steiner(2 * pi * r * r, 2 * pi * r * (r + 2), pi * (2 + pi * r), d), dict(d=.3, r=1.), 8),
    (lambda m: m.cone(m["r"], 0, m["h"]), lambda d, r, h: steiner(pi * r * r * h / 3, pi * r * (r + hypot(r, h)), pi * h + pi * r * (pi - atan2(h, r)), d), dict(d=.2, r=1., h=2.), 6),
    (lambda m: m.polyhedron([TET[0], (m["a"], 0, 0), *TET[2:]], [[0, 1, 2], [0, 1, 3], [1, 2, 3], [0, 2, 3]]), tet, dict(d=.5, a=2.), 14),
    (lambda m: m.sphere(m["r"]), lambda d, r: 4 / 3 * pi * (r + d)**3, dict(d=.2, r=1.), 2),
])
def test_steiner(make, V, p, faces):
    """Convex bodies: cylinders and tori along the edges, spheres at the corners, a sphere at the tip of a cone."""
    m = sc.Model(**p)
    s = make(m).offset(m["d"], joints="round")
    against(s, V, 1e-12, **p)
    assert len(s.faces) == faces
    gradcheck(s.mesh(.7))


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
def test_steiner_spline(k):
    """Pipes along the edges of a spline face are rational splines; the same at other sizes."""
    m = sc.Model(d=.1 * k)
    b = arch(m)
    A, P = b.area * k * k, sum(e.length for e in b.edges) * k
    s = b.extrude(1).scale(k).offset(m["d"], joints="round")
    V = lambda d: steiner(A * k, 2 * A + P * k, pi * (k + P / 2), d)
    assert s.volume == pytest.approx(V(.1 * k), rel=1e-10)
    assert s.measure()["d_measure"][0] == pytest.approx((V(.1001 * k) - V(.0999 * k)) / (2e-4 * k), rel=1e-6)


def test_distance_of_joints():
    """Common part of two cylinders: pipes about curves in space. Every point of the result has the distance d from the old solid."""
    m = sc.Model()
    b = m.cylinder(1, 4, origin=(0, 0, -2)) & m.cylinder(.6, 6, origin=(-3, 0, 0), axis=(1, 0, 0))
    s = b.offset(.1, joints="round")
    X = [f.point for f in s.faces] + [e.point_at(t) for e in s.edges for t in (.2, .7)]
    d = [b.distance(m.point(tuple(map(float, x)))).value for x in X]
    assert np.abs(np.array(d) - .1).max() < 1e-9


ELL = lambda m: m.polygon([(0, 0, 0), (3, 0, 0), (3, 1, 0), (m["a"], 1, 0), (m["a"], 3, 0), (0, 3, 0)])


def test_mixed_corners():
    """Prism with a concave edge: round edges and a sharp one meet. Sections at the height z over the lid are offsets by sqrt(d^2 - z^2)."""
    m = sc.Model(d=.2, a=1.)

    def V(d, a):
        A, P, c = 3 + 2 * a, 12, 5 / 4 * pi - 1                              # area at the distance r: A + P r + c r^2
        return 2 * (A + P * d + c * d * d) + 2 * (A * d + P * pi * d * d / 4 + c * 2 / 3 * d**3)
    s = ELL(m).extrude(2).offset(m["d"], joints="round")
    against(s, V, 1e-12, d=.2, a=1.)
    gradcheck(s.mesh(.6))
    # inwards the concave edge gets the pipe and the others stay sharp
    s = ELL(m).extrude(2).offset(-m["d"], joints="round")
    against(s, lambda d, a: (2 - 2 * d) * (3 + 2 * a - 12 * d + (5 - pi / 4) * d * d), 1e-12, d=.2, a=1.)


def test_mixed_corners_oblique():
    """Walls that are not normal to the lid: the pipes reach the concave edge at different places. Checked by distances and a rebuild."""
    m = sc.Model(d=.2, a=1.)
    b = ELL(m).extrude((.3, .8, 2))
    s = b.offset(m["d"], joints="round")
    X = [f.point for f in s.faces] + [e.point_at(t) for e in s.edges for t in (.3, .6)]
    assert max(abs(b.distance(m.point(tuple(map(float, x)))).value - .2) for x in X) < 1e-9
    for i, (n, x) in enumerate((("d", .2), ("a", 1.))):
        assert s.measure()["d_measure"][i] == pytest.approx((s.rebuild(**{n: x + 1e-4}).volume - s.rebuild(**{n: x - 1e-4}).volume) / 2e-4, rel=1e-6)


def moved(P, d):
    """Volume of the convex hull of P with all faces moved by d."""
    H = ConvexHull(P).equations.copy()
    H[:, -1] -= d
    return ConvexHull(HalfspaceIntersection(H, np.mean(P, 0)).intersections).volume


@pytest.mark.parametrize("d", [.15, -.15])
@pytest.mark.parametrize("n", [4, 6])
def test_corners_open(n, d):
    """Tip of an irregular pyramid with 4 or 6 walls: it opens into 2 or 4 corners. Reference: intersection of half spaces."""
    P = [(2 * np.cos(w), 1.4 * np.sin(w), 0) for w in np.linspace(0, 2 * pi, n, endpoint=False) + .3 * np.sin(np.arange(n))] + [(.2, .1, 2)]
    m = sc.Model(d=d)
    b = m.polyhedron([tuple(map(float, p)) for p in P], [list(range(n))[::-1]] + [[i, (i + 1) % n, n] for i in range(n)])
    s = b.offset(m["d"])
    assert s.volume == pytest.approx(moved(np.array(P), d), rel=1e-12)
    assert s.measure()["d_measure"][0] == pytest.approx((moved(np.array(P), d + 1e-4) - moved(np.array(P), d - 1e-4)) / 2e-4, rel=1e-6)
    assert len(s.vertices) == 2 * n - 2 and len(s.faces) == n + 1
    gradcheck(s.mesh(.6))


def test_thickness_by_face():
    """Walls of different thickness, closed and with an open face; the remaining faces under the key None."""
    m = sc.Model(t=.1, q=.25)
    b, t = m.box(2, 3, 4), {"xmax": m["q"], None: m["t"]}
    against(b.shell(t), lambda t, q: 24 - (2 - t - q) * (3 - 2 * t) * (4 - 2 * t), 1e-12, t=.1, q=.25)
    against(b.shell(t, open="zmax"), lambda t, q: 24 - (2 - t - q) * (3 - 2 * t) * (4 - t), 1e-12, t=.1, q=.25)
    s = b.offset({lambda f: f.normal[0] > .9: m["q"], None: 0.})
    against(s, lambda t, q: 12 * (2 + q), 1e-12, t=.1, q=.25)
    assert s.rebuild(q=.5).volume == pytest.approx(30)
    with pytest.raises(ValueError, match="no rule selects face"):
        b.offset({"xmax": .1})


SLOT = lambda m: m.box(8, 5, 3) - m.box(.3, 4, 3, origin=(4, 0, 0))
BONE = lambda m: m.polygon([(0, 0, 0), (2, 0, 0), (2, .9, 0), (4, .9, 0), (4, 0, 0), (6, 0, 0), (6, 2, 0), (4, 2, 0), (4, 1.1, 0), (2, 1.1, 0), (2, 2, 0), (0, 2, 0)]).extrude(2)
grown = lambda a, b, c: lambda d, **p: (a + 2 * d) * (b + 2 * d) * (c + 2 * d)


def notched(d, x):
    """Box with a hole of radius .5 at the distance x from a wall, moved so far that the hole breaks through."""
    R, h = .5 - d, x + d
    return ((4 + 2 * d) * (5 + 2 * d) - pi * R * R + R * R * acos(h / R) - h * sqrt(R * R - h * h)) * (3 + 2 * d)


@pytest.mark.parametrize("make, V, p, faces", [
    (SLOT, grown(8, 5, 3), dict(d=.2), 6),                                                           # a slot closes
    (lambda m: m.box(4, 5, 3) - m.cylinder(.5, 3, origin=(m["x"], 2, 0)), notched, dict(d=-.2, x=.8), 9),
    (lambda m: m.box(4, 5, 3).fillet(m["r"]), grown(4, 5, 3), dict(d=-.3, r=.1), 6),                 # fillets smaller than the distance
    (BONE, lambda d: 2 * (2 + 2 * d)**3, dict(d=-.2), 12),                                           # the neck vanishes: two solids
    (lambda m: m.box(1, 1, 1) + m.cylinder(m["r"], 1, origin=(.5, .5, 1)), grown(1, 1, 1), dict(d=-.32, r=.3), 6),
    (lambda m: m.box(1, 1, 1) + m.box(.6, .6, m["h"], origin=(.2, .2, 1)), grown(1, 1, 1), dict(d=-.32, h=1.), 6),
    (lambda m: m.box(4, 4, 1) - m.cylinder(m["r"], 1, origin=(2, 2, 0)), grown(4, 4, 1), dict(d=.3, r=.2), 6),
])
def test_topology_changes(make, V, p, faces):
    m = sc.Model(**p)
    s = make(m).offset(m["d"])
    against(s, V, 1e-12, **p)
    assert len(s.faces) == faces and len(s.solids) == (2 if faces == 12 else 1)
    gradcheck(s.mesh(.8))


def test_topology_changes_round():
    """The same with round joints: the neck of the bone leaves rounded marks, a closed slot shallow grooves along its mouth."""
    m = sc.Model(d=.2)
    mark = .04 - (.1 * sqrt(.03) + .04 * asin(.5))                         # between a line and two circles of radius .2 about points .2 apart
    s = BONE(m).offset(-m["d"], joints="round")
    assert s.volume == pytest.approx(2 * 1.6**3 + 2 * 1.6 * mark, rel=1e-12) and len(s.solids) == 2
    # slot through the whole block: outer box by Steiner, and the grooves on four sides
    b = m.box(8, 5, 3) - m.box(.3, 5, 3, origin=(4, 0, 0))
    s = b.offset(m["d"], joints="round")
    two = [steiner(a * 15, 2 * (a * 5 + a * 3 + 15), pi * (a + 8), .2) for a in (4, 3.7)]
    # overlap of both halves: at the distance u from one of them, .15 < u < .2, the section 5 x 3 moved by sqrt(.04 - u^2)
    area = (.04 * acos(.75) - .15 * sqrt(.04 - .15**2)) / 2                 # integral of this distance
    lens = 2 * (15 * .05 + 16 * area + pi * (.04 * .05 - (.2**3 - .15**3) / 3))
    assert s.volume == pytest.approx(sum(two) - lens, rel=1e-10)


def test_nothing_left():
    """Distances that leave nothing, and what is still refused; the message names the place."""
    m = sc.Model()
    for f in (lambda: m.box(1, 1, 1).offset(-.6), lambda: m.sphere(1).offset(-1.5), lambda: m.cylinder(1, 3).offset(-1.1)):
        with pytest.raises(ValueError, match="nothing is left"):
            f()
    with pytest.raises(ValueError, match="join smoothly need the same distance"):
        m.box(4, 5, 3).fillet(.2).offset({"xmax": .1, None: 0.})
    with pytest.raises(ValueError, match="'sharp' or 'round'"):
        m.box(1, 1, 1).offset(.1, joints="mitre")


@pytest.mark.parametrize("joints", ["sharp", "round"])
def test_distance_that_is_zero_now_keeps_its_derivative(joints):
    """The volume of an offset grows with the area of the surface, also at the distance 0."""
    parts = [lambda m: m.box(1, 2, 3), lambda m: m.cylinder(1, 2), lambda m: m.cone(1, .4, 2), lambda m: m.sphere(1), lambda m: m.box(2, 2, 1).fillet(.2),
             lambda m: m.box(3, 3, 1) - m.cylinder(.4, 4, origin=(1, 1.5, -1), axis=(.2, .1, 1)),
             lambda m: m.polygon([(0, 0, 0), (2, 0, 0), (2, 1, 0), (1, 1, 0), (1, 2, 0), (0, 2, 0)]).extrude((0, 0, 1))]
    for f in parts:
        m = sc.Model(d=0.)
        s = f(m)
        q = s.offset(m["d"], joints=joints).measure()
        assert abs(q["measure"] - s.volume) < 1e-11 * s.volume and abs(q["d_measure"][0] - s.area) < 1e-10 * s.area


# ---- topologies that change without a Boolean: seams between coplanar faces and blends that vanish
def scaled_against(s, V, tol, **p):
    """Like against(), for shapes of any size."""
    assert s.volume == pytest.approx(V(**p), rel=tol)
    for (n, x), g in zip(p.items(), s.measure()["d_measure"]):
        assert g == pytest.approx((V(**{**p, n: x * (1 + 1e-5)}) - V(**{**p, n: x * (1 - 1e-5)})) / (2e-5 * x), rel=1e-6, abs=1e-6 * s.volume / abs(x))


STEP2 = lambda m, k: m.box(4 * k, 3 * k, k) + m.box(2 * k, 3 * k, k, origin=(0, 0, k))                    # three faces of the step are flush with the base
step2 = lambda d, k=1.: (4 * k + 2 * d) * (3 * k + 2 * d) * (k + 2 * d) + (2 * k + 2 * d) * (3 * k + 2 * d) * k


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
@pytest.mark.parametrize("x", [.2, -.2])
def test_flush_step(k, x):
    m = sc.Model(d=x * k)
    s = STEP2(m, k).offset(m["d"])
    scaled_against(s, lambda d: step2(d, k), 1e-12, d=x * k)
    assert len(s.faces) == 8


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
def test_shell_of_flush_step(k):
    m = sc.Model(t=.2 * k)
    b = STEP2(m, k)
    s = b.shell(m["t"], open="zmin")
    scaled_against(s, lambda t: step2(0, k) - (4 * k - 2 * t) * (3 * k - 2 * t) * (k - t) - (2 * k - 2 * t) * (3 * k - 2 * t) * k, 1e-12, t=.2 * k)
    assert len(s.faces) == len(b.faces) + 7                                # the old side keeps its seams


def test_seams_with_two_distances():
    """Coplanar faces of a step that move by different parameters of one value are not one face."""
    m = sc.Model(p=.2, q=.2)
    b = STEP2(m, 1.)
    low = lambda f: abs(f.normal[1]) > .9 and f.centroid[2] < 1
    try:
        s = b.offset({low: m["p"], None: m["q"]})
    except ValueError:
        return
    assert s.volume == pytest.approx(step2(.2), rel=1e-12)


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
def test_vanishing_blends_of_a_pocket(k):
    """Concave blends vanish as the material grows, convex ones where a cavity grows."""
    m = sc.Model(r=.1 * k, d=.3 * k)
    s = (m.box(5 * k, 4 * k, 3 * k) - m.box(3 * k, 2 * k, 3 * k, origin=(k, k, k)))
    inside = [e for e in s.edges if all(.9 * k < c < 4.1 * k for c in e.point_at(.5)[:2]) and .9 * k < e.point_at(.5)[2] < 2.9 * k]
    q = s.fillet(m["r"], edges=inside).offset(m["d"])
    scaled_against(q, lambda r, d: (5 * k + 2 * d) * (4 * k + 2 * d) * (3 * k + 2 * d) - (3 * k - 2 * d) * (2 * k - 2 * d) * 2 * k, 1e-12, r=.1 * k, d=.3 * k)
    assert len(q.faces) == 11


def test_blends_of_two_sizes_vanish_in_part():
    """The large blends stay, the small ones make a sharp edge in the cavity."""
    m = sc.Model(R=.8, r=.2, t=.3)
    b = m.box(8, 5, 3).fillet({(lambda e: abs(e.point_at(0)[2] - e.point_at(1)[2]) > 1): m["R"], (lambda e: e.point_at(0)[2] + e.point_at(1)[2] > 5.9): m["r"]})
    s = b.shell(m["t"], open="zmin")
    I1, I2 = 1 - pi / 4, 1 - pi / 2 + 2 / 3
    V = lambda R, r, t: (40 - (4 - pi) * R * R) * 3 - ((26 - (8 - 2 * pi) * R) * I1 * r * r - pi * I2 * r**3) - (3 - t) * ((8 - 2 * t) * (5 - 2 * t) - (4 - pi) * (R - t)**2)
    scaled_against(s, V, 1e-11, R=.8, r=.2, t=.3)


def test_round_joint_where_an_edge_becomes_smooth():
    """Blends of two directions meet in an edge that ends where they are tangent; the round joint would close to a point there. This read memory it did not own."""
    a, b, c = 3.189320465663128, 3.3537561110131833, 5.282887334737727
    m = sc.Model(r=.2707611624466637, d=.4912457836425009)
    s = (m.box(a, b, c) - m.box(.4 * a, .4 * b, c, origin=(.3 * a, .3 * b, .4 * c))).fillet(m["r"], edges=lambda e: abs(e.point_at(0)[2] - e.point_at(1)[2]) < .1)
    with pytest.raises(ValueError, match="become tangent"):
        s.offset(-m["d"], joints="round")


def test_opening_beside_a_blend_smaller_than_the_wall():
    """A wall outside of a part with a pocket whose floor is open: in the pocket every point nearer than the thickness to a side wall belongs to the wall."""
    m = sc.Model(r=.2, t=.3)
    pocket = m.box(2, 1.6, 2, origin=(1, 1, 1)).fillet(m["r"], edges=lambda e: abs(e.midpoint[2] - 1) < 1e-9)
    s = m.box(4, 3.6, 2) - pocket
    floor = [f for f in s.faces if abs(f.centroid[2] - 1) < 1e-9 and f.normal[2] > .99]
    w = s.shell(m["t"], open=floor, outward=True)
    assert not w.check()
    for z in (1.05, 1.15, 1.29, 1.31, 1.8):
        for x, inside in ((1.1, True), (1.29, True), (1.31, False), (2., False)):
            assert (w.contains((x, 1.8, z)) == 1) == inside, (x, z)
    # the opening is cut through the wall over what is left of the floor
    outer = s.offset(m["t"])
    assert w.volume == pytest.approx(outer.volume - s.volume - 1.4 * 1. * .3, rel=1e-9)


def test_round_joint_at_the_end_of_a_blend_smaller_than_the_distance():
    """Every point of the result has the distance d; next to the end of the blend the joint follows the rounded rim. The Boolean for it may also fail, with a message."""
    for size in (1., 1e3):
        m = sc.Model(r=.2 * size, d=.4 * size)
        s = (m.box(4 * size, 4 * size, 2 * size) - m.box(2 * size, 2 * size, 2 * size, origin=(size, size, size))).fillet(m["r"], edges=lambda e: abs(e.tangent[2]) > .9 and .5 * size < e.midpoint[0] < 3.5 * size)
        try:
            q = s.offset(m["d"], joints="round")
        except ValueError as e:
            assert "near" in str(e)
            continue
        D = np.array([s.distance(x).value for x in q.tessellate(.02 * size).nodes])
        assert np.abs(D - .4 * size).max() < 1e-7 * size


# Results that came back invalid without a message, or not at all; volumes from uniform points against the distance rule in verification/offsets/rule.py
def boss_bore(m, t):
    return (m.box(20, 20, 6) + m.cylinder(5, 8, (10, 10, 6)) - m.cylinder(4, 30, (10, 10, -1))).offset(-t)


def test_ring_thinner_than_twice_the_distance_vanishes():
    """The wall of a bored boss is 1 thick: moved inwards by .7 it is gone, and the ring on its top must not turn inside out."""
    m = sc.Model()
    r = boss_bore(m, .7)
    assert not r.check() and r.volume == pytest.approx((18.6**2 - pi * 4.7**2) * 4.6, rel=1e-9)


@pytest.mark.parametrize("part", ["cone beside a hole", "ball over the rim"])
def test_rings_that_meet_in_the_open_plane(part):
    """The layers of two outlines of one open face reach over each other."""
    m = sc.Model()
    b = m.box(20, 20, 6)
    if part == "ball over the rim":
        s = b + m.sphere(5, (14, 10, 6))
    else:
        s = b + m.cylinder(4, 7, (8, 10, 6)) - m.cylinder(1.8, 40, (14, 10, 3))
    top = [f for f in s.faces if f.type == "plane" and abs(f.normal[2] - 1) < 1e-9 and abs(f.point[2] - 6) < 1e-9]
    r = s.shell(1.2, open=top, outward=True)
    assert not r.check() and len(r.solids) == (1 if part == "ball over the rim" else 2)      # the wall around the box is on its own unless the ball joins it
    x = np.array([[8, 10, 13.6], [12.6, 10, 6.5], [20.6, 10, 3], [10, 10, 5], [8, 10, 14.5]] if part != "ball over the rim" else [[14, 10, 11.6], [19.5, 10, 6.8], [20.6, 10, 3], [10, 10, 5], [14, 10, 12.4]])
    assert (r.distances(x).value < 0).tolist() == [True, True, True, False, False]


def test_part_is_not_changed_by_a_shell_that_needs_a_boolean():
    """The ring over the floor of a pocket that a hole cuts goes over its own outline; looking at it once divided the edges of the part until two points fell together."""
    m = sc.Model()
    s = m.box(19, 34, 23) - m.box(8, 7, 40, (6.6, 18.9, 16.5)) - m.cylinder(6.1, 90, (9.6, 18, -1)) - m.box(13.2, 10.5, 40, (-1, 10.9, 17.2))
    n = [len(f.edges) for f in s.faces]
    for f in [f for f in s.faces if f.type == "plane" and f.normal[2] > .9 and f.point[2] < 17]:
        assert not s.shell(.32, open=[f], outward=True).check()
    assert not s.check() and [len(f.edges) for f in s.faces] == n


def test_cavity_under_a_cone_is_not_filled():
    """The top of the boss vanishes, but its cone is wide enough at the foot for a cavity: refused, or with it."""
    m = sc.Model()
    s = m.box(18, 25, 20) + m.cone(5.1, 2.5, 5, (6.3, 16.5, 20))
    try:
        r = s.offset(-4.5)
    except ValueError as e:
        assert "near (" in str(e)
    else:
        assert r.distances([[6.3, 16.5, 17]]).value[0] < 0


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
def test_tip_of_a_cone_when_a_rib_vanishes(k):
    """Block, cone on it and a rib thinner than twice the distance: what is left is the block and the smaller cone, by formula, with derivatives."""
    def part(m):
        return m.box(30 * k, 30 * k, 10 * k) + m.cone(m["r"], 0., 6 * k, origin=(15 * k, 15 * k, 10 * k)) + m.box(1 * k, 30 * k, 14 * k, origin=(2 * k, 0, 0))

    def volume(r, d):                                       # the moved cone stands on the moved top; its tip is lower by d / sin(w)
        w = np.arctan(r / 6)
        h = 6 + d - d / np.sin(w)
        return (30 - 2 * d)**2 * (10 - 2 * d) + pi / 3 * (h * np.tan(w))**2 * h
    m = sc.Model(r=4 * k, d=.8 * k)
    s = part(m).offset(-m["d"])
    assert not s.check() and s.volume == pytest.approx(volume(4, .8) * k**3, rel=1e-9)
    e = 1e-5
    want = [(volume(4 + e, .8) - volume(4 - e, .8)) / 2 / e * k**2, (volume(4, .8 + e) - volume(4, .8 - e)) / 2 / e * k**2]
    assert s.measure()["d_measure"] == pytest.approx(want, rel=1e-7)


def test_tip_moves_outwards_when_a_slot_closes():
    """Sharp joints: the cone goes on to its new tip; round ones end at a ball there."""
    m = sc.Model()
    s = m.box(30, 30, 10) + m.cone(4, 0., 6, origin=(15, 15, 10)) - m.box(1, 40, 4, origin=(2, -5, 6))
    r, d = s.offset(.8), .8
    w = np.arctan(4 / 6)
    h = 6 - d + d / np.sin(w)
    assert not r.check() and r.volume == pytest.approx((30 + 2 * d)**2 * (10 + 2 * d) + pi / 3 * (h * np.tan(w))**2 * h, rel=1e-9)
    box, cone, slot = m.box(30, 30, 10), m.cone(4, 0., 6, origin=(15, 15, 10)), m.box(1, 40, 4, origin=(2, -5, 6))      # the slot and the cone are far from each other, so their parts add up
    v = [q.offset(d, joints="round") for q in (s, box - slot, box + cone, box)]
    assert not v[0].check() and v[0].volume - v[1].volume == pytest.approx(v[2].volume - v[3].volume, rel=1e-9)


@pytest.mark.parametrize("a", [0, .3, 1.1, 3.])
def test_offset_does_not_depend_on_the_seam_of_a_cylinder(a):
    """Two round walls overlap and a pin runs through both: its core stays when the walls are moved inwards by more than half of their overlap. The groove on the far side does not reach the pin,
    because the same wall has a nearer edge. With the seam of the wall between the two, as for a = 0, the groove once claimed the pin, and two solids came out."""
    T = lambda x, y, z: (np.cos(a) * x - np.sin(a) * y, np.sin(a) * x + np.cos(a) * y, z)
    m = sc.Model()
    s = m.cylinder(9.3, 23, origin=T(17.3, 11.4, 0)) + m.cylinder(4.5, 40.6, origin=T(-8.3, 7.9, 9.3), axis=T(1, 0, 0)) + m.cylinder(11.4, 21.7, origin=T(34.6, 11.4, 0))
    r = s.offset(-2.5)
    assert len(r.solids) == 1 and not r.check() and r.contains(T(24.95, 7.9, 9.3)) == 1
    x = np.linspace(-5.8, 43.5, 6001)                       # sections of the three smaller cylinders at equal places x: the pin only adds what lies between and before the walls
    k = lambda c, R, x: np.sqrt(np.maximum(R * R - (x - c)**2, 0))
    y = np.linspace(-2, 2, 801) + 7.9
    X, Y = np.meshgrid((x[1:] + x[:-1]) / 2, (y[1:] + y[:-1]) / 2)
    free = ((X - 17.3)**2 + (Y - 11.4)**2 > 6.8**2) & ((X - 34.6)**2 + (Y - 11.4)**2 > 8.9**2) & (X < 34.6)
    pin = (2 * k(7.9, 2, Y) * free).sum() * (x[1] - x[0]) * (y[1] - y[0])
    assert r.volume == pytest.approx(pi * 6.8**2 * 18 + pi * 8.9**2 * 16.7 + pin, rel=1e-5)


def test_wall_beside_an_open_face_keeps_its_thickness_far_away():
    """A rib ends 0.3 before the plane of the open face. Far above this face its wall is as thick as everywhere; it once ended in that plane."""
    m = sc.Model()
    s = m.box(20, 20, 10) + m.box(4, 15.7, 15, origin=(8, 4, 5))
    r = s.shell(2., open=[f for f in s.faces if f.type == "plane" and f.normal[1] > .9 and abs(f.point[1] - 20) < 1e-9], outward=True)
    assert r.volume == pytest.approx(24 * 22 * 14 + 8 * 19.7 * 10 + 8 * 1.7 * 2 - s.volume, rel=1e-12) and not r.check()


@pytest.mark.parametrize("t", [1.6, 2.2, 2.9])
@pytest.mark.parametrize("up", [True, False])
def test_round_offset_of_a_cone_that_ends_at_its_own_tip(t, up):
    """A cone on a plate, moved inwards until its tip lies below its top; the ring around its foot keeps the distance. Its face once came out inside out: a point outside counted as inside."""
    R, r, h, m = 3.2, 1.3, 10., sc.Model()
    k = 1 if up else -1                                     # the same part upside down: then the cone grows along its axis
    s = m.box(20, 20, 7, origin=(-10, -10, -7 if up else 0)) + (m.cone(R, r, h) if up else m.cone(r, R, h, origin=(0, 0, -h)))
    o = s.offset(-t, joints="round")
    a = np.arctan((R - r) / h)
    x, w = np.polynomial.legendre.leggauss(60)              # along the ring by its angle, from the plate to the cone
    q = (a + pi / 2) / 2 + (pi / 2 - a) / 2 * x
    rho = R - t * np.cos(q)
    ring = (pi * rho**2 * t * np.cos(q) * w).sum() * (pi / 2 - a) / 2
    e = R - t * np.cos(a)                                   # radius where the ring ends and the cone begins
    assert o.volume == pytest.approx((20 - 2 * t)**2 * (7 - 2 * t) + ring + pi * e**3 / 3 / np.tan(a), rel=1e-9)
    assert not o.check() and o.contains((2.2, 0, 3 * k)) == -1 and o.contains((0, 0, t * k * .3)) == 1 and o.contains((5, 0, -t * k * .9)) == -1
    assert all(f.area > 0 for f in o.faces)
