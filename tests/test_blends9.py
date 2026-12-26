"""Foot of a boss whose ball rolls on over the edge of the plate, and holes that are cut again as whole cylinders through a blend."""
import math
import os
import sys
import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verification", "blends"))
import structcad as sc  # noqa: E402
import rolled  # noqa: E402


def foot(x, y, R, z):
    return lambda e: all(abs(math.hypot(e.point_at(t)[0] - x, e.point_at(t)[1] - y) - R) + abs(e.point_at(t)[2] - z) < 1e-6 for t in (.1, .5, .8))


def plate(m, *bosses, b=50., h=12.):
    s = m.box(80, b, h)
    for x, y, R in bosses:
        s = s + m.cylinder(R, 20, origin=(x, y, h))
    return s


@pytest.mark.parametrize("seed", range(20))
def test_ball_rolls_over_the_edge(seed):
    """Sharp, rounded, chamfered and sloping edges, cylinders and cones, a boss that touches the side: the ball rule without the kernel, and the volume by an integral."""
    for k in (1., 1e-3, 1e3):
        s, r, f, distance, want, name = rolled.part(seed, k=k)
        q = s.fillet(r, f)
        ball, volume, defects = rolled.check(q, s, r, distance, want)
        assert ball < 1e-7 and abs(volume) < 1e-9 and not defects, (name, k)


@pytest.mark.parametrize("seed", [0, 1, 4])
def test_rolling_with_other_last_digits(seed):
    for i in range(50):
        s, r, f, _, want, name = rolled.part(seed, wiggle=1e-13 * (i % 9 + 1))
        q = s.fillet(r, f)
        assert not q.check() and (want is None or abs((q.volume - s.volume) / want - 1) < 1e-9), (name, i)


def test_boss_at_the_side_within_the_tolerance():
    """A boss that misses the side of the plate, or passes it, by the last digits touches it."""
    for i in range(50):
        d = 10 * (1 + 1e-15 * (i - 25))
        m = sc.Model()
        s = plate(m, (40, d, 10))
        assert abs(s.fillet(3., foot(40, 10, 10, 12)).volume - s.volume - rolled.volume(10, 10, 3)) < 1e-8


def test_derivatives_against_the_integral():
    m = sc.Model(b=8., R=6., r=4.)
    s = m.box(80, 50, 12) + m.cylinder(m["R"], 20, origin=(40, m["b"], 12))
    q = s.fillet(m["r"], lambda e: e.type == "circle" and abs(e.midpoint[2] - 12) < 1e-6)
    x, d = np.array([6., 8., 4.]), 1e-4                    # R, b, r
    want = [(rolled.volume(*(x + d * e)) - rolled.volume(*(x - d * e))) / (2 * d) for e in np.eye(3)]
    slope = q.measure()["d_measure"] - s.measure()["d_measure"]
    assert np.allclose(slope, [want[1], want[0], want[2]], rtol=1e-6)


def test_two_sides_two_bosses_and_a_bore():
    V, ring = rolled.volume, lambda R, r: 2 * math.pi * ((1 - math.pi / 4) * r * r * R + r**3 * (5 / 6 - math.pi / 4))
    m = sc.Model()
    s = plate(m, (40, 8, 6), b=16.)
    q = s.fillet(4., foot(40, 8, 6, 12))                    # the top of the plate falls into two faces
    assert not q.check() and abs(q.volume - s.volume - 2 * V(6, 8, 4) + ring(6, 4)) < 1e-8
    s = plate(m, (20, 8, 6), (60, 8, 6))
    q = s.fillet(4., lambda e: foot(20, 8, 6, 12)(e) or foot(60, 8, 6, 12)(e))
    assert not q.check() and abs(q.volume - s.volume - 2 * V(6, 8, 4)) < 1e-8
    s = plate(m, (40, 8, 6)) - m.cylinder(3, 60, origin=(40, 8, -5))
    q = s.fillet(4., foot(40, 8, 6, 12))
    assert not q.check() and abs(q.volume - s.volume - V(6, 8, 4)) < 1e-8


def test_refused_with_the_largest_radius():
    m = sc.Model()
    s = plate(m, (40, 8, 6))
    for t, x, why in ((s - m.cylinder(1, 30, origin=(45, 0, -5)), (40, 8), "not straight"), (s + m.box(80, 5, 30, origin=(0, 17, 12)), (40, 8), "run into the face"),
                      (plate(m, (6.8, 6.8, 6)), (6.8, 6.8), "beyond the end of the edge"), (m.box(80, 50, 12) + m.cylinder(6, 3, origin=(40, 8, 12)), (40, 8), "lower than the blend")):
        with pytest.raises(ValueError, match=why + r".*up to the radius [0-9.]+ the fillet stays"):
            t.fillet(4., foot(*x, 6, 12))
        t.fillet(.7, foot(*x, 6, 12))
    rail = m.box(80, 6, 3, origin=(0, -6, 0)) + m.box(80, 1, 16, origin=(0, -6, 0))      # beside the plate: the ball meets it on its way
    with pytest.raises(ValueError, match="touches another face"):
        (s + rail).fillet(4., foot(40, 8, 6, 12), method="exact")


def test_no_blend_over_the_border_of_the_plate():
    """A boss lower than the ball: with the ball on its upper edge the blend hung over the side of the plate."""
    m = sc.Model()
    s = m.box(80, 50, 12) + m.cylinder(6, 3, origin=(40, 8, 12))
    with pytest.raises(ValueError):
        s.fillet(4., foot(40, 8, 6, 12))
    q = (m.box(80, 50, 12) + m.cylinder(6, 3, origin=(40, 25, 12))).fillet(4., foot(40, 25, 6, 12))
    assert not q.check()


@pytest.mark.parametrize("seed", [697789, 1200025, 1200997, 1201537, 1201689, 1201897])
def test_holes_cut_again_as_whole_cylinders(seed):
    """Inclined holes and holes from the side that cut the plate and the wall at once: against a rule for points and the other order."""
    from features import run
    assert run(seed)[1] == "right"


def test_message_names_the_edges_that_limit_the_radius():
    """The two upper edges of a rib that ends in a boss: r = half the thickness. The foot of the boss is divided by a seam, and its second arc is no obstacle."""
    m = sc.Model()
    s = m.box(120, 60, 10, origin=(-60, -30, 0)) + m.cylinder(15, 50, origin=(0, 0, 10)) + m.box(110, 6.9, 20, origin=(-55, -3.45, 10))
    on = lambda e: e.midpoint[2] > 9.9 and e.midpoint[2] < 45 and abs(e.midpoint[0]) < 54 and not (abs(e.midpoint[1]) < 1e-6 and abs(e.tangent[2]) > .9)
    with pytest.raises(ValueError, match="edges are 6.9 apart.*there is room for about 3.45"):
        s.fillet(4, on)
    assert not s.fillet(3.4, on).check()


def ring_beside_plane(R, r, d):
    """Space between a circular edge R, a plane and a cylinder about its axis, and the ball inside of it, on one side of a plane at the distance d from the axis: by the height at every radius."""
    g, w = np.polynomial.legendre.leggauss(300)
    s, V, lo = (g + 1) / 2, 0., R - r
    kink = [lo] + ([d] if lo < d < R else []) + [R]
    for a, b in zip(kink, kink[1:]):
        q = a + (b - a) * s * s * (3 - 2 * s)
        V += np.sum(w * (b - a) * 3 * s * (1 - s) * q * (r - np.sqrt(np.maximum(0, r * r - (q - lo)**2))) * (2 * math.pi - 2 * np.arccos(np.clip(d / q, -1, 1))))
    return V


@pytest.mark.parametrize("kind", ["rim", "slot"])
def test_arc_whose_contact_line_passes_behind_the_flat(kind):
    """A rim that a flat cuts, and the floor of a round recess that is open to one side: the fillet of the full circle, up to the plane."""
    for k in range(62):
        g = np.random.default_rng(k if k < 12 else 3)
        L = (1., 1e-3, 1e3)[k % 3] if k < 12 else 1.
        R, h = L * g.uniform(1, 1.5), L * g.uniform(.8, 1.2)
        r = R * g.uniform(.25, .5)
        d = R - r * g.uniform(.1, .9)
        if k >= 12:                                         # other last digits
            R, h, r, d = (x * (1 + 1e-13 * z) for x, z in zip((R, h, r, d), np.random.default_rng(k).uniform(-1, 1, 4)))
        m = sc.Model(R=R, r=r, d=d)
        if kind == "rim":
            s = m.cylinder(m["R"], h) - m.box(3 * L, 6 * L, 3 * L, origin=(m["d"], -3 * L, -L))
            z = h
        else:
            s = m.box(3 * L + m["d"], 6 * L, 2 * L, origin=(-3 * L, -3 * L, 0)) - m.cylinder(m["R"], 3 * L, origin=(0, 0, 2 * L - h))
            z = 2 * L - h
        q = s.fillet(m["r"], lambda e: e.type == "circle" and abs(e.midpoint[2] - z) < 1e-6 * L)
        sign, f = -1 if kind == "rim" else 1, lambda R, r, d: ring_beside_plane(R, r, d)
        assert not q.check() and abs(q.volume - s.volume - sign * f(R, r, d)) < 1e-8 * L**3, k
        if k < 12:
            e = 1e-4 * L
            x = np.array([R, r, d])
            want = [sign * (f(*(x + e * u)) - f(*(x - e * u))) / (2 * e) for u in np.eye(3)]
            assert np.allclose(q.measure()["d_measure"] - s.measure()["d_measure"], want, rtol=1e-4, atol=1e-5 * L * L), k


def test_no_fillet_of_a_circle_whose_ball_leaves_the_face():
    """The rim of a hole nearer to the side of the plate than the radius: the ball inside of the plate would rest on nothing."""
    m = sc.Model()
    s = m.box(20, 20, 10) - m.cylinder(2, 30, origin=(10, 5, -5))
    with pytest.raises(ValueError, match="there is room for about 3"):
        s.fillet(4, lambda e: e.type == "circle" and abs(e.midpoint[2] - 10) < 1e-6)


def test_ball_on_a_narrow_step_of_a_shaft_at_all_scales():
    """The step is narrower than the radius, with a shoulder above it: the ball inside of the shaft rests on the edge of the shoulder."""
    from larger import cliff_area
    for L in (1e-3, .1, 1., 10., 1e3):
        m = sc.Model()
        s = m.cylinder(20 * L, 11 * L) + m.cylinder(17 * L, 11 * L, origin=(0, 0, 11 * L))
        q = s.fillet(4 * L, lambda e: e.type == "circle" and abs(math.hypot(*e.midpoint[:2]) - 20 * L) + abs(e.midpoint[2] - 11 * L) < 1e-6 * L)
        A, S = cliff_area(3, 4)
        assert not q.check() and abs((s.volume - q.volume) / L**3 - 2 * math.pi * (20 * A - S[1])) < 1e-8, L
