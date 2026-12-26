"""Curves with narrow tips after a blend, offsets whose rules select nothing."""
import math
import os
import sys
import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verification", "blends"))
import structcad as sc  # noqa: E402


def test_narrow_tip_of_an_ellipse_after_a_blend():
    """An inclined bore cuts a wall in an ellipse 0.02 wide at its tip. The blend makes this edge again; the area of the wall follows from the ellipse."""
    from features import part
    q = part(832380)
    for k in range(50):
        o, a, r = np.array([11.04929847, 18.85667196, -30.89597448]), np.array([0.01028756, -0.19272398, 0.98119908]), 1.8258911980308246
        o = o * (1 + 1e-13 * np.random.default_rng(k).uniform(-1, 1, 3)) if k else o
        h, R = q["box"][0][2] + 3, q["r"]
        m = sc.Model()
        s = m.box(90, 50, h) + m.box(10, 50, 35, origin=(0, 0, h)) - m.cylinder(r, 90, origin=tuple(o), axis=tuple(a))
        s = s.fillet(R, q["edge"])
        a, x = a / np.linalg.norm(a), 10 - o[0]
        A = 1 - a[1]**2                                     # half the width of the ellipse at the height z, squared, is a polynomial c2 z^2 + c1 z + c0
        f = [((a[1] * (x * a[0] + z * a[2]))**2 - A * (x * x + z * z - (x * a[0] + z * a[2])**2 - r * r)) / A**2 for z in (0., 1., 2.)]
        c2 = (f[2] - 2 * f[1] + f[0]) / 2
        zm = -(f[1] - f[0] - c2) / (2 * c2)
        b = math.sqrt(zm * zm - f[0] / c2)
        u = (h + R - o[2] - zm) / b
        cut = math.sqrt(-c2) * b * b * (math.pi / 2 - math.asin(u) - u * math.sqrt(1 - u * u))
        face = max((f for f in s.faces if abs(f.centroid[0] - 10) < 1e-9), key=lambda f: f.area)
        assert abs(face.area - (50 * (35 - R) - cut)) < 1e-8


def test_offset_rule_that_selects_nothing():
    m = sc.Model(d=.2)
    s = m.polyhedron([(0, 0, 0), (3, 0, 0), (0, 3, 0), (0, 0, 3)], [(0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2)])
    for f in (s.offset, s.shell):
        with pytest.raises(ValueError, match="no face has the tag 'zmin'"):
            f({"zmin": .1, None: m["d"]})


def test_fillets_wider_than_a_face():
    """Ordinary parts: the volumes by formulas or integrals of the rolling ball, and parts in which no ball fits."""
    from larger import cases
    for name, s, r, f, want in cases():
        E = [e for e in s.edges if f(e)]
        if want == "none":
            with pytest.raises(ValueError, match="too large"):
                s.fillet(r, E)
        elif isinstance(want, float):
            b = s.fillet(r, E)
            assert abs(b.volume - s.volume - want) < 3e-9 and not b.check(), name


@pytest.mark.parametrize("kind", ["wall", "boss", "ledge"])
def test_ball_on_the_far_edge(kind):
    """Random sizes, slopes and scales: the wall ends below the ball, which touches the floor and the top edge. Volume, derivatives, and distances of points of the blend."""
    from larger import cliff_area
    for k in range(20):
        g = np.random.default_rng(k)
        L = (1, 1e-3, 1e3)[k % 3]
        h, r, a = L * g.uniform(1, 4), L * g.uniform(5, 8), g.uniform(1.2, 1.9) if kind == "wall" else math.pi / 2
        m = sc.Model(h=h, r=r)

        def volume(h, r):
            A, S = cliff_area(h, r, a)
            return 30 * L * A if kind == "wall" else -30 * L * A if kind == "ledge" else 2 * math.pi * (12 * L * A + S[0])
        if kind == "wall":
            s = m.polygon([(0, 0, 0), (60 * L, 0, 0), (60 * L, 0, 10 * L), (20 * L, 0, 10 * L), (20 * L + m["h"] * (math.cos(a) / math.sin(a)), 0, 10 * L + m["h"]), (0, 0, 10 * L + m["h"])]).extrude((0, 30 * L, 0))
            on = lambda e: abs(e.midpoint[0] - 20 * L) + abs(e.midpoint[2] - 10 * L) < 1e-6 * L
            h1 = m["h"] / math.sin(a)
            volume = lambda h, r: 30 * L * cliff_area(h / math.sin(a), r, a)[0]
            assert abs(h1.value * math.sin(a) - h) < 1e-12 * L
        elif kind == "boss":
            s = m.box(60 * L, 60 * L, 10 * L) + m.cylinder(12 * L, m["h"], origin=(30 * L, 30 * L, 10 * L))
            on = lambda e: e.type == "circle" and abs(e.midpoint[2] - 10 * L) < 1e-6 * L
        else:
            s = m.box(40 * L, 30 * L, 20 * L) + m.box(40 * L - m["h"], 30 * L, 10 * L, origin=(0, 0, 20 * L))
            on = lambda e: abs(e.midpoint[0] - 40 * L) + abs(e.midpoint[2] - 20 * L) < 1e-6 * L
        b = s.fillet(m["r"], on)
        assert abs(b.volume - s.volume - volume(h, r)) < 1e-12 * s.volume + 1e-10 * L**3, (kind, k)
        d = 1e-5 * L
        want = [(volume(h + d, r) - volume(h - d, r)) / (2 * d), (volume(h, r + d) - volume(h, r - d)) / (2 * d)]
        slope = b.measure()["d_measure"] - s.measure()["d_measure"]
        assert np.allclose(slope, want, rtol=1e-6, atol=1e-7 * L**2), (kind, k)
        ball = [f for f in b.faces if "fillet" in f.tags]
        assert ball and all(f.type == ("torus" if kind == "boss" else "cylinder") for f in ball)


def test_ball_on_the_far_edge_with_other_last_digits():
    for k in range(50):
        u = 1 + 1e-13 * np.random.default_rng(k).uniform(-1, 1, 5)
        m = sc.Model()
        s = m.box(40 * u[0], 30 * u[1], 10 * u[2]) + m.box(20 * u[3], 30 * u[1], 3 * u[4], origin=(0, 0, 10 * u[2]))
        b = s.fillet(5, lambda e: abs(e.midpoint[0] - 20) + abs(e.midpoint[2] - 10) < 1e-6)
        assert abs(b.volume - s.volume - 115.179278122) < 1e-8


def test_blend_that_covers_a_face_is_not_clipped():
    """The fillet of the rim ran over the cone, which the ball does not touch, and ended at the cylinder: -19.2 instead of -166.1. A chamfer has no such continuation."""
    m = sc.Model()
    top = lambda e: e.type == "circle" and abs(e.midpoint[2] - 20) < 1e-6
    s = m.cylinder(10, 20).chamfer(1, top)
    with pytest.raises(ValueError, match="covers the whole face"):
        s.chamfer(4, top)


def test_offsets_that_sweep_whole_features():
    """A boss thinner than twice the distance leaves nothing in an offset inwards, a hole nothing in an offset outwards: boxes remain. A thicker boss stays refused or right, never a box."""
    for k in range(50):
        u = 1 + 1e-13 * np.random.default_rng(k).uniform(-1, 1, 3)
        m = sc.Model(d=1.5 * u[0])
        s = m.box(20, 20 * u[1], 10) + m.cylinder(1 * u[2], 5, origin=(10, 10, 10))
        b = s.offset(-m["d"])
        assert abs(b.volume - 17 * 17 * 7) < 1e-9
        assert abs(b.measure()["d_measure"][0] + 2 * (2 * 17 * 7 + 17 * 17)) < 1e-6      # three pairs of faces
    assert abs(s.shell(m["d"]).volume - (s.volume - 17 * 17 * 7)) < 1e-9
    h = m.box(20, 20, 10) - m.cylinder(1, 50, origin=(10, 10, -5))
    assert abs(h.offset(m["d"]).volume - 23 * 23 * 13) < 1e-9
    t = m.box(20, 20, 10) + m.cylinder(3, 5, origin=(10, 10, 10))
    assert abs(t.offset(-m["d"]).volume - (17 * 17 * 7 + math.pi * 1.5**2 * 5)) < 1e-9
