"""A turned circle that touches its axis (a ring without a hole): the surface shrinks to a cusp there. Volume and area against Pappus, sides of points, Booleans, derivatives and meshes."""
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import numpy as np
import pytest
import structcad as sc
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verification", "robust"))
import tip_sides  # noqa: E402
import volume_sums  # noqa: E402


def ring(m, r, c=(0, 0, 0), a=(0, 0, 1), across=(1, 0, 0), turn=None, angle=None):
    """The circle of radius r whose centre has the distance r from the axis; turn: angle from the outermost point to the first vertex"""
    a, u = np.array(a, float) / np.linalg.norm(a), np.array(across, float)
    u -= a * (a @ u)
    u /= np.linalg.norm(u)
    o = np.array(c, float) + r * u
    if turn is None:
        w = m.circle(r, center=tuple(o), normal=tuple(np.cross(a, u)))
    else:
        at = lambda t: tuple(o + r * (math.cos(t) * u + math.sin(t) * a))
        w = m.wire(m.arc3(at(turn), at(turn + 1.5), at(turn + 3)), m.arc3(at(turn + 3), at(turn + 4.5), at(turn)))
    return m.face(w).revolve(angle, axis=tuple(a), origin=tuple(c))


def test_volume_and_area_of_rings():
    g = np.random.default_rng(3)
    for i in range(60):
        r, c = g.uniform(.4, 1.2) * (1, 1e-3, 1e3)[i % 3], g.uniform(-9, 9, 3)
        a = np.eye(3)[i % 3] * (-1)**i if i % 2 else g.normal(size=3)      # along an axis of the space the first vertex lies on the axis, or a quarter from it
        s = ring(sc.Model(), r, c * (1, 1e-3, 1e3)[i % 3], a, across=g.normal(size=3), turn=g.uniform(0, 6) if i % 4 == 0 else None)
        assert abs(s.volume / (2 * math.pi**2 * r**3) - 1) < 2e-9 and abs(s.area / (4 * math.pi**2 * r**2) - 1) < 2e-9, i
        q = s.volume * np.array(s.centroid) / (2 * math.pi**2 * r**3)
        assert np.abs(q - c * (1, 1e-3, 1e3)[i % 3]).max() < 1e-8 * (r + np.abs(q).max()), i


def test_sides_of_points_in_a_ring():
    g = np.random.default_rng(4)
    for i in range(12):
        s, c = ring(sc.Model(), 1., a=np.eye(3)[i % 3], across=np.eye(3)[(i + 1 + i // 3 % 2) % 3], turn=None if i < 6 else i), i % 3
        X = g.normal(size=(200, 3))
        X = X / np.linalg.norm(X, axis=1)[:, None] * 10**g.uniform(-3, .4, (200, 1))
        f = np.hypot(np.hypot(X[:, (c + 1) % 3], X[:, (c + 2) % 3]) - 1, X[:, c]) - 1
        X, f = X[abs(f) > 1e-6], f[abs(f) > 1e-6]
        assert ((np.asarray(s.distances(X).value) < 0) == (f < 0)).all() and all((s.contains(tuple(x)) > 0) == (v < 0) for x, v in zip(X, f)), i


def test_sums_over_booleans_with_a_ring():
    """The two bodies share the walls of a ring"""
    for turn in (None, .7, math.pi):
        m = sc.Model()
        box = m.box(6, 6, 6, origin=(-3, -3, -3))
        hollow = box - ring(m, 1.1, turn=turn)
        V = 2 * math.pi**2 * 1.1**3
        assert abs(hollow.volume - 216 + V) < 1e-8 * V
        half = hollow & m.box(6, 6, 6, origin=(0, -3, -3))
        assert abs(half.volume - 108 + V / 2) < 1e-8 * V
        assert abs((hollow - half).volume - 108 + V / 2) < 1e-8 * V


@pytest.mark.parametrize("beside", [0, 1e-6, 1e-5, 1e-4, 1e-3, .03, .5])
def test_first_vertex_beside_the_axis(beside):
    """The circle may have its first vertex close to the point where it touches the axis"""
    for t in (math.pi - beside, math.pi + beside):
        m = sc.Model()
        s = m.face(m.circle(1, center=(1, 0, 0), normal=(0, 1, 0), xdir=(math.cos(t), 0, math.sin(t)))).revolve()
        assert len(s.faces) == 4 and abs(s.volume / (2 * math.pi**2) - 1) < 1e-10
        assert abs((s - m.box(4, 4, 4, origin=(0, -2, -2))).volume / math.pi**2 - 1) < 1e-9


def halves(i, how, d=0.):
    """A ring cut by a plane at the distance d from its pole: both volumes, relative to the whole"""
    g = np.random.default_rng(i + 9000)
    a, r, c = np.eye(3)[g.integers(3)] if i % 2 else tip_sides.direction(g), g.uniform(.4, 1.2), g.uniform(-3, 3, 3) * (i % 3 > 0)
    n = tip_sides.direction(g)
    n = {"across": a, "along": np.cross(a, n) / np.linalg.norm(np.cross(a, n)), "tilted": n}[how]
    m, (u, w) = sc.Model(), tip_sides.around(n)
    s = tip_sides.turned("ring", c, a, r, r).make(m)
    b = m.face(m.polyline([tuple(c + n * d * r + 5 * (x * u + y * w)) for x, y in ((-1, -1), (1, -1), (1, 1), (-1, 1))], closed=True)).extrude(tuple(5 * n))
    return (s & b).volume / (2 * math.pi**2 * r**3), (s - b).volume / (2 * math.pi**2 * r**3)


@pytest.mark.parametrize("how", ["across", "along", "tilted"])
def test_cut_through_the_pole(how):
    for i in (0, 1, 5, 7, 13):
        x, y = halves(i, how)
        assert abs(x - .5) < 1e-9 and abs(y - .5) < 1e-9, i


def test_cut_close_to_the_pole_is_right_or_refused():
    """1e-3 of the radius beside the pole the cut runs through a neck of 1e-6: parts were wrong by 3 to 8 % without a message"""
    for i in (4, 5, 13, 38):
        try:
            x, y = halves(i, "tilted", 1e-3)
        except RuntimeError as e:
            assert str(e).startswith("boolean: ")
        else:
            assert abs(x + y - 1) < 1e-6


@pytest.mark.parametrize("seed", [10531, 10693, 10830, 11949, 12386, 12491, 12644, 13075])
def test_sums_over_booleans_of_random_bodies(seed):
    """Rings and apples as cavities. In some of these pairs the meridians of both bodies meet at the pole, where a second vertex was made beside it and faces lost their area"""
    q = volume_sums.sums(seed)
    assert q["what"] == "met" and max(q["volume"], q["moment"], q["area"]) < 1e-9


@pytest.mark.parametrize("seed", [100162, 101920, 102322])
def test_outline_with_two_arcs_that_touch(seed):
    """A crescent between two circles: the arcs were compared in other numbers than those of the triangulation, and the last digit decides beside the contact"""
    assert tip_sides.sides(seed)[0] == "right"


def test_part_of_a_turn_and_sheets():
    for angle in (1., 2.5, 5.):
        s = ring(sc.Model(), .8, a=(0, 1, 0), across=(1, 0, 0), angle=angle)
        assert abs(s.volume / (math.pi * .8**3 * angle) - 1) < 1e-9
    m = sc.Model()
    s = m.circle(.8, center=(.8, 0, 0), normal=(0, 1, 0)).revolve(axis=(0, 0, 1))
    assert abs(s.area / (4 * math.pi**2 * .64) - 1) < 1e-9


def test_half_an_ellipse_that_touches_the_axis():
    for start in (0, math.pi / 3):
        m = sc.Model()
        s = m.face(m.ellipse(1., 2., center=(1, 0, 0), normal=(0, 1, 0))) if start == 0 else m.face(m.ellipse(2., 1., center=(1, 0, 0), normal=(0, 1, 0), xdir=(0, 0, 1)))
        assert abs(s.revolve(axis=(0, 0, 1)).volume / (2 * math.pi**2 * 2) - 1) < 1e-8


def test_radius_of_a_ring_as_parameter():
    m = sc.Model()
    r = m.param("r", 1.3)
    for n in ((0, 1, 0), (0, -1, 0)):
        s = m.face(m.circle(r, center=(r, 0, 0), normal=n)).revolve(axis=(0, 0, 1))
        q = s.measure()
        assert abs(q["measure"] - 2 * math.pi**2 * 1.3**3) < 1e-8 and abs(q["d_measure"][0] - 6 * math.pi**2 * 1.69) < 1e-6


def test_mesh_of_a_ring():
    s = ring(sc.Model(), 1., turn=.7)
    M = s.mesh(.3)
    X = M.nodes[np.concatenate([np.asarray(c)[:, :4] for k, c in M.solid_cells.items() if "tet" in k])]
    d = np.linalg.det(X[:, 1:] - X[:, :1]) / 6
    assert d.min() > 0 and abs(d.sum() / s.volume - 1) < .08
