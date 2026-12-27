"""Results that must not change by the shortcuts found with verification/speed/survey.py, and limits with a wide margin."""
import math
import os
import sys
import time

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc


def test_ring_through_a_plane():
    """The bound for a ring and a plane forgot the thickness of the ring: a ring that dips into a block was said to be beside it."""
    m = sc.Model()
    ring = m.torus(2, .5)
    for z, d in ((-1.2, .2), (-1.0, 0.), (-.8, 0.)):        # top of the block at z + 1/2
        b = m.box(9, 9, 1, center=(0, 0, z))
        assert ring.distance(b).value == pytest.approx(d, abs=1e-12)
        assert ring.interferes(b) == b.interferes(ring) == (z > -.9)
    assert ring.interferes(m.box(9, 1, 9, center=(0, 2.9, 0))) and not ring.interferes(m.box(9, 1, 9, center=(0, 3.01, 0)))     # the axis in the plane
    for tilt in (.1, .7, 1.4):
        half = 2 * math.sin(tilt) + .5                      # the ring reaches so far along z after it was turned
        t = ring.rotate(tilt, (1, 0, 0))
        assert t.interferes(m.box(9, 9, 1, center=(0, 0, -half - .49))) and not t.interferes(m.box(9, 9, 1, center=(0, 0, -half - .51)))
    assert m.collect(ring, m.rect(9, 9, center=(0, 0, -.3))).check()


def test_rings_with_one_axis():
    m = sc.Model()
    a = m.torus(5, 1)
    assert a.distance(m.torus(5, .4, center=(0, 0, 1.9))).value == pytest.approx(.5, abs=1e-12)
    assert a.interferes(m.torus(5.5, 1)) and not a.interferes(m.torus(7.1, 1)) and a.interferes(m.torus(6.9, 1))
    assert not a.interferes(m.cylinder(3.9, 9, center=(0, 0, 0))) and a.interferes(m.cylinder(4.1, 9, center=(0, 0, 0)))
    assert a.distance(m.cylinder(3.5, 9, center=(0, 0, 0))).value == pytest.approx(.5, abs=1e-12)


def test_bent_tube_thickened():
    """Both walls of a tube are rings with one axis: no search for a crossing is needed. 40 ms for 8 bends; 170 ms with the search."""
    m = sc.Model()
    path = m.polyline([(10 * ((i + 1) // 2), 10 * (i // 2), 0) for i in range(10)]).fillet_corners(3)
    s = m.sweep(m.circle(1, normal=(1, 0, 0)), path)
    t = time.process_time()
    r = s.thicken(.1)
    assert time.process_time() - t < 2
    assert r.volume == pytest.approx(2 * math.pi * .1 * path.length, rel=1e-9)


def test_many_parameters():
    """Only what depends on a block of eight parameters is integrated with derivatives, by faces and by outlines. Every hole has its own radius and place; closed formulas."""
    m = sc.Model(h=5.0, w=10.0)
    n = 21
    r = [m.param(f"r{i}", 2 + i / n) for i in range(n)]
    x = [m.param(f"x{i}", 10. * i + 5) for i in range(n)]
    s = m.box(10 * n, m["w"], m["h"]).cut(*(m.cylinder(r[i], 9, origin=(x[i], 5, -1)) for i in range(n)))
    q = s.measure()
    d = dict(zip(m.names, q["d_measure"]))
    R = [2 + i / n for i in range(n)]
    A = 100 * n - math.pi * sum(a * a for a in R)
    assert q["measure"] == pytest.approx(5 * A, rel=1e-12) and d["h"] == pytest.approx(A, rel=1e-12) and d["w"] == pytest.approx(50 * n, rel=1e-12)
    assert all(d[f"r{i}"] == pytest.approx(-10 * math.pi * R[i], rel=1e-11) and abs(d[f"x{i}"]) < 1e-9 for i in range(n))
    c = dict(zip(m.names, q["d_centroid"][0] if len(q["d_centroid"]) == 3 else q["d_centroid"].T[0]))
    assert all(c[f"x{i}"] == pytest.approx(-math.pi * R[i]**2 / A, rel=1e-10) for i in range(n))
    a = dict(zip(m.names, s.measure(2)["d_measure"]))
    assert all(a[f"r{i}"] == pytest.approx(2 * math.pi * 5 - 4 * math.pi * R[i], rel=1e-10) for i in range(n))
    v = s.edges[0].vertices[0].expr                          # a shape that is measured on another one
    b = m.box(1, 1, sc.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) + 1).measure()
    assert abs(b["d_measure"]).max() < 1 + 1e-12


def test_many_chamfers_recognised():
    """The surfaces of revolution are looked for once, not once for each chamfer: 0.15 s; 4 s before."""
    from structcad.features import chamfers
    m = sc.Model()
    s = m.box(100, 100, 8).cut(*(m.cylinder(3, 10, origin=(10 * i + 5, 10 * j + 5, -1)) for i in range(10) for j in range(10))).chamfer(.5, lambda e: e.type != "line" and e.midpoint[2] > 7)
    t = time.process_time()
    c = chamfers(s)
    assert len(c) == 100 and time.process_time() - t < 2


def _coil(m, turns, pitch=2.0):
    return m.sweep(.5, m.helix(5, pitch=pitch, turns=turns))


def test_distances_from_a_coil():
    """Distances of points from the centre line, minus the radius of the wire: a property of a tube. The nearest point of the long edges is found by a tree, and the second derivatives of the
    tube have closer bounds. 0.3 s; 6 s before for 10 turns."""
    import numpy as np
    m = sc.Model()
    n = 10
    s = _coil(m, n)
    rng = np.random.default_rng(3)
    t, a, r = rng.uniform(1, n - 1, 60) * 2 * math.pi, rng.uniform(0, 2 * math.pi, 60), rng.uniform(.1, .9, 60)
    h = 2 / (2 * math.pi)
    P = np.c_[5 * np.cos(t), 5 * np.sin(t), h * t]
    N = np.c_[-np.cos(t), -np.sin(t), 0 * t]
    T = np.c_[-5 * np.sin(t), 5 * np.cos(t), h + 0 * t] / math.hypot(5, h)
    X = P + r[:, None] * (np.cos(a)[:, None] * N + np.sin(a)[:, None] * np.cross(T, N))      # in the plane across the wire, nearer to this turn than to the next
    c = time.process_time()
    d = s.distances(X, signed=False).value
    assert time.process_time() - c < 5
    assert np.abs(d - np.abs(r - .5)).max() < 1e-5


def test_coils_checked():
    """A sound coil has no defects, two coils in each other do. 40 turns: 0.5 s; 6 s before."""
    m = sc.Model()
    s = _coil(m, 40)
    t = time.process_time()
    assert s.check() == []
    assert time.process_time() - t < 6
    a = _coil(m, 3, 3.0)                                    # the turns of two coils are nearer to each other by the cosine of the slope, 0.995, than their shift
    assert m.collect(a, a.translate(0, 0, .95)).check() and not m.collect(a, a.translate(0, 0, 1.02)).check()
    assert a.interferes(a.translate(0, 0, .95)) and not a.interferes(a.translate(0, 0, 1.02))
    b = _coil(m, 80)
    assert b.interferes(b.translate(0, 5.5, .1))            # the centre lines come to 0.27 of each other: far less than the wire, and only at a few turns
    c = _coil(m, 15)
    d = m.collect(c, c.translate(0, 0, .9)).check()         # each of the two halves of a wire with each of the other one
    assert len({tuple(str(f) for f in x.entities) for x in d if all(f.type == "nurbs" for f in x.entities)}) == 4


def test_nearest_point_of_a_long_edge():
    """The tree over the polyline finds the same place as a search of all of it."""
    import numpy as np
    m = sc.Model()
    e = m.helix(5, pitch=2, turns=30)
    t = np.linspace(0, 60 * math.pi, 400001)
    C = np.c_[5 * np.cos(t), 5 * np.sin(t), t / math.pi]
    X = np.random.default_rng(5).uniform([-7, -7, 1], [7, 7, 59], (40, 3))
    d = e.distances(X, signed=False).value
    for x, y in zip(X, d):
        assert y == pytest.approx(np.sqrt(((C - x)**2).sum(1).min()), abs=1e-5)


@pytest.mark.parametrize("turns", [3, 5, 15])
def test_coil_that_crosses_itself(turns):
    """Wire of diameter 1 with pitch 0.9: refused at every length. The search saw only one end of the long faces, and 5 and 15 turns were accepted."""
    m = sc.Model()
    with pytest.raises(ValueError, match="crosses itself"):
        m.sweep(m.circle(.5, (5, 0, 0), normal=(0, 1, 0)), m.helix(5, pitch=.9, turns=turns))
