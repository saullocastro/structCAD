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
