"""Threads: long ones through the kernel, and the ready ones of Shape.thread()."""
import math
import os
import sys
import time
import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc


def moment(p):
    """Integral of the radius over a polygon of points (radius, height)."""
    return abs(sum((a[0] * b[1] - b[0] * a[1]) * (a[0] + b[0]) for a, b in zip(p, p[1:] + p[:1]))) / 6


@pytest.mark.parametrize("turns", [20, 41, 80])
def test_long_thread_has_the_volume_of_its_section(turns):
    """A section that stays in the plane of the axis sweeps 2 pi times its moment in every turn. Crossings 20 turns apart were once taken for one, and the test for a body that crosses itself grew with the square of the turns."""
    m = sc.Model(P=1.5)
    P, R = m["P"], 5.0
    tooth = [(R + .05, 0), (R - .9, .35), (R - .9, .5), (R + .05, .85)]
    t = time.perf_counter()
    tool = m.sweep(m.polygon([(r, 0, z * P) for r, z in tooth]), m.helix(R, pitch=P, turns=turns), frame=(0, 0, 1))
    assert time.perf_counter() - t < 20                                 # 0.3 s; it was 57 s for 80 turns
    rod = m.cylinder(R, P * (turns + 2), origin=(0, 0, -P / 2)) - tool
    cut = .05 / .95 * .35
    groove = [(R, cut * 1.5), (R - .9, .35 * 1.5), (R - .9, .5 * 1.5), (R, (.85 - cut) * 1.5)]
    exact = math.pi * R**2 * 1.5 * (turns + 2) - 2 * math.pi * turns * moment(groove)
    assert len(rod.solids) == 1 and abs(rod.volume / exact - 1) < 1e-9
    assert abs(rod.measure()["d_measure"][0] - exact / 1.5) < 1e-7 * exact        # every height is a multiple of the pitch
