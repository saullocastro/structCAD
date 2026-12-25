"""Cylinder, frustum and torus, which are built at once: closed formulas for volume, area and derivatives, on tilted axes; the general way where it takes over."""
import math
import os
import sys

import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc  # noqa: E402
P = dict(R=2., r=.5, h=1.7)
pi = math.pi
CASES = {
    "cylinder": (lambda m, **k: m.cylinder(m["R"], m["h"], **k), lambda R, r, h: (pi*R*R*h, 2*pi*R*h + 2*pi*R*R)),
    "frustum": (lambda m, **k: m.cone(m["R"], m["r"], m["h"], **k), lambda R, r, h: (pi*h/3*(R*R + R*r + r*r), pi*(R + r)*math.hypot(R - r, h) + pi*(R*R + r*r))),
    "tip": (lambda m, **k: m.cone(m["R"], 0, m["h"], **k), lambda R, r, h: (pi*h/3*R*R, pi*R*math.hypot(R, h) + pi*R*R)),
    "torus": (lambda m, **k: m.torus(m["R"], m["r"], **k), lambda R, r, h: (2*pi*pi*R*r*r, 4*pi*pi*R*r))}


@pytest.mark.parametrize("name", CASES)
@pytest.mark.parametrize("axis, at", [((0, 0, 1), (0, 0, 0)), ((1, 2, -.5), (3, -1, 2)), ((-1, 0, 0), (1e3, 0, 0))])
def test_formulas(name, axis, at):
    make, exact = CASES[name]
    m = sc.Model(**P)
    s = make(m, axis=axis, **{"center" if name == "torus" else "origin": at})
    V, A = exact(**P)
    assert s.volume == pytest.approx(V, rel=1e-11) and s.area == pytest.approx(A, rel=1e-11)
    d = [(exact(**dict(P, **{k: P[k] + 1e-5}))[0] - exact(**dict(P, **{k: P[k] - 1e-5}))[0]) / 2e-5 for k in P]
    assert np.allclose(s.measure()["d_measure"], d, atol=1e-7)
    q = dict(R=1.9, r=.7, h=2.2)
    assert s.rebuild(**q).volume == pytest.approx(exact(**q)[0], rel=1e-11)


def test_general_way():
    """A height that turns negative, a radius far below the height, and a frustum far from the origin."""
    m = sc.Model(h=1.)
    s = m.cylinder(1, m["h"])
    assert s.rebuild(h=-2.).volume == pytest.approx(2*pi, rel=1e-11)
    assert m.cylinder(1e-7, 1).volume == pytest.approx(pi*1e-14, rel=1e-9)
    assert m.cone(2, 1, 1, origin=(1e4, 0, 0)).volume == pytest.approx(7*pi/3, rel=1e-9)


def test_tags():
    m = sc.Model()
    assert sorted(t for f in m.cylinder(1, 1).faces for t in f.tags) == ["end", "side", "side", "start"]
    box = m.box(1, 2, 3, origin=(1, 1, 1))
    for i, k in enumerate("xyz"):
        for j, e in enumerate(("min", "max")):
            f, = box.faces_with(k + e)
            assert f.point[i] == pytest.approx(1 + j * (i + 1)) and abs(f.normal[i]) == pytest.approx(1)
