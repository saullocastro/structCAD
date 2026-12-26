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
