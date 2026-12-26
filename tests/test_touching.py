"""Booleans of curved surfaces that touch in a point and cross there, and the side of points near such places."""
import math

import numpy as np
import pytest

import structcad as sc


def _rot(g):
    Q = np.linalg.qr(g.normal(size=(3, 3)))[0]
    return Q * np.sign(np.linalg.det(Q)), g.uniform(-2, 2, 3)


def _pair(kind, g):
    """Two shapes in a random position with random seams, and functions that are positive inside each."""
    m = sc.Model()
    Q, O = _rot(g)
    r, a = g.uniform(.5, 1.5), g.uniform(.5, math.pi - .5)

    def cyl(R, L, c, ax):
        ax = np.array(ax, float) / np.linalg.norm(ax)
        c = np.array(c, float)
        s = m.cylinder(R, L, origin=tuple(O + Q @ (c - ax * L / 2)), axis=tuple(Q @ ax), xdir=tuple(Q @ np.cross(ax, g.normal(size=3))))
        return s, lambda p: min(R - np.linalg.norm(np.cross(p - c, ax)), L / 2 - abs((p - c) @ ax))

    def ball():
        return m.sphere(r, center=tuple(O)), lambda p: r - np.linalg.norm(p)

    tilted = (math.sin(a), 0, math.cos(a))
    if kind == "equal cylinders":
        A, B = cyl(r, 12 * r, (0, 0, 0), (0, 0, 1)), cyl(r, 12 * r, (0, 0, 0), tilted)
    elif kind == "touching cylinders":
        c = g.uniform(.3, .8) * r
        A, B = cyl(r, 14 * r, (0, 0, 0), (0, 0, 1)), cyl(c, 14 * r, (0, r - c, 0), tilted)
    else:
        c = g.uniform(.2, .7) * r
        A, B = ball(), cyl(c, 5 * r, (r - c, 0, 0), (0, 0, 1))
    return A, B, lambda P: (P - O) @ Q, (r, a)


@pytest.mark.parametrize("kind", ["equal cylinders", "touching cylinders", "cylinder touching a sphere"])
def test_surfaces_that_touch_and_cross(kind):
    for i in range(8):
        g = np.random.default_rng(i)
        (A, fa), (B, fb), local, (r, a) = _pair(kind, g)
        I, U, D = A & B, A + B, A - B
        va, vb, vi, vu, vd = (s.volume for s in (A, B, I, U, D))
        assert abs(va + vb - vi - vu) < 1e-9 * va and abs(va - vi - vd) < 1e-9 * va
        if kind == "equal cylinders":                                   # Archimedes: 16 r^3 / (3 sin a)
            assert abs(vi - 16 * r ** 3 / 3 / math.sin(a)) < 1e-9 * vi
        P = g.uniform(*A.bbox, (60, 3))
        for p, q in zip(P, local(P)):
            x, y = fa(q), fb(q)
            if min(abs(x), abs(y)) < 1e-4:
                continue
            for s, t in ((I, min(x, y)), (U, max(x, y)), (D, min(x, -y))):
                assert s.contains(tuple(p)) == (1 if t > 0 else -1), (kind, i, p)


def test_faces_keep_their_order_in_a_rebuild():
    """Tools with boxes apart are one operand. The order of the faces must not change when the boxes start or stop to overlap."""
    for x in (.9, 1.1):
        m = sc.Model(x=x)
        sheets = [m.rect(1, 1, origin=(0, 1, -.5), normal=(0, 1, 0)), m.rect(1, 1, origin=(m["x"], 2, -.5), normal=(1, -1, 0)), m.rect(1, 1, origin=(.3, 3, -.5), normal=(0, 1, 0))]
        s = m.rect(4, 4).fragment(*sheets)
        C = np.array([f.centroid for f in s.faces])
        for y in (.8, .95, .999, 1.001, 1.05, 1.2):
            r = np.array([f.centroid for f in s.rebuild(x=y).faces])
            assert r.shape == C.shape and np.abs(r - C).max() < .5 * abs(y - x) + 1.01 * abs(y - x), (x, y)


def test_curve_close_to_a_seam():
    """The intersection curve runs beside the seam of the sphere: their polylines cross in the chart unless they are refined."""
    m = sc.Model()
    A = m.sphere(1.).rotate(2.1481, (.1703, .3334, -.9273))
    c = .6971827958593915
    B = m.cylinder(c, 5, origin=(1 - c, 0, -2.5), xdir=(.61164, -.3346, 0))
    I, U, D = A & B, A + B, A - B
    assert abs(A.volume + B.volume - I.volume - U.volume) < 1e-10 and abs(A.volume - I.volume - D.volume) < 1e-10
