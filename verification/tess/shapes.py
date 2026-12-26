"""Shapes of the comparison with OpenCASCADE: name -> function that builds it."""
import math
import os
import sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc  # noqa: E402
Z = (0, 0, 1)


def plate(n=20, r=.3):
    """Plate with n x n holes."""
    m = sc.Model()
    s = m.box(n, n, .5)
    return s.cut(*[m.cylinder(r, .5, origin=(i + .5, j + .5, 0)) for i in range(n) for j in range(n)])


def dome(seed, full=True):
    """Spline of random points revolved up to its axis, in a random place."""
    g = np.random.default_rng(seed)
    c = g.integers(2, 6)
    r, z = np.r_[0, g.uniform(.2, 1.5, c), 0], np.cumsum(np.r_[0, g.uniform(.1, .8, c + 1)])
    ax = g.normal(size=3)
    ax /= np.linalg.norm(ax)
    x = np.cross(ax, g.normal(size=3))
    x /= np.linalg.norm(x)
    o = g.uniform(-5, 5, 3)
    m = sc.Model()
    f = m.face(m.wire(m.bspline([tuple(o + u * x + v * ax) for u, v in zip(r, z)], degree=min(3, len(r) - 1)), m.line(tuple(o + z[-1] * ax), tuple(o))))
    return m.revolve(f, angle=None if full else g.uniform(.3, 6), axis=tuple(ax), origin=tuple(o))


def patch(n=8, h=.6):
    """Wavy bicubic patch."""
    return sc.Model().nurbs_face([[(x, y, h * math.sin(1.1 * x) * math.cos(.9 * y)) for y in range(n)] for x in range(n)])


def wing():
    m = sc.Model()
    s = []
    for z, c, x0 in ((0, 2, 0), (3, 1.5, .5), (6, .8, 1.4)):
        P = [(x0 + c * (1 + math.cos(t)) / 2, .3 * c * math.sin(t) * (.4 + .6 * math.sin(t / 2)) * (1 if t < math.pi else .5), z) for t in np.linspace(0, 2 * math.pi, 21)[:-1]]
        s.append(m.face(m.wire(m.spline(P, closed=True))))
    return m.loft(s)


def rounded():
    s = sc.Model().box(4, 3, 2)
    return s.fillet(.4)


def tee():
    m = sc.Model()
    return m.cylinder(1, 6, origin=(0, 0, -3)) + m.cylinder(.6, 3, axis=(1, 0, 0))


def pipe():
    m = sc.Model()
    p = m.spline([(0, 0, 0), (2, 1, 0), (4, 1, 2), (6, 3, 3)])
    t = np.array(p.edges[0].tangent_at(0))
    return m.sweep(m.disk(.4, (0, 0, 0), tuple(t)), p)


SHAPES = {
    "box": lambda: sc.Model().box(4, 3, 2), "cylinder": lambda: sc.Model().cylinder(1, 3), "cone": lambda: sc.Model().cone(1, 0, 2), "sphere": lambda: sc.Model().sphere(1),
    "torus": lambda: sc.Model().torus(3, 1), "tee": tee, "rounded box": rounded, "plate, 400 holes": plate, "plate, 1600 holes": lambda: plate(40), "patch": patch, "wing": wing, "pipe along a spline": pipe,
    "dome": lambda: dome(3), "part of a dome": lambda: dome(5, False)}
