"""Shapes and directions of view of the checks of the hidden lines: the Booleans of ../occt/cases.py, and shapes with splines, blends, offsets and grazing views."""
import os
import sys
from math import pi
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(here, "..", "..", "python"), os.path.join(here, "..", "occt")]
import structcad as sc  # noqa: E402
from cases import cases  # noqa: E402

X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)


class Kernel:
    def __init__(self): self.m = sc.Model()
    def box(self, o, d): return self.m.box(*d, origin=o)
    def cyl(self, o, a, r, h): return self.m.cylinder(r, h, o, a)
    def cone(self, o, a, r1, r2, h): return self.m.cone(r1, r2, h, o, a)
    def sphere(self, c, r): return self.m.sphere(r, c)
    def torus(self, c, a, R, r): return self.m.torus(R, r, c, a)
    def rot(self, s, o, a, t): return s.rotate(t, a, o)
    def fuse(self, a, b): return a + b
    def cut(self, a, b): return a - b
    def common(self, a, b): return a & b


def profile(m, c, z, a, x=0.0):
    u = m.spline([(x + c, .01, z), (x + .6 * c, a, z), (x + .2 * c, .08, z), (x, 0, z)], tangents=((-.6 * c, .1, 0), (0, -.25, 0)))
    d = m.spline([(x, 0, z), (x + .2 * c, -.06, z), (x + .6 * c, -.04, z), (x + c, -.01, z)], tangents=((0, -.25, 0), (.6 * c, .06, 0)))
    return m.wire(u, d, m.line((x + c, -.01, z), (x + c, .01, z)))


def bump(m, h=1.):
    return m.nurbs_face([[(x, y, h if 0 < x < 3 and 0 < y < 3 else 0) for y in range(4)] for x in range(4)])


M = sc.Model
more = {
    "box": lambda m: m.box(3, 2, 1),
    "cylinder": lambda m: m.cylinder(1, 3),
    "cone": lambda m: m.cone(1, 0, 2),
    "sphere": lambda m: m.sphere(1),
    "torus": lambda m: m.torus(2, .6),
    "torus-thin": lambda m: m.torus(2, .1),
    "spool": lambda m: m.cylinder(1, 2) - m.torus(1.2, .5, center=(0, 0, 1)),
    "fillet-box": lambda m: m.box(3, 2, 1).fillet(.2),
    "chamfer-box": lambda m: m.box(3, 2, 1).chamfer(.2),
    "fillet-tee": lambda m: (m.cylinder(1, 6, origin=(0, 0, -3)) + m.cylinder(.6, 3, axis=X)).fillet(.2, lambda e: e.type not in ("line", "circle")),
    "fillet-ell": lambda m: m.polygon([(0, 0, 0), (3, 0, 0), (3, .5, 0), (.5, .5, 0), (.5, 2, 0), (0, 2, 0)]).extrude(1).fillet(.3, lambda e: abs(e.midpoint[0] - .5) + abs(e.midpoint[1] - .5) < 1e-6),
    "wing": lambda m: m.loft([profile(m, 1, 0, .07), profile(m, .8, 1, .09, .1), profile(m, .5, 3, .06, .4)]),
    "vase": lambda m: m.revolve(m.face(m.wire(m.spline([(1, 0, 0), (1.6, 0, .8), (.6, 0, 2), (1, 0, 3)]), m.line((1, 0, 3), (0, 0, 3)), m.line((0, 0, 3), (0, 0, 0)), m.line((0, 0, 0), (1, 0, 0))))),
    "prism-spline": lambda m: m.face(m.spline([(0, 0, 0), (2, -.5, 0), (3, 1, 0), (1, 2, 0), (0, 1, 0)], closed=True)).extrude(1),
    "bump": bump,
    "bump-shell": lambda m: bump(m).thicken(.1),
    "pipe": lambda m: m.sweep(m.disk((0, 0, 0), .2, normal=X), m.spline([(0, 0, 0), (1, .6, 0), (2, 0, 1), (4, 1, 1)], tangents=((5, 0, 0), (5, 0, 0)))),
    "elbow": lambda m: m.sweep(m.disk((0, 0, 0), .3, normal=X), m.wire(m.line((0, 0, 0), (2, 0, 0)), m.arc((2, 1, 0), 1, -pi / 2, 0))),
    "coil": lambda m: m.sweep(m.disk((1, 0, 0), .15, normal=Y), m.helix(1, pitch=.6, turns=2.5)),
    "shell-box": lambda m: m.box(3, 2, 1).shell(.1, open=lambda f: f.normal[2] > .9),
    "half-pipe-sheet": lambda m: m.arc((0, 0, 0), 1, 0, pi).extrude((0, 0, 3)),
    "stiffened": lambda m: m.fragment([m.rect(4, 2), m.rect(4, .5, origin=(0, .6, 0), normal=(0, -1, 0), xdir=X), m.rect(4, .5, origin=(0, 1.4, 0), normal=(0, -1, 0), xdir=X)]),
    "small": lambda m: m.box(3e-3, 2e-3, 1e-3).fillet(1e-4) - m.cylinder(4e-4, 1e-2, origin=(1e-3, 1e-3, -1e-3)),
    "large": lambda m: m.box(3e3, 2e3, 1e3).fillet(1e2) - m.cylinder(4e2, 1e4, origin=(1e3, 1e3, -1e3)),
}
VIEWS = {"front": (Y, Z), "top": ((0, 0, -1), Y), "iso": ((-1, 1, -1), Z), "low": ((.3, 1, -.1), Z), "odd": ((-.62, .41, .37), Z)}      # direction of sight, up


def shapes():
    """(name, function that makes the shape) of all cases."""
    k = Kernel()

    def fresh(f):
        def g():
            k.m = sc.Model()
            return f()
        return g
    for n, f in cases(k):
        yield n, fresh(f)
    for n, f in more.items():
        yield n, lambda f=f: f(sc.Model())
