"""The parts and calls of survey.py. A case is a generator with the arguments (model, size): up to its first yield it prepares, which is not timed;
from there to the second yield, which hands over the result, it is timed. Each is the ordinary use of one method, on a part as a designer draws it."""
import math
import os

import numpy as np
import structcad as sc
from structcad import features, structural

CASES = {}                                                  # name -> (topic, function, sizes)
X, Y, Z, PI = (1, 0, 0), (0, 1, 0), (0, 0, 1), math.pi
GRID = {4: (2, 2), 10: (5, 2), 25: (5, 5), 40: (8, 5), 50: (10, 5), 100: (10, 10), 200: (20, 10), 400: (20, 20), 1000: (40, 25)}


def case(topic, name, *sizes):
    def put(f):
        assert name not in CASES, name
        CASES[name] = (topic, f, sizes or (1,))
        return f
    return put


def one(topic, name, sizes, prep, run):
    """A case of two expressions."""
    def f(m, n):
        s = prep(m, n)
        yield
        yield run(s, n)
    case(topic, name, *sizes)(f)


# ---- parts
def near(p, tol=1e-6):
    return lambda e: math.dist(e.midpoint, p) < tol


def bores(m, n, r=3., h=8.):
    a, b = GRID[n]
    return [m.cylinder(r, h + 2, origin=(10 * i + 5, 10 * j + 5, -1)) for i in range(a) for j in range(b)]


def plate(m, n, h=8., r=3.):
    a, b = GRID[n]
    return m.box(10 * a, 10 * b, h).cut(*bores(m, n, r, h))


def panel(m, n, h=30., t=2.):
    return m.box(100 * n, 300, 2).fuse(*(m.box(t, 300, h, origin=(100 * i + 50, 0, 2)) for i in range(n)))


def stiffened(m, n):
    """Blades with a foot, both ways: a waffle of n x n cells."""
    return m.box(50 * n, 50 * n, 3).fuse(*(m.box(50 * n, 3, 20, origin=(0, 50 * i + 25, 3)) for i in range(n)), *(m.box(3, 50 * n, 20, origin=(50 * i + 25, 0, 3)) for i in range(n)))


def section(m, c, x, z, turn, close=False):
    """Section of a wing with a blunt trailing edge."""
    e, f = math.cos(turn), math.sin(turn)
    at, to = lambda a, b: (x + a * e - b * f, a * f + b * e, z), lambda a, b: (a * e - b * f, a * f + b * e, 0)
    up = m.spline([at(c, .01), at(.6 * c, .07), at(.2 * c, .08), at(0, 0)], tangents=(to(-.6 * c, .1), to(0, -.25)))
    low = m.spline([at(0, 0), at(.2 * c, -.06), at(.6 * c, -.04), at(c, -.01)], tangents=(to(0, -.25), to(.6 * c, .06)))
    return m.wire(up, low, m.line(at(c, -.01), at(c, .01))) if close else m.wire(up, low)


def skin(m, n=3, turn=0., solid=False):
    return m.loft([section(m, 1 - .4 * z / 3, .1 * z, z, turn * z / 3, solid) for z in np.linspace(0, 3, n)], solid=solid)


def fuselage(m, k=12):
    rows = [[(r * math.cos(a), r * math.sin(a), z) for a in np.arange(k + 1) * 2 * PI / k] for r, z in ((.3, 0), (.8, 1), (1, 2), (1, 5), (1, 8), (.8, 10), (.4, 12))]
    return m.loft([m.wire(m.spline(p[:k // 2 + 1]), m.spline(p[k // 2:k] + p[:1])) for p in rows], solid=False)


def dome(m, n):
    """A free-form sheet through (n + 1)^2 points."""
    return m.surface_through([[(x, y, .5 * math.sin(x) * math.cos(y)) for y in np.linspace(0, 3, n + 1)] for x in np.linspace(0, 3, n + 1)])


def coil(m, turns, pitch=2.):
    return m.sweep(.5, m.helix(5, pitch=pitch, turns=turns))


def bracket(m, n=1):
    """n angles in a row, each with a gusset, holes and blends at the inner corner."""
    P = []
    for i in range(n):
        o = 70 * i
        b = m.box(60, 50, 6, origin=(o, 0, 0)) + m.box(60, 6, 50, origin=(o, 0, 0)) + m.box(6, 50, 50, origin=(o + 27, 0, 0)).cut(m.box(8, 80, 80, origin=(o + 26, 6, 50)).rotate(-PI / 4, X, (0, 6, 50)))
        P.append(b.cut(*(m.cylinder(4, 8, origin=(o + x, 30, -1)) for x in (12, 48)), *(m.cylinder(4, 8, origin=(o + x, -1, 32), axis=Y) for x in (12, 48))))
    return P[0] if n == 1 else m.collect(*P)


def casting(m):
    return (m.box(80, 50, 12).fuse(m.cylinder(16, 30, origin=(40, 25, 12)), m.box(60, 6, 20, origin=(10, 22, 12)))).cut(m.cylinder(9, 60, origin=(40, 25, -5)))


def housing(m, n=1):
    s = m.box(120, 80, 50).fillet(8, lambda e: abs(e.tangent[2]) > .9).shell(4, lambda f: f.normal[2] > .9)
    return s.fuse(*(m.cylinder(6, 40, origin=(20 + 80 * (i % 2), 15 + 12 * (i // 2), 4)) for i in range(4 * n)))


def shaft(m, n=6):
    """n shoulders."""
    z, S = 0, []
    for i in range(n):
        S.append(m.cylinder(10 + 3 * min(i, n - 1 - i), 20, origin=(0, 0, z)))
        z += 20
    return m.fuse(*S)


def tray(m, n=4, r=3., **k):
    return m.box(200, 120, 1.5).flange(lambda e: e.midpoint in [(100, 0, 1.5), (100, 120, 1.5), (0, 60, 1.5), (200, 60, 1.5)][:n], 30, r, inside=True, gap=.5, **k)


def gear(m, z, b=20.):
    return m.involute_spline(teeth=z, module=2, diameter=2 * z + 2).extrude(b)


def lattice(m, n):
    """Rods between the nodes of a square net, with balls in the nodes."""
    R = [m.cylinder(.15, n, origin=(0, j + .5, 0), axis=X) for j in range(n)] + [m.cylinder(.15, n, origin=(i + .5, 0, 0), axis=Y) for i in range(n)]
    return R + [m.sphere(.3, (i + .5, j + .5, 0)) for i in range(n) for j in range(n)]


def slotted(m, n):
    return m.rect(10 * n, 30).cut(*(m.slot(20, 5, center=(10 * i + 5, 15, 0), xdir=Y) for i in range(n)))


BIG = lambda e: e.type not in ("line",)

# ---- curves and planar faces
T = "Curves and planar faces"
one(T, "spline through n points", (10, 100, 1000), lambda m, n: (m, [(x, math.sin(x), .1 * x) for x in np.linspace(0, 9, n)]), lambda s, n: s[0].spline(s[1]).length)
one(T, "closed spline through n points", (10, 100, 1000), lambda m, n: (m, [(3 * math.cos(x), 2 * math.sin(x), 0) for x in np.arange(n) * 2 * PI / n]), lambda s, n: s[0].face(s[0].spline(s[1], closed=True)))
one(T, "bspline of n control points", (10, 100, 1000), lambda m, n: (m, [(x, math.sin(x), 0) for x in np.linspace(0, 9, n)]), lambda s, n: s[0].bspline(s[1]).length)
one(T, "curve approximated from n points", (50, 200, 1000), lambda m, n: (m, [(x, math.sin(x), .1 * x) for x in np.linspace(0, 9, n)]), lambda s, n: s[0].approximate(s[1], tol=1e-3))
one(T, "polygon of n corners", (10, 100, 1000), lambda m, n: (m, [((5 + i % 2) * math.cos(a), (5 + i % 2) * math.sin(a), 0) for i, a in enumerate(np.arange(n) * 2 * PI / n)]), lambda s, n: s[0].polygon(s[1]))
one(T, "polyline, corners rounded", (10, 100, 400), lambda m, n: m.polyline([(i, i % 2, 0) for i in range(n)]), lambda s, n: s.fillet_corners(.1))
one(T, "polyline, corners chamfered", (10, 100, 400), lambda m, n: m.polyline([(i, i % 2, 0) for i in range(n)]), lambda s, n: s.chamfer_corners(.1))
one(T, "outline with n teeth, offset outwards", (10, 50, 200), lambda m, n: m.polyline([((9 + i % 2) * math.cos(a), (9 + i % 2) * math.sin(a), 0) for i, a in enumerate(np.arange(2 * n) * PI / n)], closed=True), lambda s, n: s.offset_wire(.05))
one(T, "spline outline, offset inwards", (10, 40, 100), lambda m, n: m.spline([((9 + .5 * (i % 2)) * math.cos(a), (9 + .5 * (i % 2)) * math.sin(a), 0) for i, a in enumerate(np.arange(n) * 2 * PI / n)], closed=True), lambda s, n: s.offset_wire(-.05))
one(T, "sheet with n slots", (10, 50, 200), lambda m, n: (m, n), lambda s, n: slotted(*s))
one(T, "face with n circular holes given", (10, 100, 400), lambda m, n: (m.polyline([(0, 0, 0), (10 * GRID[n][0], 0, 0), (10 * GRID[n][0], 10 * GRID[n][1], 0), (0, 10 * GRID[n][1], 0)], closed=True),
                                                                             [m.circle(3, (10 * i + 5, 10 * j + 5, 0)) for i in range(GRID[n][0]) for j in range(GRID[n][1])], m), lambda s, n: s[2].face(s[0], *s[1]))
one(T, "conics, arcs and ellipses", (10, 100), lambda m, n: m, lambda m, n: [m.wire(m.arc3((i, 0, 0), (i + .5, .5, 0), (i + 1, 0, 0)), m.line((i + 1, 0, 0), (i + 2, 0, 0))).length + m.ellipse(2, 1, (i, 0, 0)).length
                                                                         + m.ellipse_arc(2, 1, 0, 1).length + m.parabola(1, -1, 1).length + m.hyperbola(2, 1, -1, 1).length + m.arc(2, 0, 1).length for i in range(n)][-1])
one(T, "curves trimmed and extended", (10, 100), lambda m, n: m.spline([(x, math.sin(x), 0) for x in np.linspace(0, 9, n)]), lambda s, n: s.trim(1., 1.).extend(.5, .5).length)
one(T, "points and mid-points of all edges", (10, 100, 400), plate, lambda s, n: [(e.midpoint, e.length, e.tangent, e.convex) for e in s.edges][0][0])

# ---- solids
T = "Solids"
one(T, "n boxes, cones, spheres, tori", (10, 100, 400), lambda m, n: m, lambda m, n: m.collect(*(f for i in range(n) for f in (m.box(1, 1, 1, origin=(9 * i, 0, 0)), m.cone(1, .5, 2, origin=(9 * i, 5, 0)), m.sphere(1, (9 * i, 10, 0)), m.torus(2, .5, (9 * i, 20, 0)), m.wedge(1, 2, 3, top=.2, origin=(9 * i, 30, 0))))))
one(T, "profile of n corners extruded", (10, 100, 1000), lambda m, n: m.polygon([((5 + i % 2) * math.cos(a), (5 + i % 2) * math.sin(a), 0) for i, a in enumerate(np.arange(n) * 2 * PI / n)]), lambda s, n: s.extrude(3).volume)
one(T, "profile of n corners revolved", (10, 100, 400), lambda m, n: m.polygon([(1, 0, 0)] + [(5 + i % 2, 0, i) for i in range(n)] + [(1, 0, n - 1)]), lambda s, n: s.revolve().volume)
one(T, "polyhedron of n x n quads", (5, 15, 30), lambda m, n: (m, *_ball(n)), lambda s, n: s[0].polyhedron(s[1], s[2]).volume)
one(T, "bracket with gusset", (1, 4), lambda m, n: m, lambda m, n: bracket(m, n))
one(T, "stepped shaft, n shoulders", (6, 20, 60), lambda m, n: m, lambda m, n: shaft(m, n))
one(T, "housing with n bosses", (1, 2), lambda m, n: m, lambda m, n: housing(m, n))
one(T, "disk extruded until a sphere", (1,), lambda m, n: (m.disk(.5).extrude(9), m.sphere(1, (0, 0, 3))), lambda s, n: s[0].until(s[1]))
one(T, "profile extruded to a wing", (1,), lambda m, n: (m.rect(.1, .1, origin=(.3, -1, 1), normal=(0, 1, 0)), skin(m, 3, solid=True)), lambda s, n: s[0].extrude_to(lambda f: f.type != "plane" and f.normal[1] < 0, (0, 1, 0), of=s[1]))


def _ball(n):
    P = [(0, 0, -1.)] + [(math.cos(b) * math.cos(a), math.cos(b) * math.sin(a), math.sin(b)) for b in np.linspace(-1.3, 1.3, n) for a in np.arange(2 * n) * PI / n] + [(0, 0, 1.)]
    at = lambda i, j: 1 + 2 * n * i + j % (2 * n)
    F = [(0, at(0, j + 1), at(0, j)) for j in range(2 * n)] + [(len(P) - 1, at(n - 1, j), at(n - 1, j + 1)) for j in range(2 * n)]
    return P, F + [q for i in range(n - 1) for j in range(2 * n) for q in ((at(i, j), at(i, j + 1), at(i + 1, j + 1)), (at(i, j), at(i + 1, j + 1), at(i + 1, j)))]


# ---- surfaces
T = "Sheets from points and curves"
one(T, "surface through n x n points", (6, 20, 50), lambda m, n: (m, n), lambda s, n: dome(*s).area)
one(T, "surface approximated from n x n points", (10, 30, 60), lambda m, n: (m, [[(x, y, math.sin(x) * math.cos(y)) for y in np.linspace(0, 3, n)] for x in np.linspace(0, 3, n)]), lambda s, n: s[0].approximate_surface(s[1], tol=1e-3))
one(T, "coons patches", (4, 40), lambda m, n: m, lambda m, n: sum(m.coons(m.line((0, 0, 0), (1, 0, 0)), m.line((1, 0, 0), (1, 1, 1)), m.line((1, 1, 1), (0, 1, 0)), m.line((0, 1, 0), (0, 0, 0))).area for i in range(n)))
one(T, "gordon surface, n x n curves", (3, 6, 12), lambda m, n: (m, [m.spline([(x, y, .1 * x * y) for x in range(n)]) for y in range(n)], [m.spline([(x, y, .1 * x * y) for y in range(n)]) for x in range(n)]), lambda s, n: s[0].gordon(s[1], s[2]))
one(T, "hole of n sides filled", (4, 6, 12), lambda m, n: (m, m.polyline([(math.cos(a), math.sin(a), .1 * (i % 2)) for i, a in enumerate(np.arange(n) * 2 * PI / n)], closed=True)), lambda s, n: s[0].fill(s[1], points=[(0, 0, .3)]))
one(T, "open ball closed smoothly", (1, 2), lambda m, n: m.arc(5, -PI / 2, 1., (0, 0, 0), normal=(0, -1, 0)).revolve(), lambda s, n: s.fill_hole(continuity=n))
one(T, "nurbs face of n x n control points", (6, 20, 50), lambda m, n: (m, [[(x, y, math.sin(x) * math.cos(y)) for y in np.linspace(0, 3, n)] for x in np.linspace(0, 3, n)]), lambda s, n: s[0].nurbs_face(s[1]).area)
one(T, "faces crossing each other", (1, 2), lambda m, n: m.collect(*(m.cylinder(1, 9, origin=(0, 3 * i, -4)).translate(0, 0, 0) for i in range(n)), m.cylinder(.8, 9 * n, origin=(.3, -4, 0), axis=Y)), lambda s, n: s.crossings())
one(T, "outline of a sheet with n holes", (10, 100, 400), lambda m, n: m.rect(10 * GRID[n][0], 10 * GRID[n][1]).cut(*(m.disk(3, (10 * i + 5, 10 * j + 5, 0)) for i in range(GRID[n][0]) for j in range(GRID[n][1]))), lambda s, n: s.outline())

# ---- sweeps, lofts
T = "Sweeps and lofts"
one(T, "coil spring, n turns", (5, 20, 80), lambda m, n: m, lambda m, n: coil(m, n).volume)
one(T, "coil spring, n turns, rectangular wire", (5, 20, 80), lambda m, n: m, lambda m, n: m.sweep(m.rect(1, .6, center=(5, 0, 0), normal=Y), m.helix(5, pitch=2, turns=n)).volume)
one(T, "pipe with n bends", (2, 10, 40), lambda m, n: m.polyline([(10 * ((i + 1) // 2), 10 * (i // 2), 0) for i in range(n + 2)]), lambda s, n: s.model.sweep((1, .8), s, corners="round", bend=2))
one(T, "duct with mitres, n corners", (2, 10, 40), lambda m, n: (m.rect(1, 1, center=(0, 0, 0), normal=X), m.polyline([(10 * ((i + 1) // 2), 10 * (i // 2), 0) for i in range(n + 2)])), lambda s, n: s[0].model.sweep(*s))
one(T, "tube along a spline of n points", (5, 20, 60), lambda m, n: m.spline([(3 * i, 2 * math.sin(i), math.cos(i)) for i in range(n)]), lambda s, n: s.model.sweep(.4, s).volume)
one(T, "section turned and scaled along a line", (1, 4), lambda m, n: (m, m.rect(1, .5, center=(0, 0, 0)), m.line((0, 0, 0), (0, 0, 5 * n))), lambda s, n: s[0].sweep(s[1], s[2], twist=n * 1., scale=.5))
one(T, "wing skin through n sections", (3, 10, 40), lambda m, n: m, lambda m, n: skin(m, n).area)
one(T, "wing solid through n sections", (3, 10, 40), lambda m, n: m, lambda m, n: skin(m, n, solid=True).volume)
one(T, "ruled loft through n sections", (3, 10, 40), lambda m, n: (m, [m.rect(2 + i % 2, 2, center=(0, 0, i)) for i in range(n)]), lambda s, n: s[0].loft(s[1], ruled=True))
one(T, "loft of n rounded squares", (3, 8, 20), lambda m, n: (m, [m.polyline([(-a, -a, i), (a, -a, i), (a, a, i), (-a, a, i)], closed=True).fillet_corners(.3) for i in range(n) for a in (1 + .3 * math.sin(i),)]), lambda s, n: s[0].loft(s[1]))
one(T, "fuselage of n points around", (12, 24, 48), lambda m, n: m, lambda m, n: fuselage(m, n).area)

# ---- Booleans
T = "Booleans"
one(T, "plate, n holes together", (10, 100, 400), lambda m, n: (m.box(10 * GRID[n][0], 10 * GRID[n][1], 8), bores(m, n)), lambda s, n: s[0].cut(*s[1]))
one(T, "plate, n holes one by one", (10, 40, 100), lambda m, n: (m.box(10 * GRID[n][0], 10 * GRID[n][1], 8), bores(m, n)), lambda s, n: _each(s[0], s[1], lambda a, b: a - b))
one(T, "panel, n stiffeners", (5, 20, 80), lambda m, n: (m, n), lambda s, n: panel(*s))
one(T, "waffle plate, n x n blades", (3, 8, 16), lambda m, n: (m, n), lambda s, n: stiffened(*s))
one(T, "lattice of n x n rods with balls", (2, 5, 10), lambda m, n: (m, lattice(m, n)), lambda s, n: s[0].fuse(*s[1]))
one(T, "n fibres in a matrix, cells", (4, 25, 100), lambda m, n: (m, m.box(10 * GRID[n][0], 10 * GRID[n][1], 20), [m.cylinder(3, 20, origin=(10 * i + 5, 10 * j + 5, 0)) for i in range(GRID[n][0]) for j in range(GRID[n][1])]), lambda s, n: s[0].fragment(s[1], *s[2]))
one(T, "wing with n ribs, fragments", (3, 10, 25), lambda m, n: (skin(m, 3, solid=True), [m.rect(3, 2, center=(.5, 0, z)) for z in np.linspace(.1, 2.9, n)]), lambda s, n: s[0].fragment(*s[1]))
one(T, "wing with n lightening holes", (3, 10, 25), lambda m, n: (skin(m, 3, solid=True), [m.cylinder(.03, 2, origin=(.4, -1, z), axis=Y) for z in np.linspace(.1, 2.8, n)]), lambda s, n: s[0].cut(*s[1]))
one(T, "fuselage with n windows", (4, 12, 40), lambda m, n: (fuselage(m), [m.cylinder(.05, 3, origin=(0, 0, z), axis=X) for z in np.linspace(2, 8, n)]), lambda s, n: s[0].cut(*s[1]))
one(T, "common of a wing and boxes", (1, 4), lambda m, n: (skin(m, 3, solid=True), m.box(3, 3, 1, origin=(-1, -1, 1))), lambda s, n: _each(s[0], [s[1].translate(0, 0, .1 * i) for i in range(n)], lambda a, b: a.common(b)))
one(T, "coil cut by a plane plate, n turns", (5, 20), lambda m, n: (coil(m, n), m.box(20, 20, 1, origin=(-10, -10, -1))), lambda s, n: s[0].cut(s[1]))
one(T, "branches on a pipe, n", (4, 10, 40), lambda m, n: (m, [m.cylinder(5, 12 * n + 12, axis=X)] + [m.cylinder(3, 12, origin=(12 * i + 12, 0, 0)) for i in range(n)]), lambda s, n: s[0].fuse(*s[1]))
one(T, "tiles joined, seams removed", (10, 50, 200), lambda m, n: m.box(1, 1, 1).fuse(*(m.box(1, 1, 1, origin=(i, 0, 0)) for i in range(1, n)), seams=True), lambda s, n: s.unify())
one(T, "materials of plate, bosses and bolts", (4, 10, 40), lambda m, n: (m, [m.box(10 * n, 10, 4)] + [m.cylinder(4, 8, origin=(10 * i + 5, 5, 0)) for i in range(n)] + [m.cylinder(2, 12, origin=(10 * i + 5, 5, -2)) for i in range(n)]),
    lambda s, n: s[0].cells(s[1], None))
one(T, "ribs on a corner, n", (2, 8), lambda m, n: m.box(20, 10 * n, 2) + m.box(2, 10 * n, 20), lambda s, n: _each(s, range(n), lambda a, i: a.rib(a.model.line((2, 10 * i + 5, 12), (15, 10 * i + 5, 2)), 1, (-1, 0, -1))))
one(T, "grooves across a block, n", (2, 8, 20), lambda m, n: m.box(30, 10 * n, 10), lambda s, n: _each(s, range(n), lambda a, i: a.groove(a.model.line((-1, 10 * i + 5, 10), (31, 10 * i + 5, 10)), 2, (0, 0, -2))))


def _each(a, L, f):
    for b in L:
        a = f(a, b)
    return a


# ---- blends
T = "Fillets, chamfers, drafts"
one(T, "block, all edges rounded", (1,), lambda m, n: m.box(30, 20, 10), lambda s, n: s.fillet(2))
one(T, "n hole rims rounded", (10, 100, 400), plate, lambda s, n: s.fillet(.5, BIG))
one(T, "n hole rims chamfered", (10, 100, 400), plate, lambda s, n: s.chamfer(.5, BIG))
one(T, "feet of n stiffeners rounded", (5, 20, 60), panel, lambda s, n: s.fillet(4, lambda e: e.concave))
one(T, "waffle plate, all inner edges rounded", (2, 4, 8), stiffened, lambda s, n: s.fillet(3, lambda e: e.concave))
one(T, "bracket, inner edges rounded", (1, 3), bracket, lambda s, n: s.fillet(2, lambda e: e.concave and e.midpoint[1] == e.midpoint[2] == 6))
one(T, "casting, all edges but the foot", (1,), lambda m, n: casting(m), lambda s, n: s.fillet(1.5, lambda e: e.midpoint[2] > .1))
one(T, "casting, boss chamfered", (1,), lambda m, n: casting(m), lambda s, n: s.chamfer(1, lambda e: e.midpoint[2] > 41.9))
one(T, "shaft, n shoulders rounded", (6, 20, 60), shaft, lambda s, n: s.fillet(1, lambda e: e.concave))
one(T, "shaft, ends of n steps chamfered", (6, 20, 60), shaft, lambda s, n: s.chamfer(1, lambda e: e.convex))
one(T, "branches on a pipe, joints rounded", (2, 6, 20), lambda m, n: m.fuse(m.cylinder(5, 12 * n + 12, axis=X), *(m.cylinder(3, 12, origin=(12 * i + 12, 0, 0)) for i in range(n))), lambda s, n: s.fillet(.6, lambda e: e.concave))
one(T, "wing with a strut, joint rounded", (1,), lambda m, n: skin(m, 3, solid=True) + m.cylinder(.05, 1, origin=(.4, 0, 1.5), axis=Y), lambda s, n: s.fillet(.01, lambda e: e.concave and e.type != "line"))
one(T, "wing, tip and root edges rounded", (1,), lambda m, n: skin(m, 3, solid=True), lambda s, n: s.fillet(.002, lambda e: abs(e.midpoint[2] - 3) < 1e-6))
one(T, "housing, rim and bosses rounded", (1,), lambda m, n: housing(m), lambda s, n: s.fillet(1, lambda e: e.midpoint[2] > 43))
one(T, "waffle plate, walls drafted", (2, 4, 8), stiffened, lambda s, n: s.draft(.03, lambda f: abs(f.normal[2]) < .1 and f.centroid[2] > 5, ((0, 0, 3), Z)))
one(T, "bosses drafted, n", (4, 25, 100), lambda m, n: m.box(10 * GRID[n][0], 10 * GRID[n][1], 4).fuse(*(m.cylinder(3, 8, origin=(10 * i + 5, 10 * j + 5, 4)) for i in range(GRID[n][0]) for j in range(GRID[n][1]))), lambda s, n: s.draft(.05, lambda f: f.type == "cylinder", ((0, 0, 4), Z)))
one(T, "coil, ends chamfered", (5, 20), coil, lambda s, n: s.chamfer(.1, lambda e: len({f.type for f in e.faces}) > 1))

# ---- offsets
T = "Offsets, shells, thickened sheets"
one(T, "plate with n holes, offset", (10, 40, 100), plate, lambda s, n: s.offset(.5))
one(T, "bracket, offset", (1, 2), lambda m, n: bracket(m, n), lambda s, n: s.offset(.4))
one(T, "bracket, offset inwards", (1,), lambda m, n: bracket(m, n), lambda s, n: s.offset(-.4))
one(T, "bracket, rounded offset", (1,), lambda m, n: m.box(60, 50, 6) + m.box(60, 6, 50), lambda s, n: s.offset(.4, joints="round"))
one(T, "wing, offset", (3, 10), lambda m, n: skin(m, n, solid=True), lambda s, n: s.offset(.002))
one(T, "wing, hollow", (3, 10), lambda m, n: skin(m, n, solid=True), lambda s, n: s.shell(.002, lambda f: f.type == "plane" and abs(f.normal[2]) > .9))
one(T, "housing hollowed", (1,), lambda m, n: m.box(120, 80, 50).fillet(8, lambda e: e.midpoint[2] < 49), lambda s, n: s.shell(3, lambda f: f.normal[2] > .9))
one(T, "pipe with branches, hollow", (1, 3, 8), lambda m, n: m.fuse(m.cylinder(5, 12 * n + 12, axis=X), *(m.cylinder(3, 12, origin=(12 * i + 12, 0, 0)) for i in range(n))), lambda s, n: s.shell(.5, lambda f: f.type == "plane"))
one(T, "plane sheet with n holes, thickened", (10, 100, 400), lambda m, n: m.rect(10 * GRID[n][0], 10 * GRID[n][1]).cut(*(m.disk(3, (10 * i + 5, 10 * j + 5, 0)) for i in range(GRID[n][0]) for j in range(GRID[n][1]))), lambda s, n: s.thicken(1))
for _k, _t in (("wing skin", 0.), ("twisted blade", .7)):
    one(T, f"{_k} of n sections, thickened", (3, 8, 20), lambda m, n, t=_t: skin(m, n, t), lambda s, n: s.thicken(.003))
one(T, "fuselage thickened", (12, 24), fuselage, lambda s, n: s.thicken(.003))
one(T, "fuselage with n windows, thickened", (4, 12), lambda m, n: fuselage(m).cut(*(m.cylinder(.05, 3, origin=(0, 0, z), axis=Y) for z in np.linspace(2, 8, n))), lambda s, n: s.thicken(.003))
one(T, "free-form sheet of n x n points, thickened", (4, 12, 24), dome, lambda s, n: s.thicken(.03))
one(T, "grid of n x n shells, thickened", (2, 4, 8), lambda m, n: _egg(m, n), lambda s, n: s.thicken(1))
one(T, "corrugated sheet, n waves, thickened", (4, 12, 40), lambda m, n: m.polyline([(10 * i + a, 0, b) for i in range(n) for a, b in ((0, 0), (3, 0), (5, 6), (8, 6))]).fillet_corners(1).extrude((0, 50, 0)), lambda s, n: s.thicken(.6))
one(T, "tube bent n times, thickened", (2, 8), lambda m, n: m.sweep(m.circle(1, normal=X), m.polyline([(10 * ((i + 1) // 2), 10 * (i // 2), 0) for i in range(n + 2)]).fillet_corners(3)), lambda s, n: s.thicken(.1))


def _egg(m, n):
    """Plate with crossing webs as one sheet: stiffeners of a shell model."""
    return m.rect(50 * n, 50 * n).fragment(*(m.rect(50 * n, 20, origin=(0, 50 * i + 25, 0), normal=(0, -1, 0), xdir=X) for i in range(n)), *(m.rect(50 * n, 20, origin=(50 * i + 25, 0, 0), normal=X, xdir=Y) for i in range(n)))


# ---- sheet metal
T = "Sheet metal"
one(T, "tray, n flanges", (1, 2, 4), lambda m, n: (m, n), lambda s, n: tray(*s))
one(T, "tray unfolded, n flanges", (1, 2, 4), tray, lambda s, n: s.unfold(.42))
one(T, "tray as a sheet, n flanges, thickened", (1, 2, 4), lambda m, n: m.rect(193, 113).flange(lambda e: e.midpoint in [(96.5, 0, 0), (96.5, 113, 0), (0, 56.5, 0), (193, 56.5, 0)][:n], 30, 2.75, gap=.5, thickness=1.5), lambda s, n: s.thicken(1.5))
one(T, "channel with n joggles", (1, 3), lambda m, n: m.box(100 * n, 20, 2), lambda s, n: _each(s, range(n), lambda a, i: a.joggle((0, 0, 2 if not i % 2 else -2), 12, 3, origin=(100 * i + 40, 0, 0), axis=X)))
one(T, "folded profile of n bends unfolded", (2, 6), lambda m, n: _folded(m, n), lambda s, n: s.unfold(.42))


def _folded(m, n):
    P = [(20 * ((i + 1) // 2), 0, 20 * (i // 2)) for i in range(n + 2)]
    return m.polyline(P).fillet_corners(3).extrude((0, 40, 0)).thicken(1.5)


# ---- machine parts
T = "Threads, holes, shafts, gears"
one(T, "real thread, n turns", (10, 40, 120), lambda m, n: m.cylinder(5, 1.5 * n + 5).tag("shank"), lambda s, n: s.thread("shank", "M10", 1.5 * n, start=(0, 0, 0), real=True))
one(T, "bolt with head, real thread, n turns", (10, 30), lambda m, n: m.cylinder(5, 1.5 * n + 10).tag("shank") + m.cylinder(8, 6, origin=(0, 0, 1.5 * n + 10)), lambda s, n: s.thread("shank", "M10", 1.5 * n, chamfer=.8, real=True))
one(T, "nut with real thread", (6, 12), lambda m, n: m.box(18, 18, 1.5 * n, origin=(-9, -9, 0)) - m.cylinder(4.25, 1.5 * n).tag("bore"), lambda s, n: s.thread("bore", "M10", real=True))
one(T, "marked thread", (10, 100), lambda m, n: m.cylinder(5, 1.5 * n + 5).tag("shank"), lambda s, n: s.thread("shank", "M10", 1.5 * n, start=(0, 0, 0)))
one(T, "n counterbored holes", (5, 20, 60), lambda m, n: m.box(20 * n, 20, 12), lambda s, n: _each(s, range(n), lambda a, i: a.hole(3, (20 * i + 10, 10, 12), counterbore=(5, 4))))
one(T, "flange with n bolts", (6, 24), lambda m, n: m.cylinder(120, 12) - m.cylinder(60, 12), lambda s, n: s.bolt_circle(n, 100, "M10", center=(0, 0, 12)))
one(T, "shaft with keyways, centres, grooves", (1,), lambda m, n: shaft(m, 3).tag("all"), lambda s, n: s.keyway(lambda f: f.type == "cylinder" and abs(f.centroid[2] - 30) < 1, 12, width=5, depth=3).center_hole("A2.5", (0, 0, 60)))
one(T, "ring and O-ring grooves, undercut", (1,), lambda m, n: m, lambda m, n: [m.cylinder(10, 40).ring_groove("side", (0, 0, 30), "DIN 471"), m.cylinder(15, 40).oring_groove("side", "AS568-213"), (m.cylinder(20, 50) + m.cylinder(30, 20, origin=(0, 0, -20))).undercut(lambda e: e.concave)])
one(T, "splined shaft of n teeth", (14, 30, 80), lambda m, n: m, lambda m, n: gear(m, n))
one(T, "splined hub of n teeth", (14, 30, 80), lambda m, n: m, lambda m, n: m.cylinder(n + 10, 20) - m.involute_spline(teeth=n, module=2, diameter=2 * n + 2, internal=True).extrude(20))
one(T, "splined shaft, tips chamfered", (14, 30), gear, lambda s, n: s.chamfer(.3, lambda e: abs(e.midpoint[2] - 20) < 1e-9))
one(T, "holes and rounds recognised, n", (10, 100, 400), lambda m, n: plate(m, n).chamfer(.5, lambda e: e.type != "line" and e.midpoint[2] > 7), lambda s, n: [len(features.holes(s)), len(features.rounds(s)), len(features.chamfers(s))])

# ---- welds
T = "Welds"
one(T, "fillet welds of n stiffeners", (1, 4, 12), lambda m, n: m.collect(m.box(100 * n, 80, 10), *(m.box(8, 80, 60, origin=(100 * i + 46, 0, 10)) for i in range(n))), lambda s, n: s.fillet_weld(throat=4))
one(T, "intermittent weld, n beads", (3, 10, 30), lambda m, n: m.collect(m.box(60 * n, 80, 10), m.box(60 * n, 8, 60, origin=(0, 36, 10))), lambda s, n: s.fillet_weld(throat=4, length=30, pitch=60))
one(T, "butt weld", (1,), lambda m, n: m.collect(m.box(100, 50, 10), m.box(100, 50, 10, origin=(102, 0, 0))), lambda s, n: s.butt_weld(near((100, 25, 10)), "V"))
one(T, "weld lines of n webs", (2, 8, 24), lambda m, n: m.rect(50 * n, 80).fragment(*(m.rect(80, 60, origin=(50 * i + 25, 0, 0), normal=X, xdir=Y) for i in range(n))), lambda s, n: s.weld_line(lambda e: len(e.faces) > 2, throat=4))
one(T, "tube on a plate, welded", (1,), lambda m, n: m.collect(m.box(100, 100, 10), m.cylinder(20, 60, origin=(50, 50, 10))), lambda s, n: s.fillet_weld(throat=4))

# ---- measures
T = "Measures, sections, distances"
PARTS = {"plate with n holes": (plate, (10, 100, 400)), "panel with n stiffeners": (panel, (5, 20, 80)), "wing of n sections": (lambda m, n: skin(m, n, solid=True), (3, 10, 40)), "coil of n turns": (coil, (5, 20, 80))}
for _k, (_f, _s) in PARTS.items():
    one(T, f"{_k}: volume, centroid, inertia", _s, _f, lambda s, n: [s.volume, s.area, *s.centroid, *np.ravel(s.inertia)])
    one(T, f"{_k}: bounding box", _s, _f, lambda s, n: s.bbox)
    one(T, f"{_k}: check()", _s, _f, lambda s, n: s.check())
    one(T, f"{_k}: section", _s, _f, lambda s, n: s.section(((.3, .3, .35), (0, 0, 1))))
    one(T, f"{_k}: 300 points inside", _s, _f, lambda s, n: _inside(s, 300))
    one(T, f"{_k}: distances of 300 points", _s, _f, lambda s, n: s.distances(_points(s, 300), signed=True).value)
    one(T, f"{_k}: distance to a copy beside it", _s, _f, lambda s, n: s.distance(s.translate(0, (s.bbox[1][1] - s.bbox[0][1]) * 1.1, 0)).value)
    one(T, f"{_k}: interference with a copy", _s, _f, lambda s, n: s.interferes(s.translate(0, (s.bbox[1][1] - s.bbox[0][1]) * .5, .1)))
    one(T, f"{_k}: triangles", _s, _f, lambda s, n: s.tessellate())
    one(T, f"{_k}: drawing projection", _s, _f, lambda s, n: len(s.project("iso").select()))
    one(T, f"{_k}: STEP", _s, _f, lambda s, n: s.export("a.step"))
one(T, "tube wound with n overlapping turns: check()", (5, 15, 50), lambda m, n: m.sweep(m.circle(.5, (5, 0, 0), normal=Y), m.helix(5, pitch=.9, turns=n)), lambda s, n: len(s.check()))
one(T, "two coils of n turns in each other: check()", (5, 15), lambda m, n: m.collect(*(coil(m, n).translate(0, 0, .9 * i) for i in range(2))), lambda s, n: len(s.check()))
one(T, "wall thickness from a mesh", (20, 10, 5), lambda m, n: (lambda s: (s, s.mesh(n)))(housing(m)), lambda s, n: s[0].min_thickness(s[1]).value.min())
one(T, "wall thickness at n points", (100, 1000), lambda m, n: (lambda s: (s, s.mesh(8).nodes[:n]))(casting(m)), lambda s, n: s[0].thickness(s[1]).value)
one(T, "wing with 5 ribs: distances of n points", (100, 1000), lambda m, n: (lambda s: (s, _points(s, n)))(skin(m, 5, solid=True)), lambda s, n: s[0].distances(s[1]).value)
one(T, "clearance of n parts", (10, 50, 200), lambda m, n: (m, [m.cylinder(4, 8, origin=(10 * (i % 10), 10 * (i // 10), 0)) for i in range(n)]), lambda s, n: len(s[0].clearance(s[1], 3)))
one(T, "faces and edges with tags, n", (10, 100, 400), lambda m, n: _tagged(m, n), lambda s, n: [len(s.faces_with("bore")), len(s.edges_with("bore & zmax")), s.sheet("bore").area])
one(T, "faces tagged one by one", (10, 100, 400), plate, lambda s, n: len(s.tag("mine", lambda f: f.type == "cylinder").faces_with("mine")))


def _tagged(m, n):
    a, b = GRID[n]
    return m.box(10 * a, 10 * b, 8).cut(*(c.tag("bore") for c in bores(m, n)))


def _points(s, n):
    a, b = (np.array([float(x) for x in q]) for q in s.bbox)
    return a + (b - a) * np.random.default_rng(1).random((n, 3))


def _inside(s, n):
    return sum(bool(s.contains(tuple(p))) for p in _points(s, n))


# ---- changes
T = "Transformations and changes"
one(T, "plate moved, turned, mirrored, scaled", (10, 100, 400), plate, lambda s, n: s.translate(1, 2, 3).rotate(.3).mirror(X).scale(2))
one(T, "pattern of n moved copies joined", (10, 40, 100), lambda m, n: (m, m.box(9, 9, 2) - m.cylinder(2, 2, origin=(4, 4, 0))), lambda s, n: s[0].collect(*(s[1].translate(10 * i, 0, 0) for i in range(n))))
one(T, "circular pattern of n ribs fused", (6, 24, 60), lambda m, n: (m, m.cylinder(30, 10), m.box(20, 2, 8, origin=(25, -1, 1))), lambda s, n: s[0].fuse(s[1], *(s[2].rotate(2 * PI * i / n) for i in range(n))))
one(T, "bracket bent by a field", (1,), lambda m, n: m.box(50, 10, 10) - m.cylinder(2, 10, origin=(25, 5, 0)), lambda s, n: s.deformed(lambda x: np.c_[0 * x[:, 0], 0 * x[:, 0], 1e-3 * x[:, 0]**2], tol=1e-3))
one(T, "bar with free form control points", (3, 6), lambda m, n: m.box(4, 1, 1), lambda s, n: s.free_form((n, 2, 2), {(1, 0, 0): (0, 0, .3)}))
one(T, "control points", (3, 8), lambda m, n: m.cylinder(1, 5), lambda s, n: len(str(s.control_points((n, n, n)))))
one(T, "bores removed, n", (4, 10, 40), plate, lambda s, n: s.defeature(size=7))
one(T, "bore given another diameter, n holes", (4, 10, 40), plate, lambda s, n: s.dimension(3.2, lambda f: f.type == "cylinder" and math.dist(f.point[:2], (5, 5)) < 3.1))
one(T, "faces sewn, n holes", (4, 10, 40), lambda m, n: (lambda s: m.collect(*(s.sheet(lambda f, i=i: f.point == p) for i, p in enumerate([f.point for f in s.faces]))))(plate(m, n)), lambda s, n: s.heal())

# ---- parameters
T = "Rebuilding and derivatives"


def _model_plate(m, n):
    d, t = m.param("d", 3.), m.param("t", 8.)
    a, b = GRID[n]
    return m.box(10 * a, 10 * b, t).cut(*(m.cylinder(d, 10, origin=(10 * i + 5, 10 * j + 5, -1)) for i in range(a) for j in range(b)))


one(T, "plate with n holes: rebuild", (10, 100, 400), _model_plate, lambda s, n: s.rebuild(d=3.3))
one(T, "plate with n holes: derivative of the volume", (10, 100, 400), _model_plate, lambda s, n: s.measure()["d_measure"])
one(T, "n parameters: derivative of the volume", (10, 50, 200), lambda m, n: m.box(10 * n, 10, 5).cut(*(m.cylinder(m.param(f"r{i}", 2 + i / n), 7, origin=(10 * i + 5, 5, -1)) for i in range(n))), lambda s, n: s.measure()["d_measure"])
one(T, "rounded bracket: rebuild", (1,), lambda m, n: (m.box(60, 50, m.param("t", 6.)) + m.box(60, m["t"], 50)).fillet(m.param("r", 3.), lambda e: e.concave), lambda s, n: s.rebuild(t=7.))
one(T, "wing skin thickened: rebuild", (3, 8), lambda m, n: skin(m, n).thicken(m.param("t", .003)), lambda s, n: s.rebuild(t=.004))
one(T, "distance and its derivative", (10, 100), _model_plate, lambda s, n: s.distance(s.model.sphere(1, (3, 3, 30))).gradient)
one(T, "parameters fitted to points", (30, 200), lambda m, n: (m.box(4, 2, .5) - m.cylinder(m.param("r", .5), 1, origin=(m.param("x", 2.), 1, -.25)), [(2.2 + .6 * math.cos(a), 1 + .6 * math.sin(a), .25) for a in np.linspace(0, 5, n)]), lambda s, n: list(s[0].fit(np.array(s[1])).parameters.values()))
for _k, _f in (("morphed", lambda s, n: s.morph(d=3.1)), ("derivative of the nodes", lambda s, n: s.sensitivity("d")), ("adjoint product", lambda s, n: s.vjp(s.nodes))):
    one(T, f"mesh of a plate with 10 holes, {_k}", (4, 2, 1.2), lambda m, n: _model_plate(m, 10).mesh(n), _f)

# ---- meshes
T = "Meshes"
MESH = {"plate with 10 holes": lambda m: plate(m, 10), "bracket": lambda m: bracket(m), "casting, rounded": lambda m: casting(m).fillet(1.5, lambda e: e.midpoint[2] > .1), "housing": lambda m: housing(m)}
for _k, _f in MESH.items():
    for _o in (1, 2):
        one(T, f"{_k}, tets of order {_o}", {"plate with 10 holes": (4, 2, 1), "bracket": (8, 4, 2), "casting, rounded": (8, 4, 2), "housing": (12, 6, 4)}[_k], lambda m, n, f=_f: f(m), lambda s, n, o=_o: s.mesh(n, element="tet", order=o))
SHEET = {"wing skin": (lambda m: skin(m), (.1, .04, .015)), "sheet with 10 slots": (lambda m: slotted(m, 10), (4, 1.5, .6)), "webs of a shell model": (lambda m: _egg(m, 3), (10, 4, 1.5)), "fuselage with windows": (lambda m: fuselage(m).cut(*(m.cylinder(.05, 3, origin=(0, 0, z), axis=X) for z in np.linspace(2, 8, 10))), (.3, .1, .04))}
for _k, (_f, _s) in SHEET.items():
    for _e, _o in (("tri", 1), ("tri", 2), ("quad", 1), ("quad", 2)):
        one(T, f"{_k}, {_e} of order {_o}", _s, lambda m, n, f=_f: f(m), lambda s, n, e=_e, o=_o: s.mesh(n, element=e, order=o))
for _e in ("hex", "wedge"):
    for _o in (1, 2):
        one(T, f"plate with 10 holes, {_e} of order {_o}", (4, 2, 1), lambda m, n: plate(m, 10), lambda s, n, e=_e, o=_o: s.mesh(n, element=e, order=o))
one(T, "beam elements on a frame", (1, .1, .01), lambda m, n: m.collect(*(m.line((10 * i, 0, 0), (10 * i + 10, 5, 0)) for i in range(20))), lambda s, n: s.mesh(n))
one(T, "coil of 5 turns, tets", (.5, .25), lambda m, n: coil(m, 5), lambda s, n: s.mesh(n, element="tet"))
one(T, "wing solid, tets", (.1, .05, .03), lambda m, n: skin(m, 3, solid=True), lambda s, n: s.mesh(n, element="tet"))
one(T, "wing skin thickened, tets of order 1", (.1, .05), lambda m, n: skin(m).thicken(.003), lambda s, n: s.mesh(n, element="tet"))
one(T, "thin plate, tets of order 2", (4, 2, 1), lambda m, n: m.box(100, 60, 1) - m.cylinder(5, 3, origin=(50, 30, -1)), lambda s, n: s.mesh(n, element="tet", order=2))
one(T, "fibres in a matrix, tets", (3, 2), lambda m, n: m.fragment(m.box(20, 20, 10), *(m.cylinder(3, 10, origin=(10 * i + 5, 10 * j + 5, 0)) for i in range(2) for j in range(2))), lambda s, n: s.mesh(n, element="tet"))
one(T, "splined shaft, tets", (3, 1.5), lambda m, n: gear(m, 20), lambda s, n: s.mesh(n, element="tet"))
one(T, "bolt with thread, tets", (1.5, 1), lambda m, n: m.cylinder(5, 14).tag("a").thread("a", "M10", 9, start=(0, 0, 0), real=True), lambda s, n: s.mesh(n, element="tet"))
one(T, "panel with n stiffeners, tets", (3, 10), panel, lambda s, n: s.mesh(10, element="tet"))
one(T, "local sizes at n bores", (10, 40), plate, lambda s, n: s.mesh(4, element="tet", sizes={"side": 1}))
one(T, "periodic cell, tets", (2, 1), lambda m, n: m.box(10, 10, 10) - m.sphere(4, (5, 5, 5)), lambda s, n: s.mesh(n, element="tet", periodic=[("xmin", "xmax"), ("ymin", "ymax")]))
one(T, "plate with 4 holes, slow growth of the size", (4, 2), lambda m, n: plate(m, 4), lambda s, n: s.mesh(n, element="tet", growth=1.2))
for _k, _f in (("quality", lambda s, n: s.quality()), ("measure", lambda s, n: s.measure()), ("Jacobian", lambda s, n: abs(s.jacobian()).sum()), ("buckling mode added", lambda s, n: s.imperfection(1e-3 * s.nodes, 1.)), ("nodes of a tag", lambda s, n: len(s.nodes_of("zmax"))), ("renumbered", lambda s, n: s.reorder(s.nodes)), ("deformed and measured", lambda s, n: s.deformed(1e-3 * s.nodes).measure()),
               ("field at 1000 points", lambda s, n: s.field(s.nodes)(_box_points(s, 1000))), ("loads", lambda s, n: structural.nodal_loads(s, on="zmax", pressure=1.)), ("smoothed field", lambda s, n: s.field(s.nodes[:, 0]).smooth())):
    one("Meshes in use", f"mesh of a plate, {_k}", (4, 2, 1.2), lambda m, n: plate(m, 10).mesh(n, element="tet"), _f)


def _box_points(s, n):
    a, b = s.nodes.min(0), s.nodes.max(0)
    return np.r_[s.nodes[::max(1, len(s.nodes) // n)]] * .999 + .001 * (a + b) / 2


for _x in ("inp", "bdf", "vtk", "msh"):
    one("Files", f"mesh as {_x}", (4, 2, 1.2), lambda m, n: plate(m, 10).mesh(n, element="tet"), lambda s, n, x=_x: s.export("a." + x))

# ---- files
T = "Files"
for _x in ("igs", "stl", "glb", "obj", "wrl", "scview"):
    one(T, f"plate with n holes as {_x}", (10, 100, 400), plate, lambda s, n, x=_x: s.export("a." + x))
one(T, "wing as igs", (3, 10, 40), lambda m, n: skin(m, n, solid=True), lambda s, n: s.export("a.igs"))
one(T, "page of a view", (10, 100), plate, lambda s, n: s.show().export("a.html"))


def _written(x):
    def f(m, n):
        plate(m, n).export("r." + x)
        return m
    return f


one(T, "read STEP, n holes", (10, 100, 400), _written("step"), lambda m, n: m.read_step("r.step"))
one(T, "read IGES, n holes", (10, 100, 400), _written("igs"), lambda m, n: m.read_iges("r.igs"))
one(T, "read STL and recognise, n holes", (4, 10, 40), _written("stl"), lambda m, n: m.read_stl("r.stl"))
one(T, "read OBJ and recognise, n holes", (4, 10, 40), _written("obj"), lambda m, n: m.read_obj("r.obj"))
one(T, "read glTF and recognise, n holes", (4, 10, 40), _written("glb"), lambda m, n: m.read_gltf("r.glb"))
one(T, "faces from triangles", (4, 10, 40), lambda m, n: (m, plate(m, n).tessellate(.1)), lambda s, n: s[0].from_triangles(s[1].nodes, s[1].triangles))
one(T, "coil read from STEP", (5, 20), lambda m, n: (coil(m, n).export("c.step"), m)[1], lambda m, n: m.read_step("c.step"))

# ---- drawings
T = "Drawings and pictures"


def _drawing(s, n, x):
    d = sc.Drawing(s, title="Part").standard()
    d.views["top"].holes()
    d.section(((0, 5, 0), (0, -1, 0)), "A")
    return d.export("a." + x)


for _x in ("pdf", "svg", "dxf"):
    one(T, f"drawing with a section as {_x}", (10, 100), plate, lambda s, n, x=_x: _drawing(s, n, x))
one(T, "casting: drawing", (1,), lambda m, n: casting(m).fillet(1.5, lambda e: e.midpoint[2] > .1), lambda s, n: sc.Drawing(s).standard().export("a.pdf"))
one(T, "bolt with n threads: projection", (5, 20), lambda m, n: m.cylinder(5, 1.5 * n + 5).tag("a").thread("a", "M10", 1.5 * n, start=(0, 0, 0), real=True), lambda s, n: len(s.project((1, 0, 0)).select()))
one(T, "picture", (10, 100), plate, lambda s, n: _picture(s))
one(T, "picture of a mesh", (4, 2), lambda m, n: plate(m, 10).mesh(n, element="tet"), lambda s, n: _picture(s))
one(T, "annotated STEP", (10, 100), plate, lambda s, n: _pmi(s))


def _picture(s):
    from structcad.render import Scene
    return Scene().add(s).render(400, 300)


def _pmi(s):
    from structcad.pmi import Pmi
    p = Pmi(s).datum("zmin", "A").distance("zmin", "zmax", tol=.2)
    for h in features.holes(s):
        p.size(h, tol="H7")
    return s.export("a.step", pmi=p)


# ---- structural design
T = "Structural design"
one(T, "section properties of a channel", (1, 2), lambda m, n: m.polygon([(0, 0, 0), (40, 0, 0), (40, 2 * n, 0), (2 * n, 2 * n, 0), (2 * n, 60, 0), (40, 60, 0), (40, 60 + 2 * n, 0), (0, 60 + 2 * n, 0)]), lambda s, n: structural.section_properties(s))
one(T, "section properties of a wing box", (1,), lambda m, n: m.rect(100, 30) - m.rect(46, 26, origin=(2, 2, 0)) - m.rect(48, 26, origin=(50, 2, 0)), lambda s, n: structural.section_properties(s))
one(T, "thin-walled section of n walls", (10, 100), lambda m, n: [(5 * math.cos(a), 5 * math.sin(a)) for a in np.arange(n) * 2 * PI / n], lambda s, n: structural.thin_walled_properties(s, [(i, (i + 1) % n, .1) for i in range(n)])["shear_centre"])
one(T, "mid-surface of a panel", (2, 6, 20), panel, lambda s, n: structural.midsurface(s))
one(T, "shell model of a panel", (2, 6), panel, lambda s, n: _shell_model(s))
one(T, "stiffened panel, n stringers", (3, 10, 30), lambda m, n: m, lambda m, n: structural.stiffened_panel(m, 500, 100 * n, 2, n, h=30, tw=3)["shape"])
one(T, "ribs and spars in a wing", (3, 10), lambda m, n: skin(m, 3, solid=True), lambda s, n: structural.rib_spar_grid(s, ribs=[((0, 0, z), Z) for z in np.linspace(.2, 2.8, n)], spars=[((.3, 0, 0), X)]))
one(T, "spline patches of a wing", (3, 10), lambda m, n: skin(m, n), lambda s, n: len(sc.splines.splines(s)))
one(T, "trimmed quadrature, plate with n holes", (4, 25), lambda m, n: m.rect(10 * GRID[n][0], 10 * GRID[n][1]).cut(*(m.disk(3, (10 * i + 5, 10 * j + 5, 0)) for i in range(GRID[n][0]) for j in range(GRID[n][1]))), lambda s, n: [q.measure(6) for q in sc.splines.splines(s)])
one(T, "mass properties of n parts", (10, 100), lambda m, n: m.collect(*(m.cylinder(3, 8, origin=(10 * i, 0, 0)) for i in range(n))), lambda s, n: structural.mass_properties(s, 7.85)["total"]["mass"])


def _shell_model(s):
    from structcad.shellmodel import shell_model
    return shell_model(s).mesh(20).volume


# ---- assemblies
T = "Assemblies"


def _assembly(m, n):
    a, bolt = sc.Assembly("frame").add(m.box(20 * n, 20, 5).cut(*(m.cylinder(2, 5, origin=(20 * i + 10, 10, 0)) for i in range(n))), "plate"), m.cylinder(2, 12) + m.cylinder(4, 3, origin=(0, 0, 12))
    for i in range(n):
        a.add(bolt, f"bolt{i}", at=(20 * i + 10, 10, -7))
    return a


one(T, "n bolts: STEP", (5, 20, 80), _assembly, lambda s, n: s.export("a.step"))
one(T, "n bolts: interference", (5, 20, 80), _assembly, lambda s, n: len(s.interference()))
one(T, "n bolts: contacts", (5, 20, 80), _assembly, lambda s, n: len(s.contacts()))
one(T, "n bolts: bill and mass", (5, 20, 80), _assembly, lambda s, n: [len(s.bill()), len(s.mass({"plate": 7.85, "bolt": 7.85}))])
one(T, "n bolts: drawing projection", (5, 20), _assembly, lambda s, n: len(s.project("iso").select()))
one(T, "n bolts: exploded, bounding box", (5, 20), _assembly, lambda s, n: s.exploded().bbox)
