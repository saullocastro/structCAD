"""Derivatives of the mass properties and of distances against complete rebuilds, for every operation of the kernel.

    python audit.py [part of a name ...]      # runs the cases in 4 processes; exit code 1 if one fails

For each parameter the derivatives of volume (area, length), centroid and second moments are compared with Richardson
extrapolated central differences of rebuilt shapes. A rebuild repeats every step of the recipe, so anything that depends on
the design but was taken as a constant shows up here (comparing with morph() cannot show it).
"""
import multiprocessing
import os
import sys
import time
import warnings
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import structcad as sc
from structcad import structural as st
from structcad.shellmodel import shell_model  # noqa: E402
from structcad.features import chamfers, holes
from structcad.mesh import swept_parts
from structcad.pmi import Pmi
from structcad.splines import splines
from math import cos, pi, sin

X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
near = lambda a, b: abs(a - b) < 1e-3
top = lambda z: lambda e: near(e.midpoint[2], z)


def _tee(m, long=100.0):
    return m.collect(m.box(long, 60, 10, origin=(0, -30, 0)), m.box(m["L"], m["t"], 40, origin=(9, 0, 10)))


def _skew(m):
    plate, web = m.box(60, 80, 30, origin=(0, -40, -30)), m.box(60, 8, 60, origin=(0, -4, -15)).rotate(m["q"], X)
    return m.collect(plate, web - plate)


def _stub(m):
    main = m.cylinder(30, 100, origin=(0, 0, -50))
    return m.collect(main, m.cylinder(m["r"], 60, axis=X) - main)


def profile(m, c, z, a, x=0.0, close=True):
    """Section of two splines whose knots move with a; open at the trailing edge if not close."""
    u = m.spline([(x + c, .01, z), (x + .6 * c, a, z), (x + .2 * c, .08, z), (x, 0, z)], tangents=((-.6 * c, .1, 0), (0, -.25, 0)))
    d = m.spline([(x, 0, z), (x + .2 * c, -.06, z), (x + .6 * c, -.04, z), (x + c, -.01, z)], tangents=((0, -.25, 0), (.6 * c, .06, 0)))
    return m.wire(u, d, *([m.line((x + c, -.01, z), (x + c, .01, z))] if close else []))


def bump(m, h):
    return m.nurbs_face([[(x, y, h if 0 < x < 3 and 0 < y < 3 else 0) for y in range(4)] for x in range(4)])


def square(m, r):
    return m.polygon([(0, -r, -r), (0, r, -r), (0, r, 2 * r), (0, -r, 2 * r)])


def path(m, z=1.):
    return m.spline([(0, 0, 0), (1, .6, 0), (2, 0, z), (4, 1, z)], tangents=((5, 0, 0), (5, 0, 0)))


def dome(m, h):
    """Rational patch with a moving weight."""
    return m.nurbs_face([[(x, y, h * (x == 1) * (1 + y)) for y in range(3)] for x in range(3)], (2, 3), weights=[[1, 1, 1], [h, 1 + h, 1], [1, 1, 1]])


def fold(m):
    """A spline and a flat flange that meet at a sharp fold."""
    return m.wire(m.spline([(0, 0, 0), (1, m["h"], 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (4, m["b"], 0))).extrude(2)


def parting_arch(m, R, z):
    """Part of a cylinder of the radius R along y, its top at the height z."""
    return m.arc(R, pi / 3, 2 * pi / 3, (0, -3, z - R), normal=(0, -1, 0), xdir=(1, 0, 0)).extrude((0, 6, 0))


def aerofoil_foot(m, edge, r):
    """Aerofoil that leans by the parameter x on a plate, with a fillet around its foot; edge: thickness of the trailing edge, 0 for a sharp one."""
    up = [(3., edge/2), (2., .1 + edge*.4), (.75, .24 + edge*.25), (-.5, m["t"]), (-1.5, .2), (-2., .1), (-2., 0.)]

    def at(z, k, o):
        p, q = [(k*x, k*y + o, z) for x, y in up], [(k*x, -k*y + o, z) for x, y in up[::-1]]
        return m.wire(*([m.bspline(p), m.bspline(q)] + ([m.line(q[-1], p[0])] if edge else [])))
    s = m.box(9, 4, 1, origin=(-4, -2, -.7)) + m.loft([at(0, 1, 0), at(2, .8, m["x"])])
    return s.fillet(r, lambda e: near(e.midpoint[2], .3) and abs(e.midpoint[1]) < 1.9 and -3.9 < e.midpoint[0] < 4.9)


def crossing_ribs(m, a, low):
    """Two ribs across each other on a plate, all four walls drafted in one call."""
    s = m.box(4, 4, .5) + m.box(4, .4, 1, origin=(0, m["y"], .5)) + m.box(.4, 4, low, origin=(1.8, 0, .5))
    return s.draft(a, lambda f: abs(f.normal[2]) < .1 and f.point[2] > .5 and all(.1 < c < 3.9 or abs(n) < .5 for c, n in zip(f.point[:2], f.normal[:2])), ((0, 0, .5), (0, 0, 1)))


def drafted(m, a, c=1.):
    """Box whose side x = c leans by a."""
    return m.loft([m.polyline([(0, 0, 0), (c, 0, 0), (c, .8, 0), (0, .8, 0)], closed=True), m.polyline([(0, 0, 1), (c - a, 0, 1), (c - a, .8, 1), (0, .8, 1)], closed=True)])


def lid(m):
    """Prism over a line and an arc."""
    return m.face(m.wire(m.line((0, 0, 0), (m["a"], 0, 0)), m.arc3((m["a"], 0, 0), (m["a"] / 2, m["h"], 0), (0, 0, 0)))).extrude(1)


front = lambda e: near(e.midpoint[1], 0) and near(e.midpoint[2], 1) and e.type == "line"
rim_only = lambda e: near(e.midpoint[2], 1) and e.type == "circle"


def spire(m):
    """Pyramid over a square; the tip moves with x and h."""
    c, t = [(-1, -1, 0), (1, -1, 0), (1, 1, 0), (-1, 1, 0)], (m["x"], 0, m["h"])
    return m.polyhedron(c + [t], [(3, 2, 1, 0)] + [(i, (i + 1) % 4, 4) for i in range(4)])


apex_edges = lambda e: e.midpoint[2] > .1


def ridge(m):
    """Box whose top is folded along four edges, two convex and two concave ones, from the middles of the sides to one point; h and x are heights."""
    z = [m["x"], 0, .1, -.4]
    p = [(1, 0, z[0]), (0, 1, z[1]), (-1, 0, z[2]), (0, -1, z[3])] + [(x, y, z[i] + z[(i + 1) % 4] - m["h"]) for i, (x, y) in enumerate([(1, 1), (-1, 1), (-1, -1), (1, -1)])]
    p += [(x, y, -2) for x, y in ((1, 1), (-1, 1), (-1, -1), (1, -1))] + [(0, 0, m["h"])]
    return m.polyhedron(p, [(11, 10, 9, 8)] + [(i, 4 + i, (i + 1) % 4, 12) for i in range(4)] + [((i + 1) % 4, 4 + i, 8 + i, 8 + (i + 1) % 4, 4 + (i + 1) % 4) for i in range(4)])


ridge_edges = lambda e: max(abs(e.midpoint[0]), abs(e.midpoint[1])) < .9 and e.midpoint[2] > -1.9


def ell(m):
    return m.polyline([(0, 0, 0), (4, 0, 0), (4, 1, 0), (m["a"], 1, 0), (m["a"], 3, 0), (0, 3, 0)], closed=True)


def root(e):
    return near(e.midpoint[2], 0) and near(e.point_at(0.)[2], 0) and -.1 < e.midpoint[0] < 1.1 and -.1 < e.midpoint[1] < .9


def box_edge(e):
    return near(e.midpoint[1], 0) and near(e.midpoint[2], 1)


step = lambda m: m.polygon([(0, 0, 0), (4, 0, 0), (4, m["a"], 0), (1.5, m["a"], 0), (1.5, 4, 0), (0, 4, 0)]).extrude(1)


def tip(m):                                                 # pyramid with four walls at the angle w to the vertical
    s = m.box(8, 8, 3, origin=(-4, -4, 0))
    for i in range(4):
        s = s - m.box(20, 40, 40, origin=(0, -20, -20)).rotate(-m["w"], axis=(0, 1, 0)).translate(0, 0, 1.5).rotate(i * pi / 2)
    return s


C = {
    "box-polygon": (lambda m: m.polygon([(0, 0, 0), (m["a"], 0, 0), (m["a"], m["b"], .2 * m["b"]), (0, m["b"], .2 * m["b"])]).extrude((.1, .2, m["a"])), dict(a=2., b=1.)),
    "extrude-spline": (lambda m: m.face(m.wire(m.spline([(0, 0, 0), (m["a"], m["b"], 0), (2, .6, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude((.3, 0, m["b"])), dict(a=1., b=1.)),
    "closed-spline": (lambda m: m.face(m.spline([(0, 0, 0), (2, -m["a"], 0), (3, m["b"], 0), (1, 2, 0), (0, 1, 0)], closed=True)).extrude(1), dict(a=.5, b=1.)),
    "one-tangent-spline": (lambda m: m.face(m.wire(m.spline([(0, 0, 0), (1, m["a"], 0), (2, .9, 0), (3, 0, 0)], tangents=((1, m["b"], 0), None)), m.line((3, 0, 0), (0, 0, 0)))).extrude(1), dict(a=1., b=3.)),
    "closed-spline-tangent": (lambda m: m.face(m.spline([(0, 0, 0), (2, -m["a"], 0), (3, 1, 0), (1, 2, 0), (0, 1, 0)], closed=True, tangents=((m["b"], -4, 0), None))).extrude(1), dict(a=.5, b=3.)),
    "bspline": (lambda m: m.face(m.wire(m.bspline([(0, 0, 0), (m["a"], 1, 0), (2, m["b"], 0), (3, 0, 0)], weights=[1, 2, m["b"], 1]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1), dict(a=1., b=1.2)),
    "arc3": (lambda m: m.face(m.wire(m.arc3((0, 0, 0), (1, m["a"], 0), (m["b"], 0, 0)), m.line((m["b"], 0, 0), (0, 0, 0)))).extrude(1), dict(a=.6, b=2.)),
    "ellipse-oblique": (lambda m: m.face(m.ellipse(m["a"], 1, (0, 0, 0))).extrude((m["b"], 0, 1)), dict(a=2., b=.5)),
    "revolve": (lambda m: m.polygon([(1, 0, 0), (m["a"], 0, .2), (2, 0, m["b"])]).revolve(m["b"]), dict(a=3., b=1.5)),
    "revolve-spline": (lambda m: m.face(m.wire(m.spline([(1, 0, 0), (m["a"], 0, 1), (1.2, 0, 2)]), m.line((1.2, 0, 2), (1, 0, 0)))).revolve(m["b"]), dict(a=2., b=2.)),
    "revolve-spline-full": (lambda m: m.face(m.wire(m.spline([(1, 0, 0), (m["a"], 0, 1), (1.2, 0, 2)]), m.line((1.2, 0, 2), (1, 0, 0)))).revolve(), dict(a=2.)),
    "cone-torus": (lambda m: m.torus(2, m["r"]) + m.cone(m["a"], .5, 3, origin=(2, 0, 0)), dict(r=.5, a=.8)),
    "loft-ruled": (lambda m: m.loft([m.rect(1, m["a"]), m.rect(m["b"], 1, origin=(.2, 0, 2))]), dict(a=1.3, b=.7)),
    "loft-3": (lambda m: m.loft([m.disk(1), m.disk(.6, (m["a"], 0, m["b"])), m.disk(1, (0, 0, 3))]), dict(a=.5, b=1.)),
    "loft-ruled-splines": (lambda m: m.loft([profile(m, 1, 0, .07), profile(m, .7, 2, m["a"], m["x"])]), dict(a=.05, x=.2)),
    "loft-splines": (lambda m: m.loft([profile(m, m["c"], 0, .07), profile(m, .8, 1, m["a"], .1), profile(m, .5, 3, .06, .4)]), dict(a=.07, c=1.)),
    "loft-round-square": (lambda m: m.loft([m.wire(*[m.arc(m["a"], k * pi / 2, (k + 1) * pi / 2, (0, 0, 0)) for k in range(4)]), m.rect(1, 1, origin=(-.5, -.5, 2), xdir=X)]), dict(a=1.)),
    "strip-hat": (lambda m: m.polyline([(-4, 0, 0), (-2.5, 0, 0), (-m["a"], 3, 0), (m["a"], 3, 0), (2.5, 0, 0), (4, 0, 0)]).fillet_corners(m["r"]).thicken(m["t"], "left").extrude((0, 0, 5)), dict(a=1.5, r=.5, t=.2)),
    "offset-whole": (lambda m: m.face(m.ellipse(m["a"], 2).offset_wire(m["t"], whole=True), m.ellipse(m["a"], 2).offset_wire(-m["t"], whole=True)), dict(a=3., t=.2)),
    "tagged-edges": (lambda m: (m.box(m["a"], 2, 1).tag_edges("load", "xmax & zmax") - m.cylinder(m["r"], 3, origin=(m["a"], 1, 0))).fillet(.1, "zmin"), dict(a=3., r=.4)),
    "strip-ring": (lambda m: m.ellipse(m["a"], 2, (0, 0, 0)).thicken(m["t"], "inside").extrude((0, 0, 2)), dict(a=3., t=.2)),
    "sweep-tube-helix": (lambda m: m.sweep((m["r"], .1), m.helix(m["R"], pitch=m["p"], turns=1.5)), dict(R=2., p=1., r=.2)),
    "sweep-tube-mitre": (lambda m: m.sweep((.3, m["r"]), m.polyline([(0, 0, 0), (m["a"], 0, 0), (3, 2, 0)])), dict(a=2., r=.27)),
    "draft-tag": (lambda m: m.box(4, 3, m["H"]).draft(m["q"], lambda f: abs(f.normal[2]) < .1, "zmax").fillet(m["r"], lambda e: e.convex and e.midpoint[2] < .01), dict(H=2., q=.1, r=.2)),
    "sweep-bend": (lambda m: m.sweep(m.disk(m["r"], normal=X), m.wire(m.line((0, 0, 0), (2, 0, 0)), m.arc(m["R"], -pi / 2, 0, (2, m["R"], 0)))), dict(r=.3, R=1.)),
    "sweep-spline": (lambda m: m.sweep(m.disk(.1, normal=X), m.spline([(0, 0, 0), (1, m["a"], 0), (m["b"], 0, 1), (4, 1, 1)], tangents=((5, 0, 0), (5, 0, 0)))), dict(a=.6, b=2.)),
    "sweep-kinks": (lambda m: m.sweep(m.polygon([(0, -.2, -.2), (0, .2, -.2), (0, .2, .3), (0, -.2, .3)]), m.polyline([(0, 0, 0), (m["a"], 0, 0), (3, m["b"], 0), (4, 2, 2)])), dict(a=2., b=2.)),
    "sweep-twist-scale": (lambda m: m.sweep(square(m, m["r"]), path(m), twist=m["t"], scale=[(0, 1), (m["p"], 1.3), (1, .6)]), dict(r=.1, t=.7, p=.5)),
    "sweep-frenet": (lambda m: m.sweep(square(m, .05), m.bspline([(0, 0, 0), (2, 0, 0), (3, 2, m["b"]), (3, 4, m["a"])]), frame="frenet"), dict(a=2., b=1.)),
    "sweep-upright": (lambda m: m.sweep(square(m, .05), path(m, m["a"]), frame=(m["n"], 0, 1)), dict(a=1., n=.1)),
    "sweep-fixed": (lambda m: m.sweep(square(m, .05), path(m, m["a"]), frame="fixed"), dict(a=1.)),
    "sweep-guide": (lambda m: m.sweep(square(m, .05), path(m), guide=m.spline([(-.5, .5, .2), (1, m["a"], .5), (2, .8, m["b"]), (4.5, 1.2, 2)])), dict(a=1., b=1.5)),
    "sweep-guide-contact": (lambda m: m.sweep(square(m, .05), path(m, m["b"]), guide=m.spline([(-.5, .5, .2), (1, m["a"], .5), (2, .8, 1.5), (4.5, 1.2, 2)]), contact=True, match="length"), dict(a=1., b=1.)),
    "sweep-sections": (lambda m: m.sweep([square(m, .1), m.disk(m["a"], (2, 0, 1), normal=X), m.disk(.15, (4, 1, 1), normal=X)], path(m)), dict(a=.14)),
    "sweep-sections-at": (lambda m: m.sweep([square(m, .1), m.disk(m["a"], (3 * m["p"], 0, 0), normal=X), m.disk(.2, (3, 0, 0), normal=X)], m.line((0, 0, 0), (3, 0, 0)), at=[0, m["p"], 1]), dict(a=.14, p=.4)),
    "sweep-kink-spline": (lambda m: m.sweep(square(m, m["r"]), m.wire(m.line((0, 0, 0), (1, 0, 0)), m.spline([(1, 0, 0), (1.5, m["a"], 0), (2.5, 1.5, 0)]))), dict(a=.7, r=.1)),
    "sweep-kink-space": (lambda m: m.sweep(m.disk(m["r"], normal=X), m.wire(m.line((0, 0, 0), (1, 0, 0)), m.spline([(1, 0, 0), (1.5, m["a"], .3), (2.5, 1.5, 1)]))), dict(a=.7, r=.1)),
    "sweep-round": (lambda m: m.sweep(square(m, m["r"]), m.polyline([(0, 0, 0), (1, 0, 0), (1, m["b"], 0), (2, 1, 1)]), corners="round"), dict(r=.1, b=1.)),
    "sweep-bend-radius": (lambda m: m.sweep(square(m, .1), m.polyline([(0, 0, 0), (1, 0, 0), (1, m["b"], 0), (2, 1, 1)]), bend=m["R"]), dict(R=.3, b=1.1)),
    "sweep-twist-kinks": (lambda m: m.sweep(m.polygon([(0, 0, 0), (0, .2, 0), (0, .1, .1)]), m.polyline([(0, 0, 0), (1, 0, 0), (1, m["b"], 0), (2, 1, 1)]), twist=m["t"], scale=m["s"]), dict(b=1.1, t=.7, s=.8)),
    "sweep-close": (lambda m: m.sweep(m.polygon([(0, 0, 0), (0, .2, 0), (0, .1, .1)]), m.polyline([(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 1, m["h"])], closed=True), twist="close"), dict(h=2.)),
    "sweep-close-spline": (lambda m: m.sweep(m.polygon([(0, 0, 0), (0, .2, 0), (0, .1, .1)]), m.spline([(0, 0, 0), (2, -1, 0), (3, 1, m["h"]), (1, 2, 0), (-1, 1, 1)], closed=True), twist="close"), dict(h=.7)),
    "loft-point": (lambda m: m.loft([m.disk(m["r"]), m.point((m["x"], 0, 3))]), dict(r=1., x=.3)),
    "loft-cone": (lambda m: m.loft([m.disk(m["r"]), m.point((0, 0, m["h"]))]), dict(r=1., h=2.)),
    "loft-roof": (lambda m: m.loft([m.rect(m["a"], 2), m.line((.2, m["b"], 3), (.2, 1.5, 3))]), dict(a=1., b=.5)),
    "loft-corners": (lambda m: m.loft([m.rect(m["a"], 1, origin=(-.4, -.5, 0)), m.polygon([(1, 0, 2), (.5, .9, 2), (-.5, .9, 2), (-1, 0, 2), (-.5, -.9, 2), (.5, -.9, 2)]), m.disk(m["r"], (0, 0, 4))]), dict(a=.7, r=.6)),
    "loft-holes": (lambda m: m.loft([m.rect(2, 2, origin=(-1, -1, 0)) - m.disk(.3, (m["x"], 0, 0)), m.disk(1.2, (0, 0, 3)) - m.disk(m["r"], (0, 0, 3))]), dict(x=.2, r=.5)),
    "loft-closed": (lambda m: m.loft([m.disk(.3, (m["R"], 0, 0), normal=Y), m.disk(.4, (0, 2, m["h"]), normal=(-1, 0, 0)), m.disk(.3, (-2, 0, 0), normal=(0, -1, 0)), m.disk(.3, (0, -2, 0), normal=X)], closed=True), dict(R=2., h=.3)),
    "loft-slopes": (lambda m: m.loft([m.rect(m["a"], 1), m.disk(.6, (.5, .5, 3))], tangents=((0, m["k"], 3), ("normal", m["k"]))), dict(a=.8, k=.5)),
    "loft-tangent-faces": (lambda m: m.loft([m.rect(m["a"], 1), m.rect(.4, .4, origin=(.2, .3, 2))], tangents=(m.loft([m.rect(2, m["b"], origin=(-.5, -.5, -1)), m.rect(m["a"], 1)]), "normal")), dict(a=.7, b=2.)),
    "loft-spine": (lambda m: m.loft([m.disk(m["r"]), m.disk(.3, (m["R"], 0, m["R"]), normal=X)], spine=m.arc(m["R"], pi, pi / 2, (m["R"], 0, 0), normal=(0, -1, 0), xdir=X)), dict(r=.4, R=2.)),
    "wedge": (lambda m: m.wedge(m["a"], 2, m["c"], top=(.1, m["b"], .5, 1.5)), dict(a=1., b=.4, c=3.)),
    "hole-counterbore": (lambda m: m.box(2, 2, 1).hole(m["r"], (1, m["y"], 1), axis=(m["n"], 0, -1), depth=.6, counterbore=(.4, .1), tip=2.), dict(r=.2, y=1.1, n=.1)),
    "hole-countersink": (lambda m: m.cylinder(1, 3).hole(m["r"], (1, 0, 1.5), axis=(-1, 0, 0), countersink=(m["s"], 1.5)), dict(r=.2, s=.3)),
    "extrude-to": (lambda m: m.disk(m["r"]).extrude_to(lambda f: f.type == "sphere", (m["n"], 0, 1), of=m.sphere(m["R"], (0, 0, 3))), dict(r=.5, R=1., n=.1)),
    "extrude-to-spline": (lambda m: m.disk(m["r"], (1.5, 1.5, -1)).extrude_to(lambda f: True, Z, of=bump(m, m["h"])), dict(r=.7, h=.5)),
    "extrude-until": (lambda m: m.disk(m["r"]).extrude(9).until(m.sphere(m["R"], (.2, 0, 3)), through=True), dict(r=.5, R=1.)),
    "rib": (lambda m: (m.cylinder(1, 3) + m.cylinder(3, .2)).rib(m.line((.9, 0, m["h"]), (2.5, 0, .1)), m["t"], (-1, 0, -1)), dict(h=2., t=.2)),
    "groove": (lambda m: m.cylinder(1, 3).groove(m.line((0, 0, 3.), (0, 2, 3.)), m["w"], (0, 0, -m["d"])), dict(w=.2, d=.3)),
    "sweep-arc-kink": (lambda m: m.sweep(m.disk(m["r"], (-m["R"], 0, 0), normal=X), m.wire(m.line((-m["R"], 0, 0), (m["R"], 0, 0)), m.arc(m["R"], 0, pi, (0, 0, 0)))), dict(R=2., r=.2)),
    "boolean-cylinders": (lambda m: m.cylinder(1, 4) + m.cylinder(m["r"], 2.5, origin=(m["x"], 0, 2), axis=X).rotate(.2, origin=(0, 0, 2)), dict(r=.5, x=.1)),
    "boolean-loft": (lambda m: m.loft([profile(m, 1, 0, .07), profile(m, .8, 1, m["a"], .1), profile(m, .5, 3, .06, .4)]) - m.cylinder(m["r"], 3, origin=(.45, -1, 1.2), axis=Y), dict(a=.07, r=.1)),
    "boolean-spheres": (lambda m: (m.sphere(1) - m.sphere(m["r"], (m["x"], 0, 0))) & m.box(3, 3, 3, origin=(-1.5, -1.5, -.4)), dict(r=.7, x=.8)),
    "revolve-to-axis": (lambda m: m.revolve(m.face(m.wire(m.spline([(0, 0, 0), (m["a"], 0, .5), (m["a"] * .7, 0, 1.4), (0, 0, m["h"])]), m.line((0, 0, m["h"]), (0, 0, 0))))), dict(a=1., h=2.)),
    "revolve-to-axis-cut": (lambda m: m.revolve(m.face(m.wire(m.spline([(0, 0, 0), (m["a"], 0, .5), (.7, 0, 1.4), (0, 0, 2)]), m.line((0, 0, 2), (0, 0, 0))))) - m.box(3, 3, 3, origin=(m["x"], -1.5, -.5)), dict(a=1., x=.13)),
    "boolean-half-cone": (lambda m: m.cone(m["r"], 0, m["h"]) - m.box(4, 4, 4, origin=(0, -2, -1)), dict(r=1., h=2.)),
    "boolean-cone-tip": (lambda m: m.cone(m["r"], 0, 2) - m.box(4, 4, 4, origin=(-2, m["y"], -1)), dict(r=1., y=-.128)),
    "scale-mirror": (lambda m: (m.box(1, 2, 1) - m.cylinder(.3, 2, origin=(.5, 1, -.5))).scale(m["s"]).mirror((1, m["n"], 0)).rotate(m["n"], (1, 1, 0)), dict(s=1.3, n=.2)),
    "fill-many": (lambda m: (m.sphere(1).sheet() - m.face(m.polyline([(m["r"] * np.cos(i / 7 * np.pi), (m["r"] if i % 2 else .5) * np.sin(i / 7 * np.pi), 0) for i in range(14)], closed=True)).extrude(3)).fill_hole(continuity=1), dict(r=.5)),
    "fillet-exact": (lambda m: m.box(4, m["b"], 1).fillet(m["r"]), dict(b=3., r=.2)),
    # blends made in place: concave corners, mitres with oblique angles, an end face that is normal to the edge only now, rims with seams, a conical hole
    "inplace-pocket": (lambda m: (m.box(4, m["b"], 1) - m.box(2, m["b"] - 1.2, 1, origin=(1, m["p"], .4))).fillet(m["r"], lambda e: .9 < e.midpoint[0] < 3.1 and .39 < e.midpoint[2] < .9 and .4 < e.midpoint[1] < 2.6), dict(b=3., p=.5, r=.1)),
    "inplace-pocket-chamfer": (lambda m: (m.box(4, m["b"], 1) - m.box(2, m["b"] - 1.2, 1, origin=(1, m["p"], .4))).chamfer(m["r"], lambda e: .9 < e.midpoint[0] < 3.1 and .39 < e.midpoint[2] < .9 and .4 < e.midpoint[1] < 2.6), dict(b=3., p=.5, r=.1)),
    "inplace-mitre": (lambda m: m.polygon([(0, 0, 0), (4, 0, 0), (m["x"], 1, 0), (0, 3, 0)]).extrude(m["h"]).fillet(m["r"], lambda e: e.midpoint[2] > .8), dict(x=1.2, h=1., r=.1)),
    "inplace-end-tilted": (lambda m: (m.box(4, 2, 1) - m.box(4, 4, 4, origin=(3, -1, -1)).rotate(m["e"], axis=(1, 1, 0), origin=(3, 1, .5))).fillet(m["r"], lambda e: near(e.midpoint[1], 0) and near(e.midpoint[2], 1)), dict(e=0., r=.2)),
    "inplace-rims": (lambda m: (m.box(4, 3, 1) - m.cylinder(m["R"], 3, origin=(m["x"], 1.5, -1)) + m.cylinder(m["q"], 1, origin=(3, 1.5, 1))).fillet(m["r"], lambda e: e.type == "circle"), dict(R=.5, x=1.2, q=.4, r=.1)),
    "inplace-cone-hole": (lambda m: (m.box(3, 3, 1) - m.cone(m["R"], .8, 1, origin=(1.5, m["y"], 0))).chamfer(m["r"], lambda e: e.type == "circle"), dict(R=.5, y=1.4, r=.1)),
    # ends at curved faces (the second also past a seam of the cylinder), at a ball, at a cylinder that is joined; edges of an outline of a line and an arc; circular edges
    # that end at an inclined plane, at one that holds the axis only now, and at a cylinder; one arc of 270 degrees; two solids with a common face
    "inplace-end-cylinder": (lambda m: (m.box(3, 2, 1) - m.cylinder(m["R"], 3, origin=(1.5, m["y"], -1), axis=(.1, .1, 1))).fillet(m["r"], front), dict(R=.4, y=.1, r=.1)),
    "inplace-end-seam": (lambda m: (m.box(3, 2, 1) - m.cylinder(m["R"], 3, origin=(1.5, m["y"], -1))).fillet(m["r"], front), dict(R=.4, y=.03, r=.1)),
    "inplace-end-seam-chamfer": (lambda m: (m.box(3, 2, 1) - m.cylinder(m["R"], 3, origin=(1.5, m["y"], -1))).chamfer(m["r"], front, length2=m["q"], on="zmax"), dict(R=.4, y=.03, r=.1, q=.06)),
    "inplace-end-ball": (lambda m: (m.box(3, 2, 1) - m.sphere(m["R"], (1.5, m["y"], 1))).chamfer(m["r"], front), dict(R=.4, y=.17, r=.1)),
    "inplace-end-boss": (lambda m: (m.box(3, 2, .5) + m.box(2.6, m["w"], .5, origin=(.2, 1, .5)) + m.cone(m["R"], .3, 1.5, origin=(1.5, 1.1, .1))).fillet(m["r"], lambda e: near(e.midpoint[2], .5) and near(e.midpoint[1], 1)), dict(R=.5, w=.3, r=.08)),
    # the corner lies on the seam of the cylinder, which gets longer or shorter; at the same place as the contact curve, or not
    "inplace-on-seam": (lambda m: (m.box(3, 2, 1) + m.cylinder(m["R"], 2, origin=(1.5, 0, -.5))).fillet(m["r"], front), dict(R=.4, r=.1)),
    "inplace-on-seam-tilted": (lambda m: (m.box(3, 2, 1).rotate(-.3, axis=(1, 0, 0), origin=(0, 0, 1)) + m.cylinder(m["R"], 4, origin=(1.5, 0, -2))).fillet(m["r"], front), dict(R=.4, r=.1)),
    "inplace-on-seam-foot": (lambda m: (m.box(3, 2, .5) + m.box(2.6, m["w"], .5, origin=(.2, 1, .5)) + m.cylinder(m["R"], 1.5, origin=(1.5, 1, 0))).chamfer(m["r"], lambda e: near(e.midpoint[2], .5) and near(e.midpoint[1], 1)), dict(R=.5, w=.3, r=.08)),
    "inplace-bent": (lambda m: lid(m).fillet(m["r"], top(1)), dict(a=2., h=.8, r=.1)),
    "inplace-bent-chamfer": (lambda m: lid(m).chamfer(m["r"], top(1)), dict(a=2., h=.8, r=.1)),
    "inplace-rim-tilted": (lambda m: (m.cylinder(m["R"], 1) - m.box(4, 4, 4, origin=(m["x"], -2, -1)).rotate(.2, axis=(0, 1, 0), origin=(.3, 0, 0))).fillet(m["r"], rim_only), dict(R=1., x=.3, r=.1)),
    "inplace-rim-axis": (lambda m: (m.cylinder(m["R"], 1) - m.box(4, 4, 4, origin=(m["x"], -2, -1))).fillet(m["r"], rim_only), dict(R=1., x=0., r=.1)),
    "inplace-rim-axis-chamfer": (lambda m: (m.cylinder(m["R"], 1) - m.box(4, 4, 4, origin=(m["x"], -2, -1))).chamfer(m["r"], rim_only), dict(R=1., x=0., r=.1)),
    "inplace-rim-hole": (lambda m: (m.cylinder(m["R"], 1) - m.cylinder(m["q"], 3, origin=(1, .1, -1))).unify().fillet(m["r"], rim_only), dict(R=1., q=.4, r=.1)),
    "inplace-pie": (lambda m: m.face(m.wire(m.line((0, -m["R"], 0), (0, 0, 0)), m.line((0, 0, 0), (m["R"], 0, 0)), m.arc(m["R"], 0, 1.5 * pi, (0, 0, 0)))).extrude(1).unify().chamfer(m["r"], rim_only), dict(R=1., r=.1)),
    "inplace-shared": (lambda m: m.box(m["a"], 1, 1).fragment(m.box(1, 1, 1, origin=(m["a"], 0, 0))).fillet(m["r"], lambda e: near(e.midpoint[1], 0) and near(e.midpoint[2], 1)), dict(a=1.2, r=.1)),
    # solids that share faces stay separate; the choice of parts by material
    "contact-pipe": (lambda m: m.fragment(m.cylinder(m["r"], m["L"], origin=(m["x"], .5, m["r"]), axis=(0, 1, 0)).sheet("side"), m.rect(4, 4)), dict(r=.5, L=3., x=2.)),
    "contact-then-chamfer": (lambda m: m.box(4, 4, m["h"], origin=(0, 0, -m["h"])).fragment(m.cylinder(m["r"], 3, origin=(2, .5, m["r"]), axis=(0, 1, 0))).chamfer(m["c"], lambda e: near(e.midpoint[0], 4) and near(e.midpoint[2], 0)), dict(r=.5, h=1., c=.3)),
    "contact-then-cut": (lambda m: (m.box(4, 4, 1, origin=(0, 0, -1)).fragment(m.cylinder(m["r"], 3, origin=(2, .5, m["r"]), axis=(0, 1, 0))) - m.cylinder(m["q"], 3, origin=(m["x"], 2, -2))), dict(r=.5, q=.4, x=3.2)),
    "butt-weld-V": (lambda m: m.collect(m.box(40, 60, 10), m.box(40, 60, 10, origin=(40 + m["b"], 0, 0))).butt_weld(lambda e: near(e.midpoint[0], 40) and near(e.midpoint[2], 10), "V", gap=m["b"], angle=m["w"]), dict(b=2., w=1.)),
    "contact-two-rods": (lambda m: m.fragment(m.cylinder(m["a"], 3), m.cylinder(m["b"], 2, origin=((m["a"] + m["b"]) * sc.cos(m["t"]), (m["a"] + m["b"]) * sc.sin(m["t"]), .5))), dict(a=1., b=.6, t=.4)),
    "contact-ball": (lambda m: m.fragment(m.sphere(m["r"], center=(m["x"], 2, m["r"])), m.box(4, 4, 1, origin=(0, 0, -1))), dict(r=.7, x=2.)),
    "assembly-cut": (lambda m: m.box(4, 4, m["h"]).fragment(m.cylinder(1, 1, origin=(2, 2, m["h"]))) - m.cylinder(m["r"], 5, origin=(m["x"], 2, -1)), dict(h=1., r=.3, x=2.1)),
    "assembly-fuse": (lambda m: m.box(4, 4, m["h"]).fragment(m.cylinder(1, 1, origin=(2, 2, m["h"]))).fuse(m.box(m["b"], .4, .6, origin=(2, 1.8, m["h"])), into=0), dict(h=1., b=1.6)),
    "assembly-cells": (lambda m: m.cells([m.box(4, 4, m["h"]), m.sphere(m["r"], (2, 2, m["h"])), m.cylinder(m["q"], 5, origin=(2.2, 2, -1))], {"steel": (0, (1, 2)), "rubber": (1, 2)}), dict(h=1., r=.8, q=.3)),
    # corners with a patch: four convex edges, one of five among them concave, four edges on a cylinder, a law along them; chamfers
    "corner-pyramid": (lambda m: spire(m).fillet(m["r"], apex_edges), dict(h=1., x=.1, r=.1)),
    "corner-pyramid-law": (lambda m: spire(m).fillet((m["r"], m["q"]), apex_edges, between=((0, 0, 0), (0, 0, m["h"]))), dict(h=1., x=.1, r=.1, q=.08)),
    "corner-pyramid-chamfer": (lambda m: spire(m).chamfer(m["r"], apex_edges), dict(h=1., x=.1, r=.1)),
    "corner-mixed": (lambda m: ridge(m).fillet(m["r"], ridge_edges), dict(h=.4, x=.1, r=.06)),
    "corner-mixed-chamfer": (lambda m: ridge(m).chamfer(m["r"], ridge_edges), dict(h=.4, x=.1, r=.06)),
    "chamfer-two": (lambda m: m.box(4, m["b"], 1).chamfer(m["r"], top(1), length2=m["c"], on=lambda f: abs(f.normal[2]) > .9), dict(b=3., r=.2, c=.1)),
    "chamfer-box": (lambda m: m.box(2, m["b"], 1).chamfer(m["r"]), dict(b=3., r=.2)),
    "chamfer-tee": (lambda m: (m.cylinder(1, 6, origin=(0, 0, -3)) + m.cylinder(m["R"], 3, axis=X, origin=(0, .1, 0))).chamfer(m["r"], lambda e: e.type not in ("line", "circle")), dict(R=.6, r=.1)),
    "chamfer-angle": (lambda m: (m.cylinder(1, 6, origin=(0, 0, -3)) + m.cylinder(.6, 3, axis=X)).chamfer(m["r"], lambda e: e.type not in ("line", "circle"), angle=m["w"], on=lambda f: f.type == "cylinder" and near(f.point[0]**2 + f.point[1]**2, 1)), dict(r=.1, w=.5)),
    "chamfer-tilted": (lambda m: (m.cylinder(1, 3, origin=(0, 0, -1)) - m.box(4, 4, 4, origin=(-2, -2, 1)).rotate(m["e"], axis=(1, 0, 0), origin=(0, 0, 1))).chamfer(m["r"], lambda e: e.midpoint[2] > .8 and e.point_at(0.)[2] > .8), dict(e=0., r=.2)),
    "draft-box": (lambda m: m.box(2, m["b"], 1).draft(m["w"], lambda f: abs(f.normal[2]) < .5, ((0, 0, m["z"]), (0, 0, 1))), dict(b=3., w=.1, z=.3)),
    "draft-crossing-ribs": (lambda m: crossing_ribs(m, m["w"], 1.), dict(w=.05, y=1.7)),
    "draft-crossing-ribs-0": (lambda m: crossing_ribs(m, m["w"], m["h"]), dict(w=0., y=1.7, h=.7)),
    "fillet-aerofoil-blunt": (lambda m: aerofoil_foot(m, .03, m["r"]), dict(t=.3, x=.1, r=.08)),
    "fillet-aerofoil-sharp": (lambda m: aerofoil_foot(m, 0., m["r"]), dict(t=.3, x=.1, r=.05)),
    "fillet-floor-above-corner": (lambda m: (m.box(80, 50, 20, origin=(-40, -25, 0)) - m.box(m["w"], 30, 20, origin=(-25, -15, 8))).fillet(m["c"], lambda e: abs(e.tangent[2]) > .9 and e.concave).fillet(m["R"], lambda e: e.concave and near(e.midpoint[2], 8)), dict(R=5., c=3., w=50.)),
    "fillet-min-angle": (lambda m: m.box(4, 3, m["h"]).fillet(m["r"], lambda e: abs(e.tangent[2]) > .9).fillet(m["q"], lambda e: e.midpoint[2] > .4, min_angle=.01), dict(h=1., r=.3, q=.1)),
    "fillet-after-hole": (lambda m: (m.box(8, 6, 1) + m.box(1, 6, 3, origin=(0, 0, 1)) - m.cylinder(m["q"], 6, origin=(m["x"], 3, -1))).fillet(m["r"], lambda e: near(e.midpoint[2], 1) and near(e.midpoint[0], 1)), dict(x=1.55, q=.3, r=.5)),
    "fillet-after-notch": (lambda m: (m.box(8, 6, 2) - m.box(3, m["b"], 3, origin=(6, m["y"], m["z"]))).fillet(m["r"], lambda e: near(e.midpoint[2], 2) and near(e.midpoint[0], 8)), dict(y=2.6, b=.8, z=1.6, r=.6)),
    "chamfer-after-boss": (lambda m: (m.box(8, 6, 1) + m.box(1, 6, 3, origin=(0, 0, 1)) + m.box(2, m["b"], 2.5, origin=(m["x"], 2, .5))).chamfer(m["r"], lambda e: near(e.midpoint[2], 1) and near(e.midpoint[0], 1)), dict(x=1.3, b=.8, r=.5)),
    "chamfer-two-distances": (lambda m: m.box(m["a"], 2, 1).chamfer({lambda e: near(e.midpoint[1], 0) and near(e.midpoint[2], 1): m["p"], lambda e: near(e.midpoint[0], 0) and near(e.midpoint[2], 1): m["q"]}), dict(a=3., p=.3, q=.2)),
    "draft-stepped-line": (lambda m: m.box(2, 3, 2, origin=(-1, -1.5, 0)).draft(m["w"], lambda f: abs(f.normal[2]) < .1, m.polyline([(-3, -3, .5), (m["x"], -3, .5), (.4, -3, m["z"]), (3, -3, m["z"])]).extrude((0, 6, 0)),
                                                                                direction=(0, 0, 1), other=m["v"]), dict(w=.1, v=.07, x=.1, z=.7)),
    "shell-opened-at-blend": (lambda m: m.box(4, m["b"], 2).fillet(m["r"], lambda e: near(e.midpoint[2], 1)).shell(m["t"], "ymin"), dict(b=3., r=.5, t=.1)),
    "fillet-radii-by-rule": (lambda m: m.box(4, 3, m["h"]).fillet({(lambda e: near(e.midpoint[0], 4) and near(e.midpoint[1], 3)): m["a"], (lambda e: e.midpoint[2] > 1.5 and near(e.midpoint[0], 4)): m["b"],
                                                                 (lambda e: e.midpoint[2] > 1.5 and near(e.midpoint[1], 3)): m["c"]}), dict(h=2., a=.3, b=.2, c=.1)),
    "fillet-tip-in-part": (lambda m: spire(m).fillet(m["r"], lambda e: apex_edges(e) and e.midpoint[0] < 0), dict(h=1., x=.1, r=.1)),
    "chamfer-tip-in-part": (lambda m: spire(m).chamfer(m["r"], lambda e: apex_edges(e) and e.midpoint[0] < 0), dict(h=1., x=.1, r=.1)),
    "draft-zero": (lambda m: m.box(2, m["b"], 1).fillet(m["r"], lambda e: near(e.midpoint[2], .5)).draft(m["w"], "xmax", ((0, 0, 0), (0, 0, 1))), dict(b=3., w=0., r=.4)),
    "draft-spline": (lambda m: m.face(m.wire(m.spline([(0, 0, 0), (1, m["h"], 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1).draft(m["w"], lambda f: abs(f.normal[2]) < .5, ((0, 0, .3), (0, 0, 1))), dict(h=.8, w=0.)),
    "fillet-var-corners": (lambda m: m.box(2, m["b"], 1).fillet((m["r"], m["q"]), between=((0, 0, 0), (0, m["b"], 0))), dict(b=3., r=.2, q=.3)),
    "fillet-var-mixed": (lambda m: step(m).fillet((m["r"], m["q"]), between=((0, 0, 0), (4, 0, 0))), dict(a=1.5, r=.2, q=.25)),
    "fillet-points": (lambda m: m.box(m["a"], 3, 1).fillet((m["r"], m["q"], .2), box_edge, between=((0, 0, 1), (m["x"], 0, 1), (m["a"], 0, 1))), dict(a=4., x=1.5, r=.1, q=.3)),
    "fillet-points-rim": (lambda m: m.cylinder(m["R"], 1).fillet((m["r"], m["q"], .15), top(1), between=[(m["R"] * cos(w), m["R"] * sin(w), 1) for w in (.3, 2.2, 4.4)]), dict(R=1., r=.1, q=.2)),
    "fillet-mixed": (lambda m: step(m).fillet(m["r"]), dict(a=1.5, r=.2)),
    "fillet-tip": (lambda m: tip(m).fillet(m["r"]), dict(w=.6, r=.1)),
    "chamfer": (lambda m: m.box(4, m["b"], 1).chamfer(m["r"], top(1)), dict(b=3., r=.2)),
    "fillet-pipe": (lambda m: (m.cylinder(1, 6, origin=(0, 0, -3)) + m.cylinder(m["R"], 3, axis=X)).fillet(m["r"], lambda e: e.type not in ("line", "circle")), dict(r=.2, R=.6)),
    "fillet-corners": (lambda m: (m.cone(2, m["a"], 2) - m.box(3, 6, 3, origin=(.5, -3, -.5))).fillet(m["r"], method="general"), dict(a=1., r=.15)),
    "fillet-rim": (lambda m: m.face(m.wire(m.arc(m["R"], 0, pi, (0, 0, 0)), m.line((-m["R"], 0, 0), (m["R"], 0, 0)))).extrude(1).fillet(m["r"], top(1), method="general"), dict(R=2., r=.2)),
    "fillet-nurbs-rim": (lambda m: m.face(m.wire(m.spline([(0, 0, 0), (1, m["h"], 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1).fillet(m["r"], top(1)), dict(r=.05, h=.8)),
    "fillet-nurbs-all": (lambda m: m.face(m.wire(m.spline([(0, 0, 0), (1, m["h"], 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1).fillet(m["r"]), dict(r=.05, h=.8)),
    "fillet-far-edge-step": (lambda m: (m.box(4, 3, 1) + m.box(2, 3, m["h"], origin=(0, 0, 1))).fillet(m["r"], lambda e: near(e.midpoint[0], 2) and near(e.midpoint[2], 1)), dict(r=.5, h=.3)),
    "fillet-far-edge-boss": (lambda m: (m.box(6, 6, 1) + m.cylinder(m["R"], m["h"], origin=(3, 3, 1))).fillet(m["r"], lambda e: e.type == "circle" and near(e.midpoint[2], 1)), dict(r=.5, h=.3, R=1.)),
    "fillet-rolls-over-edge": (lambda m: (m.box(6, 5, 1) + m.cylinder(m["R"], 1.5, origin=(3, m["b"], 1))).fillet(m["r"], lambda e: e.type == "circle" and near(e.midpoint[2], 1)), dict(r=.4, b=.8, R=.6)),
    "fillet-rolls-over-round-edge": (lambda m: (m.box(6, 5, 1).fillet(m["q"], lambda e: near(e.midpoint[1], 0) and near(e.midpoint[2], 1)) + m.cone(m["R"], .5, 1.5, origin=(3, m["b"], 1))).fillet(m["r"], lambda e: e.type == "circle" and near(e.midpoint[2], 1) and e.midpoint[1] > .15), dict(r=.4, b=.8, R=.6, q=.1)),
    "fillet-rolls-to-tip": (lambda m: (m.box(6, 5, 1) + m.cylinder(m["b"], 1.5, origin=(3, m["b"], 1))).fillet(m["r"], lambda e: e.type == "circle" and near(e.midpoint[2], 1)), dict(r=.4, b=.8)),
    "fillet-rim-behind-flat": (lambda m: (m.cylinder(m["R"], 1) - m.box(3, 6, 3, origin=(m["d"], -3, -1))).fillet(m["r"], lambda e: e.type == "circle" and near(e.midpoint[2], 1)), dict(R=1.2, r=.45, d=.95)),
    "fillet-inclined-hole-at-wall": (lambda m: (m.box(9, 5, 1) + m.box(1, 5, 3, origin=(0, 0, 1)) - m.cylinder(m["a"], 9, origin=(1.4 - .15 * 4, 2.5, 1 - 4), axis=(.15, .05, 1))).fillet(m["r"], lambda e: near(e.midpoint[0], 1) and near(e.midpoint[2], 1)), dict(r=.5, a=.2)),
    "fillet-over-chamfer": (lambda m: m.box(4, 3, 2).chamfer(m["c"], lambda e: near(e.midpoint[0], 4) and near(e.midpoint[2], 2)).fillet(m["r"], lambda e: e.midpoint[0] > 3.5 and near(e.midpoint[2], 2) and near(e.tangent[0], 0)), dict(r=1.2, c=.3)),
    "fillet-draft-root": (lambda m: (m.box(4, 4, 1, origin=(-2, -2, -1)) + drafted(m, m["a"])).fillet(m["r"], root), dict(r=.05, a=.2)),
    "fillet-draft-root-0": (lambda m: (m.box(4, 4, 1, origin=(-2, -2, -1)) + drafted(m, m["a"])).fillet(m["r"], root), dict(r=.05, a=0.)),
    "fillet-draft-rim": (lambda m: drafted(m, m["a"]).fillet(m["r"], lambda e: near(e.midpoint[2], 1) and near(e.point_at(0.)[2], 1)), dict(r=.05, a=.2)),
    "fillet-draft-rim-0": (lambda m: drafted(m, m["a"]).fillet(m["r"], lambda e: near(e.midpoint[2], 1) and near(e.point_at(0.)[2], 1)), dict(r=.05, a=0.)),
    "fillet-wing-root": (lambda m: (m.box(2, 1, .3, origin=(-.5, -.5, -.3)) + m.loft([profile(m, 1., 0, .07), profile(m, .8, 1, .07, .1), profile(m, m["c"], 3, .06, .4)])).fillet(m["r"], root), dict(r=.02, c=.5)),
    "fillet-variable": (lambda m: m.box(4, 3, 1).fillet((m["r"], m["q"]), box_edge, between=((0, 0, 1), (4, 0, 1))), dict(r=.1, q=.3)),
    "shell-cone-side": (lambda m: m.cone(m["R"], 0, 3).shell(m["t"], open=lambda f: f.type != "plane" and f.centroid[1] > 0), dict(R=1., t=.1)),
    "shell-box": (lambda m: (m.box(3, 2, 1) - m.cylinder(m["r"], 1, origin=(1.5, 1, 0))).shell(m["t"], open=lambda f: near(f.centroid[2], 1)), dict(r=.4, t=.1)),
    "offset-revolved": (lambda m: m.polygon([(1, 0, 0), (2, 0, 0), (1.5, 0, m["a"])]).revolve().offset(m["t"]), dict(a=1., t=.05)),
    "thicken-folded": (lambda m: m.polyline([(0, 0, 0), (m["a"], 0, 0), (2, 1, 0)]).extrude(1).thicken(m["t"]), dict(a=1.5, t=.1)),
    "thicken-narrow-channel": (lambda m: m.polyline([(0, 0, 0), (2, 0, 0), (2, m["h"], 0), (0, m["h"], 0)]).extrude(1).thicken(m["t"]), dict(h=.2, t=.25)),
    "offset-round-cone-to-tip": (lambda m: (m.box(20, 20, 10) + m.cone(5.5, m["r"], 8, origin=(10, 9, 10))).offset(-m["t"], joints="round"), dict(r=2.5, t=3.)),
    "thicken-bump": (lambda m: bump(m, m["h"]).thicken(m["t"]), dict(h=1., t=.1)),
    "thicken-rational": (lambda m: dome(m, m["h"]).thicken(m["t"], side="above"), dict(h=.5, t=.05)),
    "thicken-bump-hole": (lambda m: (bump(m, m["h"]) - m.cylinder(m["r"], 4, origin=(1.5, 1.4, -1))).thicken(.1), dict(h=1., r=.5)),
    "thicken-loft": (lambda m: m.loft([m.circle(1), m.circle(m["r"], (0, 0, 1)), m.circle(1, (0, 0, 3))], solid=False).thicken(m["t"]), dict(r=.7, t=.1)),
    "thicken-spline": (lambda m: m.spline([(0, 0, 0), (1, m["h"], 0), (2, 0, 0), (3, 1, 0)]).extrude(2).thicken(m["t"], side="below"), dict(h=.5, t=.1)),
    "thicken-cylinder-hole": (lambda m: (m.circle(1).extrude(3) - m.cylinder(m["r"], 2, origin=(0, 0, 1.5), axis=X)).thicken(m["t"], side="below"), dict(r=.5, t=.1)),
    "thicken-fold-above": (lambda m: fold(m).thicken(m["t"], side="above"), dict(h=.8, t=.1, b=2.)),
    "thicken-fold-below": (lambda m: fold(m).thicken(m["t"], side="below"), dict(h=.8, t=.1, b=2.)),
    "thicken-fold-mid": (lambda m: fold(m).thicken(m["t"]), dict(h=.8, t=.1, b=2.)),
    "offset-spline": (lambda m: m.face(m.spline([(0, 0, 0), (2, -.5, 0), (3, m["a"], 0), (1, 2, 0), (0, 1, 0)], closed=True)).extrude(1).offset(m["t"]), dict(a=1., t=.05)),
    "offset-prism": (lambda m: m.face(m.wire(m.spline([(0, 0, 0), (1, m["h"], 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1).offset(m["t"]), dict(h=.8, t=.05)),
    "shell-prism": (lambda m: m.face(m.wire(m.spline([(0, 0, 0), (1, m["h"], 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1).shell(m["t"], open=lambda f: near(f.centroid[2], 1), outward=True), dict(h=.8, t=.05)),
    "shell-wing": (lambda m: m.loft([profile(m, m["c"], 0, .07), profile(m, .8, 1, .07, .1), profile(m, .5, 3, .06, .4)]).shell(m["t"], open=lambda f: f.type == "plane"), dict(c=1., t=.001)),
    "wing-skin": (lambda m: m.loft([profile(m, m["c"], 0, .07, close=False), profile(m, .9, 1, m["a"], .1, False), profile(m, .6, 3, .06, .4, False)], solid=False).thicken(.003, side="below"), dict(a=.07, c=1.)),
    "curve-conics": (lambda m: m.wire(m.parabola(m["f"], -1, 2, (0, 0, 0))).extrude((0, 0, m["h"])), dict(f=.6, h=1.)),
    "curve-hyperbola": (lambda m: m.hyperbola(m["a"], m["b"], -.3, 1.5, (0, 0, 0)).extrude((0, .1, 1)), dict(a=1.2, b=.7)),
    "curve-helix": (lambda m: m.helix(m["r"], pitch=m["p"], turns=1.5, end_radius=m["e"]), dict(r=1., p=.4, e=.6)),
    "curve-approximate": (lambda m: m.approximate([(x / 5, m["h"] * sin(x / 4), .1 * x * m["b"]) for x in range(21)], n_control=8), dict(h=.5, b=.3)),
    "surface-approximate": (lambda m: m.approximate_surface([[(x / 5, y / 4 * m["b"], m["h"] * sin(x / 2) * sin(1 + y / 2)) for y in range(9)] for x in range(11)], n_control=(7, 6)), dict(h=.4, b=1.)),
    "surface-through": (lambda m: m.surface_through([[(x, y * m["b"], m["h"] * sin(x) * sin(1 + y)) for y in range(4)] for x in range(5)]), dict(h=.4, b=1.)),
    "coons": (lambda m: m.coons(m.arc(m["r"], 0, pi / 2, (0, 0, 0)), m.line((0, m["r"], 0), (0, 1, m["h"])), m.arc(1, 0, pi / 2, (0, 0, m["h"])), m.line((m["r"], 0, 0), (1, 0, m["h"]))), dict(r=1.4, h=2.)),
    "coons-3": (lambda m: m.coons(m.spline([(0, 0, 0), (1, m["a"], .2), (2, 0, 0)]), m.line((2, 0, 0), (1, 2, m["h"])), m.line((1, 2, m["h"]), (0, 0, 0))), dict(a=.3, h=.5)),
    "gordon": (lambda m: m.gordon([m.arc3((0, y, 0), (1, y, h), (2, y, 0)) for y, h in ((0, .1), (m["b"], m["h"]), (2, .2))], [m.line((0, 0, 0), (0, 2, 0)), m.line((2, 0, 0), (2, 2, 0))]), dict(h=.4, b=.9)),
    "fill-edges": (lambda m: m.fill(m.wire(m.spline([(0, 0, 0), (1, m["a"], .3), (2, 0, 0)]), m.line((2, 0, 0), (2, 2, m["b"])), m.arc3((2, 2, m["b"]), (1, 2.5, .5), (0, 2, 0)), m.line((0, 2, 0), (0, 0, 0)))), dict(a=.3, b=.2)),
    "fill-points": (lambda m: m.fill(m.polyline([(0, 0, 0), (2, 0, .3), (2, m["b"], 0), (0, 2, .3)], closed=True), points=[(1, 1, m["z"]), (.5, m["y"], .2)]), dict(b=2., z=.5, y=.6)),
    "fill-cap": (lambda m: m.arc(m["R"], -pi / 2, .9, (0, 0, 0), normal=(0, -1, 0)).revolve().fill_hole(), dict(R=1.1)),
    "fill-tangent": (lambda m: (m.circle(1).extrude(4) - m.cylinder(m["r"], 2, origin=(0, 0, 2), axis=X)).fill_hole(lambda e: .5 < e.midpoint[2] < 3.5), dict(r=.5)),
    "fill-curvature": (lambda m: (bump(m, m["h"]) - m.cylinder(m["r"], 4, origin=(1.5, 1.4, -1))).fill_hole(lambda e: .3 < e.midpoint[0] < 2.7 and .3 < e.midpoint[1] < 2.7, continuity=2), dict(h=1., r=.5)),
    "offset-vanishing-boss-rib": (lambda m: (m.box(20, 12, 6) + m.cylinder(1, 3, origin=(5, 6, 6)) + m.box(m["w"], 5, 4, origin=(12, 0, 6))).offset(-m["t"]), dict(w=2., t=1.2)),
    "offset-round-narrow-hole": (lambda m: (m.box(3, 2, 1) - m.cylinder(m["r"], 1, origin=(1.5, 1, 0))).offset(m["t"], joints="round"), dict(r=.1, t=.15)),
    "offset-ledge": (lambda m: (m.box(m["a"], 21, 20) + m.cylinder(10.5, 10, origin=(m["a"], 10.5, 0)) - m.box(8, 8, 20, origin=(4, 6, 6))).offset(m["t"]), dict(a=19., t=3.4)),
    "offset-round-box-hole": (lambda m: (m.box(3, 2, 1) - m.cylinder(m["r"], 1, origin=(1.5, 1, 0))).offset(m["t"], joints="round"), dict(r=.4, t=.1)),
    "offset-round-spline": (lambda m: m.face(m.wire(m.spline([(0, 0, 0), (1, m["h"], 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1).offset(m["t"], joints="round"), dict(h=.8, t=.1)),
    "offset-open-corner": (lambda m: m.polyhedron([(0, 0, 0), (2, 0, 0), (2, 1, 0), (0, 1, 0), (.9, .5, m["h"])], [[0, 1, 2, 3], [0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]]).offset(m["t"]), dict(h=1., t=.1)),
    "offset-slot-closes": (lambda m: (m.box(3, 2, 2) - m.box(m["w"], 2, 1, origin=(1, 0, 1))).offset(m["t"]), dict(w=.3, t=.2)),
    "offset-step-vanishes": (lambda m: (m.box(3, 2, 1) + m.box(1, 2, m["s"], origin=(0, 0, 1))).offset(-m["t"], joints="round"), dict(s=.1, t=.2)),
    "shell-by-face": (lambda m: m.box(3, 2, 1).shell({"zmin": m["b"], None: m["t"]}, open="zmax"), dict(b=.3, t=.1)),
    "thicken-tee": (lambda m: m.fragment([m.rect(2, 1), m.polygon([(m["x"], 0, 0), (m["x"], 1, 0), (1.2, 1, 1), (1.2, 0, 1)])]).thicken(m["t"]), dict(x=1., t=.1)),
    "draft-sphere": (lambda m: (m.sphere(m["r"]) & m.box(4, 4, .8, origin=(-2, -2, -.3))).draft(m["w"], lambda f: f.type != "plane", ((0, 0, m["z"]), (0, 0, 1))), dict(w=.1, r=1., z=.2)),
    "draft-torus": (lambda m: (m.torus(m["R"], .5) & m.box(8, 8, .4, origin=(-4, -4, -.1))).draft(m["w"], lambda f: f.type != "plane", ((0, 0, .1), (0, 0, 1))), dict(w=.1, R=2.)),
    "draft-oblique-plane": (lambda m: m.cylinder(m["r"], 2).draft(m["w"], lambda f: f.type != "plane", ((0, 0, 1), (m["s"], 0, 1)), direction=(0, 0, 1)), dict(w=.1, r=1., s=.3)),
    "draft-oblique-extrusion": (lambda m: m.face(m.spline([(0, 0, 0), (2, -.5, 0), (3, m["h"], 0), (1, 2, 0), (0, 1, 0)], closed=True)).extrude((m["x"], 0, 1)).draft(m["w"], lambda f: f.type == "nurbs", ((0, 0, .4), (0, 0, 1))), dict(w=.1, h=1., x=.2)),
    "draft-divided": (lambda m: m.box(2, m["w"], 1).fillet(m["r"], lambda e: near(e.midpoint[2], .5)).draft(m["a"], "xmax", ((0, 0, m["z"]), (0, 0, 1)), other=m["b"]), dict(w=3., r=.4, a=.1, b=0., z=.4)),
    "draft-parting": (lambda m: m.box(m["w"], 3, 2, origin=(-1, -1.5, 0)).draft(m["a"], lambda f: abs(f.normal[2]) < .5, parting_arch(m, m["R"], m["z"]), direction=(0, 0, 1), other=m["b"]), dict(w=2., R=3., a=0., b=.07, z=1.)),
    "draft-parting-whole": (lambda m: m.cylinder(m["r"], 2).draft(m["a"], lambda f: f.type != "plane", parting_arch(m, m["R"], m["z"]), direction=(m["x"], 0, 1)), dict(r=1., R=3., a=.1, x=.05, z=1.)),
    "draft-parting-sphere": (lambda m: (m.sphere(m["r"]) & m.box(4, 4, 1, origin=(-2, -2, -.5))).draft(m["a"], lambda f: f.type != "plane", parting_arch(m, m["R"], m["z"]), direction=(0, 0, 1), other=m["b"]), dict(r=1., R=3., a=.1, b=.07, z=.15)),
    "draft-parting-dome": (lambda m: (m.nurbs_face([[(2 * i - 2, 2 * j - 2, m["h"] - 1.6 * (1, -1, 1)[i] - 2 * (1, -1, 1)[j]) for j in range(3)] for i in range(3)], (2, 3)).extrude((0, 0, -9))
                            & m.box(9, 9, .6, origin=(-4, -4, .3))).draft(m["a"], lambda f: f.type == "nurbs", ((0, 0, m["z"]), (.1, 0, 1)), direction=(0, 0, 1), other=m["b"]), dict(h=1.5, a=.1, b=.07, z=.6)),
    "wire-offset-round": (lambda m: m.face(ell(m).offset_wire(m["d"])), dict(a=1.5, d=.3)),
    "wire-offset-sharp": (lambda m: m.face(ell(m), ell(m).offset_wire(-m["d"], "sharp")), dict(a=1.5, d=.3)),
    "wire-offset-spline": (lambda m: m.spline([(0, 0, 0), (2, -.5, 0), (3, m["a"], 0), (1, 2, 0), (0, 1, 0)], closed=True).offset_wire(-m["d"]), dict(a=1., d=.55)),
    "draft-blended": (lambda m: (m.box(6, 5, 1) + m.box(3, 2, 2, origin=(1.5, 1.5, 1))).fillet(m["r"], lambda e: near(e.midpoint[2], 1) and .5 < e.midpoint[0] < 5.5 and .5 < e.midpoint[1] < 4.5).draft(m["a"], lambda f: f.type == "plane" and 1.5 < f.centroid[2] < 2.9, ((0, 0, m["z"]), (0, 0, 1))), dict(r=.3, a=.08, z=1.4)),
    "blend-law-corners": (lambda m: m.box(m["a"], 4, 3).fillet([m["r"], .5, .3, .4], lambda e: near(e.midpoint[2], 3), between=[(0, 0, 3), (m["a"], 0, 3), (m["a"], 4, 3), (0, 4, 3)]), dict(a=5., r=.3)),
    "blend-joint-chamfer": (lambda m: m.polygon([(0, 0, 0), (2, 0, 0), (4, m["t"], 0), (4, 2, 0), (0, 2, 0)]).extrude(1).chamfer(m["d"], lambda e: near(e.point_at(0)[2], 1) and near(e.point_at(1)[2], 1) and e.midpoint[1] < .1, chain_angle=.05), dict(t=.04, d=.2)),
    "blend-sign-chamfer": (lambda m: m.loft([m.polygon([(0, 0, z), (2, y, z), (4.5, 0, z), (4.5, 3, z), (0, 3, z)]) for y, z in ((-m["a"], 0), (.4, 4))], ruled=True).chamfer(m["d"], lambda e: near(e.point_at(0)[0], 2) and near(e.point_at(1)[0], 2)), dict(a=.3, d=.2)),
    "blend-sign-fillet": (lambda m: m.loft([m.polygon([(0, 0, z), (2, y, z), (4.5, 0, z), (4.5, 3, z), (0, 3, z)]) for y, z in ((-m["a"], 0), (.4, 4))], ruled=True).fillet(m["d"], lambda e: near(e.point_at(0)[0], 2) and near(e.point_at(1)[0], 2)), dict(a=.3, d=.2)),
    "fillet-shared": (lambda m: m.box(6, 5, m["h"]).fragment(m.cylinder(m["R"], 2, origin=(3, 2.5, m["h"]))).fillet(m["r"], lambda e: e.type == "circle" and .5 < e.midpoint[2] < 1.5), dict(h=1., R=.8, r=.3)),
    "wire-corners": (lambda m: m.face(ell(m).fillet_corners(m["r"], lambda v: v.point[0] > 3).chamfer_corners(m["c"], lambda v: v.point[0] < .1, length2=.2)), dict(a=1.5, r=.3, c=.25)),
    "wire-ends": (lambda m: m.polyline([(0, 0, 0), (2, 0, 0), (2, m["a"], 0)]).trim(start=m["d"], end=m.line((0, .7, 0), (3, 1, 0))).extend(start=m["d"] * 2), dict(a=1.5, d=.3)),
}



def st_tee(m):
    """Plate with a web that gets thinner, both cut by an oblique plane."""
    s = m.box(4, 2, m["t"]) + m.polygon([(0, .9, 0), (0, 1.1, 0), (0, 1 + m["a"], 1), (0, 1 - m["a"], 1)]).extrude((4, 0, 0))
    return s - m.box(4, 4, 4, origin=(3.5, -1, -1)).rotate(m["w"], axis=(0, 1, 0), origin=(3.5, 0, 0))


def st_bend(m):
    r = m["r"]
    return m.wire(m.line((0, 0, 0), (2, 0, 0)), m.arc(r, -pi / 2, 0, (2, r, 0)), m.line((2 + r, r, 0), (2 + r, 2, 0))).extrude(1).thicken(m["t"])


def shell_feet(m):
    """Skin with a pad, and a stiffener with a foot as a second solid."""
    t, s, w = m["t"], m["s"], m["w"]
    a = m.box(4, 3, t) + m.box(1.5, 1, t + .06, origin=(1, .2, 0))
    b = m.box(4, m["f"], s, origin=(0, 2 - m["f"] / 2, t)) + m.box(4, w, .5, origin=(0, 2 - w / 2, t))
    return shell_model(m.collect([a, b])).shape


def shell_band(m):
    """Tube with a band that is thicker at the outside."""
    return shell_model(m.cylinder(1, 3) + m.cylinder(1 + m["d"], m["h"], origin=(0, 0, 1)) - m.cylinder(1 - m["t"], 5, origin=(0, 0, -1))).shape


C.update({
    "shell-feet": (shell_feet, dict(t=.06, s=.05, w=.07, f=.8)),
    "shell-band": (shell_band, dict(t=.06, d=.05, h=.9)),
    "shell-lap-links": (lambda m: shell_model(m.box(5, 3, m["t"]) + m.box(5, 3, m["u"], origin=(4, 0, m["t"])), joints="links").shape, dict(t=.1, u=.08)),
    "midsurface-tee": (lambda m: st.midsurface(st_tee(m)), dict(t=.2, a=.05, w=.2)),
    "midsurface-bend": (lambda m: st.midsurface(st_bend(m)), dict(t=.1, r=.4)),
    "midsurface-tray": (lambda m: st.midsurface(m.box(4, m["b"], 1).fillet(m["r"], lambda e: near(e.midpoint[2], .5)).shell(m["t"], open="zmax")), dict(b=3., r=.4, t=.1)),
    "midsurface-spline": (lambda m: st.midsurface(bump(m, m["h"]).thicken(m["t"], side="above")), dict(h=1., t=.1)),
    "midsurface-ring": (lambda m: st.midsurface(m.cylinder(1, 4) - m.cylinder(1 - m["t"], 4) + (m.cylinder(m["R"], .1, origin=(0, 0, 2)) - m.cylinder(.95, .1, origin=(0, 0, 2)))), dict(t=.1, R=1.5)),
    "panel-hat": (lambda m: st.stiffened_panel(m, m["L"], 8, .2, 2, kind="hat", h=m["h"], tw=.1, b=.8, tb=m["t"], f=.4, tf=.1, c=m["c"], runout=(m["a"], .4))["shape"], dict(L=10., h=1., t=.15, c=1.4, a=1.5)),
    "panel-shell": (lambda m: st.stiffened_panel(m, 10, m["W"], m["s"], [2, m["y"]], kind="Z", idealization="shell", h=m["h"], tw=.1, b=.8, tb=.15, f=m["f"], tf=.1, runout=(1.5, .4))["shape"], dict(W=8., s=.2, y=5., h=1., f=.7)),
    "rib-spar-grid": (lambda m: st.rib_spar_grid(m.loft([profile(m, 1, 0, .07), profile(m, m["c"], 3, .06, .2)], ruled=True), ribs=[((0, 0, m["z"]), (m["n"], 0, 1))], spars=[((m["x"], 0, 0), (1, 0, -.1))], holes=[(0, (.35, .015, 1.4), m["r"])]), dict(c=.6, z=1.4, n=.1, x=.65, r=.02)),
    "section-cut": (lambda m: (m.cylinder(1, 3) - m.sphere(m["r"], (.3, 0, 1.5))).section(((0, 0, m["z"]), (m["n"], 0, 1))), dict(r=.5, z=1.4, n=.2)),
})


def skins(m):
    """The faces of a prism with a curved side, each by itself, the lid at its own height."""
    a, h = m["a"], m["h"]
    arc = m.arc3((a, 0, 0), (a + .3, .5, 0), (a, 1, 0))
    base = m.wire(m.polyline([(a, 1, 0), (0, 1, 0), (0, 0, 0), (a, 0, 0)]), arc)
    return m.collect([m.face(base), m.face(base).translate(0, 0, h), m.polyline([(a, 1, 0), (0, 1, 0), (0, 0, 0), (a, 0, 0)]).extrude(1.), arc.extrude(1.)])


C["heal"] = (lambda m: skins(m).heal(.03), dict(a=2., h=1.))
C["heal-T"] = (lambda m: m.collect([m.box(m["a"], 1, 1), m.polygon([(0, 0, 1), (.7, 0, 1), (.7, 1, 1), (0, 1, 1)]), m.polyline([(.7, 0, 1), (.7, 0, 1 + m["h"]), (.7, 1, 1 + m["h"]), (.7, 1, 1)], closed=True).extrude((.2, 0, 0))]).heal(), dict(a=2., h=.5))


def reshaped_plate(m):
    """Plate with rounded corners, a rounded top and a hole; every number is a parameter."""
    s = m.box(m["a"], 6, m["h"]).fillet(.8, lambda e: e.type == "line" and abs(e.midpoint[2] - .5) < .1).fillet(m["r"], lambda e: e.midpoint[2] > .9)
    return s - m.cylinder(m["q"], m["h"], origin=(2, 2, 0))


def reshaped_shell(m):
    """Box without its lid, from single sheets."""
    a, h = m["a"], m["h"]
    return m.collect([m.rect(a, 3)] + [m.line(p, q).extrude((0, 0, h)) for p, q in (((0, 0, 0), (a, 0, 0)), ((a, 0, 0), (a, 3, 0)), ((a, 3, 0), (0, 3, 0)), ((0, 3, 0), (0, 0, 0)))]).rotate(.3, (1, 2, 1))


reshaped_ends = dict(faces=lambda f: f.type == "plane" and near(f.centroid[2], 0), to=lambda f: f.type == "plane" and f.normal[2] > .99)
reshaped_hole = lambda f: f.type == "cylinder" and abs(f.centroid[0] - 2) + abs(f.centroid[1] - 2) < 1
reshaped_blend = lambda f: f.type == "torus" or f.type == "cylinder" and not reshaped_hole(f) and f.centroid[2] > .6
C.update({
    "dimension-thickness": (lambda m: reshaped_plate(m).dimension(m["t"], **reshaped_ends), dict(a=8., h=1., r=.3, q=.6, t=1.4)),
    "dimension-both": (lambda m: reshaped_plate(m).dimension(m["t"], move="both", **reshaped_ends), dict(a=8., h=1., r=.3, q=.6, t=1.)),
    "dimension-radius": (lambda m: reshaped_plate(m).dimension(m["t"], reshaped_hole), dict(a=8., h=1., r=.3, q=.6, t=.6)),
    "dimension-blend": (lambda m: reshaped_plate(m).dimension(m["t"], reshaped_blend), dict(a=8., h=1., r=.3, q=.6, t=.2)),
    "dimension-position": (lambda m: reshaped_plate(m).dimension(m["t"], lambda f: f.type == "plane" and f.normal[0] < -.99, to=reshaped_hole), dict(a=8., h=1., r=.3, q=.6, t=3.)),
    "defeature-hole": (lambda m: reshaped_plate(m).defeature(reshaped_hole), dict(a=8., h=1., r=.3, q=.6)),
    "defeature-groove-accident": (lambda m: (m.box(4, m["b"], m["h"]) - m.box(.4, 9, .5, origin=(1.8, -1, .5))).defeature(lambda f: f.area < 1.2 and .1 < f.centroid[1] < 1.9), dict(b=2., h=1.)),      # the groove ends in the top face for these values only; for a larger h it is a tunnel
    "defeature-blend": (lambda m: reshaped_plate(m).defeature(reshaped_blend), dict(a=8., h=1., r=.3, q=.6)),
    "defeature-corner": (lambda m: m.box(m["a"], 3, 2).rotate(m["t"], (1, 2, 0)).fillet(m["r"], lambda e: e.type == "line").defeature(lambda f: f.type != "plane"), dict(a=4., t=.3, r=.3)),
    "heal-holes": (lambda m: reshaped_shell(m).heal(holes=True), dict(a=4., h=2.)),
    "heal-holes-smooth": (lambda m: m.arc(m["r"], -pi / 2, m["t"], (0, 0, 0), normal=(0, -1, 0)).revolve().heal(holes="smooth"), dict(r=1., t=.6)),
    "heal-trim": (lambda m: m.collect([m.rect(m["a"] + 2, 5, origin=(-1, -1, z)) for z in (0, m["h"])]
                                      + [m.rect(5, 4, normal=X, xdir=Y, origin=(x, -1, -1)) for x in (0, m["a"])] + [m.rect(m["a"] + 2, 4, normal=Y, xdir=X, origin=(-1, y, 3)) for y in (0, 3)]).heal(trim=True), dict(a=4., h=2.)),
    "heal-small": (lambda m: reshaped_plate(m).heal(small=2.), dict(a=8., h=1., r=.3, q=.6)),
})


class Apart:
    """Distance of two shapes in the place of the mass properties."""

    def __init__(self, d):
        self.d = d

    def _props(self):
        g = np.zeros((10, len(self.d.gradient)))
        g[0] = self.d.gradient
        return np.r_[self.d.value, np.zeros(9)], g

    def rebuild(self, **p):
        return Apart(self.d.rebuild(**p))


def apart(f):
    def case(m):
        a, b = f(m)
        return Apart(a.distance(b))
    return case


C.update({
    "distance-face-face": (apart(lambda m: (m.sphere(m["r"]), m.torus(m["R"], .4, center=(3, .5, m["z"])))), dict(r=.8, R=1.2, z=2.)),
    "distance-face-edge": (apart(lambda m: (m.box(1, 1, m["h"]).rotate(m["t"], (1, .3, 0)), m.sphere(m["r"], (3, .5, .5)))), dict(h=1., r=.6, t=.3)),
    "distance-edge-edge": (apart(lambda m: (m.box(m["a"], 1, 1), m.box(1, 1, m["h"], origin=(2.5, .2, 1.4)).rotate(m["t"], (1, 1, .2)))), dict(a=1., h=2., t=.7)),
    "distance-vertex-face": (apart(lambda m: (m.cone(1, 0, m["h"]).rotate(m["t"], X), bump(m, m["b"]).translate(-1.5, -2.5, 4 + .1 * m["b"]))), dict(h=2., t=.2, b=-1.)),
    "distance-vertex-vertex": (apart(lambda m: (m.box(m["a"], m["b"], 1), m.box(1, 1, 1, origin=(3, 3, 2 * m["a"])))), dict(a=1., b=1.2)),
    "distance-spline-fillet": (apart(lambda m: ((m.cylinder(1, 6, origin=(0, 0, -3)) + m.cylinder(.6, 3, axis=X)).fillet(m["r"], lambda e: e.type not in ("line", "circle")), m.sphere(m["q"], (1.6, 0.2, 1.5)))), dict(r=.3, q=.2)),
    "distance-intersection-edge": (apart(lambda m: (m.cylinder(1, 6, origin=(0, 0, -3)) - m.cylinder(m["r"], 6, origin=(-3, 0, 0), axis=X), m.point((1.4, .2, m["z"])))), dict(r=.6, z=.1)),
    "distance-loft-wire": (apart(lambda m: (m.loft([profile(m, 1, 0, .07), profile(m, .8, 1, .07, m["x"]), profile(m, m["c"], 3, .06, .4)]), m.spline([(0, .5, 1), (.5, m["y"], 1.4), (1, .5, 2)]))), dict(c=.5, x=.1, y=.3)),
    "distance-parallel": (apart(lambda m: (m.box(1, 1, m["h"]), m.box(2, 2, 1, origin=(-.5, -.5, m["h"] + m["g"])))), dict(h=1., g=.3)),
    "distance-coaxial": (apart(lambda m: (m.cylinder(1, 4) - m.cylinder(m["R"], 4), m.cylinder(m["r"], 4))), dict(R=.8, r=.5)),
})


class TriangulatedVolume:
    """Volume within the display triangles in the place of the mass properties; a rebuilt shape is triangulated again.
    For edges that are divided at the same fractions after a small change: lines and circles."""

    def __init__(self, s, d):
        self.s, self.d = s, d

    def _props(self):
        F = self.s.tessellate(self.d)
        X, (a, b, c) = F.nodes, F.triangles.T
        g = np.zeros_like(X)
        for i, j, k in ((a, b, c), (b, c, a), (c, a, b)):
            np.add.at(g, i, np.cross(X[j], X[k]) / 6)
        return np.r_[np.einsum("ij,ij->", X[a], np.cross(X[b], X[c])) / 6, np.zeros(9)], np.vstack([F.mesh.vjp(g), np.zeros((9, len(F.mesh.names)))])

    def rebuild(self, **p):
        return TriangulatedVolume(self.s.rebuild(**p), self.d)


C.update({
    "triangles-plate": (lambda m: TriangulatedVolume(m.box(m["a"], 3, m["h"]) - m.cylinder(m["r"], m["h"], origin=(1.5, 1.5, 0)), .013), dict(a=3., h=.5, r=1.)),
    "triangles-shaft": (lambda m: TriangulatedVolume(m.cylinder(m["r"], 2) + m.cone(m["r"], m["q"], m["h"], origin=(0, 0, 2)) - m.cylinder(.3, 9, origin=(0, 0, -1)), .013), dict(r=1., q=.6, h=1.)),
    "triangles-cone": (lambda m: TriangulatedVolume(m.cone(m["r"], 0, m["h"]), .013), dict(r=1., h=2.)),
})


class Seen:
    """End points of the visible and hidden curves of a projection in place of the measures of a shape."""

    def __init__(self, p):
        self.p = p

    def _props(self):
        c = [q for q in self.p.curves if not q.covered]
        x, g = np.concatenate([q.point_at([0, 1]) for q in c]).ravel(), np.concatenate([q.gradient_at([0, 1]) for q in c])
        return np.r_[1.0, 0, 0, 0, x], np.concatenate([np.zeros((4, g.shape[2])), g.reshape(-1, g.shape[2])])

    def rebuild(self, **p):
        return Seen(self.p.rebuild(**p))


C.update({
    "thread-shaft": (lambda m: (m.cylinder(m["r"], 12) + m.cylinder(8, 3, origin=(0, 0, 12))).thread(lambda f: f.type == "cylinder" and f.centroid[2] < 12, pitch=m["P"], length=m["l"], real=True), dict(r=5., P=1.5, l=6.2)),
    "thread-hole": (lambda m: m.box(16, 16, 9).hole(m["r"], (8, 8, 9), depth=8).thread(lambda f: f.type == "cylinder", pitch=m["P"], length=5, runout=m["o"], profile=(.6, 1., .3), left=True, real=True), dict(r=4., P=1.5, o=1.3)),
    "thread-mark": (lambda m: m.cylinder(m["r"], 12).thread("side", pitch=1, length=m["l"], start=(0, 0, 12), chamfer=m["c"]).sheet("thread"), dict(r=5., l=6.2, c=.7)),
})
side_of = lambda x, z: lambda e: near(e.midpoint[0], x) and near(e.midpoint[2], z)
C.update({
    "flange-plate": (lambda m: m.box(9, 5, m["t"]).flange(lambda e: near(e.midpoint[0], 9) and e.midpoint[2] > .25, m["h"], m["r"], m["a"], inside=True, trim=(m["c"], 1.), relief=(.3, m["d"])), dict(t=.3, h=3., r=.4, a=1.3, c=.8, d=.5)),
    "flange-tray": (lambda m: m.box(9, 5, m["t"]).flange("zmax", 2., m["r"], inside=True, gap=m["g"]).flange("tip", 1., .3, gap=m["g"]), dict(t=.2, r=.3, g=.1)),
    "flange-sheet": (lambda m: m.rect(m["L"], 5).flange(None, m["h"], .4, -m["a"], gap=m["g"]), dict(L=9., h=2., a=1.4, g=.1)),
    "flange-metal-gap": (lambda m: m.rect(m["L"], 5).flange(None, m["h"], .4, m["a"], gap=m["g"], thickness=m["t"]).thicken(m["t"]), dict(L=9., h=2., a=1.4, g=.1, t=.2)),
    "flange-trim-corner": (lambda m: m.box(9, 5, m["t"]).flange("zmax", 2., m["r"], trim=(m["b"], 0.), gap=m["g"]), dict(t=.2, r=.3, g=.1, b=1.)),
    "unfold-tray": (lambda m: m.box(9, 5, m["t"]).flange("zmax", 2., m["r"], m["a"], inside=True, gap=m["g"], relief=(.6, .6)).unfold(m["k"]), dict(t=.2, r=.3, g=.1, a=1.5, k=.4)),
    "unfold-hole": (lambda m: (m.box(9, 5, .3).flange(side_of(9, .3), 3, m["r"]) - m.cylinder(m["q"], 9, origin=(9.2, 2.5, -4))).unfold(.4), dict(r=.4, q=.9)),
    "joggle-plate": (lambda m: m.box(9, 5, .3).joggle((0, 0, m["d"]), m["l"], m["r"], (m["x"], 0, 0), X), dict(d=.4, l=1.5, r=.5, x=3.)),
    "joggle-unfold": (lambda m: m.rect(9, 5).joggle((0, 0, m["d"]), m["l"], m["r"], (3, 0, 0), X).unfold(.3, m["t"]), dict(d=.4, l=1.5, r=.5, t=.2)),
})
C.update({
    "keyway-shaft": (lambda m: m.cylinder(m["r"], m["h"]).keyway("side", m["l"], (0, 0, m["z"])), dict(r=20., h=80., l=40., z=35.)),
    "keyway-hub": (lambda m: (m.cylinder(35, m["h"]) - m.cylinder(m["r"], m["h"]).tag("bore")).keyway("bore", width=m["b"], depth=3, direction=(.3, 1, 0)), dict(r=20., h=40., b=11.)),
    "ring-groove": (lambda m: (m.cylinder(35, 40) - m.cylinder(m["r"], 40).tag("bore")).ring_groove("bore", (0, 0, m["z"]), width=m["b"], depth=m["d"]), dict(r=20., z=11., b=2., d=1.3)),
    "oring-shaft": (lambda m: m.cylinder(m["r"], 40).oring_groove("side", "AS568-213", (0, 0, m["z"]), clearance=m["c"]), dict(r=15., z=11., c=.1)),
    "oring-bore": (lambda m: (m.cylinder(35, 40) - m.cylinder(m["r"], 40).tag("bore")).oring_groove("bore", "AS568-129", (0, 0, m["z"])), dict(r=20., z=11.)),
    "oring-face": (lambda m: m.box(80, 80, m["h"]).oring_groove("zmax", "AS568-128", (40, m["y"], 8)), dict(h=8., y=37.)),
    **{f"undercut-{k}": (lambda m, k=k: (m.cylinder(m["r"], 50) + m.cylinder(30, m["h"], origin=(0, 0, -m["h"]))).undercut(lambda e: e.concave, k), dict(r=20., h=15.)) for k in "EF"},
    "undercut-bore": (lambda m: (m.cylinder(40, 30) - m.cylinder(m["r"], 40, origin=(0, 0, m["z"]))).undercut(lambda e: e.concave), dict(r=20., z=10.)),
    **{f"center-hole-{k}": (lambda m, k=k: m.cylinder(m["r"], m["h"]).center_hole(k + "2.5", (m["x"], 0, m["h"])), dict(r=10., h=30., x=1.2)) for k in "ABR"},
    **{f"involute-spline-{'hub' if i else 'shaft'}": (lambda m, i=i: m.involute_spline(teeth=14, module=m["m"], diameter=m["d"], internal=i, allowance=m["a"]).extrude(m["h"]), dict(m=2., d=30.3, a=.05, h=9.)) for i in (False, True)},
    "involute-spline-few-teeth": (lambda m: m.involute_spline(teeth=7, module=m["m"], diameter=m["d"]).extrude(5), dict(m=2., d=16.4)),
    "fillet-weld-corners": (lambda m: _tee(m).fillet_weld(throat=m["a"]), dict(L=60., a=4., t=8.)),
    "fillet-weld-pieces": (lambda m: _tee(m, 100.).fillet_weld(lambda e: abs(e.tangent[0]) > .9, leg=m["a"], length=m["l"], pitch=m["p"], at=(m["x"], 0, 10)), dict(L=79., a=4., t=8., l=12., p=25., x=33.)),
    "fillet-weld-skew": (lambda m: _skew(m).fillet_weld(throat=m["a"]), dict(q=.3, a=4.)),
    "fillet-weld-tube": (lambda m: m.collect(m.box(80, 80, 10, origin=(-40, -40, -10)), m.cylinder(m["r"], 40) - m.cylinder(15, 40)).fillet_weld(lambda e: (e.midpoint[0]**2 + e.midpoint[1]**2)**.5 > 17, throat=m["a"], length=m["l"], pitch=30, at=(1, m["y"], 0)),
                         dict(r=20., a=3., l=11., y=.7)),
    "fillet-weld-leaning-web": (lambda m: m.collect(m.box(10, 60, 100, origin=(-10, -30, -60)), m.polygon([(0, -m["t"] / 2, 0), (40, -m["t"] / 2, m["s"]), (40, -m["t"] / 2, 30), (0, -m["t"] / 2, 30)]).extrude((0, m["t"], 0)))
                                .fillet_weld(lambda e: near(e.midpoint[0], 0), throat=m["a"]), dict(t=8., s=12., a=4.)),
    "fillet-weld-wide-plate": (lambda m: m.collect(m.box(100, m["t"], 40), m.box(m["L"], 40, 6, origin=(20, -16, 40))).fillet_weld(lambda e: abs(e.tangent[0]) > .9, throat=m["a"]), dict(t=8., L=60., a=3.)),
    "fillet-weld-saddle": (lambda m: _stub(m).fillet_weld(leg=m["z"]), dict(r=15., z=3.)),
    **{f"butt-weld-{k}": (lambda m, k=k, w=w: m.collect(m.box(40, m["w"], m["t"]), m.box(40, m["w"], m["t"], origin=(40 + m["g"], 0, 0))).butt_weld(lambda e: near(e.midpoint[0], 40) and near(e.midpoint[2], m["t"].value), k, angle=m["q"], root=m["c"], gap=m["g"] + m["u"], **w),
                          dict(w=20., t=10., g=2., q=.9, c=1.5, u=.4)) for k, w in (("V", {}), ("X", {}), ("HV", dict(towards=X)))},
    "butt-weld-tube": (lambda m: m.collect(*[m.cylinder(m["r"], 40, origin=(x, 0, 0), axis=X) - m.cylinder(15, 40, origin=(x, 0, 0), axis=X) for x in (0, 40)]).butt_weld(lambda e: near(e.midpoint[0], 40) and near((e.midpoint[1]**2 + e.midpoint[2]**2)**.5, m["r"].value)),
                       dict(r=20.)),
    "weld-line": (lambda m: _tee(m).sheet("zmax").weld_line(lambda e: near(e.midpoint[2], 50), throat=3, length=m["l"], pitch=m["p"]), dict(L=60., t=8., l=6., p=22.)),
    "bolt-circle": (lambda m: m.cylinder(55, m["h"]).bolt_circle(5, m["R"], m["d"], (0, 0, m["h"]), start=m["a"], counterbore=(18, 4)), dict(h=10., R=40., d=11., a=.3)),
})
C.update({
    "section-plane": (lambda m: (m.box(4, 3, 2) - m.cylinder(m["r"], 2, origin=(2, 1.5, 0))).section(((0, 0, m["z"]), (sc.sin(m["t"]), .1, sc.cos(m["t"])))), dict(r=.6, z=1.1, t=.05)),
    "section-torus": (lambda m: (m.torus(m["R"], .5) + m.sphere(1.2)).section(((0, m["y"], 0), (.1, 1, .2))), dict(R=2., y=.3)),
    "section-wire": (lambda m: m.arc(m["r"], 0, 2, (0, 0, 0)).extrude((0, m["a"], 3)).section(((0, 0, m["z"]), (0, .2, 1))), dict(r=1., a=.4, z=1.)),
    "project-drilled": (lambda m: Seen((m.box(m["a"], 3, m["b"]) - m.cylinder(m["r"], 9, origin=(2, 1.5, -2))).project((-1, m["d"], -.7))), dict(a=4., b=1.5, r=.5, d=.8)),
    "project-torus": (lambda m: Seen(m.torus(m["R"], m["r"]).project((0, 1, -m["d"]), perspective=m["f"])), dict(R=2., r=.5, d=.35, f=12.)),
    "project-pipes": (lambda m: Seen((m.cylinder(1, 4, origin=(0, 0, -2)) + m.cylinder(m["r"], 4, origin=(-2, 0, 0), axis=X)).project((m["d"], 1, -.4))), dict(r=.6, d=.3)),
    "project-vase": (lambda m: Seen(m.spline([(1, 0, 0), (m["a"], 0, .8), (.7, 0, 1.7), (.9, 0, 2.6)]).revolve().project((-1, .2, -m["d"]))), dict(a=1.4, d=.5)),
})


def swayed(X):
    """A displacement that changes the volume."""
    x, y, z = X.T
    return np.c_[.05 * np.sin(z + .3 * y), .06 * np.cos(x - .2 * z), .04 * x * x - .03 * y * z]


C.update({
    "deformed-drilled": (lambda m: (m.rect(2, m["b"]) - m.disk(m["r"], (1, 1, 0))).deformed(swayed, scale=m["s"]), dict(b=2., r=.4, s=1.5)),
    "deformed-cone-tip": (lambda m: m.cone(m["r"], 0, m["h"]).deformed(swayed), dict(r=.6, h=1.)),
    "deformed-tip-linear": (lambda m: (m.cone(m["r"], 0, 1) - m.box(1, 1, m["h"])).deformed(lambda X: X * [.2, -.1, .3], scale=m["s"]), dict(r=.6, h=.4, s=1.1)),
    "deformed-ball-torus": (lambda m: (m.sphere(m["r"]) + m.torus(1.5, m["q"], center=(0, 0, .3))).deformed(swayed), dict(r=.6, q=.3)),
    "deformed-fillet": (lambda m: m.box(1, 1, m["h"]).fillet(m["r"], lambda e: abs(e.point_at(.5)[2] - .5) < .1).deformed(swayed, scale=.5 * m["h"]), dict(h=1., r=.2)),
    "deformed-linear": (lambda m: (m.box(2, 2, m["t"]) - m.cone(m["r"], .3, 1, origin=(1, 1, -.1))).deformed(lambda X: X @ np.array([[.1, .2, 0], [0, -.1, .1], [.05, 0, .2]]), scale=m["s"]), dict(t=.5, r=.5, s=1.2)),
    "deformed-rigid": (lambda m: (m.cylinder(m["r"], m["h"]) + m.sphere(m["r"])).deformed(lambda X: X @ np.array([[-1., 1, 0], [-1, -1, 0], [0, 0, 0]]) + 1), dict(r=.5, h=1.)),
})

def freed(s, counts, moves, **kw):
    return s.free_form(s.control_points(counts, **kw), moves)


C.update({
    # the box follows the shape; displacements as expressions
    "freeform-drilled": (lambda m: freed(m.box(m["L"], 2, 1) - m.cylinder(m["r"], 3, origin=(1.5, 1, -1)), (3, 2, 2), {(1, 0, 1): (0, m["a"], .3), (2, 1, 0): (.2, 0, m["a"]**2)}), dict(L=4., r=.4, a=.3)),
    "freeform-ball": (lambda m: freed(m.sphere(m["r"]), (2, 3, 3), {(1, 1, 1): (m["a"], .1, 0), (0, 2, 0): (.1, 0, m["a"])}), dict(r=1.2, a=.4)),
    # box given by expressions, turned; and a part of a sheet with fixed sides
    "freeform-box": (lambda m: freed(m.cylinder(.6, m["h"]), (2, 2, 4), {(1, 0, 2): (.3, 0, .2), (0, 1, 3): (0, m["w"] / 9, 0)}, origin=(-2, -2, -m["d"]), size=(m["w"], 5, 4), xdir=(cos(.2), sin(.2), m["d"]), normal=(0, 0, 1)),
                     dict(h=2., w=5., d=.2)),
    "freeform-fixed": (lambda m: freed(m.rect(6, m["b"]), (6, 1, 1), {(2, 0, 0): (0, 0, m["a"]), (3, 0, 0): (.1, .2, m["a"])}, degree=3, origin=(m["x"], 0, 0), size=(4, 1, 1), fixed=("xmin", "xmax")), dict(b=1., a=.4, x=1.)),
})


class SplinePatches:
    """Mass properties of the faces from their spline patches and trimmed quadrature, for run(): the derivatives of the patches, the outlines and the elements."""

    def __init__(self, shape, n=4, degree=20):
        self.shape, self.n, self.degree = shape, n, degree

    def _props(self):
        v, d = np.zeros(10), 0
        for f in splines(self.shape):
            a, b = f.measure(self.degree, *f.grid(self.n))
            d = d + np.r_[b[:1], b[1:4] * a[0] + np.outer(a[1:4], b[0]), b[4:]]
            v += np.r_[a[0], a[1:4] * a[0], a[4:]]
        d[1:4] = (d[1:4] - np.outer(v[1:4], d[0]) / v[0]) / v[0]
        v[1:4] /= v[0]
        return v, d

    def rebuild(self, **k):
        return SplinePatches(self.shape.rebuild(**k), self.n, self.degree)


C.update({
    "splineface-drilled-tube": (lambda m: SplinePatches(m.circle(m["r"]).extrude((0, 0, m["h"])) - m.cylinder(m["a"], 3, origin=(0, 0, m["h"] / 2), axis=(1, .3, 0))), dict(r=1., h=2., a=.4)),
    "splineface-ball-torus": (lambda m: SplinePatches(m.sphere(m["r"]) + m.torus(1.5, m["q"], center=(0, 0, .3)), 8), dict(r=1.4, q=.3)),
    "splineface-cone": (lambda m: SplinePatches(m.cone(m["r"], .3, 2) - m.box(1, m["b"], 1, origin=(.2, -.3, 1.5)), 8), dict(r=1., b=.5)),
    "splineface-bump": (lambda m: SplinePatches(bump(m, m["h"]) - m.cylinder(m["r"], 6, origin=(1.4, 1.5, -3)), 6), dict(h=.8, r=.6)),
    "splineface-dome": (lambda m: SplinePatches(dome(m, m["h"]), 8), dict(h=.7)),
    "splineface-offset": (lambda m: SplinePatches(bump(m, .5).thicken(m["d"])), dict(d=.1)),
    "splineface-tee": (lambda m: SplinePatches(m.rect(m["b"], 2).fragment(m.rect(m["b"], m["h"], origin=(0, m["y"], 0), normal=(0, -1, 0)))), dict(b=3., h=.5, y=.8)),
})


class SplineFewerPoints(SplinePatches):
    """The same from the rules with fewer points: the points stay, their weights have the derivatives."""

    def _props(self):
        v, d = np.zeros(10), 0
        I, J = np.triu_indices(3)
        for f in splines(self.shape):
            q = f.trimmed_quadrature(self.degree, *f.grid(self.n), fewer=True)
            X, dX = f.evaluate(q.points, 1, True)
            N = np.cross(X[:, 1], X[:, 2])
            dN = np.cross(dX[:, 1], X[:, 2, :, None], axis=1) + np.cross(X[:, 1, :, None], dX[:, 2], axis=1)
            A = np.linalg.norm(N, axis=1)
            dA = np.einsum("ni,nip->np", N, dN) / A[:, None]
            x, dx = X[:, 0], dX[:, 0]
            g = np.c_[np.ones(len(x)), x, x[:, I] * x[:, J]]
            dg = np.concatenate([0 * dx[:, :1], dx, dx[:, I] * x[:, J, None] + x[:, I, None] * dx[:, J]], 1)
            v += q.integrate(A[:, None] * g)
            d = d + q.derivative(dA[:, None] * g[:, :, None] + A[:, None, None] * dg, F=A[:, None] * g)
        v[1:4] /= v[0]
        d[1:4] = (d[1:4] - np.outer(v[1:4], d[0])) / v[0]
        return v, d

    def rebuild(self, **k):
        return SplineFewerPoints(self.shape.rebuild(**k), self.n, self.degree)


C.update({
    "splinefewer-drilled-tube": (lambda m: SplineFewerPoints(m.circle(m["r"]).extrude((0, 0, m["h"])) - m.cylinder(m["a"], 3, origin=(0, 0, m["h"] / 2), axis=(1, .3, 0)), 6, 14), dict(r=1., h=2., a=.4)),
    "splinefewer-plate": (lambda m: SplineFewerPoints(m.rect(m["b"], 2) - m.disk(m["r"], (m["x"], 1, 0)), 5, 4), dict(b=3., x=1.2, r=.5)),
    "splinefewer-bump": (lambda m: SplineFewerPoints(bump(m, m["h"]) - m.cylinder(m["r"], 6, origin=(1.4, 1.5, -3)), 6, 14), dict(h=.8, r=.6)),
})


class MeasuredNumbers:
    """Any numbers in the place of the measures of a shape. f(m) gives a list of expressions, or their values and derivatives; a rebuild calls it with a new model, from the first shape on."""

    def __init__(self, f, m):
        self.f, self.p = f, {k: float(m[k]) for k in m.names}
        x = f(m)
        self.x, self.d = x if isinstance(x, tuple) else st._grad(m, x)

    def _props(self):
        return np.r_[1.0, 0, 0, 0, self.x], np.vstack([np.zeros((4, len(self.p))), self.d])

    def rebuild(self, **k):
        return MeasuredNumbers(self.f, sc.Model(**{**self.p, **k}))


def drilled_block(m):
    return m.box(m["L"], 40, 12).hole(m["d"] / 2, (m["x"], 20, 12), counterbore=(m["d"], 5)).chamfer(m["c"], lambda e: abs(e.point_at(.5)[0]) + abs(e.point_at(.5)[2]) < 1e-6)


def drawn_numbers(m):
    """Dimensions of a front and a top view."""
    s = drilled_block(m)
    v = sc.Drawing(s).standard().views
    h, c = holes(s)[0], chamfers(s)[0]
    chain = v["top"].chain([(0, 20, 12), h, (m["L"], 20, 12)])
    dims = [*chain, v["front"].linear((0, 0, 0), (m["L"], 0, 12), along=None)]
    x, d = st._grad(m, [h.diameter, *h.counterbore, c.size])
    return np.r_[[q.value for q in dims], x], np.vstack([[q.gradient for q in dims], d])


def annotated_numbers(m):
    s = drilled_block(m)
    p = Pmi(s).size(holes(s)[0]).distance("xmin", "xmax").distance("xmax", holes(s)[0])
    w = m.polygon([(0, 0, 0), (m["L"], 0, 0), (0, 0, m["d"])]).extrude((0, 9, 0))
    p = [i.value for i in p.items]
    return p + [Pmi(w).angle(lambda f: f.normal[0] > .01 and f.normal[2] > .01, lambda f: f.normal[2] < -.99).items[0].value]


def expression_numbers(m):
    """Model.gradient of expressions, one of them measured on a shape."""
    top = max((m.disk(m["r"]) - m.rect(4, 8, origin=(m["d"], -4, 0))).vertices, key=lambda v: v.point[1] + v.point[0])
    x = [m["r"] / m["d"], sc.hypot(m["r"], m["d"]) * sc.exp(m["d"]), top.expr[1]]
    return [float(q) for q in x], m.gradient(x)


def single_edge_numbers(m):
    """Edge.measure and Face.measure: an intersection curve, an arc of a spline, and a curved face."""
    s = m.cylinder(m["r"], 3) - m.cylinder(m["d"], 4, origin=(-2, 0, 1.5), axis=X)
    e = max((q for q in s.edges if q.type == "intersection"), key=lambda q: (round(q.centroid[0], 6), round(q.centroid[1], 6)))
    w = m.spline([(0, 0, 0), (1, m["r"], 0), (3, m["d"], 1)]).edges[0]
    f = max((q for q in s.faces if q.type == "cylinder"), key=lambda q: round(q.area, 6) + 1e-3 * round(q.centroid[1], 6))
    q = [p.measure() for p in (e, w, f)]
    return np.concatenate([np.r_[p["measure"], p["centroid"]] for p in q]), np.concatenate([np.vstack([p["d_measure"], p["d_centroid"]]) for p in q])


def pinned_plates(m):
    """A slanted plate on another one, turned about a pin, with a second pin in it."""
    a = m.box(60, 40, m["t"]).hole(m["d"] / 2, (15, 20, m["t"]))
    b = m.box(50, 30, m["t"]).hole(m["d"] / 2, (10, 15, m["t"])).hole(m["d"] / 2, (m["x"], 15, m["t"]))
    wall = lambda f: f.type != "plane"
    first, second = sorted(holes(b), key=lambda h: h.point[0])
    A = sc.Assembly().add(a, "a").add(b, "b", at=(3, 2, 30), angle=.4, axis=(.2, .1, 1)).add(m.cylinder(m["d"] / 2, 30), "pin", at=(0, 0, 70), angle=.2, axis=(1, 0, 0))
    A.mate(("a", "zmax"), ("b", "zmin"), m["g"]).coaxial(("a", wall), ("b", first)).angle(("a", "ymin"), ("b", "ymin"), m["w"])
    A.coaxial(("b", second), ("pin", wall)).align(("b", "zmax"), ("pin", "end"), 2 * m["g"])
    A.solve()
    return A


def assembled_mass(m):
    t = pinned_plates(m).mass({"a": 2., "b": 3., "pin": 5.})["total"]
    k = np.triu_indices(3)
    return np.r_[t["mass"], t["center"], t["inertia"][k]], np.vstack([t["d_mass"], t["d_center"], t["d_inertia"][k]])


def pressed_pin(m):
    """Common volume of a pin and a smaller hole."""
    a = m.box(30, 30, 8) - m.cylinder(5, 8, origin=(m["x"], 15, 0))
    wall = lambda f: f.type != "plane"
    A = sc.Assembly().add(a, "ring").add(m.cylinder(m["r"], m["h"]), "pin").coaxial(("ring", wall), ("pin", wall)).align(("ring", "zmax"), ("pin", "end"), -2.)
    A.solve()
    c = A.interference()[0]
    return np.array([c.volume]), np.array([c.volume_gradient])


C.update({k: (lambda m, f=f: MeasuredNumbers(f, m), p) for k, f, p in (
    ("drawing-dimensions", drawn_numbers, dict(L=60., d=8., x=25., c=2.)),
    ("annotation-dimensions", annotated_numbers, dict(L=60., d=8., x=25., c=2.)),
    ("expressions", expression_numbers, dict(r=1., d=.3)),
    ("single-edges-faces", single_edge_numbers, dict(r=1., d=.4)),
    ("assembly-mass", assembled_mass, dict(t=6., d=5., x=38., g=1.5, w=.5)),
    ("assembly-overlap", pressed_pin, dict(x=14., r=5.1, h=7.)),
)})

def lever_foot(m):
    """Arm with sides tangent to a thicker boss: the fillet at the foot of the boss ends in points."""
    R, r, L = m["R"], 14., m["L"]
    s = (R - r) / L
    c = sc.sqrt(1 - s * s)
    arm = m.polygon([(R * s, -R * c, 5), (L + r * s, -r * c, 5), (L + r * s, r * c, 5), (R * s, R * c, 5)]).extrude((0, 0, m["t"]))
    return m.fuse(arm, m.cylinder(R, 22), m.cylinder(r, 22, origin=(L, 0, 0))).fillet(m["f"], lambda e: e.concave)


def flat_topped_gusset(m):
    """Rib whose profile begins along its direction."""
    s = m.box(200, 100, 30, origin=(0, -50, 0)) + m.box(15, 100, 300, origin=(0, -50, 0))
    return s.rib(m.polyline([(15, 0, m["h"]), (m["a"], 0, m["h"]), (100, 0, 50), (100, 0, 30)]), m["t"], (-1, 0, 0))


def bent_path_in_two_pieces(m):
    """A line of the length L and an eighth of a circle of the radius R that goes on from it."""
    L, R = m["L"], m["R"]
    at = lambda a: (L + R * sin(a), 0, R - R * cos(a))
    return m.wire(m.line((0, 0, 0), (L, 0, 0)), m.arc3((L, 0, 0), at(pi / 8), at(pi / 4)))


C.update({k: (f, p) for k, f, p in (("lever-foot", lever_foot, dict(R=20., L=170., t=12., f=3.)), ("rib-flat-top", flat_topped_gusset, dict(h=180., a=45., t=12.)))})

# steps relative to the parameters, 4e-3 unless given: the blend is accurate to 1e-9 of the size of the solid, which
# hides the effect of too small a change of a small radius (the differences then scatter around the derivative)
STEP = {"fillet-wing-root": 1e-2}


def bent_bar_with_two_seams(m):
    """Straight bar and elbow made one by one, the seams of their round sides at different angles."""
    L, R, h = m["L"], m["R"], .5**.5
    a = m.sweep(m.disk(m["r"], (0, 0, 0), (1, 0, 0), (0, 1, 0)), m.line((0, 0, 0), (L, 0, 0)))
    b = m.sweep(m.disk(m["r"], (L, 0, 0), (1, 0, 0), (0, .8, .6)), m.arc3((L, 0, 0), (L + R * h, R - R * h, 0), (L + R, R, 0)))
    return a.fragment(b)


def closed_ring(m, z, c, a):
    """Closed spline whose two parts have another share of its length in every section."""
    return m.face(m.spline([(c * (1 + .3 * cos(2 * k + z)) * cos(.7 * k) * (a if k == 2 else 1), c * sin(.7 * k), z) for k in range(9)], closed=True))


C.update({
    "ellipse-arc": (lambda m: m.face(m.wire(m.ellipse_arc(m["a"], m["b"], m["s"], m["t"], (0, 0, 0)), m.polyline([(m["a"] * sc.cos(m["t"]), m["b"] * sc.sin(m["t"]), 0), (0, 0, 0), (m["a"] * sc.cos(m["s"]), m["b"] * sc.sin(m["s"]), 0)]))).extrude(1), dict(a=2., b=1., s=.3, t=2.)),
    "ellipse-arc-polar": (lambda m: m.ellipse_arc(m["a"], m["b"], m["s"], m["t"], (0, 0, 0), normal=(0, .3, 1), polar=True), dict(a=1., b=2.5, s=-.4, t=3.5)),
    "trim-ellipse": (lambda m: m.ellipse(m["a"], 1, (0, 0, 0)).trim(start=m["s"], end=m.line((-3, m["y"], 0), (0, m["y"], 0))), dict(a=2., s=.4, y=.5)),
    "sheet-of-solid": (lambda m: (m.box(3, 3, 2) - m.cylinder(m["r"], 2, origin=(m["x"], 1.5, 0))).sheet(lambda f: f.type == "cylinder" or f.normal[2] > .5), dict(r=.6, x=1.4)),
    "stringers": (lambda m: st.rib_spar_grid(m.loft([profile(m, 1, 0, .07), profile(m, m["c"], 3, .06, .2)], ruled=True), stringers=[((m["x"], 0, 0), (1, 0, -.1), m["h"])], skin=lambda f: not {"start", "end"} & set(f.tags) and f.area > .5), dict(c=.7, x=.45, h=.02)),
    "loft-closed-splines": (lambda m: m.loft([closed_ring(m, 0, 1, m["a"]), closed_ring(m, m["h"], 1.4, 1), closed_ring(m, 2, 1, 1)]), dict(a=1.1, h=.9)),
    "section-near-the-end": (lambda m: m.cylinder(m["r"], 110).section(((m["r"] - m["d"], 0, 0), X)), dict(r=5., d=1e-3)),
    "functions": (lambda m: m.box(sc.atan(m["a"]) + sc.sinh(m["b"]), sc.cosh(m["a"]) * sc.tanh(m["b"]) + sc.asinh(m["a"]), sc.acosh(1 + m["b"]) + sc.atanh(m["a"]) + sc.hypot(m["a"], m["b"]) + sc.log10(2 + m["b"]) + sc.minimum(m["a"], m["b"]) + abs(m["a"] - m["b"])), dict(a=.4, b=.7)),
})


class Elements:
    """Volume (area) of the linear elements of a mesh, with the derivatives of its nodes, in place of the measures of the shape; a rebuilt shape is meshed again.
    For flat faces, and edges that are divided at the same fractions after a small change: the volume between chords depends on the places of the nodes."""

    def __init__(self, s, mesh):
        self.s, self.mesh = s, mesh

    def _props(self):
        M = self.mesh(self.s)
        V = np.array([M.measure(M.nodes + z * D) for D in (M.sensitivity(n) for n in M.names) for z in (1e-4, -1e-4)]).reshape(-1, 2)
        return np.r_[M.measure(), np.zeros(9)], np.vstack([(V[:, 0] - V[:, 1]) / 2e-4, np.zeros((9, len(V)))])

    def rebuild(self, **p):
        return Elements(self.s.rebuild(**p), self.mesh)


def _around(s, h):
    return {e: (3, h, 1.2) for e in s.edges if e.type == "circle"}


C.update({
    "mesh-quads-rows": (lambda m: Elements(m.rect(m["a"], 3) - m.disk(m["r"], (1.5, 1.5, 0)), lambda s: s.mesh(.3, element="quad", rows=_around(s, .05))), dict(a=4., r=.5)),
    "mesh-layers": (lambda m: Elements((m.rect(3, m["b"]) - m.disk(m["r"], (1.5, 1, 0))).extrude(m["h"]), lambda s: s.mesh(.4, element="hex", layers={0: (3, 1.5)})), dict(b=2., r=.4, h=.6)),
    "mesh-pyramids": (lambda m: Elements(m.fragment([m.polygon([(0, 0, 0), (m["a"], 0, 0), (2, 1.5, 0), (0, 1, 0)]).extrude(z).translate(0, 0, o) for z, o in ((m["t"], 0), (1, m["t"]))]), lambda s: s.mesh(.4, element={0: "hex", 1: "tet"})), dict(a=2., t=.5)),
    "swept-parts-flange": (lambda m: swept_parts(m.cylinder(1, 1.5) + m.cylinder(m["R"], m["t"]) - m.cylinder(m["r"], 1.5)), dict(R=2., r=.6, t=.3)),
    "swept-parts-path": (lambda m: swept_parts(m.sweep(m.rect(2, 2, center=(0, 0, 0), normal=(1, 0, 0)) - m.disk(m["r"], (0, 0, 0), (1, 0, 0)), bent_path_in_two_pieces(m))), dict(r=.5, L=4., R=5.)),
    "swept-parts-seams": (lambda m: swept_parts(bent_bar_with_two_seams(m)), dict(r=.5, L=4., R=5.)),
    "swept-parts-walls": (lambda m: swept_parts(m.cylinder(m["r"], 4).sheet("side").deformed(lambda X: np.c_[.02 * X[:, 2]**2, 0 * X[:, 0], 0 * X[:, 0]]).thicken(m["t"])), dict(r=1., t=.2)),
    "swept-parts-tee": (lambda m: swept_parts(m.box(4, 2, m["t"]) + m.box(4, m["w"], 1.5, origin=(0, .85, 0))), dict(t=.3, w=.3)),
})


def _rib_section(m):
    return m.polyline([(.1, 0, 0), (0, 0, 0), (0, m["h"], 0)]).extrude((0, 0, 1))


def _slanted_tube(m):
    return m.cylinder(m["r"], 4) - m.box(9, 9, 9, origin=(-4.5, -4.5, 0)).rotate(m["q"], X).translate(0, 0, 2)


C.update({
    "between-stations": (lambda m: (lambda w, s: w.between(s[6], s[1]))(m.ellipse(m["a"], m["b"]), m.ellipse(m["a"], m["b"]).stations(8)), dict(a=3., b=2.)),
    "between-joints": (lambda m: (lambda w: w.between(m["a"], m["a"] + m["b"] + .5).extrude((0, 0, m["a"])).flip())(m.polyline([(0, 0, 0), (m["a"], 0, 0), (m["a"], m["b"], 0), (0, m["b"] + 1, 0)])), dict(a=3., b=2.)),
    "wire-offset-left": (lambda m: m.ellipse(m["a"], 1).trim(end=m.line((0, 0, 0), (0, 3, 0))).offset_wire(m["d"] - .3).extrude((0, 0, 1)), dict(a=1.5, d=.1)),
    "stations-ellipse": (lambda m: _rib_section(m).repeat(at=m.ellipse(m["a"], m["b"]).stations(7)), dict(a=3., b=2., h=.3)),
    "stations-between-points": (lambda m: _rib_section(m).repeat(at=m.ellipse(m["a"], 2).stations(5, start=(0, 2, 0), end=(0, -2, 0), side="inside")[1:-1]), dict(a=3., h=.3)),
    "stations-spline": (lambda m: _rib_section(m).repeat(at=m.spline([(0, 0, 0), (1, m["b"], 0), (2, 0, 1), (4, 1, 0)]).stations([.2, .45, .9], up=(0, 0, 1))), dict(b=1., h=.3)),
    "stations-intersection": (lambda m: _rib_section(m).repeat(at=_slanted_tube(m).stations(5, edges=lambda e: e.type == "intersection", face=_slanted_tube(m).sheet(lambda f: f.type == "cylinder"))), dict(r=1., q=.5, h=.3)),
    "stations-point": (lambda m: m.box(9, 9, 1, center=(0, 0, 0)) - m.cylinder(.3, 3, center=m.ellipse(m["a"], m["b"]).stations(7)[1].point), dict(a=3., b=2.)),
    "repeat-row": (lambda m: m.cylinder(m["r"], 1).repeat(4, (m["d"], 0, m["d"] / 9)), dict(r=1., d=3.)),
    "orient": (lambda m: m.circle(m["r"]).extrude(3).orient(towards=((0, 0, 0), Z)).thicken(m["t"], "above"), dict(r=2., t=.2)),
})


def run(k):
    f, p = C[k]
    t = time.time()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            s = f(sc.Model(**p))
            v, d = (np.array(q) for q in s._props())
            build = time.time() - t
            raw = lambda q: np.r_[q[0], q[0] * q[1:4], q[4:]]                 # first moments instead of the centroid
            worst, size = 0, np.abs(raw(v)).max()
            for i, (n, x) in enumerate(p.items()):
                D = []
                for h in (STEP.get(k, 4e-3), STEP.get(k, 4e-3) / 2):
                    h *= abs(x) or 1.0
                    a, b = (raw(np.array(s.rebuild(**{n: x + z})._props()[0])) for z in (h, -h))
                    D.append((a - b) / (2 * h))
                fd = (4 * D[1] - D[0]) / 3
                g = np.r_[d[0, i], d[0, i] * v[1:4] + v[0] * d[1:4, i], d[4:, i]]
                worst = max(worst, np.abs(g - fd).max() / max(np.abs(g).max(), 1e-3 * size / (abs(x) or 1.0)))
        return k, worst, build, ""
    except Exception as e:
        return k, np.inf, time.time() - t, f"{type(e).__name__}: {str(e)[:150]}"


if __name__ == "__main__":
    part = [a[7:].split("/") for a in sys.argv[1:] if a.startswith("--part=")]      # --part=1/3: the first of three parts
    words = [a for a in sys.argv[1:] if not a.startswith("--")]
    names = [k for k in C if not words or any(a in k for a in words)]
    if part:
        names = names[int(part[0][0]) - 1::int(part[0][1])]
    bad = 0
    with multiprocessing.Pool(4) as pool:
        for k, e, t, msg in pool.imap_unordered(run, names):
            ok = e < 1e-6
            bad += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {k:22s} largest relative difference {e:.1e}   {t:5.2f} s {msg}", flush=True)
    print(f"{len(names) - bad} of {len(names)} cases agree with rebuilds")
    sys.exit(bad > 0)
