"""Derivatives of the mass properties against complete rebuilds, for every operation of the kernel.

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
from math import pi

X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
near = lambda a, b: abs(a - b) < 1e-3
top = lambda z: lambda e: near(e.midpoint[2], z)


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
    return m.nurbs_face([[(x, y, h * (x == 1) * (1 + y)) for y in range(3)] for x in range(3)], pu=2, pv=2, weights=[[1, 1, 1], [h, 1 + h, 1], [1, 1, 1]])


def fold(m):
    """A spline and a flat flange that meet at a sharp fold."""
    return m.wire(m.spline([(0, 0, 0), (1, m["h"], 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (4, m["b"], 0))).extrude(2)


def drafted(m, a, c=1.):
    """Box whose side x = c leans by a."""
    return m.loft([m.polyline([(0, 0, 0), (c, 0, 0), (c, .8, 0), (0, .8, 0)], closed=True), m.polyline([(0, 0, 1), (c - a, 0, 1), (c - a, .8, 1), (0, .8, 1)], closed=True)])


def root(e):
    return near(e.midpoint[2], 0) and near(e.at(0.)[2], 0) and -.1 < e.midpoint[0] < 1.1 and -.1 < e.midpoint[1] < .9


def box_edge(e):
    return near(e.midpoint[1], 0) and near(e.midpoint[2], 1)


C = {
    "box-polygon": (lambda m: m.polygon([(0, 0, 0), (m["a"], 0, 0), (m["a"], m["b"], .2 * m["b"]), (0, m["b"], .2 * m["b"])]).extrude((.1, .2, m["a"])), dict(a=2., b=1.)),
    "extrude-spline": (lambda m: m.face(m.wire(m.spline([(0, 0, 0), (m["a"], m["b"], 0), (2, .3, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude((.3, 0, m["b"])), dict(a=1., b=1.)),
    "closed-spline": (lambda m: m.face(m.spline([(0, 0, 0), (2, -m["a"], 0), (3, m["b"], 0), (1, 2, 0), (0, 1, 0)], closed=True)).extrude(1), dict(a=.5, b=1.)),
    "bspline": (lambda m: m.face(m.wire(m.bspline([(0, 0, 0), (m["a"], 1, 0), (2, m["b"], 0), (3, 0, 0)], weights=[1, 2, m["b"], 1]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1), dict(a=1., b=1.2)),
    "arc3": (lambda m: m.face(m.wire(m.arc3((0, 0, 0), (1, m["a"], 0), (m["b"], 0, 0)), m.line((m["b"], 0, 0), (0, 0, 0)))).extrude(1), dict(a=.6, b=2.)),
    "ellipse-oblique": (lambda m: m.face(m.ellipse((0, 0, 0), m["a"], 1)).extrude((m["b"], 0, 1)), dict(a=2., b=.5)),
    "revolve": (lambda m: m.polygon([(1, 0, 0), (m["a"], 0, .2), (2, 0, m["b"])]).revolve(m["b"]), dict(a=3., b=1.5)),
    "revolve-spline": (lambda m: m.face(m.wire(m.spline([(1, 0, 0), (m["a"], 0, 1), (1.2, 0, 2)]), m.line((1.2, 0, 2), (1, 0, 0)))).revolve(m["b"]), dict(a=2., b=2.)),
    "revolve-spline-full": (lambda m: m.face(m.wire(m.spline([(1, 0, 0), (m["a"], 0, 1), (1.2, 0, 2)]), m.line((1.2, 0, 2), (1, 0, 0)))).revolve(), dict(a=2.)),
    "cone-torus": (lambda m: m.torus(2, m["r"]) + m.cone(m["a"], .5, 3, origin=(2, 0, 0)), dict(r=.5, a=.8)),
    "loft-ruled": (lambda m: m.loft([m.rect(1, m["a"]), m.rect(m["b"], 1, origin=(.2, 0, 2))]), dict(a=1.3, b=.7)),
    "loft-3": (lambda m: m.loft([m.disk((0, 0, 0), 1), m.disk((m["a"], 0, m["b"]), .6), m.disk((0, 0, 3), 1)]), dict(a=.5, b=1.)),
    "loft-ruled-splines": (lambda m: m.loft([profile(m, 1, 0, .07), profile(m, .7, 2, m["a"], m["x"])]), dict(a=.05, x=.2)),
    "loft-splines": (lambda m: m.loft([profile(m, m["c"], 0, .07), profile(m, .8, 1, m["a"], .1), profile(m, .5, 3, .06, .4)]), dict(a=.07, c=1.)),
    "loft-round-square": (lambda m: m.loft([m.wire(*[m.arc((0, 0, 0), m["a"], k * pi / 2, (k + 1) * pi / 2) for k in range(4)]), m.rect(1, 1, origin=(-.5, -.5, 2), xdir=X)]), dict(a=1.)),
    "sweep-bend": (lambda m: m.sweep(m.disk((0, 0, 0), m["r"], normal=X), m.wire(m.line((0, 0, 0), (2, 0, 0)), m.arc((2, m["R"], 0), m["R"], -pi / 2, 0))), dict(r=.3, R=1.)),
    "sweep-spline": (lambda m: m.sweep(m.disk((0, 0, 0), .1, normal=X), m.spline([(0, 0, 0), (1, m["a"], 0), (m["b"], 0, 1), (4, 1, 1)], tangents=((5, 0, 0), (5, 0, 0)))), dict(a=.6, b=2.)),
    "sweep-kinks": (lambda m: m.sweep(m.polygon([(0, -.2, -.2), (0, .2, -.2), (0, .2, .3), (0, -.2, .3)]), m.polyline([(0, 0, 0), (m["a"], 0, 0), (3, m["b"], 0), (4, 2, 2)])), dict(a=2., b=2.)),
    "sweep-twist-scale": (lambda m: m.sweep(square(m, m["r"]), path(m), twist=m["t"], scale=[(0, 1), (m["p"], 1.3), (1, .6)]), dict(r=.1, t=.7, p=.5)),
    "sweep-frenet": (lambda m: m.sweep(square(m, .05), m.bspline([(0, 0, 0), (2, 0, 0), (3, 2, m["b"]), (3, 4, m["a"])]), frame="frenet"), dict(a=2., b=1.)),
    "sweep-upright": (lambda m: m.sweep(square(m, .05), path(m, m["a"]), frame=(m["n"], 0, 1)), dict(a=1., n=.1)),
    "sweep-fixed": (lambda m: m.sweep(square(m, .05), path(m, m["a"]), frame="fixed"), dict(a=1.)),
    "sweep-guide": (lambda m: m.sweep(square(m, .05), path(m), guide=m.spline([(-.5, .5, .2), (1, m["a"], .5), (2, .8, m["b"]), (4.5, 1.2, 2)])), dict(a=1., b=1.5)),
    "sweep-guide-contact": (lambda m: m.sweep(square(m, .05), path(m, m["b"]), guide=m.spline([(-.5, .5, .2), (1, m["a"], .5), (2, .8, 1.5), (4.5, 1.2, 2)]), contact=True, match="length"), dict(a=1., b=1.)),
    "sweep-sections": (lambda m: m.sweep([square(m, .1), m.disk((2, 0, 1), m["a"], normal=X), m.disk((4, 1, 1), .15, normal=X)], path(m)), dict(a=.14)),
    "sweep-sections-at": (lambda m: m.sweep([square(m, .1), m.disk((3 * m["p"], 0, 0), m["a"], normal=X), m.disk((3, 0, 0), .2, normal=X)], m.line((0, 0, 0), (3, 0, 0)), at=[0, m["p"], 1]), dict(a=.14, p=.4)),
    "sweep-kink-spline": (lambda m: m.sweep(square(m, m["r"]), m.wire(m.line((0, 0, 0), (1, 0, 0)), m.spline([(1, 0, 0), (1.5, m["a"], 0), (2.5, 1.5, 0)]))), dict(a=.7, r=.1)),
    "sweep-kink-space": (lambda m: m.sweep(m.disk((0, 0, 0), m["r"], normal=X), m.wire(m.line((0, 0, 0), (1, 0, 0)), m.spline([(1, 0, 0), (1.5, m["a"], .3), (2.5, 1.5, 1)]))), dict(a=.7, r=.1)),
    "sweep-round": (lambda m: m.sweep(square(m, m["r"]), m.polyline([(0, 0, 0), (1, 0, 0), (1, m["b"], 0), (2, 1, 1)]), corners="round"), dict(r=.1, b=1.)),
    "sweep-bend-radius": (lambda m: m.sweep(square(m, .1), m.polyline([(0, 0, 0), (1, 0, 0), (1, m["b"], 0), (2, 1, 1)]), bend=m["R"]), dict(R=.3, b=1.1)),
    "sweep-twist-kinks": (lambda m: m.sweep(m.polygon([(0, 0, 0), (0, .2, 0), (0, .1, .1)]), m.polyline([(0, 0, 0), (1, 0, 0), (1, m["b"], 0), (2, 1, 1)]), twist=m["t"], scale=m["s"]), dict(b=1.1, t=.7, s=.8)),
    "sweep-close": (lambda m: m.sweep(m.polygon([(0, 0, 0), (0, .2, 0), (0, .1, .1)]), m.polyline([(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 1, m["h"])], closed=True), twist="close"), dict(h=2.)),
    "sweep-close-spline": (lambda m: m.sweep(m.polygon([(0, 0, 0), (0, .2, 0), (0, .1, .1)]), m.spline([(0, 0, 0), (2, -1, 0), (3, 1, m["h"]), (1, 2, 0), (-1, 1, 1)], closed=True), twist="close"), dict(h=.7)),
    "loft-point": (lambda m: m.loft([m.disk((0, 0, 0), m["r"]), m.point((m["x"], 0, 3))]), dict(r=1., x=.3)),
    "loft-cone": (lambda m: m.loft([m.disk((0, 0, 0), m["r"]), m.point((0, 0, m["h"]))]), dict(r=1., h=2.)),
    "loft-roof": (lambda m: m.loft([m.rect(m["a"], 2), m.line((.2, m["b"], 3), (.2, 1.5, 3))]), dict(a=1., b=.5)),
    "loft-corners": (lambda m: m.loft([m.rect(m["a"], 1, origin=(-.4, -.5, 0)), m.polygon([(1, 0, 2), (.5, .9, 2), (-.5, .9, 2), (-1, 0, 2), (-.5, -.9, 2), (.5, -.9, 2)]), m.disk((0, 0, 4), m["r"])]), dict(a=.7, r=.6)),
    "loft-holes": (lambda m: m.loft([m.rect(2, 2, origin=(-1, -1, 0)) - m.disk((m["x"], 0, 0), .3), m.disk((0, 0, 3), 1.2) - m.disk((0, 0, 3), m["r"])]), dict(x=.2, r=.5)),
    "loft-closed": (lambda m: m.loft([m.disk((m["R"], 0, 0), .3, normal=Y), m.disk((0, 2, m["h"]), .4, normal=(-1, 0, 0)), m.disk((-2, 0, 0), .3, normal=(0, -1, 0)), m.disk((0, -2, 0), .3, normal=X)], closed=True), dict(R=2., h=.3)),
    "loft-slopes": (lambda m: m.loft([m.rect(m["a"], 1), m.disk((.5, .5, 3), .6)], tangents=((0, m["k"], 3), ("normal", m["k"]))), dict(a=.8, k=.5)),
    "loft-tangent-faces": (lambda m: m.loft([m.rect(m["a"], 1), m.rect(.4, .4, origin=(.2, .3, 2))], tangents=(m.loft([m.rect(2, m["b"], origin=(-.5, -.5, -1)), m.rect(m["a"], 1)]), "normal")), dict(a=.7, b=2.)),
    "loft-spine": (lambda m: m.loft([m.disk((0, 0, 0), m["r"]), m.disk((m["R"], 0, m["R"]), .3, normal=X)], spine=m.arc((m["R"], 0, 0), m["R"], pi, pi / 2, normal=(0, -1, 0), xdir=X)), dict(r=.4, R=2.)),
    "wedge": (lambda m: m.wedge(m["a"], 2, m["c"], top=(.1, m["b"], .5, 1.5)), dict(a=1., b=.4, c=3.)),
    "hole-counterbore": (lambda m: m.box(2, 2, 1).hole(m["r"], (1, m["y"], 1), axis=(m["n"], 0, -1), depth=.6, counterbore=(.4, .1), tip=2.), dict(r=.2, y=1.1, n=.1)),
    "hole-countersink": (lambda m: m.cylinder(1, 3).hole(m["r"], (1, 0, 1.5), axis=(-1, 0, 0), countersink=(m["s"], 1.5)), dict(r=.2, s=.3)),
    "extrude-to": (lambda m: m.disk((0, 0, 0), m["r"]).extrude_to(lambda f: f.type == "sphere", (m["n"], 0, 1), of=m.sphere(m["R"], (0, 0, 3))), dict(r=.5, R=1., n=.1)),
    "extrude-to-spline": (lambda m: m.disk((1.5, 1.5, -1), m["r"]).extrude_to(lambda f: True, Z, of=bump(m, m["h"])), dict(r=.7, h=.5)),
    "extrude-until": (lambda m: m.disk((0, 0, 0), m["r"]).extrude(9).until(m.sphere(m["R"], (.2, 0, 3)), through=True), dict(r=.5, R=1.)),
    "rib": (lambda m: (m.cylinder(1, 3) + m.cylinder(3, .2)).rib(m.line((.9, 0, m["h"]), (2.5, 0, .1)), m["t"], (-1, 0, -1)), dict(h=2., t=.2)),
    "groove": (lambda m: m.cylinder(1, 3).groove(m.line((0, 0, 3.), (0, 2, 3.)), m["w"], (0, 0, -m["d"])), dict(w=.2, d=.3)),
    "sweep-arc-kink": (lambda m: m.sweep(m.disk((-m["R"], 0, 0), m["r"], normal=X), m.wire(m.line((-m["R"], 0, 0), (m["R"], 0, 0)), m.arc((0, 0, 0), m["R"], 0, pi))), dict(R=2., r=.2)),
    "boolean-cylinders": (lambda m: m.cylinder(1, 4) + m.cylinder(m["r"], 2.5, origin=(m["x"], 0, 2), axis=X).rotate(.2, origin=(0, 0, 2)), dict(r=.5, x=.1)),
    "boolean-loft": (lambda m: m.loft([profile(m, 1, 0, .07), profile(m, .8, 1, m["a"], .1), profile(m, .5, 3, .06, .4)]) - m.cylinder(m["r"], 3, origin=(.45, -1, 1.2), axis=Y), dict(a=.07, r=.1)),
    "boolean-spheres": (lambda m: (m.sphere(1) - m.sphere(m["r"], (m["x"], 0, 0))) & m.box(3, 3, 3, origin=(-1.5, -1.5, -.4)), dict(r=.7, x=.8)),
    "revolve-to-axis": (lambda m: m.revolve(m.face(m.wire(m.spline([(0, 0, 0), (m["a"], 0, .5), (m["a"] * .7, 0, 1.4), (0, 0, m["h"])]), m.line((0, 0, m["h"]), (0, 0, 0))))), dict(a=1., h=2.)),
    "revolve-to-axis-cut": (lambda m: m.revolve(m.face(m.wire(m.spline([(0, 0, 0), (m["a"], 0, .5), (.7, 0, 1.4), (0, 0, 2)]), m.line((0, 0, 2), (0, 0, 0))))) - m.box(3, 3, 3, origin=(m["x"], -1.5, -.5)), dict(a=1., x=.13)),
    "boolean-half-cone": (lambda m: m.cone(m["r"], 0, m["h"]) - m.box(4, 4, 4, origin=(0, -2, -1)), dict(r=1., h=2.)),
    "boolean-cone-tip": (lambda m: m.cone(m["r"], 0, 2) - m.box(4, 4, 4, origin=(-2, m["y"], -1)), dict(r=1., y=-.128)),
    "scale-mirror": (lambda m: (m.box(1, 2, 1) - m.cylinder(.3, 2, origin=(.5, 1, -.5))).scale(m["s"]).mirror((1, m["n"], 0)).rotate(m["n"], (1, 1, 0)), dict(s=1.3, n=.2)),
    "fillet-exact": (lambda m: m.box(4, m["b"], 1).fillet(m["r"]), dict(b=3., r=.2)),
    "chamfer": (lambda m: m.box(4, m["b"], 1).chamfer(m["r"], top(1)), dict(b=3., r=.2)),
    "fillet-pipe": (lambda m: (m.cylinder(1, 6, origin=(0, 0, -3)) + m.cylinder(m["R"], 3, axis=X)).fillet(m["r"], lambda e: e.type not in ("line", "circle")), dict(r=.2, R=.6)),
    "fillet-corners": (lambda m: (m.cone(2, m["a"], 2) - m.box(3, 6, 3, origin=(.5, -3, -.5))).fillet(m["r"], method="general"), dict(a=1., r=.15)),
    "fillet-rim": (lambda m: m.face(m.wire(m.arc((0, 0, 0), m["R"], 0, pi), m.line((-m["R"], 0, 0), (m["R"], 0, 0)))).extrude(1).fillet(m["r"], top(1), method="general"), dict(R=2., r=.2)),
    "fillet-nurbs-rim": (lambda m: m.face(m.wire(m.spline([(0, 0, 0), (1, m["h"], 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1).fillet(m["r"], top(1)), dict(r=.05, h=.8)),
    "fillet-nurbs-all": (lambda m: m.face(m.wire(m.spline([(0, 0, 0), (1, m["h"], 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1).fillet(m["r"]), dict(r=.05, h=.8)),
    "fillet-draft-root": (lambda m: (m.box(4, 4, 1, origin=(-2, -2, -1)) + drafted(m, m["a"])).fillet(m["r"], root), dict(r=.05, a=.2)),
    "fillet-draft-root-0": (lambda m: (m.box(4, 4, 1, origin=(-2, -2, -1)) + drafted(m, m["a"])).fillet(m["r"], root), dict(r=.05, a=0.)),
    "fillet-draft-rim": (lambda m: drafted(m, m["a"]).fillet(m["r"], lambda e: near(e.midpoint[2], 1) and near(e.at(0.)[2], 1)), dict(r=.05, a=.2)),
    "fillet-draft-rim-0": (lambda m: drafted(m, m["a"]).fillet(m["r"], lambda e: near(e.midpoint[2], 1) and near(e.at(0.)[2], 1)), dict(r=.05, a=0.)),
    "fillet-wing-root": (lambda m: (m.box(2, 1, .3, origin=(-.5, -.5, -.3)) + m.loft([profile(m, 1., 0, .07), profile(m, .8, 1, .07, .1), profile(m, m["c"], 3, .06, .4)])).fillet(m["r"], root), dict(r=.02, c=.5)),
    "fillet-variable": (lambda m: m.box(4, 3, 1).fillet((m["r"], m["q"]), box_edge, between=((0, 0, 1), (4, 0, 1))), dict(r=.1, q=.3)),
    "shell-box": (lambda m: (m.box(3, 2, 1) - m.cylinder(m["r"], 1, origin=(1.5, 1, 0))).shell(m["t"], open=lambda f: near(f.center[2], 1)), dict(r=.4, t=.1)),
    "offset-revolved": (lambda m: m.polygon([(1, 0, 0), (2, 0, 0), (1.5, 0, m["a"])]).revolve().offset(m["t"]), dict(a=1., t=.05)),
    "thicken-folded": (lambda m: m.polyline([(0, 0, 0), (m["a"], 0, 0), (2, 1, 0)]).extrude(1).thicken(m["t"]), dict(a=1.5, t=.1)),
    "thicken-bump": (lambda m: bump(m, m["h"]).thicken(m["t"]), dict(h=1., t=.1)),
    "thicken-rational": (lambda m: dome(m, m["h"]).thicken(m["t"], side="above"), dict(h=.5, t=.05)),
    "thicken-bump-hole": (lambda m: (bump(m, m["h"]) - m.cylinder(m["r"], 4, origin=(1.5, 1.4, -1))).thicken(.1), dict(h=1., r=.5)),
    "thicken-loft": (lambda m: m.loft([m.circle((0, 0, 0), 1), m.circle((0, 0, 1), m["r"]), m.circle((0, 0, 3), 1)], solid=False).thicken(m["t"]), dict(r=.7, t=.1)),
    "thicken-spline": (lambda m: m.spline([(0, 0, 0), (1, m["h"], 0), (2, 0, 0), (3, 1, 0)]).extrude(2).thicken(m["t"], side="below"), dict(h=.5, t=.1)),
    "thicken-cylinder-hole": (lambda m: (m.circle((0, 0, 0), 1).extrude(3) - m.cylinder(m["r"], 2, origin=(0, 0, 1.5), axis=X)).thicken(m["t"], side="below"), dict(r=.5, t=.1)),
    "thicken-fold-above": (lambda m: fold(m).thicken(m["t"], side="above"), dict(h=.8, t=.1, b=2.)),
    "thicken-fold-below": (lambda m: fold(m).thicken(m["t"], side="below"), dict(h=.8, t=.1, b=2.)),
    "thicken-fold-mid": (lambda m: fold(m).thicken(m["t"]), dict(h=.8, t=.1, b=2.)),
    "offset-spline": (lambda m: m.face(m.spline([(0, 0, 0), (2, -.5, 0), (3, m["a"], 0), (1, 2, 0), (0, 1, 0)], closed=True)).extrude(1).offset(m["t"]), dict(a=1., t=.05)),
    "offset-prism": (lambda m: m.face(m.wire(m.spline([(0, 0, 0), (1, m["h"], 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1).offset(m["t"]), dict(h=.8, t=.05)),
    "shell-prism": (lambda m: m.face(m.wire(m.spline([(0, 0, 0), (1, m["h"], 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1).shell(m["t"], open=lambda f: near(f.center[2], 1), outward=True), dict(h=.8, t=.05)),
    "shell-wing": (lambda m: m.loft([profile(m, m["c"], 0, .07), profile(m, .8, 1, .07, .1), profile(m, .5, 3, .06, .4)]).shell(m["t"], open=lambda f: f.type == "plane"), dict(c=1., t=.001)),
    "wing-skin": (lambda m: m.loft([profile(m, m["c"], 0, .07, close=False), profile(m, .9, 1, m["a"], .1, False), profile(m, .6, 3, .06, .4, False)], solid=False).thicken(.003, side="below"), dict(a=.07, c=1.)),
}

# steps relative to the parameters, 4e-3 unless given: the blend is accurate to 1e-9 of the size of the solid, which
# hides the effect of too small a change of a small radius (the differences then scatter around the derivative)
STEP = {"fillet-wing-root": 4e-2}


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
    names = [k for k in C if len(sys.argv) < 2 or any(a in k for a in sys.argv[1:])]
    bad = 0
    with multiprocessing.Pool(4) as pool:
        for k, e, t, msg in pool.imap_unordered(run, names):
            ok = e < 1e-6
            bad += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {k:22s} largest relative difference {e:.1e}   {t:5.2f} s {msg}", flush=True)
    print(f"{len(names) - bad} of {len(names)} cases agree with rebuilds")
    sys.exit(bad > 0)
