"""Thin-walled parts of structural practice with known answers, for the checks of shell_model().

Every part has a builder, its parameters, and two closed formulas written by hand from the drawing: the volume of the solid, and the walls of the shell model
as a list of (thickness, offset of the middle of the wall from the sheet, area). The formulas are plain arithmetic, so a step in the imaginary direction
gives their derivatives. ``python thin_parts.py old`` runs midsurface() on all parts, ``python thin_parts.py`` runs shell_model().
"""
import pathlib
import sys
import time
import warnings
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "python"))
import structcad as sc  # noqa: E402
from structcad import structural as st  # noqa: E402
from structcad.shellmodel import shell_model  # noqa: E402

pi = np.pi
PARTS = {}


def part(volume, walls, solids=1, **params):
    def keep(f):
        PARTS[f.__name__] = SimpleNamespace(build=f, volume=volume, walls=walls, solids=solids, params=params)
        return f
    return keep


def model(name, **change):
    """Model and solid of a part; several solids stay apart."""
    q = PARTS[name]
    m = sc.Model(**{**q.params, **change})
    s = q.build(m, SimpleNamespace(**{k: m[k] for k in q.params}))
    return m, m.collect(s) if isinstance(s, list) else s


def values(name, **change):
    return SimpleNamespace(**{**PARTS[name].params, **change})


def bx(m, x, y, z):
    return m.box(x[1] - x[0], y[1] - y[0], z[1] - z[0], origin=(x[0], y[0], z[0]))


def prism(m, yz, L):
    """Profile in the plane (y, z), length L along x."""
    return m.polygon([(0, y, z) for y, z in yz]).extrude((L, 0, 0))


# ------------------------------------------------------------------------------------------------ plates, webs, frames
@part(lambda p: (12 - 3 * pi * p.r**2) * p.t, lambda p: [(p.t, 0, 12 - 3 * pi * p.r**2)], t=.05, r=.4)
def web_with_holes(m, p):
    return m.box(6, 2, p.t).cut(*[m.cylinder(p.r, 1, origin=(x, 1, -.5)) for x in (1, 3, 5)])


@part(lambda p: 24 * p.t + 3 * 6 * p.h * p.w, lambda p: [(p.t, 0, 24), (p.w, 0, 18 * (p.h + p.t / 2))], t=.05, w=.08, h=.5)
def blade_panel(m, p):
    return m.box(6, 4, p.t).fuse(*[bx(m, (0, 6), (y - p.w / 2, y + p.w / 2), (0, p.t + p.h)) for y in (1, 2, 3)])


@part(lambda p: 40 * p.t + 40 * p.h * p.w, lambda p: [(p.t, 0, 40), (p.w, 0, 20 * (2 * p.h + p.t))], t=.1, w=.08, h=1.)
def webs_at_different_places(m, p):
    return m.box(20, 2, p.t) + bx(m, (0, 20), (.5 - p.w / 2, .5 + p.w / 2), (0, p.t + p.h)) + bx(m, (0, 20), (1.4 - p.w / 2, 1.4 + p.w / 2), (-p.h, p.t))


@part(lambda p: (6 * 1.5 - 2 * pi * .16) * p.t + 12 * (p.b + p.t) * p.f, lambda p: [(p.t, 0, 6 * (1.5 + p.f) - 2 * pi * .16), (p.f, 0, 12 * (p.b + p.t / 2))], t=.04, f=.06, b=.5)
def rib_with_flanges(m, p):
    return bx(m, (0, 6), (0, p.t), (-p.f, 1.5 + p.f)).fuse(bx(m, (0, 6), (0, p.t + p.b), (-p.f, 0)), bx(m, (0, 6), (0, p.t + p.b), (1.5, 1.5 + p.f))).cut(
        *[m.cylinder(.4, 1, origin=(x, -.5, .75), axis=(0, 1, 0)) for x in (1.5, 4.5)])


@part(lambda p: 3 * (6 - p.t) * p.t + p.w * p.g**2 / 2 - pi * .09 * p.t,
      lambda p: [(p.t, 0, 3 * (4 - p.t / 2 + 2 - p.t / 2) - pi * .09), (p.w, 0, p.g**2 / 2 + p.t * p.g + p.t**2 / 2)], t=.1, w=.08, g=1.)
def bracket_with_gusset(m, p):
    s = bx(m, (0, 4), (0, 3), (0, p.t)) + bx(m, (0, p.t), (0, 3), (0, 2)) - m.cylinder(.3, 1, origin=(2.5, 1.5, -.5))
    return s + m.polygon([(p.t, 1.5 - p.w / 2, p.t), (p.t + p.g, 1.5 - p.w / 2, p.t), (p.t, 1.5 - p.w / 2, p.t + p.g)]).extrude((0, p.w, 0))


@part(lambda p: 3 * (6 - p.t) * p.t + 3 * (1 - pi / 4) * p.r**2, lambda p: [(p.t, 0, 3 * (6 - p.t))], t=.1, r=.15)
def angle_with_fillet(m, p):
    s = bx(m, (0, 4), (0, 3), (0, p.t)) + bx(m, (0, p.t), (0, 3), (0, 2))
    return s.fillet(p.r, lambda e: abs(e.midpoint[0] - .1) + abs(e.midpoint[2] - .1) < 1e-3)


@part(lambda p: 24 * p.t + 2 * (6 + 4 - 2 * p.t) * p.t * (1 - p.t) + (6 + 4 - 4 * p.t - p.w) * (p.h) * p.w,
      lambda p: [(p.t, 0, (6 - p.t) * (4 - p.t) + 2 * (10 - 2 * p.t) * (1 - p.t / 2)), (p.w, 0, (10 - 2 * p.t) * (p.h + p.t / 2))], t=.08, w=.06, h=.5)
def ribbed_casting(m, p):
    tray = m.box(6, 4, 1) - bx(m, (p.t, 6 - p.t), (p.t, 4 - p.t), (p.t, 2))
    return tray + bx(m, (p.t / 2, 6 - p.t / 2), (2 - p.w / 2, 2 + p.w / 2), (0, p.t + p.h)) + bx(m, (3 - p.w / 2, 3 + p.w / 2), (p.t / 2, 4 - p.t / 2), (0, p.t + p.h))


@part(lambda p: 6 * (6 * p.t - 4 * p.t**2), lambda p: [(p.t, 0, 6 * (6 - 4 * p.t))], t=.1)
def box_beam(m, p):
    return m.box(6, 2, 1) - bx(m, (-1, 7), (p.t, 2 - p.t), (p.t, 1 - p.t))


@part(lambda p: 8 * pi * (p.t - p.t**2 / 2) + .1 * pi * (1.4**2 - 1), lambda p: [(p.t, 0, 8 * pi * (1 - p.t / 2)), (.1, 0, pi * (1.4**2 - (1 - p.t / 2)**2))], t=.06)
def tube_with_ring(m, p):
    return m.cylinder(1, 4) + m.cylinder(1.4, .1, origin=(0, 0, 2)) - m.cylinder(1 - p.t, 6, origin=(0, 0, -1))


@part(lambda p: 4 * 3 * (p.t + .02) / 2, None, t=.2)
def tapered_plate(m, p):
    return m.polygon([(0, 0, 0), (4, 0, 0), (4, 0, p.t), (0, 0, .02)]).extrude((0, 3, 0))


@part(lambda p: 4 * 3 * p.t / 2, None, t=.2)
def wedge(m, p):
    return m.polygon([(0, 0, 0), (4, 0, 0), (4, 0, p.t)]).extrude((0, 3, 0))


# ------------------------------------------------------------------------------------------------ steps of the thickness
@part(lambda p: 24 * p.t + p.a**2 * p.d, lambda p: [(p.t, 0, 24 - p.a**2), (p.t + p.d, p.d / 2, p.a**2)], t=.1, d=.06, a=2.)
def pad(m, p):
    return m.box(6, 4, p.t) + bx(m, (3 - p.a / 2, 3 + p.a / 2), (2 - p.a / 2, 2 + p.a / 2), (0, p.t + p.d))


@part(lambda p: 24 * p.t + 2 * p.a**2 * p.d, lambda p: [(p.t, 0, 24 - p.a**2), (p.t + 2 * p.d, 0, p.a**2)], t=.1, d=.06, a=2.)
def pad_on_both_sides(m, p):
    return m.box(6, 4, p.t) + bx(m, (3 - p.a / 2, 3 + p.a / 2), (2 - p.a / 2, 2 + p.a / 2), (-p.d, p.t + p.d))


@part(lambda p: 24 * p.t + 3 * 2 * p.d + 3 * 2 * p.e, lambda p: [(p.t, 0, 24 - 9), (p.t + p.d, p.d / 2, 3), (p.t + p.d + p.e, (p.d - p.e) / 2, 3), (p.t + p.e, -p.e / 2, 3)], t=.1, d=.06, e=.04)
def pads_that_overlap(m, p):
    return m.box(6, 4, p.t) + bx(m, (1, 3), (.5, 3.5), (0, p.t + p.d)) + bx(m, (2, 4), (.5, 3.5), (-p.e, p.t))


@part(lambda p: (24 - pi * .25) * p.t + pi * (1 - .25) * p.d, lambda p: [(p.t, 0, 24 - pi), (p.t + p.d, p.d / 2, pi * .75)], t=.1, d=.06)
def reinforced_hole(m, p):
    return m.box(6, 4, p.t) + m.cylinder(1, p.t + p.d, origin=(3, 2, 0)) - m.cylinder(.5, 2, origin=(3, 2, -1))


@part(lambda p: 3 * (2 * p.t + 2 * p.u + p.c * (p.t + p.u) / 2), None, t=.1, u=.2, c=1.5)
def ply_drop_ramp(m, p):
    return m.polygon([(0, 0, 0), (4 + p.c, 0, 0), (4 + p.c, 0, p.t), (2 + p.c, 0, p.t), (2, 0, p.u), (0, 0, p.u)]).extrude((0, 3, 0))


@part(lambda p: 15 * p.t + 18 * p.d, lambda p: [(p.t, 0, 6)] + [(p.t + k * p.d, k * p.d / 2, 3) for k in (1, 2, 3)], t=.1, d=.02)
def ply_drop_stairs(m, p):
    return m.box(5, 3, p.t).fuse(*[m.box(k, 3, p.t + (4 - k) * p.d) for k in (3, 2, 1)])


@part(lambda p: 3 * (2 * p.t + 4 * p.u), lambda p: [(p.u, 0, 12), (p.t, (p.t - p.u) / 2, 6)], t=.1, u=.2)
def tailored_blank(m, p):
    return m.box(2, 3, p.t) + bx(m, (2, 6), (0, 3), (0, p.u))


@part(lambda p: 3 * (2 * p.t + 4 * p.u), lambda p: [(p.u, 0, 12), (p.t, 0, 6)], t=.1, u=.2)
def step_in_the_middle(m, p):
    return bx(m, (0, 2), (0, 3), (-p.t / 2, p.t / 2)) + bx(m, (2, 6), (0, 3), (-p.u / 2, p.u / 2))


@part(lambda p: 24 * p.t + 6 * p.b * p.d + 6 * p.h * p.w, lambda p: [(p.t, 0, 24 - 6 * p.b), (p.t + p.d, p.d / 2, 6 * p.b), (p.w, 0, 6 * (p.h + p.d + p.t / 2))], t=.05, d=.04, b=.8, w=.08, h=.6)
def padded_web(m, p):
    return m.box(6, 4, p.t) + bx(m, (0, 6), (2 - p.b / 2, 2 + p.b / 2), (0, p.t + p.d)) + bx(m, (0, 6), (2 - p.w / 2, 2 + p.w / 2), (0, p.t + p.d + p.h))


@part(lambda p: 6 * (2.5 * p.t + 1.5 * p.u) + 3 * p.w * (2 * p.h - p.t - p.u), lambda p: [(p.t, 0, 15), (p.u, (p.u - p.t) / 2, 9), (p.w, 0, 6 * (p.h - p.t / 2))], t=.05, u=.09, w=.08, h=.6)
def web_at_a_step(m, p):
    return bx(m, (0, 6), (0, 2.5), (0, p.t)) + bx(m, (0, 6), (2.5, 4), (0, p.u)) + bx(m, (0, 6), (2.5 - p.w / 2, 2.5 + p.w / 2), (0, p.h))


@part(lambda p: 24 * p.t + (4 + 4 * p.d + 4 / 3 * p.d**2) * p.d, None, t=.1, d=.05)
def pad_with_chamfer(m, p):
    s = bx(m, (2, 4), (1, 3), (0, p.t + p.d))
    low = m.polygon([(2 - p.d, 1 - p.d, p.t), (4 + p.d, 1 - p.d, p.t), (4 + p.d, 3 + p.d, p.t), (2 - p.d, 3 + p.d, p.t)])
    top = m.polygon([(2, 1, p.t + p.d), (4, 1, p.t + p.d), (4, 3, p.t + p.d), (2, 3, p.t + p.d)])
    return m.box(6, 4, p.t) + s + m.loft([low, top], ruled=True)


@part(lambda p: 4 * pi * (1 - (1 - p.t)**2) + pi * ((1 + p.d)**2 - 1), lambda p: [(p.t, 0, 2 * pi * (1 - p.t / 2) * 3), (p.t + p.d, p.d / 2, 2 * pi * (1 - p.t / 2))], t=.06, d=.05)
def tube_with_thick_band(m, p):
    return m.cylinder(1, 4) + m.cylinder(1 + p.d, 1, origin=(0, 0, 1.5)) - m.cylinder(1 - p.t, 6, origin=(0, 0, -1))


@part(lambda p: 3 * (4 * p.t + 2 * p.d + (pi / 2) * (p.r + p.t / 2) * p.t + 2 * p.t),
      lambda p: [(p.t, 0, 3 * (2 + 2 + (pi / 2) * (p.r + p.t / 2))), (p.t + p.d, -p.d / 2, 6)], t=.1, r=.4, d=.05)
def bend_with_pad(m, p):
    """Flat part 4 long, half of it thicker at the outside, a bend with the inner radius r, and a flange of 2."""
    e = p.r + p.t
    out = m.wire(m.line((0, 0, 0), (4, 0, 0)), m.arc(e, -pi / 2, 0, (4, 0, e), normal=(0, -1, 0), xdir=(1, 0, 0)), m.line((4 + e, 0, e), (4 + e, 0, e + 2)), m.line((4 + e, 0, e + 2), (4 + p.r, 0, e + 2)),
                 m.line((4 + p.r, 0, e + 2), (4 + p.r, 0, e)), m.arc(p.r, 0, -pi / 2, (4, 0, e), normal=(0, -1, 0), xdir=(1, 0, 0)), m.line((4, 0, p.t), (0, 0, p.t)), m.line((0, 0, p.t), (0, 0, 0)))
    return m.face(out).extrude((0, 3, 0)) + bx(m, (1, 3), (0, 3), (-p.d, p.t))


# ------------------------------------------------------------------------------------------------ stiffeners with feet, in one piece and bonded
def feet(kind, one, **d):
    """Volume and walls of a panel 6 x 4 with one stiffener whose foot is a part of the skin, or bonded to it."""
    def volume(p):
        k = p.f * p.s + (p.b * p.s + (p.h - 2 * p.s) * p.w if kind == "Z" else (p.h - p.s) * p.w)
        return 6 * (4 * p.t + k)

    def walls(p):
        web = p.h + p.t / 2 - (p.s / 2 if kind == "Z" else 0)
        r = [(p.w, 0, 6 * web)] + ([(p.s, 0, 6 * (p.b - p.w / 2))] if kind == "Z" else [])
        f = p.f if kind == "T" else p.f - p.w / 2
        return r + ([(p.t, 0, 6 * (4 - f)), (p.t + p.s, p.s / 2, 6 * f)] if one else [(p.t, 0, 24), (p.s, (p.t + p.s) / 2, 6 * f)])
    return part(volume, walls, 1 if one else 2, t=.05, s=.04, w=.06, h=.6, f=.8, **d)


def stiffener(m, p, kind):
    """Foot of the width f and thickness s on z = t, web of the thickness w, height h with the foot; the web of Z and L lies at the end y = 2 of the foot."""
    a, b = p.t, p.t + p.h
    if kind == "T":
        yz = [(2 - p.f / 2, a), (2 + p.f / 2, a), (2 + p.f / 2, a + p.s), (2 + p.w / 2, a + p.s), (2 + p.w / 2, b), (2 - p.w / 2, b), (2 - p.w / 2, a + p.s), (2 - p.f / 2, a + p.s)]
    elif kind == "L":
        yz = [(2 - p.f, a), (2, a), (2, b), (2 - p.w, b), (2 - p.w, a + p.s), (2 - p.f, a + p.s)]
    else:
        yz = [(2 - p.f, a), (2, a), (2, b - p.s), (2 - p.w + p.b, b - p.s), (2 - p.w + p.b, b), (2 - p.w, b), (2 - p.w, a + p.s), (2 - p.f, a + p.s)]
    return prism(m, yz, 6)


for _k, _d in (("T", {}), ("L", {}), ("Z", dict(b=.5))):
    def _one(m, p, k=_k):
        return m.box(6, 4, p.t) + stiffener(m, p, k)

    def _two(m, p, k=_k):
        return [m.box(6, 4, p.t), stiffener(m, p, k)]
    _one.__name__, _two.__name__ = f"{_k}_with_foot", f"{_k}_bonded"
    feet(_k, True, **_d)(_one)
    feet(_k, False, **_d)(_two)


def hat(m, p):
    """Hat with vertical webs: cap of the width c, feet of the width f outside of the webs, one thickness s."""
    a, b, y = p.t, p.t + p.h, p.c / 2
    r = [(y + p.f, a), (y + p.f, a + p.s), (y, a + p.s), (y, b)]
    i = [(y - p.s, b - p.s), (y - p.s, a)]
    P = [*r, *[(-u, v) for u, v in r[::-1]], *[(-u, v) for u, v in i[::-1]], *i]
    return prism(m, [(2 + u, v) for u, v in P], 6)


_hat = lambda p: 6 * (4 * p.t + 2 * p.f * p.s + 2 * p.s * p.h + (p.c - 2 * p.s) * p.s)
_hatw = lambda p: [(p.s, 0, 6 * (p.c - p.s) + 12 * (p.h - p.s / 2 + p.t / 2))]


@part(_hat, lambda p: _hatw(p) + [(p.t, 0, 24 - 12 * (p.f + p.s / 2)), (p.t + p.s, p.s / 2, 12 * (p.f + p.s / 2))], t=.05, s=.04, h=.6, f=.4, c=1.)
def hat_with_feet(m, p):
    return m.box(6, 4, p.t) + hat(m, p)


@part(_hat, lambda p: _hatw(p) + [(p.t, 0, 24), (p.s, (p.t + p.s) / 2, 12 * (p.f + p.s / 2))], 2, t=.05, s=.04, h=.6, f=.4, c=1.)
def hat_bonded(m, p):
    return [m.box(6, 4, p.t), hat(m, p)]


# ------------------------------------------------------------------------------------------------ joints of plates
@part(lambda p: 3 * 5 * 2 * p.t, lambda p: [(p.t, 0, 12), (2 * p.t, p.t / 2, 3), (p.t, p.t, 12)], t=.1)
def lap_joint_in_one_piece(m, p):
    return bx(m, (0, 5), (0, 3), (0, p.t)) + bx(m, (4, 9), (0, 3), (p.t, 2 * p.t))


@part(lambda p: 3 * 5 * 2 * p.t, lambda p: [(p.t, 0, 15), (p.t, p.t, 15)], 2, t=.1)
def lap_joint(m, p):
    return [bx(m, (0, 5), (0, 3), (0, p.t)), bx(m, (4, 9), (0, 3), (p.t, 2 * p.t))]


@part(lambda p: 3 * (8 * p.t + 4 * p.s), lambda p: [(p.t, 0, 24), (p.s, (p.t + p.s) / 2, 12)], 4, t=.1, s=.06)
def butt_joint_with_straps(m, p):
    return [bx(m, (0, 4), (0, 3), (0, p.t)), bx(m, (4, 8), (0, 3), (0, p.t)), bx(m, (3, 5), (0, 3), (p.t, p.t + p.s)), bx(m, (3, 5), (0, 3), (-p.s, 0))]


@part(lambda p: 6 * (2 * 2 * p.t + 2 * (1 - 2 * p.t) * p.w) + p.w * (2 - 2 * p.w) * (1 - 2 * p.t),
      lambda p: [(p.t, 0, 12 * (2 - p.w)), (p.w, 0, 12 * (1 - p.t) + (2 - p.w) * (1 - p.t))], 5, t=.1, w=.08)
def welded_box(m, p):
    k = (p.t, 1 - p.t)
    return [bx(m, (0, 6), (0, 2), (0, p.t)), bx(m, (0, 6), (0, 2), (1 - p.t, 1)), bx(m, (0, 6), (0, p.w), k), bx(m, (0, 6), (2 - p.w, 2), k), bx(m, (3 - p.w / 2, 3 + p.w / 2), (p.w, 2 - p.w), k)]


@part(lambda p: 6 * (2 * p.t + 1 * p.w + 1.4 * p.s), lambda p: [(p.t, 0, 12), (p.w, 0, 6 * (1 + p.t / 2)), (p.s, (p.t + p.s) / 2, 8.4)], 2, t=.08, w=.06, s=.05)
def tee_with_cover_plate(m, p):
    return [m.box(6, 2, p.t) + bx(m, (0, 6), (1 - p.w / 2, 1 + p.w / 2), (0, p.t + 1)), bx(m, (0, 6), (.3, 1.7), (-p.s, 0))]


@part(lambda p: 12 * p.t + 1, lambda p: [(p.t, 0, 11)], t=.1)
def plate_with_block(m, p):
    """The block is not thin: the shell model has to say so."""
    return m.box(4, 3, p.t) + bx(m, (1, 2), (1, 2), (0, 1 + p.t))


def derivative(f, name):
    """Derivatives of a formula with respect to all parameters."""
    q = PARTS[name].params
    return {k: f(values(name, **{k: v + 1e-30j})) for k, v in q.items()}


def table(walls):
    """Areas summed up over equal thickness and distance of the offset."""
    r = {}
    for t, e, a in walls:
        k = (round(float(np.real(t)), 9), round(abs(float(np.real(e))), 9))
        r[k] = r.get(k, 0) + a
    return r


def check(name, s, r):
    """Walls against the formulas, and the volume against that of the solid: the difference is what the joints explain."""
    q = PARTS[name]
    out, ok = f"dV {100 * (r.volume / s.volume - 1):+.2f} %, joints {100 * r.joint_volume / s.volume:.2f} %, {len(r.shape.faces)} faces, {len(r.thick)} thick", True
    if q.walls:
        a, b = table(q.walls(values(name))), table([(w["thickness"][0], w["offset"][0], w["area"]) for w in r.walls])
        ok = a.keys() == b.keys() and all(abs(a[k] - b[k]) < 1e-9 * a[k] for k in a) and all(np.ptp(w["thickness"]) + np.ptp(w["offset"]) < 1e-9 for w in r.walls)
        if not ok:
            out += f"\n      formula {a}\n      sheets  {b}"
    return ("ok    " if ok else "WRONG ") + out, ok


def main(old):
    good = 0
    for name, q in PARTS.items():
        m, s = model(name)
        V = q.volume(values(name))
        assert len(s.solids) == q.solids and abs(s.volume / V - 1) < 1e-9, (name, len(s.solids), s.volume, V)
        t0 = time.perf_counter()
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            try:
                if old:
                    r = st.midsurface(s)
                    out = f"{len(r.faces)} faces, area {r.area:.6g}"
                    if q.walls:
                        A = sum(a for _, _, a in q.walls(values(name)))
                        out += f", expected {A:.6g}" + ("  WRONG" if abs(r.area / A - 1) > 1e-9 else "  ok")
                        good += abs(r.area / A - 1) < 1e-9
                else:
                    r = shell_model(s)
                    out, ok = check(name, s, r)
                    good += ok
            except Exception as e:
                out = f"{type(e).__name__}: {str(e)[:170]}"
        print(f"{name:26s}{1e3 * (time.perf_counter() - t0):7.1f} ms  {out}", *[f"\n      warns: {str(i.message)[:150]}" for i in w], flush=True)
    print(good, "of", len(PARTS), "as the formulas say")
    return good == len(PARTS)


if __name__ == "__main__":
    sys.exit(0 if main("old" in sys.argv[1:]) else 1)
