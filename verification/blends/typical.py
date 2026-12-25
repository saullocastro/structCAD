"""Typical requests of structural parts for fillets, chamfers, shells, offsets, thickening and draft. Every request is a function of a kernel K and of its parameters.
typical_sc.py and typical_occ.py give K the same few methods, so both programs get the same request; typical_table.py checks the results and writes the table.

Edges and faces are named by points on them. K.fillet(s, (r, points), (r2, points2), ...) asks for all edges in one call, each with its own radius.
Lengths are in mm, angles in radians. `exact` holds volumes known from a closed formula or an integral, written without a kernel."""
import math
from math import asin, atan, cos, pi, sin, sqrt, tan

CASES, exact = {}, {}


def case(group, **p):
    def add(f):
        CASES[f.__name__] = dict(group=group, make=f, p=p)
        return f
    return add


def volume(name):
    def add(f):
        exact[name] = f
        return f
    return add


def rect(x0, y0, x1, y1, z):
    """Middles of the four edges of a rectangle at height z: front, right, back, left."""
    return [((x0 + x1) / 2, y0, z), (x1, (y0 + y1) / 2, z), ((x0 + x1) / 2, y1, z), (x0, (y0 + y1) / 2, z)]


def uprights(x0, y0, x1, y1, z):
    return [(x0, y0, z), (x1, y0, z), (x1, y1, z), (x0, y1, z)]


def racetrack(K, x0, x1, y, R, z, h):
    """Prism with half circles at both ends."""
    return K.prism([(x0, y - R), ("line", (x1, y - R)), ("arc", (x1 + R, y), (x1, y + R)), ("line", (x0, y + R)), ("arc", (x0 - R, y), (x0, y - R))], z, h)


def spandrel(r):
    return (1 - pi / 4) * r * r


def rounded_floor(a, b, R, r):
    """What a floor blend of radius r leaves in a pocket a x b with vertical corners of radius R >= r: the sections shrink towards the floor."""
    # at the height z the outline is moved inwards by w = r - sqrt(r^2 - (r - z)^2)
    A0 = a * b - (4 - pi) * R * R
    P0 = 2 * (a + b) - (8 - 2 * pi) * R
    # area removed: P0 w - pi w^2; integrals of w and w^2 over 0..r
    I1, I2 = r * r * (1 - pi / 4), r**3 * (1 - pi / 2 + 2 / 3)
    return A0, P0 * I1 - pi * I2


# ---------------------------------------------------------------------------------------------------------------- machined pockets
def pocket(K, a, b, h, d, w):
    return K.cut(K.box(0, 0, 0, a, b, h), K.box(w, w, h - d, a - w, b - w, h + 10))


@case("pocket", R=6., d=20.)
def pocket_uprights(K, R, d):
    return K.fillet(pocket(K, 100, 60, 30, d, 10), (R, uprights(10, 10, 90, 50, 20)))


@volume("pocket_uprights")
def _(R, d):
    return 100 * 60 * 30 - d * (80 * 40 - (4 - pi) * R * R)


@case("pocket", r=4., d=20.)
def pocket_one_radius(K, r, d):
    return K.fillet(pocket(K, 100, 60, 30, d, 10), (r, uprights(10, 10, 90, 50, 20) + rect(10, 10, 90, 50, 30 - d)))


@volume("pocket_one_radius")
def _(r, d):
    A, w = rounded_floor(80, 40, r, r)
    return 100 * 60 * 30 - d * A + w


@case("pocket", R=8., r=3.)
def pocket_two_radii(K, R, r):
    return K.fillet(pocket(K, 100, 60, 30, 20, 10), (R, uprights(10, 10, 90, 50, 20)), (r, rect(10, 10, 90, 50, 10)))


@volume("pocket_two_radii")
def _(R, r):
    A, w = rounded_floor(80, 40, R, r)
    return 100 * 60 * 30 - 20 * A + w


@case("pocket", R=3., r=6.)
def pocket_larger_floor(K, R, r):
    return K.fillet(pocket(K, 100, 60, 30, 20, 10), (R, uprights(10, 10, 90, 50, 20)), (r, rect(10, 10, 90, 50, 10)))


@case("pocket", R=8., r=3.)
def pocket_outline_floor(K, R, r):
    s = K.cut(K.box(0, 0, 0, 100, 60, 30), K.fillet(K.box(10, 10, 10, 90, 50, 50), (R, uprights(10, 10, 90, 50, 30))))
    return K.fillet(s, (r, [(50, 10, 10)]))


exact["pocket_outline_floor"] = exact["pocket_two_radii"]


@case("pocket", R=8.)
def pocket_ball_corners(K, R):
    s = K.cut(K.box(0, 0, 0, 100, 60, 30), K.fillet(K.box(10, 10, 10, 90, 50, 50), (R, uprights(10, 10, 90, 50, 30))))
    return K.fillet(s, (R, [(50, 10, 10)]))


@volume("pocket_ball_corners")
def _(R):
    return exact["pocket_two_radii"](R, R)


@case("pocket", r=3., R=8.)
def pocket_island(K, r, R):
    s = K.fuse(pocket(K, 100, 60, 30, 20, 10), K.cylinder((50, 30, 10), R, 12))
    return K.fillet(s, (r, uprights(10, 10, 90, 50, 20) + rect(10, 10, 90, 50, 10) + [(50 + R, 30, 10), (50 - R, 30, 10)]))


@volume("pocket_island")
def _(r, R):
    A, w = rounded_floor(80, 40, r, r)
    s = (r**3 / 2 - (pi * r * r / 4) * (r - 4 * r / (3 * pi))) / spandrel(r)
    # s: way of the centroid of the spandrel from the boss
    return 100 * 60 * 30 - 20 * A + w + pi * R * R * 12 + 2 * pi * (R + s) * spandrel(r)


@case("pocket", r=3., c=1.5)
def pocket_floor_and_rim(K, r, c):
    s = K.fillet(pocket(K, 100, 60, 30, 20, 10), (r, uprights(10, 10, 90, 50, 20) + rect(10, 10, 90, 50, 10)))
    return K.chamfer(s, (c, rect(10, 10, 90, 50, 30)))


@case("pocket", r=4.)
def pocket_open_side(K, r):
    s = K.cut(K.box(0, 0, 0, 100, 60, 30), K.box(20, 10, 10, 120, 50, 50))
    return K.fillet(s, (r, [(20, 10, 20), (20, 50, 20), (60, 10, 10), (60, 50, 10), (20, 30, 10)]))


@case("pocket", r=3.)
def pocket_two_levels(K, r):
    s = K.cut(K.cut(K.box(0, 0, 0, 100, 60, 30), K.box(10, 10, 20, 90, 50, 50)), K.box(40, 20, 10, 80, 40, 50))
    return K.fillet(s, (r, uprights(10, 10, 90, 50, 25) + rect(10, 10, 90, 50, 20) + uprights(40, 20, 80, 40, 15) + rect(40, 20, 80, 40, 10)))


@case("pocket", R=6., r=2.)
def pocket_two_levels_flush(K, R, r):
    """The deep part shares a wall with the shallow one."""
    s = K.cut(K.cut(K.box(0, 0, 0, 100, 60, 30), K.box(10, 10, 20, 90, 50, 50)), K.box(50, 10, 10, 90, 50, 50))
    return K.fillet(s, (r, [(10, 10, 25), (10, 50, 25), (10, 30, 20), (30, 10, 20), (30, 50, 20), (50, 10, 15), (50, 50, 15), (50, 30, 10), (70, 10, 10), (70, 50, 10), (90, 30, 10), (90, 10, 15), (90, 50, 15), (90, 10, 25), (90, 50, 25)]))


@case("pocket", r=3., a=.1)
def pocket_drafted(K, r, a):
    s = K.draft(pocket(K, 100, 60, 30, 20, 10), a, [(50, 10, 20), (50, 50, 20), (10, 30, 20), (90, 30, 20)], (0, 0, 30), (0, 0, 1))
    w = 20 * tan(K.num(a))
    return K.fillet(s, (r, [(10 + w / 2, 10 + w / 2, 20), (90 - w / 2, 10 + w / 2, 20), (90 - w / 2, 50 - w / 2, 20), (10 + w / 2, 50 - w / 2, 20)] + rect(10 + w, 10 + w, 90 - w, 50 - w, 10)))


# ---------------------------------------------------------------------------------------------------------------- castings
def casting(K, a):
    s = K.draft(K.box(0, 0, 0, 80, 50, 30), a, [(40, 0, 15), (40, 50, 15), (0, 25, 15), (80, 25, 15)], (0, 0, 0), (0, 0, 1))
    w = 30 * tan(K.num(a))
    return s, w, uprights(w / 2, w / 2, 80 - w / 2, 50 - w / 2, 15), rect(w, w, 80 - w, 50 - w, 30)


@case("casting", a=.08, r=5.)
def casting_one_radius(K, a, r):
    s, w, up, top = casting(K, a)
    return K.fillet(s, (r, up + top))


@case("casting", a=.08, R=8., r=3.)
def casting_two_radii(K, a, R, r):
    s, w, up, top = casting(K, a)
    return K.fillet(s, (R, up), (r, top))


@case("casting", a=.08, R=10., r=3.)
def casting_boss(K, a, R, r):
    s = K.draft(K.fuse(K.box(0, 0, 0, 80, 50, 10), K.cylinder((40, 25, 10), R, 20)), a, [(40, 25 + R, 20), (40, 25 - R, 20)], (0, 0, 10), (0, 0, 1))
    w = 20 * tan(K.num(a))
    return K.fillet(s, (r, [(40, 25 + R, 10), (40, 25 - R, 10), (40, 25 + R - w, 30), (40, 25 - R + w, 30)]))


@case("casting", a=.05, r=4.)
def draft_after_foot(K, a, r):
    """The walls of a boss join its foot blend smoothly and do not reach the plate."""
    s = K.fillet(K.fuse(K.box(0, 0, 0, 80, 50, 10), K.box(20, 15, 10, 60, 35, 40)), (r, rect(20, 15, 60, 35, 10)))
    return K.draft(s, a, [(40, 15, 25), (40, 35, 25), (20, 25, 25), (60, 25, 25)], (0, 0, 10), (0, 0, 1))


@case("casting", a=.05, r=5.)
def draft_rounded_block(K, a, r):
    s = K.fillet(K.box(0, 0, 0, 80, 50, 30), (r, uprights(0, 0, 80, 50, 15)))
    return K.draft(s, a, [(40, 0, 15), (0, 25, 15), (40, 50, 15), (80, 25, 15), (r * (1 - sqrt(.5)), r * (1 - sqrt(.5)), 15), (80 - r * (1 - sqrt(.5)), r * (1 - sqrt(.5)), 15),
                          (r * (1 - sqrt(.5)), 50 - r * (1 - sqrt(.5)), 15), (80 - r * (1 - sqrt(.5)), 50 - r * (1 - sqrt(.5)), 15)], (0, 0, 0), (0, 0, 1))


@volume("draft_rounded_block")
def _(a, r):
    A, P, h, t = 80 * 50 - (4 - pi) * r * r, 260 - (8 - 2 * pi) * r, 30, tan(a)
    return A * h - P * t * h * h / 2 + pi * t * t * h**3 / 3 if r >= h * t else None


@case("casting", a=.05)
def draft_both_sides(K, a):
    return K.draft(K.box(0, 0, -20, 80, 50, 30), a, [(40, 0, 1), (40, 50, 1), (0, 25, 1), (80, 25, 1)], (0, 0, 0), (0, 0, 1), other=a)


@volume("draft_both_sides")
def _(a):
    t = tan(a)
    return sum(80 * 50 * h - 130 * t * h * h + 4 * t * t * h**3 / 3 for h in (20, 30))


@case("casting", a=.05, h=6.)
def draft_stepped_line(K, a, h):
    """The parting line of the long walls has a step."""
    line = [(-10, -10, 0), (35, -10, 0), (35, -10, h), (90, -10, h)]
    sheet = K.sheet(line, (0, 70, 0))
    return K.draft(K.box(0, 0, -20, 80, 50, 30), a, [(20, 0, 20), (20, 50, 20), (0, 25, 20), (80, 25, 20)], sheet, (0, 0, 1), other=a)


@case("casting", a=.05, h=6.)
def draft_sloped_line(K, a, h):
    """The step of the parting line is sloped, as it is made in practice."""
    sheet = K.sheet([(-10, -10, 0), (35, -10, 0), (45, -10, h), (90, -10, h)], (0, 70, 0))
    return K.draft(K.box(0, 0, -20, 80, 50, 30), a, [(20, 0, 20), (20, 50, 20), (0, 25, 20), (80, 25, 20)], sheet, (0, 0, 1), other=a)


@volume("draft_sloped_line")
def _(a, h):
    """Every part of the line has a plane of slope a; the depth of a wall at (x, z) is the middle one of the three. Exact: linear in x between the ridges, cubic in z."""
    t, s = tan(a), h / 10
    c = sin(a) / sqrt(1 - sin(a)**2 * (1 + s * s))                      # depth per height over the sloped part
    v = 0
    for lo, hi in ((-20, 0), (0, h), (h, 30)):
        for g in (-sqrt(.6), 0, sqrt(.6)):
            z, w = (lo + hi) / 2 + g * (hi - lo) / 2, (8 if g == 0 else 5) / 18 * (hi - lo)
            up = 1 if z > 0 else -1
            depth = lambda x: sorted((up * t * z, up * c * (z - s * (x - 35)), up * t * (z - h)))[1]
            left, right = 35 + (z - t * z / c) / s, 35 + (z - t * (z - h) / c) / s      # the ridges from the two corners
            if 0 < z < h:                                               # above the line on the left, below it on the right
                f = [lambda x: min(t * z, c * (z - s * (x - 35)))] * 2 + [lambda x: min(t * (h - z), c * (s * (x - 35) - z))] * 2
                xs = [t * z, left, 35 + z / s, right, 80 - t * (h - z)]
            else:
                f, xs = [depth] * 3, [t * abs(z), left, right, 80 - t * abs(z - h)]
            v += w * sum((q - p) * (50 - k(p) - k(q)) for p, q, k in zip(xs, xs[1:], f))
    return v


@case("casting", a=.03, r=3.)
def draft_rib_and_blends(K, a, r):
    s = K.draft(K.fuse(K.box(0, 0, 0, 100, 60, 8), K.box(20, 27, 8, 80, 33, 30)), a, [(50, 27, 20), (50, 33, 20), (20, 30, 20), (80, 30, 20)], (0, 0, 30), (0, 0, 1))
    w = 22 * tan(K.num(a))
    return K.fillet(s, (r, rect(20 - w, 27 - w, 80 + w, 33 + w, 8)))


# ---------------------------------------------------------------------------------------------------------------- brackets
def angle(K, t=5.):
    return K.fuse(K.box(0, 0, 0, 60, 40, t), K.box(0, 0, 0, t, 40, 50))


@case("bracket", r=4., t=5.)
def bracket_bend(K, r, t):
    return K.fillet(angle(K, t), (r, [(t, 20, t)]), (r + t, [(0, 20, 0)]))


@volume("bracket_bend")
def _(r, t):
    return 40 * (60 * t + 50 * t - t * t + spandrel(r) - spandrel(r + t))


def gusset(K, t=5.):
    s = K.fuse(angle(K, t), K.prism_y([(t, t), (40, t), (t, 35)], 17, 6))
    return s, [(t, 5, t), (t, 35, t)], [(20, 17, t), (20, 23, t), (t, 17, 20), (t, 23, 20)]


@case("bracket", r=3.)
def bracket_gusset(K, r):
    s, bend, sides = gusset(K)
    return K.fillet(s, (r, bend + sides))


@case("bracket", R=5., r=2.)
def bracket_gusset_two_radii(K, R, r):
    s, bend, sides = gusset(K)
    return K.fillet(s, (R, bend), (r, sides))


@case("bracket", r=2.)
def bracket_gusset_sides_only(K, r):
    s, bend, sides = gusset(K)
    return K.fillet(s, (r, sides))


@case("bracket", r=5.)
def flange_holes_in_blend(K, r):
    """The holes for the bolts cut the blend between the pipe and the flange."""
    s = K.fuse(K.cylinder((0, 0, 0), 50, 8), K.cylinder((0, 0, 8), 25, 40))
    s = K.fillet(K.cut(s, K.cylinder((0, 0, -5), 20, 80)), (r, [(0, 25, 8), (0, -25, 8)]))
    for i in range(4):
        w = pi / 4 + i * pi / 2
        s = K.cut(s, K.cylinder((33 * cos(w), 33 * sin(w), -5), 5, 60))
    return s


@case("bracket", r=5.)
def flange_blend_after_holes(K, r):
    """The same, but the holes are there before the blend, which has to run into them."""
    s = K.cut(K.fuse(K.cylinder((0, 0, 0), 50, 8), K.cylinder((0, 0, 8), 25, 40)), K.cylinder((0, 0, -5), 20, 80))
    for i in range(4):
        w = pi / 4 + i * pi / 2
        s = K.cut(s, K.cylinder((33 * cos(w), 33 * sin(w), -5), 5, 60))
    return K.fillet(s, (r, [(0, 25, 8), (0, -25, 8)]))


def wall_and_foot(K):
    """Plate with a wall along one side; the foot of the wall is the edge x = 10, z = 10."""
    return K.fuse(K.box(0, 0, 0, 80, 60, 10), K.box(0, 0, 10, 10, 60, 40))


@case("feature", r=5., R=3.)
def foot_after_hole(K, r, R):
    """A bolt hole so close to a wall that the fillet of the foot runs into it."""
    return K.fillet(K.cut(wall_and_foot(K), K.cylinder((15.5, 30, -5), R, 60)), (r, [(10, 5, 10)]))


@case("feature", r=5., w=3.)
def foot_after_pocket(K, r, w):
    return K.fillet(K.cut(wall_and_foot(K), K.box(10 + w, 20, 6, 40, 40, 60)), (r, [(10, 5, 10)]))


@case("feature", r=5., w=4.)
def foot_after_slot(K, r, w):
    """A slot along the foot, open at one end of the plate."""
    return K.fillet(K.cut(wall_and_foot(K), K.box(12, -5, 6, 12 + w, 35, 60)), (r, [(10, 45, 10)]))


@case("feature", r=5., w=4.)
def foot_after_boss(K, r, w):
    """A pad on the plate, inside the reach of the fillet."""
    return K.fillet(K.fuse(wall_and_foot(K), K.box(13, 25, 5, 40, 25 + 2 * w, 25)), (r, [(10, 5, 10)]))


@case("feature", r=5., R=3.)
def rim_after_hole(K, r, R):
    """The outer edge of a plate is rounded; a hole stands at 4 from it."""
    return K.fillet(K.cut(K.box(0, 0, 0, 80, 60, 20), K.cylinder((76, 30, -5), R, 60)), (r, [(80, 30, 20)]))


@case("feature", r=6., w=8.)
def rim_after_notch(K, r, w):
    """A notch, less deep than the radius, divides the edge."""
    return K.fillet(K.cut(K.box(0, 0, 0, 80, 60, 20), K.box(60, 26, 16, 90, 26 + w, 60)), (r, [(80, 5, 20), (80, 55, 20)]))


@case("feature", c=4., R=3.)
def chamfer_after_hole(K, c, R):
    return K.chamfer(K.cut(wall_and_foot(K), K.cylinder((14.5, 30, -5), R, 60)), (c, [(10, 5, 10)]))


def strip(r, *x):
    """Integral over x of the height of a foot fillet of radius r at the distance x from the wall, times a width: x = (from, to, width(x))."""
    a, b, f = x
    n = 200000
    # substitution x = b - (b - a) t^2 takes the root of the circle and of a round hole out of the borders
    g = lambda t: (lambda q: (r - sqrt(max(0., r * r - (r - q)**2))) * f(q) * (b - a) * 2 * t)(b - (b - a) * t * t)
    h = 1 / n
    return h / 3 * (g(0) + g(1) + 4 * sum(g((2 * i + 1) * h) for i in range(n // 2)) + 2 * sum(g(2 * i * h) for i in range(1, n // 2)))


@volume("foot_after_pocket")
def _(r, w):
    return 66000 - (30 - w) * 20 * 4 + spandrel(r) * 60 - 20 * strip(r, w, r, lambda q: 1.)


@volume("foot_after_slot")
def _(r, w):
    return 66000 - w * 4 * 35 + spandrel(r) * 60 - 35 * strip(r, 2, min(r, 2 + w), lambda q: 1.)


@volume("foot_after_boss")
def _(r, w):
    return 66000 + 27 * 2 * w * 15 + spandrel(r) * 60 - 2 * w * strip(r, 3, r, lambda q: 1.)


@volume("rim_after_notch")
def _(r, w):
    a = sqrt(r * r - (r - 4)**2)                            # half chord of the ball at the height of the floor, 4 below the edge
    above = 4 * r - (r * r * (pi / 2 - asin((r - 4) / r)) - (r - 4) * a) / 2      # what the ball leaves there above the floor, in the section
    return 96000 - 20 * 4 * w - spandrel(r) * 60 + above * w


def chord(R, c):
    return lambda q: 2 * sqrt(max(0., R * R - (q - c)**2))


@volume("foot_after_hole")
def _(r, R):
    return 66000 - 10 * pi * R * R + spandrel(r) * 60 - strip(r, 5.5 - R, r, chord(R, 5.5))


@volume("rim_after_hole")
def _(r, R):
    return 96000 - 20 * pi * R * R - spandrel(r) * 60 + strip(r, 4 - R, r, chord(R, 4))


@volume("chamfer_after_hole")
def _(c, R):
    # integral of (c - q) times the chord from the left end of the hole to c, with y = q - 4.5
    y = c - 4.5
    A, S = y * sqrt(R * R - y * y) + R * R * (asin(y / R) + pi / 2), -2 / 3 * (R * R - y * y)**1.5
    return 66000 - 10 * pi * R * R + 30 * c * c - (y * A - S)


@case("bracket", r=4., c=1.)
def lug(K, r, c):
    s = K.fuse(K.box(-30, -20, -6, 30, 20, 0), K.prism_y([(-12, 0), ("line", (12, 0)), ("line", (12, 25)), ("arc", (0, 37), (-12, 25)), ("line", (-12, 0))], -4, 8))
    s = K.cut(s, K.cylinder((0, -20, 25), 6, 40, (0, 1, 0)))
    s = K.fillet(s, (r, rect(-12, -4, 12, 4, 0)))
    return K.chamfer(s, (c, [(0, -4, 31), (0, 4, 31), (0, -4, 19), (0, 4, 19)]))


@case("bracket", r=3., R=8.)
def racetrack_foot(K, r, R):
    s = K.fuse(K.box(0, 0, 0, 100, 40, 6), racetrack(K, 30, 70, 20, R, 6, 20))
    return K.fillet(s, (r, [(50, 20 - R, 6)]))


@case("bracket", t=2., r=3.)
def bent_sheet_one_side(K, t, r):
    s = K.sheet([(0, 0, 0), (40, 0, 0), (40, 0, 30), (70, 0, 30)], (0, 25, 0))
    s = K.thicken(s, t, (20, 12, .1))
    return K.fillet(s, (r, [(40 - t, 12, t), (40, 12, 30)]), (r + t, [(40, 12, 0), (40 - t, 12, 30 + t)]))


@volume("bent_sheet_one_side")
def _(t, r):
    return 25 * (t * (40 + 30 + 30 + t - t) + 2 * spandrel(r) - 2 * spandrel(r + t))


# ---------------------------------------------------------------------------------------------------------------- ribs
def rib_web(K):
    """A plate with a web and a rib that ends on it."""
    return K.fuse(K.fuse(K.box(0, 0, 0, 80, 60, 6), K.box(0, 0, 6, 6, 60, 40)), K.box(6, 27, 6, 80, 33, 25))


@case("rib", r=3.)
def rib_on_web(K, r):
    return K.fillet(rib_web(K), (r, [(40, 27, 6), (40, 33, 6), (6, 27, 15), (6, 33, 15), (6, 10, 6), (6, 50, 6), (6, 30, 25)]))


@case("rib", r=2., R=4.)
def rib_on_web_two_radii(K, r, R):
    return K.fillet(rib_web(K), (R, [(6, 10, 6), (6, 50, 6)]), (r, [(40, 27, 6), (40, 33, 6), (6, 27, 15), (6, 33, 15), (6, 30, 25)]))


@case("rib", r=3.)
def rib_on_web_sides(K, r):
    """All edges of the foot, but not the one at the top of the rib."""
    return K.fillet(rib_web(K), (r, [(40, 27, 6), (40, 33, 6), (6, 27, 15), (6, 33, 15), (6, 10, 6), (6, 50, 6)]))


@case("rib", r=2.)
def rib_sloped_end(K, r):
    s = K.fuse(K.box(0, 0, 0, 100, 40, 5), K.prism_y([(10, 5), (90, 5), (60, 25), (40, 25)], 17, 6))
    return K.fillet(s, (r, rect(10, 17, 90, 23, 5)))


@case("rib", t=6.)
def rib_full_round(K, t):
    s = K.fuse(K.box(0, 0, 0, 100, 40, 5), K.box(0, 17, 5, 100, 17 + t, 25))
    return K.fillet(s, (t / 2, [(50, 17, 25), (50, 17 + t, 25)]))


@volume("rib_full_round")
def _(t):
    return 100 * (40 * 5 + 20 * t - 2 * spandrel(t / 2))


@case("rib", t=6., r=3.)
def rib_round_top_and_foot(K, t, r):
    s = K.fuse(K.box(0, 0, 0, 100, 40, 5), K.box(0, 17, 5, 100, 17 + t, 25))
    return K.fillet(s, (r, [(50, 17, 5), (50, 17 + t, 5)]), (r - .5, [(50, 17, 25), (50, 17 + t, 25)]))


@volume("rib_round_top_and_foot")
def _(t, r):
    return 100 * (40 * 5 + 20 * t + 2 * spandrel(r) - 2 * spandrel(r - .5))


@case("rib", r=3.)
def ribs_crossing(K, r):
    s = K.fuse(K.fuse(K.box(0, 0, 0, 80, 80, 5), K.box(0, 37, 5, 80, 43, 25)), K.box(37, 0, 5, 43, 80, 25))
    return K.fillet(s, (r, [(x, y, 5) for x in (15, 65) for y in (37, 43)] + [(x, y, 5) for y in (15, 65) for x in (37, 43)] + [(x, y, 15) for x in (37, 43) for y in (37, 43)]))


@case("rib", R=2.9, r=2.)
def rib_rounded_ends(K, R, r):
    """The upright edges first, then the top and the foot around the whole rib."""
    s = K.fuse(K.box(0, 0, 0, 100, 40, 5), K.box(20, 17, 5, 80, 23, 25))
    return K.fillet(s, (R, uprights(20, 17, 80, 23, 15)), (r, rect(20, 17, 80, 23, 5) + rect(20, 17, 80, 23, 25)))


# ---------------------------------------------------------------------------------------------------------------- bosses on curved skins
def skin(K, R=100., t=4.):
    return K.prism_y([(-R * sin(.5), R * cos(.5)), ("arc", (0, R), (R * sin(.5), R * cos(.5))), ("line", ((R - t) * sin(.5), (R - t) * cos(.5))), ("arc", (0, R - t), (-(R - t) * sin(.5), (R - t) * cos(.5))), ("line", (-R * sin(.5), R * cos(.5)))], 0, 80)


@case("boss", r=3., b=10.)
def boss_on_skin(K, r, b):
    s = K.fuse(skin(K), K.cylinder((0, 40, 98), b, 17))
    return K.fillet(s, (r, [(0, 40 + b, 100), (0, 40 - b, 100)]))


@case("boss", r=3., b=10.)
def boss_on_skin_bored(K, r, b):
    s = K.fuse(skin(K), K.cylinder((0, 40, 98), b, 17))
    s = K.cut(s, K.cylinder((0, 40, 80), 5, 60))
    s = K.fillet(s, (r, [(0, 40 + b, 100), (0, 40 - b, 100)]))
    return K.chamfer(s, (1, [(0, 40 + b, 115), (0, 40 - b, 115), (0, 45, 115), (0, 35, 115)]))


@case("boss", r=3., w=.3)
def boss_inclined(K, r, w):
    d = (K.sin(w), 0, K.cos(w))
    s = K.fuse(K.box(-40, -30, -6, 40, 30, 0), K.cylinder((-4 * d[0], 0, -4 * d[2]), 10, 34, d))
    return K.fillet(s, (r, [(0, 10, 0), (0, -10, 0)]))


@case("boss", r=3.)
def boss_on_sphere(K, r):
    s = K.fuse(K.sphere((0, 0, 0), 40), K.cylinder((0, 0, 0), 10, 55))
    return K.fillet(s, (r, [(0, 10, sqrt(1500)), (0, -10, sqrt(1500))]))


@case("boss", r=3., x=4.)
def boss_half_in_wall(K, r, x):
    """A screw boss that is partly inside of the wall: its foot, the wall and the plate."""
    s = K.fuse(K.fuse(K.box(0, 0, 0, 80, 60, 6), K.box(0, 0, 6, 6, 60, 40)), K.cylinder((6 + x, 30, 6), 8, 24))
    y = sqrt(64 - K.num(x)**2)
    return K.fillet(s, (r, [(6, 10, 6), (6, 50, 6), (6 + K.num(x) + 8 * cos(.6), 30 + 8 * sin(.6), 6), (6, 30 - y, 20), (6, 30 + y, 20)]))


@case("boss", r=3., b=10.)
def boss_tangent_to_side(K, r, b):
    """A boss flush with the side of the plate: the foot blend ends there."""
    s = K.fuse(K.box(0, 0, 0, 80, 50, 8), K.cylinder((40, b, 8), b, 20))
    return K.fillet(s, (r, [(40, 2 * b, 8)]))


# ---------------------------------------------------------------------------------------------------------------- stiffened panels
def blades(K, n=3, t=3.):
    s = K.box(0, 0, 0, 150, 40 * n, 3)
    for i in range(n):
        s = K.fuse(s, K.box(0, 20 + 40 * i, 3, 150, 20 + 40 * i + t, 28))
    return s


@case("panel", r=4., t=3.)
def panel_blades(K, r, t):
    return K.fillet(blades(K, 3, t), (r, [(75, 20 + 40 * i + z * t, 3) for i in range(3) for z in (0, 1)]))


@volume("panel_blades")
def _(r, t):
    return 150 * (120 * 3 + 3 * (25 * t + 2 * spandrel(r)))


@case("panel", r=4., t=3.)
def panel_runout(K, r, t):
    """Stiffeners with sloped ends before the end of the panel."""
    s, p = K.box(0, 0, 0, 200, 80, 3), []
    for y in (20, 60):
        s = K.fuse(s, K.prism_y([(20, 3), (180, 3), (180, 6), (140, 28), (60, 28), (20, 6)], y, t))
        p += [(100, y, 3), (100, y + t, 3), (20, y + t / 2, 3), (180, y + t / 2, 3)]
    return K.fillet(s, (r / 2, p))


@case("panel", r=3., R=2.)
def panel_tee(K, r, R):
    s = K.fuse(K.fuse(K.box(0, 0, 0, 150, 60, 3), K.box(0, 28.5, 3, 150, 31.5, 28)), K.box(0, 18, 28, 150, 42, 31))
    return K.fillet(s, (r, [(75, 28.5, 3), (75, 31.5, 3)]), (R, [(75, 28.5, 28), (75, 31.5, 28)]))


@volume("panel_tee")
def _(r, R):
    return 150 * (180 + 75 + 72 + 2 * spandrel(r) + 2 * spandrel(R))


@case("panel", R=8., r=3.)
def panel_orthogrid(K, R, r):
    s, up, fl = K.box(0, 0, 0, 130, 88, 20), [], []
    for i in range(3):
        for j in range(2):
            q = (4 + 42 * i, 4 + 42 * j, 42 + 42 * i, 42 + 42 * j)
            s = K.cut(s, K.box(q[0], q[1], 3, q[2], q[3], 40))
            up, fl = up + uprights(*q, 12), fl + rect(*q, 3)
    return K.fillet(s, (R, up), (r, fl))


@volume("panel_orthogrid")
def _(R, r):
    A, w = rounded_floor(38, 38, R, r)
    return 130 * 88 * 20 - 6 * (17 * A - w)


@case("panel", r=3.)
def panel_isogrid(K, r):
    s, e = K.box(0, 0, 0, 120, 70, 16), []
    for p in ([(8, 8), (68, 8), (38, 60)], [(75, 10), (112, 60), (47, 60)]):
        s = K.cut(s, K.prism([p[0], *(("line", q) for q in p[1:]), ("line", p[0])], 3, 30))
        e += [(*q, 10) for q in p] + [((p[i][0] + p[i - 1][0]) / 2, (p[i][1] + p[i - 1][1]) / 2, 3) for i in range(3)]
    return K.fillet(s, (r, e))


@case("panel", R=6., r=2.)
def panel_isogrid_two_radii(K, R, r):
    s, e, f = K.box(0, 0, 0, 120, 70, 16), [], []
    for p in ([(8, 8), (68, 8), (38, 60)], [(75, 10), (112, 60), (47, 60)]):
        s = K.cut(s, K.prism([p[0], *(("line", q) for q in p[1:]), ("line", p[0])], 3, 30))
        e, f = e + [(*q, 10) for q in p], f + [((p[i][0] + p[i - 1][0]) / 2, (p[i][1] + p[i - 1][1]) / 2, 3) for i in range(3)]
    return K.fillet(s, (R, e), (r, f))


@case("panel", r=3.)
def panel_curved_skin(K, r):
    """Blades along the axis of a curved skin, on its outer side."""
    s, e = skin(K), []
    for w in (-.25, 0, .25):
        d, n = (sin(w), cos(w)), (cos(w), -sin(w))
        p = [(d[0] * h + n[0] * z, d[1] * h + n[1] * z) for h, z in ((98, -1.5), (98, 1.5), (118, 1.5), (118, -1.5))]
        s = K.fuse(s, K.prism_y([p[0], *(("line", q) for q in p[1:]), ("line", p[0])], 0, 80))
        h = sqrt(100**2 - 1.5**2)
        e += [(d[0] * h + n[0] * z, 40, d[1] * h + n[1] * z) for z in (-1.5, 1.5)]
    return K.fillet(s, (r, e))


# ---------------------------------------------------------------------------------------------------------------- corners
@case("corner", a=3., b=6., c=9.)
def corner_three_radii(K, a, b, c):
    return K.fillet(K.box(0, 0, 0, 60, 50, 40), (a, [(30, 50, 40)]), (b, [(60, 25, 40)]), (c, [(60, 50, 20)]))


@case("corner", R=9., r=3.)
def corner_two_radii(K, R, r):
    """A large radius on the upright edge and a small one around the top."""
    return K.fillet(K.box(0, 0, 0, 60, 50, 40), (R, [(60, 50, 20)]), (r, [(30, 50, 40), (60, 25, 40)]))


@case("corner", R=8., r=3.)
def block_two_radii(K, R, r):
    return K.fillet(K.box(0, 0, 0, 60, 50, 40), (R, uprights(0, 0, 60, 50, 20)), (r, rect(0, 0, 60, 50, 40)))


@volume("block_two_radii")
def _(R, r):
    A, w = rounded_floor(60, 50, R, r)
    return 40 * A - w


def roof(K, p, h=30.):
    """A pyramid over the polygon p with the tip at (5, 3, h) on a prism."""
    n = len(p)
    q = [(x, y, -20) for x, y in p] + [(x, y, 0) for x, y in p] + [(5, 3, h)]
    s = K.polyhedron(q, [list(range(n))[::-1]] + [[i, (i + 1) % n, n + (i + 1) % n, n + i] for i in range(n)] + [[n + i, n + (i + 1) % n, 2 * n] for i in range(n)])
    return s, [((x + 5) / 2, (y + 3) / 2, h / 2) for x, y in p]


FOUR, FIVE, SIX = [(-40, -30), (45, -35), (50, 40), (-35, 45)], [(-40, -30), (20, -45), (55, 0), (25, 45), (-35, 40)], [(-40, -25), (0, -50), (45, -30), (50, 25), (0, 50), (-45, 25)]


@case("corner", r=4.)
def corner_four(K, r):
    s, e = roof(K, FOUR)
    return K.fillet(s, (r, e))


@case("corner", r=4.)
def corner_four_two_adjacent(K, r):
    s, e = roof(K, FOUR)
    return K.fillet(s, (r, e[:2]))


@case("corner", r=4.)
def corner_four_two_opposite(K, r):
    s, e = roof(K, FOUR)
    return K.fillet(s, (r, e[::2]))


@case("corner", r=4.)
def corner_four_one(K, r):
    s, e = roof(K, FOUR)
    return K.fillet(s, (r, e[:1]))


@case("corner", r=4.)
def corner_four_three(K, r):
    s, e = roof(K, FOUR)
    return K.fillet(s, (r, e[:3]))


@case("corner", r=3.)
def corner_five_three(K, r):
    s, e = roof(K, FIVE)
    return K.fillet(s, (r, e[:3]))


@case("corner", r=3., R=5.)
def corner_six_two_radii(K, r, R):
    s, e = roof(K, SIX)
    return K.fillet(s, (r, e[::2]), (R, e[1::2]))


@case("corner", c=3.)
def corner_four_two_chamfered(K, c):
    s, e = roof(K, FOUR)
    return K.chamfer(s, (c, e[:2]))


@case("corner", r=4.)
def step_convex_concave(K, r):
    """A step in a block: the inner edge and one of the edges at its end; the third one stays sharp."""
    s = K.cut(K.box(0, 0, 0, 80, 50, 40), K.box(40, -1, 20, 90, 30, 50))
    return K.fillet(s, (r, [(60, 30, 20), (40, 30, 30), (60, 30, 40)]))


@case("corner", r=4.)
def step_inner_edge_only(K, r):
    s = K.cut(K.box(0, 0, 0, 80, 50, 40), K.box(40, 20, 20, 90, 60, 50))
    return K.fillet(s, (r, [(60, 20, 20), (40, 35, 20), (60, 20, 40)]))


# ---------------------------------------------------------------------------------------------------------------- shells and offsets
def housing(K, R, r):
    return K.fillet(K.box(0, 0, 0, 80, 50, 30), (R, uprights(0, 0, 80, 50, 15)), (r, rect(0, 0, 80, 50, 30)))


@case("shell", R=8., t=2.)
def shell_rounded_box(K, R, t):
    return K.shell(K.fillet(K.box(0, 0, 0, 80, 50, 30), (R, uprights(0, 0, 80, 50, 15) + rect(0, 0, 80, 50, 30))), t, [(40, 25, 0)])


@volume("shell_rounded_box")
def _(R, t):
    def V(a, b, h, R):
        A, w = rounded_floor(a, b, R, R)
        return A * h - w
    return V(80, 50, 30, R) - V(80 - 2 * t, 50 - 2 * t, 30 - t, R - t)


@case("shell", R=8., r=3., t=2.)
def shell_two_radii(K, R, r, t):
    return K.shell(housing(K, R, r), t, [(40, 25, 0)])


@volume("shell_two_radii")
def _(R, r, t):
    def V(a, b, h, R, r):
        A, w = rounded_floor(a, b, R, r)
        return A * h - w
    return V(80, 50, 30, R, r) - V(80 - 2 * t, 50 - 2 * t, 30 - t, R - t, r - t)


@case("shell", R=8., r=2., t=3.)
def shell_thicker_than_blend(K, R, r, t):
    """The blend of the top is smaller than the wall: the cavity has a sharp edge there."""
    return K.shell(housing(K, R, r), t, [(40, 25, 0)])


@volume("shell_thicker_than_blend")
def _(R, r, t):
    A, w = rounded_floor(80, 50, R, r)
    return A * 30 - w - (30 - t) * ((80 - 2 * t) * (50 - 2 * t) - (4 - pi) * (R - t)**2)


@case("shell", R=8., t=2.)
def shell_open_through_blend(K, R, t):
    """The opening has a blend at its border: the face in front is removed, the blends around it stay."""
    return K.shell(K.fillet(K.box(0, 0, 0, 80, 50, 30), (R, uprights(0, 0, 80, 50, 15))), t, [(40, 0, 15)])


@volume("shell_open_through_blend")
def _(R, t):
    A = lambda a, b, r: a * b - (4 - pi) * r * r
    return A(80, 50, R) * 30 - (A(80 - 2 * t, 50 - 2 * t, R - t) + (80 - 2 * R) * t) * (30 - 2 * t)


@case("shell", r=5., t=2.)
def shell_window_in_blend(K, r, t):
    s = K.shell(K.fillet(K.box(0, 0, 0, 80, 50, 30), (r, uprights(0, 0, 80, 50, 15) + rect(0, 0, 80, 50, 30))), t, [(40, 25, 0)])
    return K.cut(s, K.box(20, -5, 15, 60, 15, 50))


@case("shell", t=2., R=10.)
def shell_boss_and_step(K, t, R):
    s = K.fuse(K.fuse(K.box(0, 0, 0, 80, 50, 20), K.box(0, 0, 20, 40, 50, 35)), K.cylinder((60, 25, 20), R, 20))
    return K.shell(s, t, [(40, 25, 0)])


@volume("shell_boss_and_step")
def _(t, R):
    return 80 * 50 * 20 + 40 * 50 * 15 + pi * R * R * 20 - ((80 - 2 * t) * (50 - 2 * t) * (20 - t) + (40 - 2 * t) * (50 - 2 * t) * 15 + pi * (R - t)**2 * 20)


@case("shell", d=3., r=2.)
def offset_blends_vanish(K, d, r):
    """Inwards by more than the radius of the blends."""
    return K.offset(K.fillet(K.box(0, 0, 0, 80, 50, 30), (r, uprights(0, 0, 80, 50, 15) + rect(0, 0, 80, 50, 30))), -d)


@volume("offset_blends_vanish")
def _(d, r):
    return (80 - 2 * d) * (50 - 2 * d) * (30 - 2 * d)


@case("shell", d=2.)
def offset_round_joints(K, d):
    return K.offset(angle(K), d, True)


@volume("offset_round_joints")
def _(d):
    """Sections across y: the outline of area S and length P moved by w, five corners rounded and one sharp; w = d along the part and sqrt(d^2 - y^2) past its ends."""
    S, P, c = 60 * 5 + 5 * 45, 2 * (60 + 50), 5 * pi / 4 - 1
    return 40 * (S + P * d + c * d * d) + 2 * (S * d + P * pi * d * d / 4 + c * 2 * d**3 / 3)


@case("shell", t=2.)
def thicken_tee_one_side(K, t):
    """A web on a plate; the plate lies above its sheet, the web on one side of its own."""
    s = K.sheets([(0, 0, 0), (30, 0, 0), (60, 0, 0)], (0, 40, 0), [(30, 0, 0), (30, 0, 25)], (0, 40, 0))
    return K.thicken(s, t, (45, 20, .1))


@volume("thicken_tee_one_side")
def _(t):
    return 40 * t * (60 + 25 - t)


@case("shell", t=2.)
def thicken_curved_one_side(K, t):
    s = K.sheet([(0, 0, 0), (30, 0, 0), ("arc", (30 + 10 * sin(pi / 4), 0, 10 - 10 * cos(pi / 4)), (40, 0, 10)), (40, 0, 40)], (0, 30, 0))
    return K.thicken(s, t, (15, 15, .1))


# ---------------------------------------------------------------------------------------------------------------- draft of walls with blends, faces that two solids share
def between_wall_and_plate(r, a, x, n=2000):
    """2 pi times the first moment about x = 0, and the area, of the space between the plate z = 0, a wall x - z tan(a) and the circle of radius r that touches both. n: Simpson."""
    zc = r - r * sin(a)
    xc = x - zc * tan(a) + r * cos(a)                       # centre of the circle; heights z = r - r cos(p) keep the integrand smooth
    M = A = 0.
    for i in range(n + 1):
        p = (pi / 2 - a) * i / n
        z, w = r - r * cos(p), r * sin(p) * (pi / 2 - a) / n / 3 * (1 if i in (0, n) else 4 if i % 2 else 2)
        b, c = xc - r * sin(p), x - z * tan(a)
        M, A = M + w * pi * (b * b - c * c), A + w * (b - c)
    return M, A


@case("casting", a=.05, r=4.)
def draft_round_boss_blended(K, a, r):
    s = K.fillet(K.fuse(K.box(0, 0, 0, 80, 60, 10), K.cylinder((40, 30, 10), 15, 25)), (r, [(40, 45, 10), (40, 15, 10)]))
    return K.draft(s, a, [(40, 45, 25), (40, 15, 25)], (0, 0, 10), (0, 0, 1))


@volume("draft_round_boss_blended")
def _(a, r):
    q = 15 - 25 * tan(a)
    return 80 * 60 * 10 + pi * 25 / 3 * (225 + 15 * q + q * q) + between_wall_and_plate(r, a, 15)[0]


@case("casting", a=.05, r=4.)
def draft_wall_blended(K, a, r):
    s = K.fillet(K.fuse(K.box(0, 0, 0, 80, 60, 10), K.box(0, 0, 10, 20, 60, 40)), (r, [(20, 30, 10)]))
    return K.draft(s, a, [(20, 30, 25)], (0, 0, 10), (0, 0, 1))


@volume("draft_wall_blended")
def _(a, r):
    return 60 * (80 * 10 + 30 * 20 - 450 * tan(a) + between_wall_and_plate(r, a, 20)[1])


@case("shared", r=4., R=12.)
def shared_boss_foot(K, r, R):
    """Plate and boss stay two solids; the boss gets the blend."""
    return K.fillet(K.join(K.box(0, 0, 0, 80, 60, 10), K.cylinder((40, 30, 10), R, 25)), (r, [(40, 30 + R, 10), (40, 30 - R, 10)]))


@volume("shared_boss_foot")
def _(r, R):
    return 80 * 60 * 10 + pi * R * R * 25 + between_wall_and_plate(r, 0, R)[0]


@case("shared", r=3.)
def shared_blades(K, r):
    s, at = K.box(0, 0, 0, 90, 60, 5), []
    for x in (15, 45, 75):
        s = K.join(s, K.box(x - 2, 0, 5, x + 2, 60, 30))
        at += [(x - 2, 30, 5), (x + 2, 30, 5)]
    return K.fillet(s, (r, at))


@volume("shared_blades")
def _(r):
    return 90 * 60 * 5 + 3 * 4 * 25 * 60 + 6 * 60 * spandrel(r)
