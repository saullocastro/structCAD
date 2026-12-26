"""Offsets and shells of structural parts, checked by the rule of rule.py: stiffened panels, brackets, housings with ribs and bosses, pockets with rounded corners, wing boxes, pipes with branches.
All are boxes and cylinders that are added or cut, 15 to 40 long, with distances as they are used: walls and allowances of 0.2 to 1.5.

    python structural.py [number] [first seed] [-v] [--no-mesh] [--save=FOLDER of refused requests]"""
import sys
import numpy as np
import rule
from rule import Prim


def box(sign, x, y, z, a, b, c):
    return Prim(sign, "box", (x, y, z), (x + a, y + b, z + c))


def cyl(sign, x, y, z, r, l, axis=(0, 0, 1)):
    return Prim(sign, "cyl", (x, y, z), axis, l, r, r)


def panel(g):
    """Skin with blades, T or L stringers, sometimes a rib across."""
    u, a, b, t = g.uniform, g.uniform(24, 36), g.uniform(18, 30), g.uniform(1, 3)
    P, n, kind = [box(1, 0, 0, 0, a, b, t)], int(g.integers(1, 4)), str(g.choice(["blade", "T", "L"]))
    w, h, f, tf = u(1, 2.5), u(4, 9), u(4, 6), u(1, 2)
    for i in range(n):
        y = b * (i + .5) / n
        P.append(box(1, 0, y - w / 2, t * .5, a, w, h + t * .5))
        if kind != "blade":
            P.append(box(1, 0, y - (f / 2 if kind == "T" else w / 2), t + h - tf, a, f, tf))
    if g.random() < .4:
        P.append(box(1, a * .5, 0, t * .5, w, b, h * .6))
    return P, kind


def bracket(g):
    """Angle with a gusset plate, holes in the foot, sometimes a round lug."""
    u, a, b, h, t = g.uniform, g.uniform(16, 28), g.uniform(12, 24), g.uniform(12, 24), g.uniform(2, 4)
    P = [box(1, 0, 0, 0, a, b, t), box(1, 0, 0, 0, t, b, h)]
    if g.random() < .6:
        P.append(box(1, t * .5, b / 2 - t / 2, t * .5, a * u(.3, .7), t, h * u(.3, .7)))
    if g.random() < .5:
        P += [cyl(1, 0, b / 2, h, b / 2, t, (1, 0, 0)), cyl(-1, -9, b / 2, h, b * u(.15, .35), 40, (1, 0, 0))]
    r = u(.8, min(2.5, b * .12))
    P += [cyl(-1, a * .8, b * y, -9, r, 40) for y in (.22, .78)]
    return P, "angle"


def rounded(sign, x, y, z, a, b, c, r):
    """A block with rounded upright edges."""
    s = [box(sign, x + r, y, z, a - 2 * r, b, c), box(sign, x, y + r, z, a, b - 2 * r, c)]
    return s + [cyl(sign, x + r + i * (a - 2 * r), y + r + j * (b - 2 * r), z, r, c) for i in (0, 1) for j in (0, 1)]


def housing(g):
    """Open box with inner bosses, bored or not, and ribs up to the walls."""
    u, a, b, h, t = g.uniform, g.uniform(24, 36), g.uniform(20, 32), g.uniform(8, 16), g.uniform(1.5, 3)
    P = [box(1, 0, 0, 0, a, b, h), box(-1, t, t, t, a - 2 * t, b - 2 * t, h)]
    if g.random() < .6:
        P.append(box(1, a * u(.35, .65), t * .5, t * .5, t * u(.6, 1), b - t, h * u(.4, .8)))
    r = u(1.5, 3)
    for x, y in ((.2, .25), (.8, .75))[:int(g.integers(1, 3))]:
        k = h * u(.4, .8)
        P += [cyl(1, a * x, b * y, t * .5, r, k)] + ([cyl(-1, a * x, b * y, t + 1, r * u(.35, .6), 40)] if g.random() < .5 else [])
    return P, "housing"


def pocketed(g):
    """Plate with one or two pockets with rounded corners, sometimes a hole in the floor."""
    u, a, b, h = g.uniform, g.uniform(26, 38), g.uniform(16, 28), g.uniform(5, 12)
    P, n = [box(1, 0, 0, 0, a, b, h)], int(g.integers(1, 3))
    t, r, f = u(1.5, 3), u(1, 4), h * u(.2, .6)
    for i in range(n):
        w = (a - (n + 1) * t) / n
        P += rounded(-1, t + i * (w + t), t, f, w, b - 2 * t, 40, r)
    if g.random() < .5:
        P.append(cyl(-1, t + (a - (n + 1) * t) / n / 2, b / 2, -9, u(1, 3), 60))
    return P, "pockets"


def wingbox(g):
    """Two skins, spars and ribs: closed cells, some with an access hole."""
    u, a, b, h, t = g.uniform, g.uniform(28, 38), g.uniform(18, 28), g.uniform(8, 14), g.uniform(1.5, 3)
    P, nx, ny = [box(1, 0, 0, 0, a, b, h)], int(g.integers(1, 4)), int(g.integers(1, 3))
    w, d = (a - (nx + 1) * t) / nx, (b - (ny + 1) * t) / ny
    hole = u(.15, .4)
    for i in range(nx):
        for j in range(ny):
            x, y = t + i * (w + t), t + j * (d + t)
            P.append(box(-1, x, y, t, w, d, h - 2 * t))
            if g.random() < .6:
                P.append(cyl(-1, x + w / 2, y + d / 2, h / 2, hole * min(w, d), 40))
    return P, f"wing box {nx}x{ny}"


def pipe(g):
    """Pipe with one or two branches, flanges, bored through."""
    u, l, R, t = g.uniform, g.uniform(26, 38), g.uniform(4, 7), g.uniform(1, 2)
    r, k, x = R * u(.4, .8), u(5, 10), l * u(.3, .6)
    P, name = [cyl(1, 0, 0, 0, R, l, (1, 0, 0)), cyl(1, x, 0, 0, r, R + k)], "pipe"
    if g.random() < .5:
        P += [cyl(1, 0, 0, 0, R + u(1.5, 4), t * 1.5, (1, 0, 0))]
        name += "+flange"
    if g.random() < .4:
        P += [cyl(1, x, 0, R + k - t, r + u(1, 3), t * 1.5)]
        name += "+branch flange"
    if g.random() < .75:
        P += [cyl(-1, -9, 0, 0, R - t, l + 20, (1, 0, 0)), cyl(-1, x, 0, 0, max(r - t, .4 * r), 60)]
        name += "+bore"
    return P, name


def request(g):
    f = (panel, bracket, housing, pocketed, wingbox, pipe)[int(g.integers(6))]
    P, name = f(g)
    kind = "shell" if g.random() < .4 else "offset"
    return P, f"{f.__name__}:{name}", 1 if g.random() < .5 else -1, kind == "shell" or g.random() < .7, kind, float(g.uniform(.2, .6) if g.random() < .5 else g.uniform(.6, 1.5))


if __name__ == "__main__":
    rule.main(request)
