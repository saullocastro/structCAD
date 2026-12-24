"""Random parts with edges to round or chamfer: plates with holes and bosses, stepped shafts, pockets, ribs, prisms. The same description is built
by structCAD (cases_sc.py) and by OCCT (cases_occ.py), so it holds plain numbers only:
    dict(kind, k scale, op "fillet" or "chamfer", r size, solids [...], edges [points on the edges that are chosen])
solids: ("+" or "-", shape, numbers); the first one is the base. Points name the edges independently of the kernel."""
import math
import random
import sys


def points_on(x0, y0, x1, y1, z):
    """Middles of the four edges of a rectangle at height z."""
    a, b = (x0 + x1) / 2, (y0 + y1) / 2
    return [(a, y0, z), (x1, b, z), (a, y1, z), (x0, b, z)]


def circle(x, y, R, z):
    """One point on each half of a circle, away from the places where it is divided."""
    return [(x + R * math.cos(w), y + R * math.sin(w), z) for w in (1.1, 4.4)]


def plate(g):
    n, m = g.randint(1, 4), g.randint(1, 3)
    t, s, e = g.uniform(.3, .8), [("+", "box", (0, 0, 0, n, m, 0))], []
    s[0] = ("+", "box", (0, 0, 0, n, m, t))
    for i in range(n):
        for j in range(m):
            x, y, q = i + g.uniform(.45, .55), j + g.uniform(.45, .55), g.random()
            if q < .55:                                     # hole, straight or conical
                R = g.uniform(.1, .25)
                R2 = R if g.random() < .7 else R * g.uniform(.6, .9)
                s.append(("-", "cone", (x, y, -.1 * t, R2 - (R - R2) * .1, x, y, 1.1 * t, R + (R - R2) * .1)) if R2 != R else ("-", "cyl", (x, y, -1, R, 3)))
                e += [c for z, a in ((t, R), (0, R2)) if g.random() < .7 for c in circle(x, y, a, z)]
            elif q < .9:                                    # boss
                R, h = g.uniform(.12, .25), g.uniform(.3, .6)
                s.append(("+", "cyl", (x, y, t, R, h)))
                e += [c for z in (t, t + h) if g.random() < .7 for c in circle(x, y, R, z)]
    if g.random() < .5:
        e += points_on(0, 0, n, m, t)
    return s, e, g.uniform(.02, .06)


def shaft(g):
    R, z, s, e = g.uniform(1.5, 2), 0, [], []
    for i in range(g.randint(2, 4)):
        h, q = g.uniform(.5, 1.5), g.uniform(.25, .5) * g.choice((1, -1) if R < 1.5 else (-1,))
        s.append(("+", "cyl", (0, 0, z, R, h)))
        e += [c for c in circle(0, 0, max(R, R + q), z + h)] if g.random() < .6 and i < 9 else []
        z, last, R = z + h, R, max(.4, R + q)
    e = [p for p in e if math.hypot(p[0], p[1]) > 0]
    e += circle(0, 0, last, z) + (circle(0, 0, s[0][2][3], 0) if g.random() < .5 else [])
    if g.random() < .5:
        s.append(("-", "cyl", (0, 0, -1, .15, z + 2)))
        e += circle(0, 0, .15, z)
    return s, e, g.uniform(.03, .1)


def pocket(g):
    a, b, h = g.uniform(1.5, 3), g.uniform(1.5, 3), g.uniform(.6, 1.2)
    x0, y0, x1, y1, z = g.uniform(.2, .4), g.uniform(.2, .4), a - g.uniform(.2, .4), b - g.uniform(.2, .4), h * g.uniform(.3, .6)
    s = [("+", "box", (0, 0, 0, a, b, h)), ("-", "box", (x0, y0, z, x1, y1, h + 1))]
    e = []
    for p in (points_on(x0, y0, x1, y1, h), points_on(x0, y0, x1, y1, z), points_on(0, 0, a, b, h), points_on(0, 0, a, b, 0)):
        if g.random() < .5:
            e += p if g.random() < .8 else p[:1]
    if g.random() < .3:
        e += [(x, y, h / 2) for x in (0, a) for y in (0, b)]
    return s, e or points_on(x0, y0, x1, y1, h), g.uniform(.02, .07)


def rib(g):
    a, b, t, h = g.uniform(2, 4), g.uniform(1.5, 3), g.uniform(.2, .5), g.uniform(.4, 1)
    y0, w = g.uniform(.4, .8), g.uniform(.15, .3)
    q = 0 if g.random() < .5 else g.uniform(.2, .4)          # as long as the plate, or shorter
    s = [("+", "box", (0, 0, 0, a, b, t)), ("+", "box", (q, y0, t, a - q, y0 + w, t + h))]
    foot, top = points_on(q, y0, a - q, y0 + w, t), points_on(q, y0, a - q, y0 + w, t + h)
    foot = foot if q else [foot[0], foot[2]]
    e = (foot if g.random() < .7 else foot[:1]) + (top if g.random() < .4 else [])
    return s, e, g.uniform(.02, .06)


def prism(g):
    n = g.randint(3, 6)
    w = sorted((i + g.uniform(-.2, .2)) * 2 * math.pi / n for i in range(n))
    p, h = [(math.cos(x) * 2, math.sin(x) * 2) for x in w], g.uniform(1, 2)
    if g.random() < .5:                                     # an inner corner
        p[0] = (p[0][0] * .25, p[0][1] * .25)
    mid = [((p[i][0] + p[i - 1][0]) / 2, (p[i][1] + p[i - 1][1]) / 2) for i in range(n)]
    e = [(x, y, z) for z in (0, h) if g.random() < .6 for x, y in mid] or [(*mid[g.randrange(n)], h)]
    if g.random() < .3 and p[0][0]**2 + p[0][1]**2 > 1:
        e = [(x, y, z) for z in (0, h) for x, y in mid] + [(x, y, h / 2) for x, y in p]
    return [("+", "prism", (p, h))], e, g.uniform(.03, .08)


KINDS = dict(plate=plate, shaft=shaft, pocket=pocket, rib=rib, prism=prism)


def parts(n=300, seed=1, large="--large" in sys.argv):
    """large: sizes up to eight times larger, so that many blends collide and have to be refused."""
    r, g = [], random.Random(seed + 1000 * large)
    for i in range(n):
        kind = list(KINDS)[i % len(KINDS)]
        s, e, size = KINDS[kind](g)
        size *= g.uniform(1, 8) if large else 1
        r.append(dict(name=f"{kind}-{i}", k=(1., 1e-3, 1e3)[i // len(KINDS) % 3], op=("fillet", "chamfer")[i // (3 * len(KINDS)) % 3 // 2], r=size, solids=s, edges=e))
    return r
