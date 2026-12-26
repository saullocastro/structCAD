"""Random offsets, shells and thickened sheets for check.py. The original and the result go to a folder as STEP files, both divided by their size, with a line of data.

    make.py FOLDER first last [step]        seeds first, first + step, ... below last (families by the seed, see `solid`)
    make.py FOLDER speed4                   the 17 requests that were refused before the agent speed4 and are made since then
"""
import json
import math
import os
import random
import sys
import time
import warnings
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import structcad as sc

SPEED4 = [14, 56, 68, 80, 148, 156, 172, 27, 37, 51, 57, 75, 107, 135, 175, 199, 227]


def block(m, g, L):
    """The parts of agent speed4 (its random numbers must be drawn in this order)."""
    a, b, c = [L * g.uniform(3, 6) for _ in range(3)]
    kind = g.randrange(6)
    s = m.box(a, b, c)
    if kind == 1:
        s = s + m.box(a * g.uniform(.3, .7), b, c * .5, origin=(0, 0, c))
    if kind == 2:
        s = s + m.box(a * .5, b * g.choice([.5, 1]), c * .6, origin=(a * .25, 0, c))
    if kind == 3:
        s = s - m.box(a * .4, b * .4, c, origin=(a * .3, b * .3, c * .4))
    if kind == 4:
        s = s + m.cylinder(L * g.uniform(.3, .9), c * .5, origin=(a / 2, b / 2, c))
    if kind == 5:
        s = s - m.cylinder(L * g.uniform(.2, .9), c * 2, origin=(a / 2, b / 2, -c / 2))
    return s, g.randrange(4)


def profile(m, g, L, pts):
    """A prism of a polygon in the plane y = 0 (x, z in units of L)."""
    w = L * g.uniform(2, 5)
    return m.polygon([(L * x, 0, L * z) for x, z in pts]).extrude((0, w, 0))


def other(m, g, L):
    """Angles that are not right, ribs, bosses, thin plates, bodies of revolution."""
    u = g.uniform
    kind = g.randrange(8)
    if kind == 0:                                                               # L, U or T section
        a, b, t = u(3, 5), u(2, 4), u(.6, 1.2)
        s = profile(m, g, L, g.choice([[(0, 0), (a, 0), (a, t), (t, t), (t, b), (0, b)],
                                       [(0, 0), (a, 0), (a, b), (a - t, b), (a - t, t), (t, t), (t, b), (0, b)],
                                       [(0, 0), (a, 0), (a, t), (a / 2 + t / 2, t), (a / 2 + t / 2, b), (a / 2 - t / 2, b), (a / 2 - t / 2, t), (0, t)]]))
    elif kind == 1:                                                             # convex or star-shaped polygon
        n = g.choice([3, 5, 6, 8])
        r = [u(1.5, 3) if n > 5 else 2.5 for _ in range(n)]
        s = profile(m, g, L, [(r[i] * math.cos(2 * math.pi * i / n), 3 + r[i] * math.sin(2 * math.pi * i / n)) for i in range(n)])
    elif kind == 2:                                                             # plate with a rib, blade or sloped
        a, b, t = u(4, 6), u(3, 5), u(.4, 1)
        s = m.box(L * a, L * b, L * t) + profile_at(m, g, L, a, b, t)
    elif kind == 3:                                                             # plate with bosses, one with a hole
        a, b, t = u(5, 7), u(3, 5), u(.5, 1)
        s = m.box(L * a, L * b, L * t) + m.cylinder(L * u(.4, .9), L * u(.3, 1.5), origin=(L * a * .25, L * b / 2, L * t)) + m.box(L * u(.5, 1.5), L * u(.5, 1.5), L * u(.2, 1.5), origin=(L * a * .6, L * b * .3, L * t))
        if g.random() < .5:
            s = s - m.cylinder(L * .3, L * 6, origin=(L * a * .25, L * b / 2, -L))
    elif kind == 4:                                                             # cylinder with a step, cone
        r, h = u(1, 2.5), u(1.5, 4)
        s = m.cylinder(L * r, L * h) + (m.cylinder(L * r * u(.3, .8), L * u(.3, 2), origin=(0, 0, L * h)) if g.random() < .5 else m.cone(L * r, L * r * u(.4, .8), L * u(1, 2), origin=(0, 0, L * h)))
    elif kind == 5:                                                             # frustum of a pyramid, wedge
        a, b, c = u(3, 5), u(3, 5), u(2, 4)
        q = u(.1, .3)
        s = m.polyhedron([(L * x, L * y, L * z) for x, y, z in [(0, 0, 0), (a, 0, 0), (a, b, 0), (0, b, 0), (q * a, q * b, c), (a - q * a, q * b, c), (a - q * a, b - q * b, c), (q * a, b - q * b, c)]],
                         [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)])
    elif kind == 6:                                                             # ball, ring or lens
        r = u(1, 2.5)
        s = m.sphere(L * r) - m.box(L * 6, L * 6, L * 6, origin=(-3 * L, -3 * L, L * r * u(.2, .7))) if g.random() < .5 else m.torus(L * r * 1.6, L * r * u(.3, .8))
    else:                                                                       # two levels and a slot
        a, b, c = u(4, 6), u(3, 5), u(2, 3)
        s = m.box(L * a, L * b, L * c) + m.box(L * a * .5, L * b, L * u(.1, 1), origin=(0, 0, L * c)) - m.box(L * u(.2, 1), L * b, L * c * u(.3, .7), origin=(L * a * .7, 0, L * c * .5))
    return s


def profile_at(m, g, L, a, b, t):
    x, w, h = a * .5, g.uniform(.3, .8), g.uniform(.5, 2)
    e = g.choice([0, 0, h * .4])
    return m.polygon([(L * (x - w / 2 - e), 0, L * t), (L * (x + w / 2 + e), 0, L * t), (L * (x + w / 2), 0, L * (t + h)), (L * (x - w / 2), 0, L * (t + h))]).extrude((0, L * b, 0))


def sheet(m, g, L):
    """Bent sheets of plane and round parts, a corner of three walls, a T joint."""
    u = g.uniform
    kind = g.randrange(4)
    if kind == 0:                                                               # zigzag with any angles
        x, a, p = [0., 0.], 0., [(0., 0.)]
        for i in range(g.randrange(2, 5)):
            a = u(-1.1, 1.1)
            x = [x[0] + 1.5 * math.cos(a), x[1] + 1.5 * math.sin(a)]
            p.append(tuple(x))
        return m.polyline([(L * q, 0, L * z) for q, z in p]).extrude((0, L * u(1, 3), 0))
    if kind == 1:                                                               # corner of three walls
        a, b, c = u(2, 4), u(2, 4), u(2, 4)
        return m.fuse([m.rect(L * a, L * b), m.rect(L * a, L * c, normal=(0, -1, 0), xdir=(1, 0, 0)), m.rect(L * b, L * c, normal=(1, 0, 0), xdir=(0, 1, 0))])
    if kind == 2:                                                               # T joint
        a, b, c = u(2, 4), u(2, 4), u(1, 3)
        return m.fuse([m.rect(L * a, L * b), m.rect(L * b, L * c, origin=(L * a * u(.3, .7), 0, 0), normal=(1, 0, 0), xdir=(0, 1, 0))])
    r = u(1, 2)                                                                 # half pipe with a flat end
    return m.wire(m.arc(L * r, 0, math.pi * u(.4, 1), (0, 0, 0), normal=(0, -1, 0), xdir=(1, 0, 0)), m.line((L * r, 0, 0), (L * r, 0, -L * u(1, 2)))).extrude((0, L * u(1, 3), 0))


def lowest(s):
    return min((f.centroid[2] for f in s.faces if f.normal[2] < -.999), default=s.bbox[0][2])              # bbox may be a little larger than a curved part


def run(n, out):
    g = random.Random(n)
    L = g.choice([1, 1, 1e-3, 1e3])
    m = sc.Model(r=L * g.uniform(.1, .4), d=L * g.uniform(.05, .6))
    q = dict(seed=n, L=L, d=m["d"].value / L, r=m["r"].value / L)
    if n >= 20000:
        s = sheet(m, g, L)
        q["op"], q["side"] = "thicken", g.choice(["mid", "mid", "above", "below"])
        f = lambda: s.thicken(m["d"], side=q["side"])
        q["normal"] = [[(np.array(h.centroid) / L).tolist(), list(map(float, h.normal))] for h in s.faces]
    else:
        s, pick = block(m, g, L) if n < 10000 else (other(m, g, L), g.randrange(4))
        E = s.edges
        up = lambda e: abs(e.point_at(0.)[2] - e.point_at(1.)[2]) > .1 * L
        try:
            if pick:
                s = s.fillet(m["r"], edges=None if pick == 1 else [e for e in E if up(e) == (pick == 2)])
        except Exception:
            q["unblended"] = True
        op, z = g.randrange(4), g.choice([-1, 1])
        q["op"], q["way"] = ["offset", "round", "shell", "zmin"][op], z
        f = [lambda: s.offset(z * m["d"]), lambda: s.offset(z * m["d"], joints="round"), lambda: s.shell(m["d"], open="zmin", outward=z > 0),
             lambda: s.offset({"zmin": 0., None: z * m["d"]})][op]
        if n >= 10000 and op > 1:                                               # these solids need not have the tag
            low = lowest(s)
            rule = lambda h: abs(h.centroid[2] - low) < 1e-6 * L and abs(h.normal[2]) > .999
            f = (lambda: s.shell(m["d"], open=rule, outward=z > 0)) if op == 2 else lambda: s.offset({rule: 0., None: z * m["d"]})
        tagged = s.faces_with("zmin") if op > 1 and n < 10000 else []                # also the floor of a pocket
        q["stay"] = [[float(x) / L for x in h.centroid] for h in s.faces if (rule(h) if op > 1 and n >= 10000 else any(np.allclose(h.centroid, k.centroid, atol=1e-9 * L) for k in tagged))]
    t = time.time()
    try:
        r = f()
        q["time"], q["V"], q["A"], q["check"] = time.time() - t, r.volume / L**3, r.area / L**2, [str(c)[:120] for c in r.check()]
        s.scale(1 / L).export(f"{out}/{n}-old.step")
        r.scale(1 / L).export(f"{out}/{n}-new.step")
    except Exception as e:
        q["refused"] = str(e) if isinstance(e, ValueError) else repr(e)
    return q


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    for n in SPEED4 if sys.argv[2] == "speed4" else range(*map(int, sys.argv[2:])):
        json.dump(run(n, out), open(f"{out}/{n}.json", "w"))
