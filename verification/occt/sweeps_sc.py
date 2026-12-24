"""Sweeps, lofts and features against OCCT (sweeps_occ.py) and against exact volumes.

    python sweeps_sc.py out/sweeps_occ.json

Exact volumes: area times the length of the path when the centroid of a section perpendicular to the path follows it (Pappus), area times the
length seen from above for sections that stay vertical, prismatoids for ruled lofts, elementary formulas for the rest.
"""
import json
import os
import sys
import time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import structcad as sc
from math import cos, pi, sin, sqrt

X, Z = (1, 0, 0), (0, 0, 1)
B = np.array([(0, 0, 0), (2, 0, 0), (3, 2, 1), (3, 4, 3)], float)
G, W = np.polynomial.legendre.leggauss(60)
u, w = (G + 1) / 2, W / 2
d1 = 3 * ((1 - u)**2 * (B[1] - B[0])[:, None] + 2 * u * (1 - u) * (B[2] - B[1])[:, None] + u**2 * (B[3] - B[2])[:, None])


def scaled():
    """Integral of (1 + s/L)^2 along the path: the scale is linear in the length, so it is 7/3 L."""
    return .04 * 7 / 3 * length


length = np.sqrt((d1**2).sum(0)) @ w
above = np.sqrt((d1[:2]**2).sum(0)) @ w
ball = 1.47 * pi - 2 * pi / 3 * (1 - (1 - .49)**1.5)
square = lambda m, r: m.polygon([(0, -r, -r), (0, r, -r), (0, r, r), (0, -r, r)])
disc = lambda m, r, x=0.: m.disk((x, 0, 0), r, normal=X)
bez = lambda m, p=B: m.bspline([tuple(q) for q in p])
quad = lambda m: m.polygon([(-.5, -.5, 0), (.5, -.5, 0), (.5, .5, 0), (-.5, .5, 0)])
C = {
    "square, minimal": (lambda m: m.sweep(square(m, .1), bez(m)), .04 * length),
    "disc, minimal": (lambda m: m.sweep(disc(m, .1), bez(m)), pi * .01 * length),
    "square, Frenet": (lambda m: m.sweep(square(m, .1), bez(m), frame="frenet"), .04 * length),
    "square, binormal z": (lambda m: m.sweep(square(m, .1), bez(m), frame=Z), .04 * above),
    "square, fixed": (lambda m: m.sweep(square(m, .1), bez(m, [*B[:3], (4, 4, 3)]), frame="fixed"), .16),
    "square, guide": (lambda m: m.sweep(square(m, .1), bez(m), guide=bez(m, [(0, 1, 0), (2, 1, 0), (3, 3, 2), (3, 4, 4)])), .04 * length),
    "square, scale to 2": (lambda m: m.sweep(square(m, .1), bez(m), scale=2.), scaled()),
    "line, scale to 2": (lambda m: m.sweep(square(m, .1), m.line((0, 0, 0), (3, 0, 0)), scale=2.), .28),
    "three sections": (lambda m: m.sweep([disc(m, .1), disc(m, .2, 1.5), disc(m, .15, 3.)], m.line((0, 0, 0), (3, 0, 0))), None),
    "mitre, polyline": (lambda m: m.sweep(square(m, .1), m.polyline([(0, 0, 0), (1, 0, 0), (1, 1, 0), (2, 1, 1)])), .04 * (2 + sqrt(2))),
    "round, polyline": (lambda m: m.sweep(disc(m, .1), m.polyline([(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)]), corners="round"), pi * .03 + 4 / 3 * .001 * (pi / 2 - 2)),
    "mitre, line and curve": (lambda m: m.sweep(disc(m, .1, -1.), m.wire(m.line((-1, 0, 0), (0, 0, 0)), bez(m, [(0, 0, 0), (1, 1, 0), (2, 1, 0), (3, 0, 0)]))), None),
    "loft square-hexagon": (lambda m: m.loft([quad(m), m.polygon([(cos(pi * k / 3), sin(pi * k / 3), 2) for k in range(6)])], ruled=True), None),
    "loft square-disc": (lambda m: m.loft([quad(m), m.disk((0, 0, 2), .6)], ruled=True), None),
    "loft disc-point": (lambda m: m.loft([m.disk((0, 0, 0), .7), m.point((.5, 0, 3))]), pi * .49),
    "loft tilted discs": (lambda m: m.loft([m.disk((0, 0, 0), 1), m.disk((3, 0, 3), 1, normal=(1, 0, 1))], ruled=True), None),
    "loft three discs": (lambda m: m.loft([m.disk((0, 0, 0), 1), m.disk((.5, 0, 1), .6), m.disk((0, 0, 3), 1)]), None),
    "wedge": (lambda m: m.wedge(1, 2, 3, top=(.1, .4, .5, 1.5)), 3.1),
    "wedge to an edge": (lambda m: m.wedge(1, 3, 2), 3.),
    "hole": (lambda m: m.box(2, 2, 1).hole(.35, (1, 1, 1)), 4 - pi * .1225),
    "prism to a sphere": (lambda m: m.box(4, 4, 1, origin=(-2, -2, -1)) + m.disk((0, 0, 0), .7).extrude_to(lambda f: f.type == "sphere", Z, of=m.sphere(1, (0, 0, 3))), 16 + ball),
    "rib": (lambda m: (m.box(3, 1, .2) + m.box(.2, 1, 2)).rib(m.line((.2, .5, 1.2), (1.7, .5, .2)), .2, (-1, 0, -1)), 1.11),
}

if __name__ == "__main__":
    occ, bad = json.load(open(sys.argv[1])), 0
    print(f"{'':24s}{'volume':>16s} {'- exact':>9s} {'OCCT':>9s} {'ms':>8s} {'OCCT ms':>8s}   (differences relative)")
    for k, (f, exact) in C.items():
        f(sc.Model())
        t, n = time.perf_counter(), 0
        while n < 3 or time.perf_counter() - t < .2:
            s = f(sc.Model())
            n += 1
        t = (time.perf_counter() - t) / n
        V, o = s.volume, occ[k]
        ref = V if exact is None else exact
        e = abs(V / ref - 1)
        bad += e > 1e-9
        print(f"{k:24s}{V:16.12f} {'' if exact is None else f'{e:9.1e}':>9s} " + (f"{abs(o['volume'] / ref - 1):9.1e}" if "volume" in o else f"{'failed':>9s}") + f" {1e3 * t:8.2f} {1e3 * o.get('seconds', 0):8.2f}  {'' if o.get('valid', True) else 'OCCT: not valid'}")
    print(f"{bad} volumes differ from the exact ones")
    sys.exit(bad > 0)
