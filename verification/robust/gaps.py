"""Surfaces that are nearly equal or nearly touch, from 1e-10 to 3e-3 of the size on both sides of the exact case.

    python verification/robust/gaps.py [PART PARTS]            every pair of SHAPES at every distance of GAPS
    python verification/robust/gaps.py turned FROM TO          random parts against themselves, turned and shifted a little

Checked: V(A&B) + V(A+B) = V(A) + V(B), V(A&B) + V(A-B) = V(A), V(A&B) + V(B-A) = V(B). A line for every case with the largest error, relative to the larger volume. "near" is
the larger tolerance of the answer if a warning told that there was one."""
import math
import os
import random
import sys
import time
import warnings

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import structcad as sc

CONE = -.5 * math.hypot(1, .3) / .3 - .8 / .3 + 1      # height of a cone that touches a sphere of radius 0.5 around the origin
SHAPES = {
    "sphere in cylinder": lambda m, t: (m.sphere(.5+t), m.cylinder(.5, 3, origin=(0, 0, -1.5))),
    "sphere in cone": lambda m, t: (m.sphere(.5, (0, 0, t)), m.cone(.8, .2, 2, origin=(0, 0, CONE))),
    "torus in cylinder": lambda m, t: (m.torus(1, .3), m.cylinder(1.3+t, 2, origin=(0, 0, -1))),
    "torus on plane": lambda m, t: (m.torus(1, .3), m.box(4, 4, 1, origin=(-2, -2, .3+t))),
    "torus on tilted plane": lambda m, t: (m.torus(1, .3), m.box(4, 4, 1, origin=(-2, -2, .3)).rotate(t, (1, .3, 0), (0, 0, .3))),
    "cylinders side by side": lambda m, t: (m.cylinder(.5, 2), m.cylinder(.7, 2, origin=(1.2+t, 0, .5))),
    "cylinder in cylinder": lambda m, t: (m.cylinder(.5, 2, origin=(.5+t, 0, .3)), m.cylinder(1, 2)),
    "crossed cylinders touch": lambda m, t: (m.cylinder(.5, 2, origin=(0, 0, -1)), m.cylinder(.5, 2, origin=(1+t, 1, 0), axis=(0, -1, 0))),
    "crossed equal cylinders": lambda m, t: (m.cylinder(.5, 2, origin=(0, 0, -1)), m.cylinder(.5+t, 2, origin=(0, 1, 0), axis=(0, -1, 0))),
    "crossed cylinders shifted": lambda m, t: (m.cylinder(.5, 2, origin=(0, 0, -1)), m.cylinder(.5, 2, origin=(t, 1, 0), axis=(0, -1, 0))),
    "box turned": lambda m, t: (m.box(1, 1, 1), m.box(1, 1, 1).rotate(t, (0, 0, 1))),
    "box turned skew": lambda m, t: (m.box(1, 1, 1), m.box(1, 1, 1).rotate(t, (1, .7, .3), (.5, .5, .5))),
    "box shifted": lambda m, t: (m.box(1, 1, 1), m.box(1, 1, 1).translate(t, .6*t, .3*t)),
    "spheres touch": lambda m, t: (m.sphere(1), m.sphere(.5, (1.5+t, 0, 0))),
    "sphere in sphere": lambda m, t: (m.sphere(1), m.sphere(.5, (.5+t, 0, 0))),
    "sphere larger": lambda m, t: (m.sphere(1), m.sphere(1+t, (0, 0, 0))),
    "cylinder on plane shifted": lambda m, t: (m.cylinder(.5, 2, origin=(-1, 0, .5+t), axis=(1, 0, 0)), m.box(4, 4, 1, origin=(-2, -2, -1))),
    "cone on plane": lambda m, t: (m.cone(.5, .2, 2, origin=(-1, 0, 0), axis=(1, 0, 0)).rotate(math.atan(.15)+t, (0, 1, 0), (-1, 0, -.5)), m.box(4, 4, 1, origin=(-2, -2, -1.5))),
    "cones shifted": lambda m, t: (m.cone(1, .4, 2), m.cone(1, .4, 2).translate(t, 0, 0)),
    "cone and slope": lambda m, t: (m.cone(1, .4, 2), m.cone(1, .4+t, 2, origin=(0, 0, .3))),
    "cylinder in torus tube": lambda m, t: (m.torus(1, .3), m.cylinder(.3+t, .8, origin=(1, -.4, 0), axis=(0, 1, 0))),
    "sphere in torus tube": lambda m, t: (m.torus(1, .3), m.sphere(.3+t, (1, 0, 0))),
    "tori radii": lambda m, t: (m.torus(1, .3), m.torus(1, .3+t)),
    "tori lifted": lambda m, t: (m.torus(1, .3), m.torus(1, .3).translate(0, 0, t)),
    "cylinders tilted": lambda m, t: (m.cylinder(.5, 4, origin=(0, 0, -2)), m.cylinder(.5, 4, origin=(0, 0, -2)).rotate(t, (1, 0, 0))),
    "cylinders tilted, seams apart": lambda m, t: (m.cylinder(.5, 4, origin=(0, 0, -2)), m.cylinder(.5, 3, origin=(0, 0, -1), axis=(math.sin(t), 0, math.cos(t)), xdir=(.3, .7, -.3*math.sin(t)/math.cos(t)))),
    "cones tilted": lambda m, t: (m.cone(1, .4, 2), m.cone(1, .4, 2).rotate(t, (1, 0, 0))),
    "tori tilted": lambda m, t: (m.torus(1, .3), m.torus(1, .3).rotate(t, (1, 0, 0))),
    "tori shifted": lambda m, t: (m.torus(1, .3), m.torus(1, .3).translate(t, 0, 0)),
    "spheres shifted": lambda m, t: (m.sphere(1), m.sphere(1, (t, .3*t, .2*t))),
    "cylinder on plane tilted": lambda m, t: (m.cylinder(.5, 2, origin=(-1, 0, .5), axis=(1, 0, 0)).rotate(t, (0, 1, 0)), m.box(4, 4, 1, origin=(-2, -2, -1))),
}
GAPS = [1e-10, 1e-9, 3e-9, 1e-8, 3e-8, 1e-7, 2e-7, 4e-7, 8e-7, 1.5e-6, 3e-6, 6e-6, 1.2e-5, 2.5e-5, 5e-5, 1e-4, 2e-4, 4e-4, 1e-3, 3e-3]


def errors(m, a, b):
    """Volume of A&B, the largest error of the identities (not divided by anything) and the tolerance of the answer (0: the normal one)."""
    v, near = [], 0.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for f in (lambda: a & b, lambda: a + b, lambda: a - b, lambda: b - a):
            s = f()
            v.append(s.volume if s.solids else 0.)
            near = max(near, m._m.near)
    i, u, c, d = v
    return i, max(abs(i + u - a.volume - b.volume), abs(i + c - a.volume), abs(i + d - b.volume)), near


def gap(name, t):
    m = sc.Model()
    a, b = SHAPES[name](m, t)
    i, e, near = errors(m, a, b)
    return e / max(a.volume, b.volume), near


def turned(seed):
    """A part against itself after a turn, a shift or both of 3e-9 to 3e-4. Returns the error, the error allowed and the tolerance: two walls that are nearly the same count as
    touching up to 1e-7 of the size, or up to the tolerance of the answer."""
    r, m = random.Random(seed), sc.Model()
    k, vec = seed % 6, lambda: [r.gauss(0, 1) for _ in range(3)]
    e = 10 ** r.uniform(-8.5, -3.5)
    make = (lambda: m.box(1, .8, .6), lambda: m.cylinder(.5, 1), lambda: m.cone(.6, .3, 1), lambda: m.box(1, .8, .6) - m.box(.5, .4, 1, origin=(.2, .2, .3)),
            lambda: m.box(1, 1, 1) - m.cylinder(.2, 2, origin=(.5, .5, -.5)), lambda: m.sphere(.6) & m.box(1, 1, 1))[k]
    a, b, kind = make(), make(), r.randrange(4)
    if kind != 1:
        b = b.rotate(e, vec(), [r.random() for _ in range(3)])
    if kind != 0:
        d = vec() if kind < 3 else [r.choice((0, 1, -1)) for _ in range(3)]
        b = b.translate(*[e * x for x in d])
    i, q, near = errors(m, a, b)
    allow = a.area * max(2 * near, 4.5e-7)
    return max(q, abs(i - a.volume) - 6 * e * a.area), allow, near


if __name__ == "__main__":
    if sys.argv[1:2] == ["turned"]:
        bad = 0
        for s in range(int(sys.argv[2]), int(sys.argv[3])):
            try:
                q, allow, near = turned(s)
                line = f"error {q:.1e}, allowed {allow:.1e}" if q > allow else ""
            except RuntimeError as x:
                line = f"refused: {x}"
            bad += bool(line)
            if line:
                print(s, line, flush=True)
        print(f"{int(sys.argv[3]) - int(sys.argv[2])} cases, {bad} failed")
    else:
        k, n = (int(x) for x in sys.argv[1:3]) if len(sys.argv) > 2 else (0, 1)
        for name, t in [(a, s * t) for a in SHAPES for t in GAPS for s in (1, -1)][k::n]:
            z = time.perf_counter()
            try:
                e, near = gap(name, t)
                line = f"{'near %.0e ' % near if near else ''}{e:.1e}"
            except RuntimeError as x:
                line = f"refused: {x}"
            print(f"{name} | {t:g} | {line} | {time.perf_counter() - z:.1f} s", flush=True)
