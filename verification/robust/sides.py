"""Points beside places where two solids touch: python verification/robust/sides.py [SEED] [POINTS]

The operands are balls, boxes and cylinders, so the side of every point follows from a rule without a kernel. Points lie in four boxes around the contact, from 0.3 to 3e-4
wide; those closer than 1e-6 to a surface are not asked. One line for every wrong case; the last line counts."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import numpy as np
import structcad as sc


def ball(r, c):
    return lambda m: m.sphere(r).translate(*c), lambda X: np.linalg.norm(X - c, axis=1) - r


def box(a, o):
    a, o = np.array(a, float), np.array(o, float)
    return lambda m: m.box(*a, origin=tuple(o)), lambda X: np.max(np.maximum(o - X, X - o - a), axis=1)


def rod(r, h, o):
    return lambda m: m.cylinder(r, h, origin=tuple(o)), lambda X: np.maximum(np.maximum(o[2] - X[:, 2], X[:, 2] - o[2] - h), np.hypot(X[:, 0] - o[0], X[:, 1] - o[1]) - r)


B, C = box((1, .5, .5), (0, 0, 0)), rod(1, 1, (0, 0, 0))
CASES = [(B, ball(1, (1, 0, 0)), (0, 0, 0)), (B, ball(1, (-1, 0, 0)), (0, 0, 0)), (B, ball(.3, (.3, .25, .25)), (0, .25, .25)), (B, rod(.25, 2, (.5, .25, -1)), (.5, 0, .25)),
         (B, rod(1, 2, (1, 0, -1)), (0, 0, .2)), (B, rod(1, .5, (1, 0, 0)), (0, 0, 0)), (C, rod(.5, 1, (.5, 0, 0)), (1, 0, 0)), (C, ball(.5, (.5, 0, .5)), (1, 0, .5)),
         (ball(1, (0, 0, 0)), ball(.5, (.5, 0, 0)), (1, 0, 0)), (B, box((1, .5, .5), (1, .5, 0)), (1, .5, .2)), (C, box((1, 1, 1), (1, -.5, 0)), (1, 0, .5))]


def wrong(case, seed=1, number=700):
    """Number of points on the wrong side for each operation, and the number of points asked."""
    (a, fa), (b, fb), c = CASES[case]
    m, rng, r, asked = sc.Model(), np.random.default_rng(seed), {}, 0
    a, b = a(m), b(m)
    for name, s, rule in (("cut", a - b, lambda x, y: np.maximum(x, -y)), ("fuse", a + b, np.minimum), ("common", a & b, np.maximum)):
        if not s.solids:
            continue
        X = np.concatenate([c + rng.uniform(-w, w, (number, 3)) for w in (.3, .03, .003, .0003)])
        x, y = fa(X), fb(X)
        X, inside = X[np.minimum(abs(x), abs(y)) > 1e-6], (rule(x, y) < 0)[np.minimum(abs(x), abs(y)) > 1e-6]
        r[name] = int(np.sum((np.array([s.contains(tuple(p)) for p in X]) > 0) != inside))
        asked += len(X)
    return r, asked


if __name__ == "__main__":
    seed, number = [int(x) for x in sys.argv[1:3]] + [1, 700][len(sys.argv) - 1:]
    R = [wrong(i, seed, number) for i in range(len(CASES))]
    for i, (r, _) in enumerate(R):
        if any(r.values()):
            print("case", i, r)
    print(sum(n for _, n in R), "points,", sum(sum(r.values()) for r, _ in R), "wrong")
