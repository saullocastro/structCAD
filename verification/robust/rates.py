"""Derivatives of volume and area of random Booleans against rebuilds: python verification/robust/rates.py FROM TO [--spend=60]

The random pairs of random_pairs.py with a gap or a crossing (coincident faces have no derivative). Parameters: the first size of each solid, a shift of the second one. The rebuilds are
complete, at two distances (Richardson), closer ones where the result differs. One line for every difference above 1e-5 of the size; the last line counts."""
import json
import os
import sys
import time
import warnings

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import numpy as np
import random_pairs
import structcad as sc
from run import SC

FIRST = {"box": "a", "cyl": "r", "cone": "r1", "sphere": "r", "torus": "r", "wave": "w"}


def shapes(c, q, param):
    """Both solids and the sizes: q are the changes of the three parameters."""
    m = sc.Model()
    K = SC.__new__(SC)
    K.sc, K.m = sc, m
    p = [m.param(n, v) if param else v for n, v in zip("pqs", q)]
    a, b = dict(c["a"]), dict(c["b"])
    a[FIRST[a["kind"]]] = a[FIRST[a["kind"]]] + p[0]
    b[FIRST[b["kind"]]] = b[FIRST[b["kind"]]] + p[1]
    n = c["b"]["q"] @ np.array([.48, .6, .64])
    b["o"] = [float(o) + p[2] * float(k) for o, k in zip(b["o"], n)]
    return K.make(a), K.make(b)


def check(c):
    """Largest difference between a derivative and rebuilds, relative to the size; None where the shape changes its topology near by."""
    d = np.linalg.norm(np.ptp(np.vstack([random_pairs.corners(c["a"]), random_pairs.corners(c["b"])]), axis=0))
    ops = (lambda a, b: a & b, lambda a, b: a - b, lambda a, b: a + b)
    S = [f(*shapes(c, (0., 0., 0.), True)) for f in ops]
    count = [(len(s.faces), len(s.edges)) for s in S]
    best = None
    for h in (2e-4 * d, 2e-5 * d, 4e-6 * d):      # where another topology is near, the derivative itself changes quickly
        e = difference(c, S, ops, count, d, h)
        best = e if best is None else best if e is None else min(best, e)
        if best is not None and best < 1e-6:
            break
    return best


def difference(c, S, ops, count, d, h):
    F, worst = {}, 0.
    for k in range(3):
        for t in (-2, -1, 1, 2):
            A, B = shapes(c, [t * h * (i == k) for i in range(3)], False)
            R = [f(A, B) for f in ops]
            if [(len(s.faces), len(s.edges)) for s in R] != count:
                return None
            F[k, t] = np.array([[s.volume / d**3, s.area / d**2] for s in R])
    for i, s in enumerate(S):
        for j, dim in enumerate((3, 2)):
            g = s._props(dim)[1][0] / d**(dim - 1)
            for k in range(3):
                r = (8 * (F[k, 1] - F[k, -1]) - (F[k, 2] - F[k, -2]))[i, j] / (12 * h / d)
                worst = max(worst, abs(g[k] - r))
    return worst


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x[0] != "-"]
    spend = float(dict(x[2:].split("=") for x in sys.argv[1:] if x[0] == "-").get("spend", 60))
    warnings.simplefilter("ignore")
    t0, n = time.time(), dict(ok=0, other=0, wrong=0)
    for i in range(int(a[0]), int(a[1])):
        if time.time() - t0 > spend:
            break
        c = random_pairs.make(i)
        if c["conf"] not in ("generic", "pierce"):
            continue
        try:
            e = check(c)
        except Exception as x:
            e = f"{type(x).__name__}: {x}"[:200]
        n["other" if e is None else "ok" if isinstance(e, float) and e < 1e-5 else "wrong"] += 1
        if e is not None and not (isinstance(e, float) and e < 1e-5):
            print(json.dumps(dict(seed=i, pair=c["pair"], conf=c["conf"], error=e)), flush=True)
    print(json.dumps(n))
