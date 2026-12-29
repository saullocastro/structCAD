"""Sums of volumes, areas and moments over the Booleans of two random bodies: python verification/robust/volume_sums.py [NUMBER] [FIRST SEED] [-v] [--out=FILE] [--tol=1e-8]

The bodies are those of tip_sides.py: primitives, cavities with tips, walls that touch. Two of three pairs lie across each other in any position; in the others both are cut from the same outer body,
so that they share walls and cavities. For the volumes and the first moments M of solids

    M(a & b) + M(a - b) = M(a),    M(a & b) + M(b - a) = M(b),    M(a + b) + M(a & b) = M(a) + M(b)

and the areas obey S(a + b) + S(a & b) = S(a) + S(b), without shared walls that look against each other, which these pairs do not have. A volume is compared with that of the smaller body, a first moment with
this volume times the size, an area with that of the smaller one. An error that all of these solids have in common cancels in the sums. Therefore as many turned circles, which touch their axis or are
cut by it, are compared with Pappus's formulas. STRUCTCAD=folder takes another build, --out writes one line of JSON for every pair. The last two lines count. 100 pairs take about 40 s."""
import collections
import json
import math
import sys
import time
import warnings

import numpy as np
from tip_sides import body, direction, made, sc, turned


def pair(seed):
    """Two lists of pieces, the shift of the second one, the unit, the names."""
    g = np.random.default_rng(seed + 2 * 10**8)
    P, n, _ = body(seed)
    unit = float(g.choice([1, 1, 1, 1e-3, 1e3]))
    if g.random() < 1 / 3 and len(P) > 1:                    # the same outer body with other cavities
        k = 1 + int(g.integers(len(P) - 1))
        Q = [P[0]] + [p for i, p in enumerate(P) if i and i != k]
        return P[:1 + max(k, 1)], Q, np.zeros(3), unit, f"same {n}"
    Q, q, _ = body(seed + 10**8)
    at = lambda W: np.array([p for _, w in W for p in w.places] or [np.zeros(3)])
    A, B = at(P), at(Q)                                      # a sharp place of one beside a sharp place of the other, or the middles beside each other
    t = (A[g.integers(len(A))] - B[g.integers(len(B))] if g.random() < .5 else A.mean(0) - B.mean(0)) + g.normal(size=3) * 10**g.uniform(-2, .5)
    return P, Q, t, unit, f"{n} / {q}"


def solids(seed):
    P, Q, t, unit, name = pair(seed)
    m = sc.Model()
    a, b = made(P, m), made(Q, m)
    if t.any():
        b = b.translate(tuple(t))
    if unit != 1:
        a, b = a.scale(unit), b.scale(unit)
    return m, a, b, name


def ten(s):
    """Volume, first moments and area; an empty result counts as nothing"""
    if s is None or not s.faces:
        return np.zeros(5)
    v = s.volume
    return np.array([v, *(v * np.asarray(s.centroid)), s.area])


def sums(seed):
    try:
        m, a, b, name = solids(seed)
    except (ValueError, RuntimeError) as e:
        return dict(seed=seed, what="not made", why=str(e)[:200])
    r = dict(seed=seed, name=name)
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        try:
            t = time.perf_counter()
            A, B, I, U, D, E = map(ten, (a, b, a & b, a + b, a - b, b - a))
            r["time"] = time.perf_counter() - t
        except (ValueError, RuntimeError) as e:
            return dict(r, what="refused", why=str(e)[:200])
    size = float(np.linalg.norm(np.subtract(*(a if A[0] < B[0] else b).bbox)))
    far = max(size, *(np.abs(s.bbox).max() for s in (a, b)))
    v, s = min(A[0], B[0]), min(A[4], B[4])
    unit = np.array([v, v * far, v * far, v * far, s])
    e = {"a&b + a-b - a": (I + D - A) / unit, "a&b + b-a - b": (I + E - B) / unit, "a+b + a&b - a - b": (U + I - A - B) / unit}
    r.update(what="met" if I[0] else "apart", volume=max(abs(x[0]) for x in e.values()), moment=max(float(abs(x[1:4]).max()) for x in e.values()), area=abs(e["a+b + a&b - a - b"][4]),
             sums={k: float(x[0]) for k, x in e.items()}, said=sorted({str(w.message)[:200] for w in W}), values=[x.tolist() for x in (A, B, I, U, D, E)])
    return r


def pappus(seed):
    """Kind, and the relative error of volume and area of a turned circle, or the message"""
    g = np.random.default_rng(seed + 3 * 10**8)
    k, r, unit = str(g.choice(["ring", "ring", "apple", "lemon"])), g.uniform(.4, 1.2), float(g.choice([1, 1, 1, 1e-3, 1e3]))
    R = {"ring": r, "apple": r * g.uniform(.1, .95), "lemon": -r * g.uniform(.3, .95)}[k]
    a, c = direction(g) if g.random() < .5 else np.eye(3)[g.integers(3)] * g.choice([-1, 1]), g.uniform(-9, 9, 3)      # along an axis of the space the circle has a vertex where it touches
    w, f = math.sqrt(max(r * r - R * R, 0)), math.pi - math.acos(R / r)                                              # half of the chord on the axis, half of the angle of the arc
    V, S = 4 * math.pi * (w**3 / 3 + R * (r * r / 2 * (math.pi / 2 + math.asin(R / r)) + R * w / 2)), 4 * math.pi * r * (R * f + r * math.sin(f))
    try:
        s = turned(k, c * unit, a, R * unit, r * unit).make(sc.Model())
        return k, max(abs(s.volume / (V * unit**3) - 1), abs(s.area / (S * unit**2) - 1))
    except (ValueError, RuntimeError) as e:
        return k, str(e)[:150]


def main():
    a = [int(x) for x in sys.argv[1:] if x[0] != "-"]
    opt = dict(x[2:].split("=") for x in sys.argv[1:] if x.startswith("--") and "=" in x)
    n, first, tol = a[0] if a else 60, a[1] if len(a) > 1 else 0, float(opt.get("tol", 1e-8))
    count, worst, out = collections.Counter(), np.zeros(3), open(opt["out"], "w") if "out" in opt else None
    for seed in range(first, first + n):
        r = sums(seed)
        if out:
            print(json.dumps(r), file=out, flush=True)
        if "volume" in r:
            e = np.array([r["volume"], r["moment"], r["area"]])
            worst = np.maximum(worst, e)
            if e.max() > tol:
                r["what"] = "WRONG" if not r["said"] else "wrong, with a warning"
        count[r["what"]] += 1
        if r["what"][:5].upper() == "WRONG" or "-v" in sys.argv:
            print(seed, r["what"], r.get("name", ""), *(f"{r[k]:.1e}" for k in ("volume", "moment", "area") if k in r), r.get("sums", ""), r.get("said", ""), r.get("why", ""), flush=True)
    alone = [(seed, *pappus(seed)) for seed in range(first, first + n)]
    for q in alone:
        if isinstance(q[2], str) or q[2] > tol:
            print(q[0], "turned", *q[1:])
    print(f"{n} turned circles, refused: {sum(isinstance(q[2], str) for q in alone)}, wrong: {sum(q[2] > tol for q in alone if not isinstance(q[2], str))}, largest error:",
          "%.1e" % max((q[2] for q in alone if not isinstance(q[2], str)), default=0))
    print(dict(count), "largest error of volume, first moments, area: %.1e %.1e %.1e" % tuple(worst))


if __name__ == "__main__":
    main()
