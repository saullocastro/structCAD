"""Visible lines of structCAD and OpenCASCADE as sets of points: both draw the same if every point of one lies on a line of the other. Lengths cannot be
compared directly, as OpenCASCADE lists lines that coincide in the drawing more than once. compare.py [limit relative to the size]"""
import glob
import json
import os
import sys
import numpy as np
from scipy.spatial import cKDTree
here = os.path.dirname(os.path.abspath(__file__))
A, B = ({k: v for p in glob.glob(f"{here}/out/{w}[0-9].json") for k, v in json.load(open(p)).items()} for w in ("sc", "occ"))
limit = float(sys.argv[1]) if len(sys.argv) > 1 else 2e-3


def dense(P, h):
    """Points at most h apart on the lines, and the length each stands for."""
    X, W = [np.zeros((0, 2))], [np.zeros(0)]
    for p in P:
        p = np.array(p)
        s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
        if not s[-1] > 0:
            continue
        m = int(np.ceil(s[-1] / h))
        t = (np.arange(m) + .5) * s[-1] / m
        X.append(np.stack([np.interp(t, s, p[:, k]) for k in (0, 1)], 1))
        W.append(np.full(m, s[-1] / m))
    return np.concatenate(X), np.concatenate(W)


def outside(p, q, tol):
    """Length of the lines p farther than tol from all lines q, and the largest distance."""
    if not len(q[0]):
        return p[1].sum(), np.inf
    g = cKDTree(q[0]).query(p[0])[0]
    return p[1][g > tol].sum(), g.max(initial=0)


n = bad = 0
T, U, W, name, differ = [], [], [], [], []
for k in A:
    for v in A[k]:
        if v == "size":
            continue
        a, b, z = A[k][v], B[k][v], A[k]["size"]
        n += 1
        if "error" in b:
            print(f"{k:28s} {v:6s} OCCT: {b['error']}")
            continue
        T.append(1e3 * a["time"]); U.append(1e3 * b["time"]); W.append(1e3 * b["poly time"]); name.append((k, v))
        x, y = dense(a["lines"], limit * z / 2), dense(b["lines"], limit * z / 2)
        (p, f), (q, g) = outside(x, y, limit * z), outside(y, x, limit * z)
        if max(p, q) > 5e-3 * z:
            bad += 1
            differ.append((k, v, y[0][cKDTree(x[0]).query(y[0])[0] > limit * z].tolist()))
            print(f"{k:28s} {v:6s} only structCAD {p / z:.4f} (up to {f / z:.1e} away), only OCCT {q / z:.4f} (up to {g / z:.1e} away)")
json.dump(differ, open(f"{here}/out/differ.json", "w"))
T, U, W = map(np.array, (T, U, W))
print(f"{n} views, {n - bad} drawn alike (limit {limit} of the size)")
print("time in ms, median and sum: structCAD %.2f %.0f, HLRBRep_Algo %.2f %.0f, PolyAlgo with its mesh %.2f %.0f" % tuple(f(q) for q in (T, U, W) for f in (np.median, np.sum)))
print("slowest:", *(f"{name[i][0]}/{name[i][1]} {T[i]:.0f} (OCCT {U[i]:.0f})" for i in np.argsort(-T)[:12]))
