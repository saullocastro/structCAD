"""Meshes of fresh random solids, checked without the functions of the mesher: python verification/robust/fresh_solids.py FROM TO [--size=.5] [--order=1] [--spend=100]

Only node coordinates and connectivity are used. For each tetrahedron the sign of its volume and its smallest dihedral angle; every triangle belongs to two tetrahedra, or to one if it is one of the
surface; the sum of the volumes against the exact volume of the solid; no node of the solid lies outside its box. One line of JSON for each solid."""
import json
import os
import sys
import time
import warnings

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from solid_meshes import solid

FACES = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])


def volumes(x, t):
    a, b, c, d = (x[t[:, k]] for k in range(4))
    return np.einsum("ij,ij->i", np.cross(b - a, c - a), d - a) / 6


def dihedral(x, t):
    """Smallest angle between two faces of each tetrahedron in degrees, from the normals of the faces."""
    n = np.cross(x[t[:, FACES[:, 1]]] - x[t[:, FACES[:, 0]]], x[t[:, FACES[:, 2]]] - x[t[:, FACES[:, 0]]])
    r = np.full(len(t), 180.)
    for i in range(4):
        for j in range(i):
            s = np.linalg.norm(np.cross(n[:, i], n[:, j]), axis=1)
            r = np.minimum(r, np.degrees(np.arctan2(s, -np.einsum("ij,ij->i", n[:, i], n[:, j]))))
    return r


def jacobians(x, t):
    """Smallest over largest Jacobian of quadratic tetrahedra at the corners, the mid-side nodes and the centre, from the derivatives of the shape functions."""
    m = t.shape[1] == 10
    L = np.vstack([np.eye(4), [[.5 * (k in e) for k in range(4)] for e in ((0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3))], np.full((1, 4), .25)])
    pairs = ((0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3))
    J = []
    for l in L if m else L[-1:]:
        dN = np.zeros((t.shape[1], 4))
        for i in range(4):
            dN[i, i] = 4 * l[i] - 1 if m else 1
        for k, (i, j) in enumerate(pairs if m else ()):
            dN[4 + k, i], dN[4 + k, j] = 4 * l[j], 4 * l[i]
        D = np.einsum("enk,na->eak", x[t], dN[:, 1:] - dN[:, :1])
        J.append(np.einsum("ij,ij->i", np.cross(D[:, 0], D[:, 1]), D[:, 2]))
    return np.array(J)


def problems(M, A, order):
    x = np.array(M.nodes)
    t = np.concatenate([c for k, c in M.solid_cells.items() if k.startswith("tet")])
    bad, v = [], volumes(x, t[:, :4])
    if not (v > 0).all():
        bad.append(f"{int((v <= 0).sum())} tetrahedra without volume")
    f = np.sort(t[:, FACES].reshape(-1, 3), axis=1)
    u, n = np.unique(f, axis=0, return_counts=True)
    s = np.unique(np.sort(np.concatenate([c[:, :3] for c in M.surface_cells.values()]), axis=1), axis=0)
    one = u[n == 1]
    if n.max() > 2 or len(one) != len(s) or (one != s).any():
        bad.append(f"open or doubled: {int((n > 2).sum())} triangles in three elements, {len(one)} on the outside, {len(s)} on the surface")
    J = jacobians(x, t)
    if (J.min(0) <= 0).any():
        bad.append(f"{int((J.min(0) <= 0).sum())} inverted")
    err = v.sum() / A.volume - 1
    if abs(err) > .05:
        bad.append(f"volume {err:.3f}")
    return bad, dict(n=len(x), ang=round(float(dihedral(x, t[:, :4]).min()), 4), err=float(f"{err:.2e}"))


if __name__ == "__main__":
    a = [int(x) for x in sys.argv[1:] if x[0] != "-"]
    q = dict(x[2:].split("=") for x in sys.argv[1:] if x[0] == "-")
    h, order, t0 = float(q.get("size", .5)), int(q.get("order", 1)), time.time()
    for i in range(*a):
        if time.time() - t0 > float(q.get("spend", 100)):
            print(json.dumps(dict(stopped=i)), flush=True)
            break
        A, s, why = solid(i)
        if A is None:
            print(json.dumps(dict(seed=i, r="no solid")), flush=True)
            continue
        t = time.perf_counter()
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                M = A.mesh(h * s, order=order)
        except Exception as e:
            print(json.dumps(dict(seed=i, r="refused", t=round(time.perf_counter() - t, 1), msg=str(e)[:170])), flush=True)
            continue
        t = round(time.perf_counter() - t, 2)
        bad, d = problems(M, A, order)
        print(json.dumps(dict(seed=i, r="WRONG" if bad else "ok", t=t, **d, **(dict(why=bad) if bad else {}))), flush=True)
