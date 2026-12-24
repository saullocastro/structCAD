"""Is any outline missing? Where the normal turns past the line of sight along a side of a triangle, an outline must be near. complete.py [part/parts]"""
import sys
import warnings
import numpy as np
from scipy.spatial import cKDTree
from shapes import VIEWS, shapes
from structcad import _core
from structcad.gltf import tessellate

warnings.simplefilter("ignore")
part, parts = map(int, (sys.argv[1] if len(sys.argv) > 1 else "1/1").split("/"))
views = bad = points = 0
for j, (name, f) in enumerate(shapes()):
    if j % parts != part - 1:
        continue
    s = f()
    if all(q.type == "plane" for q in s.faces):
        continue
    size = float(np.linalg.norm(np.subtract(*s.bbox)))
    try:
        g = tessellate(s, size / 1000, angle=.12)
    except RuntimeError as e:
        print("no triangles:", name, str(e)[:80])
        continue
    X, N, where = [], [], []
    for face, t, v, normal in g.faces:
        e = np.unique(np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1), axis=0)
        X.append(g.nodes[v[e]])
        N.append(np.asarray(normal)[e])
    X, N = np.concatenate(X), np.concatenate(N)
    for v, (d, up) in VIEWS.items():
        for f in (None, 4 * size + 2 * float(np.abs(s.bbox).max())) if v == "iso" else (None,):
            D = _core.Drawn([(s.model._m, s._b, np.eye(4).tolist())], d, up, (0, 0, 0), f, 1e-4, True)
            F = D.frame[0]
            w = F[3] if f is None else (F[0] + f * F[3] - X) / np.linalg.norm(F[0] + f * F[3] - X, axis=2)[..., None]
            h = (N * w).sum(2)
            turn = (h[:, 0] * h[:, 1] < 0) & (np.abs(h).min(1) > 1e-6)
            a = (h[turn, 0] / (h[turn, 0] - h[turn, 1]))[:, None]
            p = X[turn, 0] * (1 - a) + X[turn, 1] * a
            side = np.linalg.norm(X[turn, 0] - X[turn, 1], axis=1)
            P = D.pieces()
            Q = []                                                                                       # edges too: an outline can end up in one
            for i in range(len(P)):
                q = D.points(i, np.linspace(0, 1, 33))[:, :3]
                m = int(np.linalg.norm(np.diff(q, axis=0), axis=1).sum() / size / 1e-3)
                Q.append(D.points(i, np.linspace(0, 1, m))[:, :3] if m > 33 else q)
            views += 1
            points += len(p)
            if not len(p):
                continue
            q = np.stack([(p - F[0]) @ F[k] for k in (1, 2, 3)], 1)
            Q = np.concatenate(Q)
            if f:
                Q[:, :2] *= ((f - Q[:, 2]) / f)[:, None]
            tol = 2e-3 + .1 * side / size                                                                # the crossing is interpolated along the side
            far = cKDTree(Q).query(q)[0] / size
            flat = cKDTree(Q[:, :2]).query(q[:, :2])[0] / size
            miss, end_on = flat > tol, (far > tol) & (flat <= tol)                                       # seen end-on it is a point and not drawn
            if end_on.mean() > 2e-3:
                print(f"end-on {name} {v}: {end_on.sum()} of {len(q)} points lie behind or in front of other lines only")
            if miss.mean() > 2e-3:
                bad += 1
                print(f"MISSING? {name:26s} {v}{' eye' if f else ''}: {miss.sum()} of {len(q)} points, up to {far.max():.1e} of the size, e.g. {p[miss][0].round(4)}")
print(f"part {part}: {views - bad} of {views} views have every outline; {points} points checked")
