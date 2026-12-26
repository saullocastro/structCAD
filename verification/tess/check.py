"""Checks of a display triangulation that do not use its own bounds."""
from collections import Counter
import numpy as np
import tess_shapes  # noqa: F401  (path of the package)
from structcad import _core


def weights(n):
    """Barycentric coordinates of a regular grid of points in a triangle."""
    i, j = np.meshgrid(np.arange(n + 1), np.arange(n + 1))
    k = i + j <= n
    return np.c_[i[k], j[k], (n - i - j)[k]] / n


def examine(s, d, angle=.35, n=6, most=40000):
    """Dictionary with the number of triangles, the bound, the measured deflection (both over d), open or doubled sides, and folded triangles."""
    m = s.model._m
    T = _core.tessellate(m, s._b, d, angle)
    X, N, t, pn, p0, t0 = T.nodes, T.normals, T.triangles, T.points, T.point_start, T.triangle_start
    sign = {}
    for i in range(s._b.n_solids):
        for sh in s._b.shells(i):
            for f, z in sh:
                sign.setdefault(f, []).append(z)
    use, W, dev, fold, nd = Counter(), weights(n), 0., 0, 0
    step = max(1, len(t) * len(W) // most)
    for i, f in enumerate(T.faces.tolist()):
        q, v, nor = t[t0[i]:t0[i + 1]], pn[p0[i]:p0[i + 1]], N[p0[i]:p0[i + 1]]
        g = v[q]
        P = X[g]
        A = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
        fold += int(((A[:, None] * nor[q]).sum(2) <= 0).any(1).sum())
        nd += int((g[:, 0] == g[:, 1]).sum() + (g[:, 1] == g[:, 2]).sum() + (g[:, 2] == g[:, 0]).sum())
        for z in sign.get(f, []):
            h = g if z > 0 else g[:, ::-1]
            for a, b in ((0, 1), (1, 2), (2, 0)):
                use.update(zip(h[:, a].tolist(), h[:, b].tolist()))
        if m.face_info(f)["type"] != "plane":
            Y = np.einsum("wk,tkj->twj", W, P[i % step::step]).reshape(-1, 3)
            if len(Y):
                dev = max(dev, np.linalg.norm(_core.surface_points(m, f, Y)[1] - Y, axis=1).max())
    for k, e in enumerate(T.edges.tolist()):
        i = T.edge_nodes[T.edge_start[k]:T.edge_start[k + 1]]
        if m.edge_info(e)["type"] == "line":
            continue
        a, u = X[i[:-1]], np.diff(X[i], axis=0)
        w = np.array([m.edge_point(e, z) for z in np.linspace(0, 1, min(400, 8 * len(i)))])[:, None] - a
        z = np.clip((w * u).sum(2) / np.maximum((u * u).sum(1), 1e-300), 0, 1)
        dev = max(dev, np.linalg.norm(w - z[..., None] * u, axis=2).min(1).max())
    # solids that touch along an edge use it more than once
    on = set()
    for k in range(len(T.edges)):
        i = T.edge_nodes[T.edge_start[k]:T.edge_start[k + 1]].tolist()
        on.update(zip(i, i[1:]))
        on.update(zip(i[1:], i))
    bad = sum(1 for q, c in use.items() if use.get(q[::-1]) != c or c != 1 and q not in on)
    return dict(n=len(t), bound=max([T.edge_deviation, *T.deviations]) / d, dev=dev / d, open=bad, fold=fold, same=nd, nodes=len(X))


def volume(s, d, angle=.35):
    """Volume and area of the triangles."""
    T = _core.tessellate(s.model._m, s._b, d, angle)
    v = a = 0.
    X, t, pn, p0, t0 = T.nodes, T.triangles, T.points, T.point_start, T.triangle_start
    at = {f: i for i, f in enumerate(T.faces.tolist())}
    for k in range(s._b.n_solids):
        for sh in s._b.shells(k):
            for f, z in sh:
                i = at[f]
                P = X[pn[p0[i]:p0[i + 1]][t[t0[i]:t0[i + 1]]]]
                C = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
                v += z * (P[:, 0] * C).sum() / 6
                a += np.linalg.norm(C, axis=1).sum() / 2
    return v, a
