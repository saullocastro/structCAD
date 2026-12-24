"""Independent check of the hidden lines: points of every piece against rays through a triangulation (Moeller-Trumbore), which knows nothing of outlines or
crossings. Where the two differ, points along the ray are classified as inside or outside the solid.

    python rays.py [part/parts] [name ...]      # e.g. 1/3 does the first third of the shapes"""
import sys
import time
import warnings
import numpy as np
from shapes import VIEWS, sc, shapes
from structcad import _core
from structcad.gltf import tessellate

CLASS, STATE = ("sharp", "smooth", "seam", "outline"), ("visible", "hidden", "covered")


def hits(P, T, least):
    """For points (x, y, z) in the drawing: is a triangle in front, farther than least?"""
    a, b, c = T[:, 0], T[:, 1], T[:, 2]
    D = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])
    ok = np.abs(D) > 1e-13 * np.abs(T).max()**2
    a, b, c, D = a[ok], b[ok], c[ok], D[ok]
    lo, hi = np.minimum(np.minimum(a, b), c), np.maximum(np.maximum(a, b), c)
    out = np.zeros(len(P), bool)
    for i, p in enumerate(P):
        k = np.nonzero((lo[:, 0] <= p[0]) & (hi[:, 0] >= p[0]) & (lo[:, 1] <= p[1]) & (hi[:, 1] >= p[1]) & (hi[:, 2] > p[2] + least))[0]
        A, B, C, d = a[k], b[k], c[k], D[k]
        v = ((p[0] - A[:, 0]) * (C[:, 1] - A[:, 1]) - (p[1] - A[:, 1]) * (C[:, 0] - A[:, 0])) / d
        w = ((B[:, 0] - A[:, 0]) * (p[1] - A[:, 1]) - (B[:, 1] - A[:, 1]) * (p[0] - A[:, 0])) / d
        z = A[:, 2] + v * (B[:, 2] - A[:, 2]) + w * (C[:, 2] - A[:, 2])
        out[i] = np.any((v >= 0) & (w >= 0) & (v + w <= 1) & (z > p[2] + least))
    return out


def material(s, x, w, size):
    t = np.r_[np.geomspace(3e-6, 1e-2, 60), np.linspace(1.1e-2, 1.01, 300)] * size
    return any(s.contains(x + a * w) == 1 for a in t)


def check(s, view, dist=None):
    d, up = view
    t = time.perf_counter()
    D = _core.Drawn([(s.model._m, s._b, np.eye(4).tolist())], d, up, (0, 0, 0), dist, 1e-4, False)
    t = time.perf_counter() - t
    F, size = D.frame[0], D.size
    f = getattr(s, "_triangles", None)
    if f is None:
        try:
            g = tessellate(s, size / 2000)
            f = np.concatenate([g.nodes[v[t]] for _, t, v, _ in g.faces])
        except RuntimeError:                                # refused by the mesher: the coarse triangles of the kernel
            f = np.concatenate([x[t] for x, t, _ in (s.model._m.facets(q.index) for q in s.faces)])
        s._triangles = f
    T = np.stack([(f - F[0]) @ F[k] for k in (1, 2, 3)], -1)
    if dist:
        T[..., :2] *= (dist / (dist - T[..., 2]))[..., None]
    L, bad, n = {}, 0.0, 0
    shift = 2e-3 * size * np.array([(0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)])
    wrong = []
    for i, p in enumerate(D.pieces()):
        x = D.points(i, np.linspace(0, 1, 65))
        l = np.linalg.norm(np.diff(x[:, :2], axis=0), axis=1).sum()
        k = STATE[p[4]], CLASS[p[3]]
        L[k] = L.get(k, 0) + l
        if p[4] == 2:
            continue
        q = D.points(i, np.linspace(.04, .96, 9))[:, :3]
        h = hits((q[:, None] + shift).reshape(-1, 3), T, 6e-3 * size if p[4] == 0 else 2e-4 * size).reshape(-1, 5)
        e = h.all(1) if p[4] == 0 else ~h[:, 0] & ((~h[:, 1:]).sum(1) >= 2)
        if s.solids and e.any():               # close to an outline triangles do not decide: is there material on the ray?
            for j in np.nonzero(e)[0]:
                x = q[j] * ((dist - q[j, 2]) / dist, (dist - q[j, 2]) / dist, 1) if dist else q[j]
                x = F[0] + x @ F[1:]
                w = F[0] + dist * F[3] - x if dist else F[3]
                e[j] = (p[4] == 0) == material(s, x, w / np.linalg.norm(w), size)
        n += 1
        if l > 8e-3 * size:
            bad += l * e.mean()
        if e.mean() > .3 and l > 8e-3 * size:
            wrong.append((i, k, p[2], p[8], np.round(q[4], 4).tolist(), round(l, 4)))
    return L, bad / sum(L.values()), n, t, wrong, D


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    arg = sys.argv[1:]
    part, parts = map(int, arg.pop(0).split("/")) if arg and "/" in arg[0] else (1, 1)
    fail = total = 0
    for j, (name, f) in enumerate(shapes()):
        if j % parts != part - 1 or arg and name not in arg:
            continue
        try:
            s = f()
        except Exception as e:
            print("BUILD", name, str(e)[:100])
            continue
        for v, view in VIEWS.items():
            for dist in (None, 3) if v == "iso" else (None,):
                total += 1
                if dist:
                    dist = 3 * float(np.linalg.norm(np.subtract(*s.bbox)) + np.abs(s.bbox).max())
                try:
                    L, bad, n, t, wrong, D = check(s, view, dist)
                except Exception as e:
                    fail += 1
                    print("ERROR", name, v, dist, f"{type(e).__name__}: {str(e)[:150]}", flush=True)
                    continue
                if bad > 5e-3 or D.overlap or t > .5:
                    fail += bad > 5e-3
                    print(f"{'FAIL' if bad > 5e-3 else 'look'} {name:28s} {v:6s}{'eye' if dist else ''} wrong {bad:.1e} of the length, {n} pieces, {t * 1e3:.0f} ms", D.overlap or "", *[f"\n      {w}" for w in wrong[:4]], flush=True)
    print(f"part {part}: {total - fail} of {total} views agree")
