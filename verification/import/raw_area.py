"""Area of the trimmed spline surfaces (128) of an IGES file from the numbers in it: Green's theorem along the trimming curves in the parameter plane, which
structCAD does not use. Only the splitting of the file into entities is shared with structCAD; splines are evaluated by scipy. raw_area.py files.
Good to about 1e-5: the panels follow the knots, not the kinks that the trimming curves cut out of them. With --whole the outlines are ignored and whole
patches are integrated, refined until it converges."""
import os
import sys
import numpy as np
from scipy.interpolate import BSpline
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
from structcad.iges_in import Iges  # noqa: E402
gx, gw = np.polynomial.legendre.leggauss(12)


def nodes(k, n=1):
    """Gauss points and weights on every interval of k, each cut into n."""
    k = np.unique(np.concatenate([np.linspace(a, b, n + 1) for a, b in zip(k, k[1:])]))
    h = np.diff(k)
    return (k[:-1, None] + h[:, None] * (gx + 1) / 2).ravel(), (h[:, None] * gw / 2).ravel()


def curve(s, i):
    """[(function t -> points, derivatives; breakpoints)] of a curve in the parameter plane."""
    d, a = s.e(i)
    if d["t"] == 102:
        return [q for j in a[1:1 + s.i(a, 0)] for q in curve(s, j)]
    if d["t"] == 110:
        x = s.f(a[:6]).reshape(2, 3)
        return [(lambda t: (x[0] + (x[1] - x[0]) * t[:, None], np.tile(x[1] - x[0], (len(t), 1))), np.array([0, 1.0]))]
    if d["t"] != 126:
        raise ValueError(f"curve of type {d['t']}")
    n, p = s.i(a, 0) + 1, s.i(a, 1)
    K, w, X, r = s.f(a[6:7 + n + p]), s.f(a[7 + n + p:7 + 2 * n + p]), s.f(a[7 + 2 * n + p:7 + 5 * n + p]).reshape(-1, 3), s.f(a[7 + 5 * n + p:9 + 5 * n + p])
    B = BSpline(K, np.c_[X * w[:, None], w], p)
    dB = B.derivative()

    def f(t):
        H, G = B(t), dB(t)
        x = H[:, :3] / H[:, 3:]
        return x, (G[:, :3] - x * G[:, 3:]) / H[:, 3:]
    return [(f, np.unique(np.r_[r, K[(K > r[0]) & (K < r[1])]]))]


def surface(s, i):
    """Function u, v -> |Su x Sv| and the breakpoints in u and v."""
    d, a = s.e(i)
    if d["t"] != 128:
        raise ValueError(f"surface of type {d['t']}")
    n, m, p, q = s.i(a, 0) + 1, s.i(a, 1) + 1, s.i(a, 2), s.i(a, 3)
    c = np.cumsum([9, n + p + 1, m + q + 1, n * m, 3 * n * m])
    U, V, w, X = (s.f(a[x:y]) for x, y in zip(c, c[1:]))
    w = w.reshape(m, n).T
    H = np.concatenate([X.reshape(m, n, 3).transpose(1, 0, 2) * w[..., None], w[..., None]], 2)
    A, B = BSpline(U, np.eye(n), p), BSpline(V, np.eye(m), q)
    dA, dB = A.derivative(), B.derivative()

    def jacobian(u, v):
        u, v = np.clip(u, U[p], U[n]), np.clip(v, V[q], V[m])
        h, hu, hv = (np.einsum("ki,kj,ijx->kx", x, y, H) for x, y in ((A(u), B(v)), (dA(u), B(v)), (A(u), dB(v))))
        x = h[:, :3] / h[:, 3:]
        return np.linalg.norm(np.cross((hu[:, :3] - x * hu[:, 3:]) / h[:, 3:], (hv[:, :3] - x * hv[:, 3:]) / h[:, 3:]), axis=1)
    return jacobian, np.unique(U[p:n + 1]), np.unique(V[q:m + 1])


def trimmed(s, i, loops):
    J, U, _ = surface(s, i)
    A = []
    for l in loops:
        L = 0
        for f, k in (q for c in l for q in curve(s, c)):
            t, w = nodes(k, 4)
            x, dx = f(t)
            for (u, v, _), z in zip(x, w * dx[:, 1]):       # inner integral from the first knot to u
                c = np.r_[U[U < u], u]
                if z and len(c) > 1:
                    uu, wu = nodes(c, 2)
                    L += z * (wu @ J(uu, np.full(len(uu), v)))
        A.append(abs(L))
    return A[0] - sum(A[1:])


def faces(s):
    """(surface, outlines as lists of curves in the parameter plane)"""
    for i, d in s.D.items():
        a = s.e(i)[1] if d["t"] in (144, 510) else None
        if d["t"] == 144:
            yield s.i(a, 0), [[s.i(s.e(q)[1], 2)] for q in [a[3]] + a[4:4 + s.i(a, 2)]]
        elif d["t"] == 510:
            L = []
            for q in a[3:3 + s.i(a, 1)]:
                c, k, l = s.e(q)[1], 1, []
                for _ in range(s.i(c, 0)):
                    n = s.i(c, k + 4)
                    l += [s.i(c, k + 6 + 2 * j) for j in range(n)]
                    k += 5 + 2 * n
                L.append(l)
            yield s.i(a, 0), L


if __name__ == "__main__":
    for p in [a for a in sys.argv[1:] if a[0] != "-"]:
        with open(p, encoding="latin-1") as f:
            s = Iges(f.read())
        if "--whole" in sys.argv:
            q = [surface(s, i) for i, d in s.D.items() if d["t"] == 128]
            for n in (1, 2, 4, 8):
                A = 0
                for J, U, V in q:
                    (u, wu), (v, wv) = nodes(U, n), nodes(V, n)
                    A += sum(z * (wu @ J(u, np.full(len(u), y))) for y, z in zip(v, wv))
                print(os.path.basename(p), "whole patches", n, f"{A * s.L**2:.12g}", flush=True)
            continue
        T, bad = [], []
        for i, l in faces(s):
            try:
                T.append(trimmed(s, i, l))
            except ValueError as e:
                bad.append(str(e))
        print(os.path.basename(p), "faces", len(T), "not integrated", len(bad), sorted(set(bad)), f"area {sum(T) * s.L**2:.9g}")
