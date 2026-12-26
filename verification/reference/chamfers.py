"""Volumes of chamfers from their definition, without any CAD kernel.

In the plane normal to the edge at G(s) the chamfer region is bounded by the two faces and the straight line between the contact points
(distance d from G, or an angle at the first contact point). With the curvature vector k of the edge the volume is the integral of
(1 - k . (x - G)) over the region and along the edge. Faces are given as implicit functions."""
import os
import sys
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "occt"))
gx, gw = np.polynomial.legendre.leggauss(24)
gx, gw = (gx + 1) / 2, gw / 2


def cyl(o, a, r):
    o, a = np.array(o, float), np.array(a, float) / np.linalg.norm(a)
    return lambda x: np.linalg.norm((x - o) - a * ((x - o) @ a)) - r


plane = lambda o, n: lambda x: (x - np.array(o, float)) @ np.array(n, float)
ball = lambda c, r: lambda x: np.linalg.norm(x - np.array(c, float)) - r


def grad(f, x, h=1e-5):
    return np.array([(8 * (f(x + h * e) - f(x - h * e)) - f(x + 2 * h * e) + f(x - 2 * h * e)) / (12 * h) for e in np.eye(3)])


def section(F, G, t, k, d, d2, angle, out):
    """Integral over the region at one point; out = (+-1, +-1): sides of the two faces on which the region lies."""
    u = []
    for i in (0, 1):                             # direction from the edge into each face: along face i, on the region side of the other
        n = [grad(f, G) for f in F]
        e = np.cross(t, n[i])
        e /= np.linalg.norm(e)
        u.append(e * np.sign((e @ n[1 - i]) * out[1 - i]))
    e1 = u[0]
    e2 = np.cross(t, e1)
    e2 *= np.sign(e2 @ u[1])
    at = lambda r, w: G + r * (np.cos(w) * e1 + np.sin(w) * e2)
    top = np.arctan2(u[1] @ e2, u[1] @ e1)

    def ray(i, r):                               # angle of face i at the distance r
        w0 = 0. if i == 0 else top
        h = 1e-3
        while F[i](at(r, w0 - h)) * F[i](at(r, w0 + h)) > 0:
            h *= 1.5
        return brentq(lambda w: F[i](at(r, w)), w0 - h, w0 + h, xtol=1e-15)
    a = ray(0, d)
    P = at(d, a)
    if angle:
        c = np.cross(t, grad(F[0], P))
        c /= np.linalg.norm(c)
        c *= -np.sign(c @ e1)
        s = np.cross(t, c)
        s *= np.sign(s @ e2)
        w = np.cos(d2) * c + np.sin(d2) * s
        far = brentq(lambda z: F[1](P + z * w), 1e-6 * d, 20 * d, xtol=1e-15) if F[1](P + 1e-6 * d * w) * F[1](P + 20 * d * w) < 0 else brentq(lambda z: F[1](P + z * w), 1e-6 * d, 3 * d, xtol=1e-15)
        d2 = np.linalg.norm(P + far * w - G)
    b = ray(1, d2)
    Q = at(d2, b)
    # polar coordinates around G: triangle G P Q plus or minus the slivers between the chords and the faces
    I = lambda A, B, C: 0.5 * np.linalg.norm(np.cross(B - A, C - A)) * (1 - k @ ((A + B + C) / 3 - G))
    V = I(G, P, Q)
    for i, D, w1, sg in ((0, d, a, 1), (1, d2, b, -1)):
        for x, w in zip(gx, gw):
            r = D * x
            wi = ray(i, r)
            V += sg * w * D * sum(q * (w1 - wi) * r * (1 - k @ (at(r, wi + (w1 - wi) * y) - G)) for y, q in zip(gx[::3], gw[::3] / gw[::3].sum()))
    return V


def along(edge, F, d, d2, out, angle=False, n=64, period=2 * np.pi):
    """Integral along a closed edge x(a): equal steps, which converge exponentially for a periodic function."""
    V = 0
    for a in np.arange(n) * period / n:
        h = 1e-3
        x = [edge(a + i * h) for i in (-2, -1, 0, 1, 2)]
        d1 = (8 * (x[3] - x[1]) - x[4] + x[0]) / (12 * h)
        dd = (-x[4] + 16 * x[3] - 30 * x[2] + 16 * x[1] - x[0]) / (12 * h * h)
        s = np.linalg.norm(d1)
        t = d1 / s
        V += section(F, x[2], t, (dd - t * (dd @ t)) / s**2, d, d2, angle, out) * s
    return V * period / n


def branch(o, a, R=.6):
    """Edge between the unit cylinder about z and a branch of radius R through o along a."""
    o, a = np.array(o, float), np.array(a, float) / np.linalg.norm(a)
    u = np.cross([0, 0, 1], a)
    u /= np.linalg.norm(u)
    v = np.cross(a, u)

    def x(w):
        p = o + R * (np.cos(w) * u + np.sin(w) * v)
        A, B, C = a[0]**2 + a[1]**2, p[0] * a[0] + p[1] * a[1], p[0]**2 + p[1]**2 - 1
        return p + a * (-B + np.sqrt(B * B - A * C)) / A
    return x, [cyl((0, 0, 0), (0, 0, 1), 1), cyl(o, a, R)]


def polyhedron(faces, d, pairs, corners):
    """Convex polyhedron n . x <= c with chamfers of the edges between the given pairs of faces and planes at the given corners, by half-spaces."""
    from scipy.optimize import linprog
    from scipy.spatial import ConvexHull, HalfspaceIntersection
    N = np.array([np.r_[np.array(n, float), c] / np.linalg.norm(n) for n, c in faces])
    H = [np.r_[n[:3], -n[3]] for n in N]
    vol = lambda H: ConvexHull(HalfspaceIntersection(np.array(H), linprog([0, 0, 0, -1], np.c_[np.array(H)[:, :3], np.ones(len(H))], -np.array(H)[:, 3], bounds=[(None, None)] * 3 + [(0, None)]).x[:3]).intersections).volume
    V0, C = vol(H), {}

    def line(i, j):                              # the contact line on face i of the edge with face j: normal in the plane of the face
        a, b = N[i, :3], N[j, :3]
        e = -(b - a * (a @ b))
        return e / np.linalg.norm(e)
    for i, j in pairs:
        a, b = N[i], N[j]
        P = np.linalg.lstsq(np.array([a[:3], b[:3]]), [a[3], b[3]], rcond=None)[0]
        p, q = P + d * line(i, j), P + d * line(j, i)
        t = np.cross(a[:3], b[:3])
        n = np.cross(q - p, t)
        n /= np.linalg.norm(n) * np.sign(n @ (P - p))
        H.append(np.r_[n, -n @ p])
        C[i, j], C[j, i] = (P, line(i, j)), (P, line(j, i))
    for f in corners:
        x = []
        for i in f:
            j, k = (g for g in f if g != i)
            (P, u), (Q, w) = C[i, j], C[i, k]
            x.append(np.linalg.solve([N[i, :3], u, w], [N[i, 3], u @ P + d, w @ Q + d]))
        n = np.cross(x[1] - x[0], x[2] - x[0])
        o = np.linalg.solve(N[list(f), :3], N[list(f), 3])
        n /= np.linalg.norm(n) * np.sign(n @ (o - x[0]))
        H.append(np.r_[n, -n @ x[0]])
    return vol(H) - V0


X = (1, 0, 0)
def cases():
    import itertools
    import structcad as sc
    curved = lambda e: e.type not in ("line", "circle")
    wall = lambda f: f.type in ("cylinder", "plane") and abs(f.normal[2]) < 1e-9 and (abs(np.hypot(*f.point[:2]) - 1) < 1e-6)

    def tee(o, a, xdir=None, cut=False, **k):
        def f(m):
            c = m.cylinder(1, 6, origin=(0, 0, -3), xdir=xdir)
            n = np.array(a) / np.linalg.norm(a)
            b = m.cylinder(.6, 3, axis=a, origin=o) if not cut else m.cylinder(.6, 6, axis=a, origin=tuple(np.array(o) - 3 * n))
            s = c - b if cut else c + b
            return s, s.chamfer(edges=curved, on=wall if "length2" in k or "angle" in k else None, **k)
        return f
    r = {}
    for nm, o, a, xd in (("tee", (0, 0, 0), X, None), ("oblique", (0, 0, 0), (1, 0, .6), None), ("offset", (0, .2, 0), X, None), ("tee-turned-seam", (0, 0, 0), X, (np.cos(.3), np.sin(.3), 0)),
                         ("oblique-turned-seam", (0, 0, 0), (1, 0, .6), (np.cos(.45), np.sin(.45), 0))):
        x, F = branch(o, a)
        r[nm] = (tee(o, a, xd, length=.15), (lambda x, F: lambda: along(x, F, .15, .15, (1, 1)))(x, F))
        r[nm + "-two"] = (tee(o, a, xd, length=.1, length2=.2), (lambda x, F: lambda: along(x, F, .1, .2, (1, 1)))(x, F))
    x, F = branch((0, 0, 0), X)
    r["tee-angle"] = (tee((0, 0, 0), X, None, length=.1, angle=.5), lambda: along(x, F, .1, .5, (1, 1), True))
    r["drilled"] = (tee((0, 0, 0), X, None, cut=True, length=.1), lambda: -2 * along(x, F, .1, .1, (-1, 1)))
    r["drilled-angle"] = (tee((0, 0, 0), X, None, cut=True, length=.1, angle=.6), lambda: -2 * along(x, F, .1, .6, (-1, 1), True))

    def pipe(m):
        s = m.sphere(1.5) + m.cylinder(.6, 3, origin=(.3, 0, 0))
        return s, s.chamfer(.15, lambda e: 1 < e.midpoint[2] < 2)
    e = lambda w: np.array([.3 + .6 * np.cos(w), .6 * np.sin(w), np.sqrt(2.25 - (.3 + .6 * np.cos(w))**2 - (.6 * np.sin(w))**2)])
    r["pipe-on-sphere"] = (pipe, lambda: along(e, [ball((0, 0, 0), 1.5), cyl((.3, 0, 0), (0, 0, 1), .6)], .15, .15, (1, 1)))
    # polyhedra: a wedge with all edges chamfered, the rim of a drafted boss
    w, b = [np.array(q, float) for q in ((0, 0, 0), (3, 0, 0), (1, 2, 0))], np.array((.3, .2, 1.5))
    side = [np.cross(w[(i + 1) % 3] - w[i], b) for i in range(3)]
    W = [((0, 0, -1), 0), ((0, 0, 1), 1.5)] + [(n, n @ w[i]) for i, n in enumerate(side)]
    P = list(itertools.combinations(range(2, 5), 2))
    r["wedge"] = (lambda m: (lambda s: (s, s.chamfer(.15)))(m.polygon([tuple(q) for q in w]).extrude(tuple(b))),
                  lambda: polyhedron(W, .15, [(i, j) for i in (0, 1) for j in (2, 3, 4)] + P, [(i,) + p for i in (0, 1) for p in P]))
    from fillet_sc import drafted
    D = [((0, 0, -1), 0), ((0, 0, 1), 1), ((0, -1, 0), 0), ((0, 1, 0), .8), ((-1, 0, 0), 0), ((1, 0, .2), 1)]
    r["draft-rim"] = (lambda m: (lambda s: (s, s.chamfer(.05, lambda e: min(e.point_at(0.)[2], e.point_at(1.)[2]) > .999)))(drafted(m, .2)), lambda: polyhedron(D, .05, [(1, j) for j in (2, 3, 4, 5)], []))

    # rim of a lofted body of revolution: the ring between the profile and the chord turns about the axis
    def vase(m):
        s = m.loft([m.disk(1, (0, 0, -2)), m.disk(.7), m.disk(1, (0, 0, 2))])
        return s, s.chamfer(.1, lambda e: min(e.point_at(0.)[2], e.point_at(1.)[2]) > 1.999)

    def ring():
        s = sc.Model()
        e = [x for x in vase(s)[0].edges if abs(x.midpoint[2]) < 1.9][0]
        q = lambda t: np.array([np.hypot(*e.point_at(t)[:2]), e.point_at(t)[2]])
        up = q(1.)[1] > 0
        G = q(1.) if up else q(0.)
        z = brentq(lambda t: np.linalg.norm(q(t) - G) - .1, *((.5, 1) if up else (0, .5)), xtol=1e-15)
        A = q(z)
        # volume of the solid of revolution below the profile between the heights, less the truncated cone
        a, b = min(z, 1. if up else 0.), max(z, 1. if up else 0.)
        V = 0
        for x, w in zip(gx, gw):
            h = 1e-5
            c = a + (b - a) * x
            dz = (q(c + h)[1] - q(c - h)[1]) / 2 / h
            V += w * (b - a) * np.pi * q(c)[0]**2 * abs(dz)
        B = np.array([G[0] - .1, G[1]])
        return -(V - np.pi / 3 * (B[1] - A[1]) * (A[0]**2 + A[0] * B[0] + B[0]**2))
    r["vase-rim"] = (vase, ring)
    return r


def one(k):
    import structcad as sc
    f, g = cases()[k]
    try:
        a, b = f(sc.Model())
        dV, V = b.volume - a.volume, g()
        return k, dV / V - 1, f"added {dV:+.10f}  from the definition {V:+.10f}"
    except Exception as e:
        return k, np.inf, f"{type(e).__name__}: {str(e)[:150]}"


if __name__ == "__main__":
    import multiprocessing
    names = [k for k in cases() if len(sys.argv) < 2 or any(a in k for a in sys.argv[1:])]
    bad = 0
    with multiprocessing.Pool(3) as pool:
        for k, e, t in pool.imap_unordered(one, names):
            bad += not abs(e) < 1e-6
            print(f"{'ok  ' if abs(e) < 1e-6 else 'FAIL'} {k:24s} {e:+.1e}  {t}", flush=True)
    sys.exit(int(bad > 0))
