"""Volumes of the filleted solids of ../occt/fillet_*.py from the definition of a rolling ball, without a CAD kernel.

ball():  two surfaces given by distance functions. In the plane normal to the path of the ball centre the blend fills the region between
         the ball and the surfaces; its volume is the integral of (1 - curvature . offset) dA ds.
others:  convex bodies by the Steiner formula, rims from the sections at each height, one edge with a changing radius as the envelope of balls.

    python fillets.py          # after fillet_sc.py and fillet_occ.py; compares both programs with these values; exit code 1 if structCAD is off
"""
import itertools
import json
import os
import sys
from math import acos, atan, cos, pi, sin, sqrt, tan
import numpy as np
from numpy.linalg import norm
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "import"))
import independent as ind  # noqa: E402
Z = np.array([0., 0, 1])
unit = lambda v: np.asarray(v, float) / norm(v)
I = lambda f, a, b: quad(f, a, b, epsabs=1e-12, epsrel=1e-12, limit=200)[0]
GX, GW = np.polynomial.legendre.leggauss(24)
GX, GW = (GX + 1) / 2, GW / 2


def cylinder(o, a, R):
    o, a = np.array(o, float), unit(a)
    return lambda x: norm((x - o) - ((x - o) @ a)[..., None] * a, axis=-1) - R


def ball(c, r, d1, d2):
    """Volume between a ball of radius r whose centre runs along the closed path c (n x 3, equal steps of a smooth periodic parameter)
    and the surfaces d1 = 0, d2 = 0; both distances are positive on the side of the ball."""
    n = len(c)
    k = np.fft.fftfreq(n, 1 / n)
    k[n // 2] = 0
    D = lambda f: np.fft.ifft(1j * k[:, None] * np.fft.fft(f, axis=0), axis=0).real
    d = D(c)
    L = norm(d, axis=1)
    T = d / L[:, None]
    K = D(T) / L[:, None]
    assert max(abs(d1(c) - r).max(), abs(d2(c) - r).max()) < 1e-12
    h, V = 1e-5, 0
    grad = lambda f, x: np.array([(f(x + h * e) - f(x - h * e)) / (2 * h) for e in np.eye(3)])
    for i in range(n):
        e = -unit(grad(d1, c[i]))
        w = -unit(grad(d2, c[i]))
        f = unit(np.cross(T[i], e))
        a = np.arctan2(w @ f, w @ e)                        # directions to the two contact points: angles 0 and a
        ray = lambda t: cos(t) * e + sin(t) * f

        def hit(g, t):                                      # distance from the centre to the surface g along the ray; the contact is a double root at r
            u, s = ray(t), np.linspace(r, 12 * r, 400)
            y = g(c[i] + s[:, None] * u)
            j = np.nonzero(y[1:] <= 0)[0]
            return brentq(lambda q: g((c[i] + q * u)[None])[0], s[j[0]], s[j[0] + 1], xtol=1e-14) if len(j) else np.inf
        lo, hi = 1e-3 * a, a * (1 - 1e-3)
        far = lambda t: min(hit(d1, t), 50 * r) - min(hit(d2, t), 50 * r)
        m = brentq(far, lo, hi, xtol=1e-13)                 # direction of the edge
        for g, p, q in ((d1, 0, m), (d2, a, m)):
            for x, wt in zip(GX, GW):
                t = p + (q - p) * x
                b, u = hit(g, t), ray(t)
                V += abs(q - p) * wt * ((b * b - r * r) / 2 - (K[i] @ u) * (b**3 - r**3) / 3) * L[i] * 2 * pi / n
    return V


def path(o, a, R, f, n=96):
    """Points at distance R from the axis (o, a), moved along the axis to the largest root of f(t) = q2 t^2 + q1 t + q0."""
    a = unit(a)
    e = unit(np.cross(a, [0, 1, 0] if abs(a[1]) < .9 else [1, 0, 0]))
    t = 2 * pi * np.arange(n) / n
    p = np.array(o, float) + R * (np.cos(t)[:, None] * e + np.sin(t)[:, None] * np.cross(a, e))
    A, B, C = f(p, a)
    return p + ((-B + np.sqrt(B * B - 4 * A * C)) / (2 * A))[:, None] * a


def on_cylinder(R):                                         # around z
    return lambda p, a: (a[0]**2 + a[1]**2, 2 * (p[:, 0] * a[0] + p[:, 1] * a[1]), p[:, 0]**2 + p[:, 1]**2 - R * R)


def on_sphere(R):
    return lambda p, a: (1., 2 * p @ a, (p * p).sum(1) - R * R)


def over_disk(o, a, R, f):
    """Integral over the section of a pipe of the distance along the axis to the surface."""
    x, w = np.polynomial.legendre.leggauss(60)
    s, w = (x + 1) / 2 * R, w / 2 * R
    return sum(q * z * 2 * pi * np.mean(((path(o, a, z, f, 128) - np.array(o, float)) @ unit(a))) for z, q in zip(s, w))


main = cylinder((0, 0, 0), Z, 1)
R = .6


def tee(r, a=(1, 0, 0), o=(0, 0, 0)):
    o = np.array(o, float)
    base = 6 * pi + pi * R * R * 3 - over_disk(o, a, R, on_cylinder(1))
    return base + ball(path(o, a, R + r, on_cylinder(1 + r)), r, main, cylinder(o, a, R))


def drilled(r):
    base = 6 * pi - 2 * over_disk((0, 0, 0), (1, 0, 0), R, on_cylinder(1))
    return base - 2 * ball(path((0, 0, 0), (1, 0, 0), R + r, on_cylinder(1 - r)), r, lambda x: -main(x), cylinder((0, 0, 0), (1, 0, 0), R))


def ring(q, z, n=16):
    t = 2 * pi * np.arange(n) / n
    return np.c_[q * np.cos(t), q * np.sin(t), z + 0 * t]


plane = lambda x: x[..., 2] - 1
rho = lambda x: norm(x[..., :2], axis=-1)


def on_ball(r):
    s = lambda x: norm(x - np.array([0, 0, 1.3]), axis=-1) - 1
    return 16 + pi * 1.3**2 * 1.7 / 3 + ball(ring(sqrt((1 + r)**2 - (r - .3)**2), 1 + r), r, plane, s)


def on_cone(r):                                             # radius 1 at z = 1, R at z = 3
    k = (1 - R) / 2
    d = lambda x: (rho(x) - 1 + k * (x[..., 2] - 1)) / sqrt(1 + k * k)
    return 16 + 2 * pi / 3 * (1 + R + R * R) + ball(ring(1 - k * r + r * sqrt(1 + k * k), 1 + r), r, plane, d)


def on_sphere_pipe(r):
    o = (.3, 0, 0)
    base = 4 / 3 * pi * 1.5**3 + 3 * pi * R * R - over_disk(o, Z, R, on_sphere(1.5))
    return base + ball(path(o, Z, R + r, on_sphere(1.5 + r)), r, lambda x: norm(x, axis=-1) - 1.5, cylinder(o, Z, R))


def groove(r):                                              # both edges between the plane z = 1 and the cylinder of radius 1 around (y, z) = (0, 1.5)
    base = 16 - 4 * (acos(.5) - .5 * sqrt(.75))
    y = sqrt((1 + r)**2 - (.5 + r)**2)                      # centre of the ball at (y, 1 - r)
    cut = lambda z: (y - sqrt(r * r - (z - 1 + r)**2)) - sqrt(1 - (1.5 - z)**2)       # width between groove and ball
    return base - 8 * I(cut, 1.5 - (.5 + r) / (1 + r), 1)   # from the contact height up


def steiner(V, S, M, r):
    return V + S * r + M * r * r + 4 / 3 * pi * r**3


def wedge(r):
    from scipy.spatial import ConvexHull, HalfspaceIntersection
    P = np.array([(0, 0, 0), (3, 0, 0), (R + .4, 2, 0)], float)
    P = np.vstack([P, P + (.3, .2, 1.5)])
    H = np.unique(np.round(ConvexHull(P).equations, 13), axis=0)
    H[:, 3] += r
    Q = HalfspaceIntersection(H, P.mean(0)).intersections
    h = ConvexHull(Q)
    M = 0
    for a, b in itertools.combinations(H, 2):               # edge: the points on both planes
        p = Q[(abs(Q @ a[:3] + a[3]) < 1e-9) & (abs(Q @ b[:3] + b[3]) < 1e-9)]
        if len(p) > 1:
            M += max(norm(x - y) for x in p for y in p) * acos(a[:3] @ b[:3]) / 2
    return steiner(h.volume, h.area, M, r)


def segment(q, y):                                          # part of a disk of radius q beyond the line at distance y: area, arc length, chord
    w = acos(y / q)
    return q * q * w - y * sqrt(q * q - y * y), 2 * q * w, 2 * sqrt(q * q - y * y)


def half_disk(r):
    a, l, c = segment(2 - r, r)
    p, h = l + c, 1 - 2 * r
    return steiner(a * h, 2 * a + p * h, pi * h + pi * p / 2, r)


def cone_corner(r):                                         # cone of radius 2 - z / 2 between z = 0 and 2, x <= R - .1
    s, x0 = sqrt(1.25), R - .1 - r
    q = lambda z: 2 - z / 2 - r * s
    sec = lambda z: segment(q(z), -x0)
    a, b = r, 2 - r
    V = I(lambda z: sec(z)[0], a, b)
    S = sec(a)[0] + sec(b)[0] + s * I(lambda z: sec(z)[1], a, b) + I(lambda z: sec(z)[2], a, b)
    n = 1 / s, .5 / s                                       # normal of the cone: radial, axial
    M = I(lambda z: sec(z)[1] * n[0] / q(z), a, b) * s / 2                               # curved face
    M += sec(a)[1] * acos(-n[1]) / 2 + sec(b)[1] * acos(n[1]) / 2 + (sec(a)[2] + sec(b)[2]) * pi / 4

    def side(z):                                            # curve between cone and cut plane: length element and angle, both halves
        y = sqrt(q(z)**2 - x0**2)
        return 2 * sqrt(1 + (q(z) * .5 / y)**2) * acos(n[0] * x0 / q(z)) / 2
    return steiner(V, S, M + I(side, a, b), r)


inset = lambda r, t: r - sqrt(max(0, r * r - (r - t)**2))   # depth t below the top


def rim(area):
    return lambda r: area(0) * (1 - r) + I(lambda u: area(inset(r, r * u * u)) * 2 * r * u, 0, 1)


def spline_rim(r):
    n = os.path.abspath(os.path.join(here, "..", "occt", "out", "fillet-nurbs-rim-base.step"))
    part = [i for i, c in enumerate(q for q in ind.read_step(n).curves if q["type"] == "nurbs") if np.abs(np.array(c["cp"])[:, 2]).max() < 1e-9]
    P = {i: [ind.curve(n, i)[0](t)[0] for t in (0, 1)] for i in part}                    # the outline z = 0, in pieces that follow each other
    at, A, todo = P[part[0]][0], 0, list(part)
    while todo:
        i = next(j for j in todo if min(norm(P[j][0] - at), norm(P[j][1] - at)) < 1e-9)
        way = 1 if norm(P[i][0] - at) < 1e-9 else -1
        A += way * ind.along(n, lambda x, d: (x[0] * d[1] - x[1] * d[0]) / 2, i)
        at = P[i][1 if way > 0 else 0]
        todo.remove(i)
    A, L = abs(A), sum(ind.along(n, lambda x, d: norm(d), i) for i in part)
    return rim(lambda e: A - L * e + pi * e * e)(r)


def spline_edge(r):
    n = os.path.abspath(os.path.join(here, "..", "occt", "out", "fillet-nurbs-edge-base.step"))
    f, _ = ind.curve(n)
    A = abs(ind.along(n, lambda x, d: (x[0] * d[1] - x[1] * d[0]) / 2))
    for end in (0, 1):                                      # ball tangent to the chord y = 0 and the curve at parameter t
        def centre(t):
            x, d = f(t)
            m = unit([-d[1], d[0]])
            m = m if m[1] < 0 else -m                       # into the solid, below the curve
            return x[:2] + r * m, x[:2]
        t = brentq(lambda q: centre(q)[0][1] - r, *((1e-9, .4) if end == 0 else (.6, 1 - 1e-9)), xtol=1e-15)
        c, x = centre(t)
        g = lambda q: (f(q)[0][0] * f(q)[1][1] - f(q)[0][1] * f(q)[1][0]) / 2
        corner = f(end)[0]
        a = I(g, 0, t) if end == 0 else I(g, t, 1)          # Green: curve, spokes to the centre and back along the chord, minus the sector
        P = [corner[:2], x, c, np.array([c[0], 0])] if end == 0 else [x, corner[:2], np.array([c[0], 0]), c]
        cr = lambda p, q: (p[0] * q[1] - p[1] * q[0]) / 2
        a += sum(cr(P[i], P[(i + 1) % 4]) for i in (1, 2, 3))
        w = acos((c[1] - x[1]) / r)                         # between the directions to the two contacts
        A -= abs(a) - r * r * w / 2
    return A


def varying(r, k=.05):
    """Envelope of balls of radius q(s) = r + k s with centres (s, q, 1 - q): contact where n . c' = -k."""
    c1 = np.array([1, k, -k])                               # direction of the path of the centres

    def normal(w):                                          # w = 0: (0, -1, 0), w = 1: (0, 0, 1); circle n . c1 = -k on the unit sphere
        m = -k * c1 / (c1 @ c1)
        a, b = np.array([0, -1, 0]) - m, np.array([0, 0, 1]) - m
        al = acos(a @ b / (a @ a))
        f = unit(np.cross(np.cross(a, b), a)) * norm(a)
        return m + cos(w * al) * a + sin(w * al) * f

    def area(x):                                            # section at x: 0 <= y below the envelope
        s = lambda w: (x - r * normal(w)[0]) / (1 + k * normal(w)[0])
        y = lambda w: (r + k * s(w)) * (1 + normal(w)[1])
        z = lambda w: 1 - (r + k * s(w)) * (1 - normal(w)[2])
        h = 1e-5
        return sum(q * y(w) * (z(w + h) - z(w - h)) / (2 * h) for w, q in zip(GX, GW))
    return 12 - 4 * sum(q * area(4 * x) for x, q in zip(GX, GW))


def inset_at(q, y, d):
    """Distance from the face x = 0, at (y, depth d below the top), to the envelope of balls of radius q(t) with centres (q, t, 1 - q): the least over all balls."""
    g = lambda t: q(t) - sqrt(max(0, q(t)**2 - (y - t)**2 - (q(t) - d)**2))
    return minimize_scalar(g, bounds=(y - .4 * sqrt(d * q(y)), y + .4 * sqrt(d * q(y))), method="bounded", options=dict(xatol=1e-10)).fun


def var_points(r):                                          # radii at x = 0, 1.5, 4: Hermite cubics, slope in the middle from the parabola through the points
    v, d = (r, r + .2, r + .05), (.2 / 1.5, -.15 / 2.5)
    s = (d[0], (d[0] * 2.5 + d[1] * 1.5) / 4, d[1])

    def q(x):
        i = int(x > 1.5)
        l = (1.5, 2.5)[i]
        w = (x - (0, 1.5)[i]) / l
        return v[i] * (1 - w)**2 * (1 + 2 * w) + v[i + 1] * w * w * (3 - 2 * w) + l * w * (1 - w) * (s[i] * (1 - w) - s[i + 1] * w)
    V = 0
    for a, b in ((0, .75), (.75, 1.4), (1.4, 1.6), (1.6, 2.8), (2.8, 4)):       # depth q u^2 below the top
        V += sum(p * w * (b - a) * q(x) * 2 * u * inset_at(q, x, q(x) * u * u) for y, p in zip(GX, GW) for x in [a + (b - a) * y] for u, w in zip(GX, GW))
    return 12 - V


def var_rim(r, g=.1 / 3):                                   # rim of the box 2 x 3 x 1; the short edges carry constant radii, the long ones cones
    q = lambda y: r + g * y
    lo, hi = r / (1 - g), (3 - r) / (1 + g)                 # y of the centres at the ends, equal to their radii (from y = 0 and y = 3)
    a, b = q(lo), q(hi)
    V = 6 - 2 * (1 - pi / 4) * (a * a + b * b)              # box without the material above the blends of the short edges
    long = 0                                                # and that of the long edges between them
    for y, p in zip(GX, GW):
        for u, w in zip(GX, GW):
            for part in (0, 1, 2):
                if part == 1:                               # full depth
                    x = a + (3 - b - a) * y
                    long += p * w * (3 - b - a) * q(x) * 2 * u * inset_at(q, x, q(x) * u * u)
                else:                                       # beside a short edge: y = e (1 - cos t), depth from its blend down to the contact
                    e, at = (a, lambda s: s) if part == 0 else (b, lambda s: 3 - s)
                    t = pi / 2 * y
                    x = at(e * (1 - cos(t)))
                    top = e * (1 - sin(t))
                    if q(x) > top:
                        d = top + (q(x) - top) * u * u
                        long += p * w * pi / 2 * e * sin(t) * (q(x) - top) * 2 * u * inset_at(q, x, d)
    return V - 2 * long


def var_corners(r, g=.1 / 3, n=240):                        # hull of eight balls; error of the grids O(1 / n^2)
    from scipy.spatial import ConvexHull

    def hull(n):
        k, P = pi / 2 / n, []
        a, b = np.meshgrid(*[np.arange(-n // 12, n + n // 12 + 1) * k] * 2, indexing="ij")
        for q, y, s in ((r / (1 - g), r / (1 - g), -1), ((r + 3 * g) / (1 + g), 3 - (r + 3 * g) / (1 + g), 1)):
            for x, i in ((q, -1), (2 - q, 1)):
                for z, j in ((q, -1), (1 - q, 1)):
                    P.append(np.c_[(x + i * q * np.cos(a) * np.cos(b)).ravel(), (y + s * q * np.sin(a)).ravel(), (z + j * q * np.cos(a) * np.sin(b)).ravel()])
        return ConvexHull(np.vstack(P)).volume
    return (4 * hull(n) - hull(n // 2)) / 3


def corner_L(r):                                            # slices: outline with five convex and one concave arc, moved inwards by s
    c = 1 - pi / 4
    A, P = 9.75 - 4 * c * r * r, 16 - 12 * r + 3 * pi * r
    return A - 2 * P * c * r * r + 2 * pi * r**3 * (5 / 3 - pi / 2)


def pyramid(r, h=1.5, n=4):                                 # the inner pyramid is similar to the whole one
    a, p = R, n * tan(pi / n)
    f = 1 - r * (1 + sin(a)) / (h * sin(a))                 # incentre at the distance h sin(a) / (1 + sin(a)) from all faces
    h, w = h * f, h * f * tan(a)                            # height, inradius of the base
    side = 2 * w * tan(pi / n)
    up = cos(a)**2 * cos(2 * pi / n) + sin(a)**2            # product of the normals of two neighbouring walls
    M = n * side * acos(-sin(a)) / 2 + n * sqrt(h * h + w * w + side * side / 4) * acos(up) / 2
    return steiner(p * w * w * h / 3, p * w * w + n * side * sqrt(h * h + w * w) / 2, M, r)


def draft(r):                                               # walls x = 0, y = 0, y = .8 upright, x = 1 - k z; all top edges rounded
    k = R - .4
    a = atan(k)
    xc = (1 - k) + k * r - r / cos(a)                       # centre of the ball at the sloping wall, height 1 - r
    zt = 1 - r + r * sin(a)                                 # contact height
    right = lambda z: 1 - k * z if z < zt else xc + sqrt(max(0, r * r - (z - 1 + r)**2))
    left = lambda z: 0 if z < 1 - r else inset(r, 1 - z)
    f = lambda z: (right(z) - left(z)) * (.8 - 2 * left(z))
    top = lambda u: f(1 - (1 - zt) * u * u) * 2 * u * (1 - zt)
    return I(f, 0, 1 - r) + I(f, 1 - r, zt) + I(top, 0, 1)


def draft_foot(r):                                          # fillet between the plate z = 0 and the walls y = 0 and x = 1 - k z, mitred
    k = R - .4
    a = atan(k)
    xc, zt = 1 - k * r + r / cos(a), r - r * sin(a)
    gy = lambda z: r - sqrt(max(0, r * r - (r - z)**2)) if z < r else 0
    right = lambda z: xc - sqrt(max(0, r * r - (r - z)**2)) if z < zt else 1 - k * z
    f = lambda z: right(z) * (.8 + gy(z))
    return 16 + I(lambda u: f(zt * u * u) * 2 * zt * u, 0, 1) + I(f, zt, r) + I(f, r, 1)


REF = {
    "box-edge": lambda r: 12 - 4 * (1 - pi / 4) * r * r, "boss-root": lambda r: 16 + 2 * pi + ball(ring(1 + r, 1 + r), r, plane, lambda x: rho(x) - 1),
    "T-pipe": tee, "T-pipe-large": tee, "drilled-shaft": drilled, "oblique-branch": lambda r: tee(r, (1, 0, .6)), "offset-branch": lambda r: tee(r, o=(0, .2, 0)),
    "groove": groove, "sphere-on-plate": on_ball, "cone-on-plate": on_cone, "pipe-on-sphere": on_sphere_pipe, "var-box-edge": varying,
    "corner-half-disk": half_disk, "corner-cone": cone_corner, "corner-wedge": wedge, "rim-half-disk": rim(lambda e: segment(2 - e, e)[0]),
    "rim-L": rim(lambda e: 6 - 14 * e + 4 * e * e), "nurbs-rim": spline_rim, "var-points": var_points, "var-rim": var_rim, "var-corners": var_corners, "corner-L": corner_L, "corner-pyramid": pyramid,
    "corner-pocket": lambda r: 22 + (1 - pi / 4) * r * r * (10 - 12 * r) + 4 * (1 - pi / 6) * r**3, "nurbs-edge": spline_edge, "draft-rim": draft, "draft-corner": draft_foot,
}
if __name__ == "__main__":
    out = os.path.join(here, "..", "occt", "out")
    occ, bad, wrong = json.load(open(f"{out}/fillet-occ.json")), 0, []
    names = [k[7:-5] for k in sorted(os.listdir(out)) if k.startswith("fillet-") and k.endswith(".json") and k != "fillet-occ.json"]
    print(f"{'':17s}{'independent':>16s} {'structCAD':>10s} {'OCCT':>10s}   (relative differences)")
    for k in names:
        q = json.load(open(f"{out}/fillet-{k}.json"))
        if k not in REF:
            print(f"{k:17s} no independent value; OCCT - structCAD {occ[k] / q['V'] - 1:+.1e}")
            continue
        try:
            v = REF[k](q["r"])
        except Exception as x:
            print(f"{k:17s} independent calculation failed: {type(x).__name__} {x}")
            bad += 1
            continue
        a, b = q["V"] / v - 1, occ[k] / v - 1 if k in occ else np.nan
        bad += abs(a) > 1e-7
        wrong += [k] if abs(b) > 1e-6 else []
        print(f"{k:17s}{v:16.10g} {a:+10.1e} {b:+10.1e}{'   structCAD OFF' if abs(a) > 1e-7 else ''}", flush=True)
    print(f"structCAD off: {bad}; OCCT off by more than 1e-6: {', '.join(wrong) or 'none'}")
    sys.exit(int(bad > 0))
