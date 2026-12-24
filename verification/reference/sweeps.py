"""Volumes of sweeps and lofts from their definition, without any CAD kernel.

    python sweeps.py [part of a name ...]      # exit code 1 if a value differs by more than 1e-7

A section point y (first component along the path) goes to X = P(w) + c(w) F(w) y with the frame F = (T, N, B) and the scale c.
Its flux through the section gives V = int c^2 [A n.P' + n.(c F)' M] dw with the area A and the first moments M of the section, for
every frame, twist, scale and guide. The minimal rotation is integrated here as an ordinary differential equation; the path is
evaluated by scipy. At kinks V = V1 + V2 - (common part) + (outer corner); the common part is integrated along the fibres of the
second part up to the point where they leave the first one. Smooth lofts are integrated on splines made by scipy."""
import os
import sys
import time
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.interpolate import BSpline, CubicSpline, make_interp_spline
from scipy.optimize import brentq
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import structcad as sc
from math import cos, pi, sin, sqrt, tan

X, Y, Z = np.eye(3)
G, W = leggauss(16)
unit = lambda v: v / np.linalg.norm(v)


def gauss(f, a, b, n=8):
    e = np.linspace(a, b, n + 1)
    return sum(0.5 * (q - p) * sum(w * f(0.5 * (p + q) + 0.5 * (q - p) * g) for g, w in zip(G, W)) for p, q in zip(e[:-1], e[1:]))


# ---- paths: functions of w in [0, 1] with derivatives
class Path:
    def __init__(self, spline, breaks):
        self.c, self.br = [spline] + [spline.derivative(k) for k in (1, 2)], breaks
        self.L = self.length(1.0)

    def __call__(self, w, k=0):
        return self.c[k](w)

    def length(self, w):
        b = [q for q in self.br if q < w - 1e-14] + [w]
        return sum(gauss(lambda x: np.linalg.norm(self(x, 1)), p, q, 6) for p, q in zip(b[:-1], b[1:]))

    def total(self, f, extra=()):
        b = sorted(set(self.br) | set(extra))
        return sum(gauss(f, p, q, 6) for p, q in zip(b[:-1], b[1:]))


def bezier(p):
    n = len(p) - 1
    return Path(BSpline(np.r_[np.zeros(n + 1), np.ones(n + 1)], np.array(p, float), n), [0, 1])


def interpolated(p, d=None):
    """The kernel's spline(): cubic through the points, chord parameters, end derivatives or averaged knots."""
    p = np.array(p, float)
    u = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
    u /= u[-1]
    if d is not None:
        s = make_interp_spline(u, p, 3, t=np.r_[[0] * 3, u, [1] * 3], bc_type=([(1, np.array(d[0], float))], [(1, np.array(d[1], float))]))
        return Path(s, list(u))
    t = np.r_[[0] * 4, [u[i:i + 3].mean() for i in range(1, len(p) - 3)], [1] * 4]
    return Path(make_interp_spline(u, p, 3, t=t), sorted(set(t)))


# ---- frames F(w), and their derivatives
def minimal(P):
    def rhs(w, y):
        a, b = P(w, 1), P(w, 2)
        t = unit(a)
        dt = (b - t * (t @ b)) / np.linalg.norm(a)
        om = np.cross(t, dt)
        return np.r_[np.cross(om, y[:3]), np.cross(om, y[3:])]
    t = unit(P(0.0, 1))
    n = unit(np.cross(Z, t)) if abs(t[2]) < .9 else X
    F0 = np.c_[t, n, np.cross(t, n)]
    sol, y = [], np.r_[n, np.cross(t, n)]
    for a, b in zip(P.br[:-1], P.br[1:]):
        s = solve_ivp(rhs, (a, b), y, method="DOP853", rtol=1e-13, atol=1e-14, dense_output=True)
        sol.append((a, b, s.sol))
        y = s.y[:, -1]

    def F(w):
        s = next(q for a, b, q in sol if w <= b + 1e-13)
        v = s(w)
        return np.c_[unit(P(w, 1)), v[:3], v[3:]]
    return F, F0


def direct(f):
    return f, f(0.0)


def frenet(P):
    def F(w):
        t = unit(P(w, 1))
        n = unit(P(w, 2) - t * (t @ P(w, 2)))
        return np.c_[t, n, np.cross(t, n)]
    return direct(F)


def upright(P, up):
    def F(w):
        a = P(w, 1)
        a = unit(a - up * (a @ up))
        n = np.cross(up, a)
        return np.c_[a, n, np.cross(a, n)]
    return direct(F)


def guided(P, Q, length=False):
    dist = {}

    def F(w):
        p, t = P(w), unit(P(w, 1))
        if length:
            s = P.length(w) / P.L * Q.L
            v = brentq(lambda v: Q.length(v) - s, 0, 1, xtol=1e-15) if 1e-13 < w < 1 - 1e-13 else round(w)
        else:
            g = np.linspace(-.02, 1.02, 105)
            h = [(Q(x) - p) @ t for x in g]
            v = min((brentq(lambda v: (Q(v) - p) @ t, a, b, xtol=1e-15) for a, b, c, d in zip(g[:-1], g[1:], h[:-1], h[1:]) if c * d <= 0), key=lambda v: np.linalg.norm(Q(v) - p))
        d = Q(v) - p
        d -= t * (d @ t)
        dist[w] = np.linalg.norm(d)
        return np.c_[t, d / dist[w], np.cross(t, d / dist[w])]
    return F, F(0.0), lambda w: (F(w), dist[w])[1]


def moments(pts):
    """Area and first moments of a polygon in the plane x = 0 about the origin."""
    p, q = np.array(pts)[:, 1:], np.roll(np.array(pts)[:, 1:], -1, 0)
    c = p[:, 0] * q[:, 1] - p[:, 1] * q[:, 0]
    return c.sum() / 2, np.r_[0, ((p + q) * c[:, None]).sum(0) / 6]


def smooth(P, frame, sec, scale=lambda s: 1.0, twist=lambda s: 0.0, extra=(), cs=None):
    """Volume of a sweep with a smooth path; laws over the fraction of the length; cs: scale as a function of w."""
    F, F0 = frame[:2]
    A, M = sec
    M = F0.T @ M                                          # section in the axes of the first frame

    def body(w):
        s = P.length(w) / P.L
        a, c = twist(s), (scale(s) if cs is None else cs(w))
        return c * F(w) @ np.array([[1, 0, 0], [0, cos(a), -sin(a)], [0, sin(a), cos(a)]])

    def f(w):
        e = 1e-3
        b = next(z for z in zip(sorted(set(P.br) | set(extra))[:-1], sorted(set(P.br) | set(extra))[1:]) if z[0] <= w <= z[1])
        h = min(e, .24 * (w - b[0]), .24 * (b[1] - w))
        D = (672 * (body(w + h) - body(w - h)) - 168 * (body(w + 2 * h) - body(w - 2 * h)) + 32 * (body(w + 3 * h) - body(w - 3 * h)) - 3 * (body(w + 4 * h) - body(w - 4 * h))) / (840 * h)
        n = unit(F(w)[:, 0])
        c = np.linalg.norm(body(w)[:, 0])
        return c * c * (A * n @ P(w, 1) + n @ (D @ M))
    b = sorted(set(P.br) | set(extra))
    return sum(gauss(f, p, q, 3) for p, q in zip(b[:-1], b[1:]))


# ---- kinks between a line (length L1, along x, ending at the origin of the second part) and a curve, round section
def kink(P, r, L1, up=None):
    p, t1, t2 = P(0.0), X, unit(P(0.0, 1))
    b = unit(np.cross(t1, t2))
    n1, n2 = np.cross(b, t1), np.cross(b, t2)
    th = np.arccos(t1 @ t2)
    F, F0 = minimal(P)
    a0 = F0.T

    def common(u, v):
        """The fibre through p + u n2 + v b from its start to where it leaves the first part: through its wall or through its end."""
        y = a0 @ (u * n2 + v * b)
        x = lambda w: P(w) + F(w) @ y - p

        def leave(out):
            w = .002
            while out(w) < 0 and w < .9:
                w += .002
            return brentq(out, w - .002, w, xtol=1e-15) if out(w) > 0 else 1.
        wall, end = leave(lambda w: np.linalg.norm(np.cross(x(w), t1)) - r), leave(lambda w: x(w) @ t1)
        k = lambda z: (lambda a, c: np.linalg.norm(a) * (1 - ((c - a * (a @ c) / (a @ a)) / (a @ a)) @ (F(z) @ y)))(P(z, 1), P(z, 2))
        return wall - end, gauss(k, 0, min(wall, end), 1)

    def strip(v):
        """Over u at the height v, divided where the fibres change from one way out to the other."""
        a, f = sqrt(r * r - v * v), lambda u: common(u, v)[0]
        c = brentq(f, 1e-6 * a, a * (1 - 1e-9), xtol=1e-13) if f(1e-6 * a) * f(a * (1 - 1e-9)) < 0 else a / 2
        return sum(.5 * (q - o) * sum(w * common(.5 * (o + q) + .5 * (q - o) * g, v)[1] for g, w in zip(G, W)) for o, q in ((0, c), (c, a)))
    G1, W1 = leggauss(12)
    V = sum(w * strip(r * sin(g * pi / 2)) * r * cos(g * pi / 2) * pi / 2 for g, w in zip(G1, W1))
    return pi * r * r * (L1 + P.L) - V + 2 * tan(th / 2) * 2 * r**3 / 3


# ---- models
def sq(m, r):
    return m.polygon(SQ(r))


def SQ(r):
    return [(0, -r, -r), (0, r, -r), (0, r, 2 * r), (0, -r, 2 * r)]


PT, TG = [(0, 0, 0), (1, .6, 0), (2, 0, 1), (4, 1, 1)], ((5, 0, 0), (5, 0, 0))
BZ = [(0, 0, 0), (2, 0, 0), (3, 2, 1), (3, 4, 2.1)]
GD = [(-.5, .5, .2), (1, 1, .5), (2, .8, 1.5), (4.5, 1.2, 2)]
KN = [(1, 0, 0), (1.5, .7, .3), (2.5, 1.5, 1)]
path = lambda m: m.spline(PT, tangents=TG)
disk = lambda m, r, o=(0, 0, 0): m.disk(o, r, normal=(1, 0, 0))
line = lambda m, *p: m.polyline(p)
POL = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)]


def helix(m, R, h, n):
    """Helix as polynomials of degree 9, one per eighth of a turn."""
    k, t = 8 * n, np.linspace(0, 1, 10)
    B = BSpline(np.r_[[0] * 10, [1] * 10], np.eye(10), 9)(t)
    parts = []
    for i in range(k):
        a = pi * (i + t) / 4
        q = np.linalg.solve(B, np.c_[R * np.cos(a), R * np.sin(a), h * a / 2 / pi])
        parts.append(q)
        if i:
            q[0] = parts[i - 1][-1]
    return m.wire(*[m.bspline([tuple(x) for x in q], degree=9) for q in parts])


def quad(t, v):
    return lambda s: float(np.polyval(np.polyfit(t, v, len(t) - 1), s))


def g_pair(contact=False, length=False):
    P, Q = interpolated(PT, TG), interpolated(GD)
    f = guided(P, Q, length)
    cs = (lambda w: f[2](w) / f[2](0.0)) if contact else None
    return smooth(P, f, moments(SQ(.05)), cs=cs)


def bent(s, r):
    """Polyline with straight parts of given lengths, right angles and arcs: round section on the path."""
    return pi * r * r * s


def frustums(ring, cyclic=True, bc="periodic", n=64):
    """Smooth loft through rings of points given as functions of u in [0, 1]: flux of x/3 through the walls and the caps."""
    u = (np.r_[[g for g in G]] + 1) / 2
    V = 0
    for a in range(4):
        for uu, wu in zip((a + u) / 4, W / 8):
            for e in (0,):
                d = 1e-4
                S = [CubicSpline(*ring(uu + k * d), bc_type=bc) for k in (-2, -1, 0, 1, 2)]
                x = S[2].x
                for p, q in zip(x[:-1], x[1:]):
                    for g, w in zip(G, W):
                        v = .5 * (p + q) + .5 * (q - p) * g
                        P = [s(v) for s in S]
                        V += np.dot(P[2], np.cross((P[0] - 8 * P[1] + 8 * P[3] - P[4]) / 12 / d, S[2](v, 1))) / 3 * w * (q - p) / 2 * wu
    return abs(V)


def torus_ring(u):
    k = np.arange(13)
    c = np.c_[np.cos(2 * pi * k / 12), np.sin(2 * pi * k / 12), 0 * k]
    p = c * (2 + .35 * sin(2 * pi * u)) + np.outer(np.ones(13), Z) * .35 * cos(2 * pi * u)
    p[-1] = p[0]
    return np.linspace(0, 1, 13), p


C = {
    "twist-line": (lambda m: m.sweep(sq(m, .1), line(m, (0, 0, 0), (3, 0, 0)), twist=5.), lambda: .18),
    "scale-line": (lambda m: m.sweep(sq(m, .1), line(m, (0, 0, 0), (3, 0, 0)), scale=.7), lambda: .18 * (1 + .7 + .49) / 3),
    "minimal": (lambda m: m.sweep(sq(m, .1), path(m)), lambda: (lambda P: smooth(P, minimal(P), moments(SQ(.1))))(interpolated(PT, TG))),
    "twist-scale": (lambda m: m.sweep(sq(m, .1), path(m), twist=2., scale=[(0, 1), (.5, 1.3), (1, .6)]), lambda: (lambda P: smooth(P, minimal(P), moments(SQ(.1)), quad([0, .5, 1], [1, 1.3, .6]), lambda s: 2 * s))(interpolated(PT, TG))),
    "frenet": (lambda m: m.sweep(sq(m, .1), m.bspline(BZ), frame="frenet"), lambda: (lambda P: smooth(P, frenet(P), moments(SQ(.1))))(bezier(BZ))),
    "upright": (lambda m: m.sweep(sq(m, .1), path(m), frame=(0, 0, 1)), lambda: (lambda P: smooth(P, upright(P, Z), moments(SQ(.1))))(interpolated(PT, TG))),
    "fixed": (lambda m: m.sweep(sq(m, .1), path(m), frame="fixed"), lambda: .06 * 4),
    "guide": (lambda m: m.sweep(sq(m, .05), path(m), guide=m.spline(GD)), lambda: g_pair()),
    "guide-contact": (lambda m: m.sweep(sq(m, .05), path(m), guide=m.spline(GD), contact=True), lambda: g_pair(True)),
    "guide-length": (lambda m: m.sweep(sq(m, .05), path(m), guide=m.spline(GD), match="length"), lambda: g_pair(False, True)),
    "sections": (lambda m: m.sweep([m.disk((2 * cos(a), 2 * sin(a), 0), r, normal=(-sin(a), cos(a), 0), xdir=(0, 0, 1)) for a, r in ((0, .1), (pi / 4, .14), (pi / 2, .15))], m.arc((0, 0, 0), 2, 0, pi / 2)), lambda: pi * pi * gauss(lambda s: quad([0, .5, 1], [.1, .14, .15])(s)**2, 0, 1)),
    "helix-frenet": (lambda m: m.sweep(m.disk((1, 0, 0), .1, normal=(0, 1, .4 / 2 / pi)), helix(m, 1., .4, 2), frame="frenet"), lambda: pi * .01 * 2 * sqrt(4 * pi**2 + .16)),
    "kink-plane": (lambda m: m.sweep(disk(m, .1), m.wire(line(m, (0, 0, 0), (1, 0, 0)), m.spline([(1, 0, 0), (1.5, .7, 0), (2.5, 1.5, 0)]))), lambda: kink(interpolated2([(1, 0, 0), (1.5, .7, 0), (2.5, 1.5, 0)]), .1, 1)),
    "kink-space": (lambda m: m.sweep(disk(m, .1), m.wire(line(m, (0, 0, 0), (1, 0, 0)), m.spline(KN))), lambda: kink(interpolated2(KN), .1, 1)),
    "kink-arc-out": (lambda m: m.sweep(disk(m, .1), m.wire(line(m, (0, 0, 0), (1, 0, 0)), m.arc((1, 0, 1), 1, -pi / 2, 0, normal=(1, -1, 0), xdir=(1, 1, 0)))), lambda: kink(Arc(), .1, 1)),
    "round": (lambda m: m.sweep(disk(m, .1), m.polyline(POL), corners="round"), lambda: pi * .03 + 2 * (pi / 2 - 2) * 2e-3 / 3),
    "bend": (lambda m: m.sweep(disk(m, .1), m.polyline(POL), bend=.3), lambda: pi * .01 * (3 - 4 * .3 + pi * .3)),
    "loft-closed": (lambda m: m.loft([m.disk((2 * cos(a), 2 * sin(a), 0), .35, normal=(-sin(a), cos(a), 0), xdir=(0, 0, 1)) for a in np.arange(12) * pi / 6], closed=True), lambda: frustums(torus_ring)),
    "loft-ring-ruled": (lambda m: m.loft([m.disk((2 * cos(a), 2 * sin(a), 0), .35, normal=(-sin(a), cos(a), 0), xdir=(0, 0, 1)) for a in np.arange(12) * pi / 6], closed=True, ruled=True), lambda: 12 * pi * .35**2 * 2 * 2 * sin(pi / 12) * cos(pi / 12)),
    "loft-slopes": (lambda m: m.loft([m.disk((0, 0, 0), .7), m.disk((1, 0, 3), 1)], tangents=((0, 0, 4), (0, 0, 4))), lambda: slopes()),
    "roof": (lambda m: m.loft([m.rect(.7, 2), m.line((.2, 1, 3), (.5, 1, 3))]), lambda: 3 * 2 * (1.4 + .3) / 6),
    "oblique-cone": (lambda m: m.loft([m.disk((0, 0, 0), .7), m.point((.5, 0, 3))]), lambda: pi * .49),
    "tube": (lambda m: m.loft([m.face(m.circle((0, 0, 0), 2), m.circle((0, 0, 0), .6)), m.face(m.circle((0, 0, 3), 1.5), m.circle((0, 0, 3), .3))]), lambda: pi * (4 + 3 + 2.25 - .36 - .18 - .09)),
}


def interpolated2(p):
    """Through three points: one parabola with chord parameters."""
    p = np.array(p, float)
    u = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
    return Path(make_interp_spline(u / u[-1], p, 2), [0, 1])


class Arc(Path):
    def __init__(self):
        e = unit(np.array([1., 1, 0]))
        self.f = [lambda a: X + Z + e * sin(a * pi / 2) - Z * cos(a * pi / 2), lambda a: pi / 2 * (e * cos(a * pi / 2) + Z * sin(a * pi / 2)), lambda a: (pi / 2)**2 * (-e * sin(a * pi / 2) + Z * cos(a * pi / 2))]
        self.br, self.L = [0, 1], pi / 2

    def __call__(self, w, k=0):
        return self.f[k](w)


def slopes():
    """Horizontal sections are circles of radius R(v) around (x(v), 0), at the height z(v): cubic Hermite polynomials."""
    h = lambda a, b, s, t: np.poly1d([2 * a - 2 * b + s + t, -3 * a + 3 * b - 2 * s - t, s, a])
    R, z = h(.7, 1, 0, 0), h(0, 3, 4, 4)
    q = (R * R * z.deriv()).integ()
    return pi * (q(1) - q(0))


def main():
    names = [k for k in C if len(sys.argv) < 2 or any(a in k for a in sys.argv[1:])]
    bad = 0
    for k in names:
        t = time.time()
        v = C[k][0](sc.Model()).volume
        t = time.time() - t
        r = C[k][1]()
        e = abs(v / r - 1)
        bad += e > 1e-7
        print(f"{'ok  ' if e <= 1e-7 else 'FAIL'} {k:16s} structCAD {v:.12f}  definition {r:.12f}  difference {e:.1e}  ({t:.2f} s)", flush=True)
    print(f"{len(names) - bad} of {len(names)} volumes agree with their definition")
    return bad > 0


if __name__ == "__main__":
    sys.exit(int(main()))
