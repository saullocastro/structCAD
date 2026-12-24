"""Checks OCCT's volumes and areas of the import cases without OCCT and without structCAD's kernel: closed formulas, integrals of the
curves in the file, and ray integration (../reference/csg.py). Writes out/confirmed.json, which check.py uses:
where OCCT's two integrals differ, the independent value decides; where there is none the reference is called unconfirmed."""
import json
import os
import sys
from math import pi, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.interpolate import BSpline
from scipy.special import ellipe
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(here, "..", "reference"), os.path.join(here, "..", "..", "python")]
import csg  # noqa: E402
from structcad.step_in import read_step  # noqa: E402  (only the text parser: control points and knots)
k = csg.K()
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
cyl, box, cone, sph = k.cyl, k.box, k.cone, k.sphere
TOR = k.torus((0, 0, 0), Z, 2, .5)
BALL, CYL, TIP = sph((0, 0, 0), 1), cyl((0, 0, 0), Z, 1, 2), cone((0, 0, 0), Z, 1, 0, 2)


def curve(name, i=0):
    """i-th spline curve of a file, as points and derivatives over [0, 1]."""
    c = [q for q in read_step(name if os.path.isabs(name) else f"{here}/out/{name}.step").curves if q["type"] == "nurbs"][i]
    w = np.array(c["w"]) if c["w"] else np.ones(len(c["cp"]))
    s = BSpline(c["k"], np.c_[np.array(c["cp"]) * w[:, None], w], c["p"])
    d = s.derivative()

    def f(t):
        h, g = s(t), d(t)
        x = h[:3] / h[3]
        return x, (g[:3] - x * g[3]) / h[3]
    return f, sorted(set(c["k"]))


def along(name, g, i=0):
    f, K = curve(name, i)
    return sum(quad(lambda t: g(*f(t)), a, b, epsabs=1e-12, epsrel=1e-12)[0] for a, b in zip(K, K[1:]))


def prism(name, v):
    v = np.array(v, float)
    A = abs(along(name, lambda x, d: (x[0] * d[1] - x[1] * d[0]) / 2))
    return A * v[2], 2 * A + along(name, lambda x, d: np.linalg.norm(np.cross(d, v)))


def bump(name, angle):                                      # profile between the spline and the chord (1.2, 2) - (1, 0)
    def chord(f):
        return quad(lambda t: f(np.array([1.2 - .2 * t, 0, 2 - 2 * t]), np.array([-.2, 0, -2])), 0, 1)[0]
    r = lambda x: np.hypot(x[0], x[1])
    M = lambda x, d: r(x)**2 / 2 * d[2]                     # first moment of the profile about the axis
    S = lambda x, d: r(x) * np.linalg.norm(d)
    F = lambda x, d: r(x) * d[2]
    full = angle > 6.28
    return abs(along(name, M) + chord(M)) * angle, (along(name, S) + chord(S)) * angle + (0 if full else 2 * abs(along(name, F) + chord(F)))


def meridian(name, angle):
    r = lambda x: np.hypot(x[0], x[1])
    return abs(along(name, lambda x, d: r(x)**2 / 2 * d[2])) * angle, along(name, lambda x, d: r(x) * np.linalg.norm(d)) * angle + (
        0 if angle > 6.28 else 2 * abs(along(name, lambda x, d: r(x) * d[2])))


def steiner(a, b, c, r):
    a, b, c, S = a - 2 * r, b - 2 * r, c - 2 * r, 0
    S = 2 * (a * b + b * c + c * a)
    return a * b * c + S * r + pi * (a + b + c) * r**2 + 4 / 3 * pi * r**3, S + 2 * pi * (a + b + c) * r + 4 * pi * r**2


def round_cylinder(R, h, r):
    q = R - r
    side = 2 * pi * R * (h - 2 * r) + 2 * pi * q**2 + 2 * (2 * pi * (q * pi / 2 * r + r * r))
    return pi * R**2 * (h - 2 * r) + 2 * quad(lambda z: pi * (q + sqrt(r * r - z * z))**2, 0, r, epsabs=1e-13)[0], side


def drilled_prism(n):
    """Hole of radius .2 along x at (y, z) = (.5, .5): the prism has the same width at every height."""
    f, K = curve("spline-prism")

    def width(y):
        x = []
        for a, b in zip(K, K[1:]):
            t = np.linspace(a, b, 41)
            g = [f(q)[0][1] - y for q in t]
            x += [f(brentq(lambda q: f(q)[0][1] - y, t[i], t[i + 1], xtol=1e-15))[0][0] for i in range(40) if g[i] * g[i + 1] < 0]
        return max(x) - min(x)
    hole = quad(lambda u: width(.5 + .2 * np.sin(u)) * 2 * (.2 * np.cos(u))**2, -pi / 2, pi / 2, epsabs=1e-11, epsrel=1e-11)[0]
    return prism("spline-prism", (0, 0, 1))[0] - hole, None


def drilled_dome(n):
    """Hole of radius .2 along x at (y, z) = (0, 1): chord 2 sqrt(r(z)^2 - y^2)."""
    f, K = curve("revolved-to-axis-part")

    def radius(z):
        t = brentq(lambda q: f(q)[0][2] - z, .15, .95, xtol=1e-15)
        return np.hypot(*f(t)[0][:2])

    def slab(u):
        z, w = 1 + .2 * np.sin(u), .2 * np.cos(u)
        R = radius(z)
        return 2 * (w * sqrt(R * R - w * w) + R * R * np.arcsin(w / R)) * w
    return meridian("revolved-to-axis-part", 2 * pi)[0] - quad(slab, -pi / 2, pi / 2, epsabs=1e-11, epsrel=1e-11)[0], None


class Patch:
    """Spline surface of a file, moved along its normal by the offset given with it."""

    def __init__(self, name, i=0):
        q = [q for q in read_step(f"{here}/out/{name}.step").surfs if q["type"] == "nurbs"][i]
        w = np.array(q["w"]) if len(q["w"]) else np.ones(len(q["cp"]))
        self.c = np.c_[np.array(q["cp"]) * w[:, None], w].reshape(q["nu"], q["nv"], 4)
        if q["nu"] * q["nv"] != len(w):
            raise ValueError("control points")
        self.q, self.off = q, float(q.get("off", 0))
        self.K = [sorted(set(q[k])) for k in ("ku", "kv")]

    def base(self, u, v, nd=1):
        """Point and first (second) derivatives at pairs of parameters."""
        q = self.q
        B = [[BSpline(q[k], np.eye(n), q[p])(t, nu=d) for d in range(nd + 1)] for k, n, p, t in (("ku", q["nu"], "pu", u), ("kv", q["nv"], "pv", v))]
        H = {(a, b): np.einsum("mi,mj,ijk->mk", B[0][a], B[1][b], self.c) for a in range(nd + 1) for b in range(nd + 1) if a + b <= nd}
        W = {k: h[:, 3:] for k, h in H.items()}
        S = {(0, 0): H[0, 0][:, :3] / W[0, 0]}
        for a, b in ((1, 0), (0, 1)):
            if nd:
                S[a, b] = (H[a, b][:, :3] - W[a, b] * S[0, 0]) / W[0, 0]
        for (a, b), (p, r) in {(2, 0): ((1, 0), (1, 0)), (1, 1): ((1, 0), (0, 1)), (0, 2): ((0, 1), (0, 1))}.items():
            if nd > 1:
                S[a, b] = (H[a, b][:, :3] - W[p] * S[r] - W[r] * S[p] - W[a, b] * S[0, 0]) / W[0, 0]
        return S

    def __call__(self, u, v):
        u, v = np.atleast_1d(u).astype(float), np.atleast_1d(v).astype(float)
        S = self.base(u, v, 2 if self.off else 1)
        x, a, b = S[0, 0], S[1, 0], S[0, 1]
        if not self.off:
            return x, a, b
        m = np.cross(a, b)
        L = np.linalg.norm(m, axis=1)[:, None]
        n = m / L
        d = [np.cross(S[2, 0], b) + np.cross(a, S[1, 1]), np.cross(S[1, 1], b) + np.cross(a, S[0, 2])]
        d = [(q - n * (n * q).sum(1)[:, None]) / L for q in d]
        return x + self.off * n, a + self.off * d[0], b + self.off * d[1]

    def grid(self, n=24):
        """Gauss points over all knot spans."""
        g, w = np.polynomial.legendre.leggauss(n)
        P = [np.concatenate([(a + b) / 2 + (b - a) / 2 * g for a, b in zip(K, K[1:])]) for K in self.K]
        Q = [np.concatenate([(b - a) / 2 * w for a, b in zip(K, K[1:])]) for K in self.K]
        return np.repeat(P[0], len(P[1])), np.tile(P[1], len(P[0])), np.outer(*Q).ravel()

    def between(self, z0, z1, n=48):
        """The same with v only between the heights z0 and z1 (the height grows with v)."""
        g, w = np.polynomial.legendre.leggauss(n)
        U, V, W, ends = [], [], [], []
        for u, wu in ((.5 + .5 * g[i], .5 * w[i]) for i in range(n)):
            f = lambda v: self(u, v)[0][0, 2]
            e = [brentq(lambda v: f(v) - z, 0, 1, xtol=1e-15) if (f(0) - z) * (f(1) - z) < 0 else float(z == z1) for z in (z0, z1)]
            k = [e[0]] + [q for q in self.K[1] if e[0] < q < e[1]] + [e[1]]
            for a, b in zip(k, k[1:]):
                U.append(np.full(n, u)); V.append((a + b) / 2 + (b - a) / 2 * g); W.append((b - a) / 2 * w * wu)
            ends.append(e)
        return np.concatenate(U), np.concatenate(V), np.concatenate(W), .5 + .5 * g, np.array(ends).T, .5 * w


def flux(p, u, v, w, dims=2):
    """Integral of (x, y, 0) . n / 2 (blind to horizontal faces), or of x . n / 3, and the area."""
    x, a, b = p(u, v)
    m = np.cross(a, b)
    return (x[:, :dims] * m[:, :dims]).sum(1) @ w / dims, np.linalg.norm(m, axis=1) @ w


def loft_circles(n):
    v, a = flux(Patch(n), *Patch(n).grid())
    return abs(v), a + 2 * pi


def loft_hole(n):
    """The side surface is written untrimmed: subtract the chords of the hole along x at (y, z) = (0, 1.5), radius .3."""
    p = Patch(n)
    v, a = loft_circles(n)
    g, w = np.polynomial.legendre.leggauss(40)
    t = 2 * pi * np.arange(120) / 120
    r = np.concatenate([.15 + .15 * g, [.3]])
    T, R = np.meshgrid(t, r)
    y, z = (R * np.cos(T)).ravel(), (1.5 + R * np.sin(T)).ravel()
    s = np.linspace(0, 1, 81)
    G = [q.ravel() for q in np.meshgrid(s[:-1], s)]
    X0 = p(*G)[0]
    X, J = [], []
    for sign in (1, -1):
        far = np.where(sign * (X0[:, 0] - .25) > 0, 0, 1e9)
        i = np.argmin((X0[:, 1] - y[:, None])**2 + (X0[:, 2] - z[:, None])**2 + far, 1)
        q = np.array([G[0][i], G[1][i]])
        for _ in range(30):
            x, a1, b1 = p(q[0] % 1, q[1])
            e = np.array([y - x[:, 1], z - x[:, 2]])
            D = a1[:, 1] * b1[:, 2] - a1[:, 2] * b1[:, 1]
            q = q + np.array([e[0] * b1[:, 2] - e[1] * b1[:, 1], a1[:, 1] * e[1] - a1[:, 2] * e[0]]) / D
        if np.abs(e).max() > 1e-12:
            raise RuntimeError("chord")
        m = np.cross(a1, b1)
        X.append(x[:, 0].reshape(R.shape)); J.append((np.linalg.norm(m, axis=1) / np.abs(m[:, 0])).reshape(R.shape))
    L, dt = X[0] - X[1], 2 * pi / len(t)
    disk = lambda f: (.15 * w) @ (f[:-1] * R[:-1]).sum(1) * dt
    return v - disk(L), a - disk(J[0] + J[1]) + L[-1].sum() * dt * .3


def hollow_loft(n):
    """Outer side whole; inner side (the outer one moved by the thickness) between the floor at .05 and the open end at 3."""
    p, q = Patch(n, 0), Patch(n, 1)
    v, a = flux(p, *p.grid())
    U, V, W, u, e, w = q.between(.05, 3.)
    vi, ai = flux(q, U, V, W)

    def section(ev):
        x, a, b = q(u, ev)
        k = -a[:, 2] / b[:, 2]                              # direction in the chart that keeps the height
        d = a + k[:, None] * b
        return abs((x[:, 0] * d[:, 1] - x[:, 1] * d[:, 0]) @ w / 2)
    return abs(v) - abs(vi), a + ai + pi + section(e[0]) + pi - section(e[1])


def sweep(n):
    """Side whole, and two disks of radius .2 whose planes and centres are the ends of the path."""
    p, c = Patch(n), pi * .04
    v, a = flux(p, *p.grid(), 3)
    N = np.array([1, 1.5, 0]) / sqrt(3.25)
    f, d = [q for q in read_step(f"{here}/out/{n}.step").surfs if q["type"] == "plane"]
    if abs(abs(np.dot(f["ez"], N)) - 1) > 1e-12 or np.abs(np.array(f["o"])).max() > 1e-9 or np.abs(np.array(d["o"]) - [4, 1, 1]).max() > 1e-9:
        raise ValueError("ends")
    m = np.array(d["ez"]) * np.sign(np.dot(d["ez"], [1, 1.5, 0]))
    x, su, sv = p(np.array([.3]), np.array([.3]))
    return abs(abs(v) + c * (m @ [4, 1, 1]) / 3), a + 2 * c


def fillet_T(n):
    """Rounded block (as fillet-box) less a hole of radius .4 with two rounded rims (r = .1)."""
    v, a = steiner(3, 2, 1, .1)
    r, R = .1, .5                                           # rim: circle of radius r about a ring of radius R
    ring = 2 * quad(lambda s: pi * ((R - sqrt(r * r - s * s))**2 - .16), 0, r, epsabs=1e-13)[0]
    return v - pi * .16 - ring, a - 2 * pi * R**2 + 2 * pi * .4 * .8 + 2 * 2 * pi * r * (R * pi / 2 - r)


EXACT = {
    "cylinder": (2 * pi, 6 * pi), "cone-tip": (2 * pi / 3, pi + pi * sqrt(5)), "cone-tip-down": (2 * pi / 3, pi + pi * sqrt(5)),
    "frustum": (2 * pi / 3 * 1.56, 1.16 * pi + 1.4 * pi * sqrt(4.36)), "sphere": (4 / 3 * pi * 1.5**3, 9 * pi), "torus": (pi**2, 4 * pi**2),
    "torus-wedge": (1.3 * pi / 2, 1.3 * 2 * pi + pi / 2), "sphere-hollow": (4 / 3 * pi * (1 - .512), 4 * pi * 1.64),
    "sphere-drilled": (4 / 3 * pi * .91**1.5, 4 * pi * .91**.5 * 1.3), "sphere-drilled-x": (4 / 3 * pi * .91**1.5, 4 * pi * .91**.5 * 1.3),
    "sphere-octant": (pi / 6, pi / 2 + 3 * pi / 4), "sphere-minus-octant": (7 * pi / 6, 7 * pi / 2 + 3 * pi / 4),
    "sphere-cap": (pi * .01 * (3 - .1) / 3, 2 * pi * .1 + pi * .19), "sphere-no-cap": (4 / 3 * pi - pi * .0025 * 2.95 / 3, 4 * pi - .1 * pi + pi * .0975),
    "cone-sector": (pi / 6, (pi + pi * sqrt(5)) / 4 + 2), "cone-no-sector": (pi / 2, (pi + pi * sqrt(5)) * .75 + 2),
    "pipe": (2 * pi * .19, 2 * pi * 1.9 * 2 + 2 * pi * .19), "ellipse-prism": (2 * pi, 4 * pi + 8 * ellipe(.75)),
    "oblique-cylinder": (pi, 2 * pi + quad(lambda t: sqrt(1 + .25 * np.sin(t)**2), 0, 2 * pi, epsabs=1e-13)[0]),      # |c' x v|, v = (.5, 0, 1)
    "hyperboloid": (6 * pi, 12 * pi + 6 * pi), "revolved-ellipse": (3 * pi**2, 6 * pi * 4 * ellipe(.75)),
    "fillet-box": steiner(3, 2, 1, .2), "fillet-cylinder": round_cylinder(1, 2, .3), "hollow-cylinder": (2 * pi - pi * .81 * 1.9, None),
    "loft-ruled": (pi / 3 * 1.96 + 2 * pi / 3 * 1.96, None), "assembly": (6 * (2 - .04 * pi) + 4 / 3 * pi, 6 * (10 - .08 * pi + .4 * pi) + 4 * pi),
}
FILE = {
    "spline-prism-hole": drilled_prism, "revolved-to-axis-hole": drilled_dome,
    "spline-prism": lambda n: prism(n, (0, 0, 1)), "spline-prism-oblique": lambda n: prism(n, (.3, .2, 1)),
    "revolved-spline": lambda n: bump(n, 2 * pi), "revolved-spline-part": lambda n: bump(n, 2.),
    "revolved-to-axis": lambda n: meridian("revolved-to-axis-part", 2 * pi), "revolved-to-axis-part": lambda n: meridian(n, 4.),
    "loft-circles": loft_circles, "loft-hole": loft_hole, "hollow-loft": hollow_loft, "sweep": sweep, "fillet-T": fillet_T,
}
RAYS = {
    "torus-hole": k.cut(TOR, cyl((1.5, 0, 1), X, .1, 2)), "torus-drilled": k.cut(TOR, cyl((2, 0, -1), Z, .2, 2)),
    "torus-half": k.common(TOR, box((-3, 0, -1), (6, 3, 2))), "torus-top": k.common(TOR, box((-3, -3, .1), (6, 6, 2))),
    "torus-inner": k.common(TOR, cyl((0, 0, -1), Z, 1.9, 2)),
    "sphere-3-holes": k.cut(k.cut(k.cut(BALL, cyl((-2, 0, 0), X, .3, 4)), cyl((0, 0, -2), Z, .2, 4)), cyl((0, -2, 0), Y, .25, 4)),
    "cone-hole": k.cut(TIP, cyl((-2, .1, .5), X, .2, 4)), "cone-slit": k.cut(TIP, box((0, -.05, -1), (2, .1, 4))),
    "cylinder-hole-at-seam": k.cut(CYL, cyl((0, 0, 1), X, .3, 2)), "cylinder-holes": k.cut(k.cut(CYL, cyl((-2, 0, 1), X, .3, 4)), cyl((0, -2, .7), Y, .2, 4)),
    "cylinder-sliced": k.cut(CYL, box((.5, -2, -1), (2, 4, 4))), "cylinder-slot": k.cut(CYL, box((.5, -.2, .5), (2, .4, 1))),
}
RAYS.update({"bool-" + n.replace("&", "and").replace("=", "eq"): f() for n, f in csg.cases(k)})


def value(n):
    """(volume, area or None, tolerance, how)"""
    b = n[6:] if n.startswith("nurbs-") else n
    if b in EXACT:
        return *EXACT[b], 1e-7, "formula"
    if b in FILE:
        return *FILE[b](b), 1e-7, "curves"
    if b in RAYS:
        r = csg.integrate(RAYS[b], 400)[:, 0]
        return r.mean(), None, max(1e-6, 2 * np.ptp(r) / max(abs(r.mean()), 1e-3)), "rays"
    return None


def main(n):
    return n, value(n)


if __name__ == "__main__":
    import multiprocessing
    ref = json.load(open(f"{here}/out/ref.json"))
    out, wrong, none = {}, [], []
    with multiprocessing.Pool(int(os.environ.get("NP", 3))) as p:
        for n, q in p.imap(main, ref):
            r = ref[n]
            cand = [(r["v"], r["a"], "")] + ([(*r["alt"], " over pieces")] if r["alt"] else [])
            if not r["valid"]:
                print(f"{n:26s} OCCT itself calls this shape invalid")
            if q is None:
                none.append(n)
                out[n] = dict(r, how=None if r["alt"] else "OCCT only")
                continue
            v, a, tol, how = q
            hit = [c for c in cand if abs(c[0] / v - 1) < tol and (a is None or abs(c[1] / a - 1) < max(tol, 1e-7))]
            if len(hit) < len(cand) or "-v" in sys.argv:
                for c in cand:
                    print(f"{n:26s} {'ok   ' if c in hit else 'WRONG'} OCCT{c[2]}: V {c[0]:.9g} ({c[0] / v - 1:+.1e})" + (f"  A {c[1]:.9g} ({c[1] / a - 1:+.1e})" if a else "") + f"  against {how}")
            wrong += [n] if not hit else []
            c = hit[0] if hit else (v, a, "")               # the independent value replaces a wrong reference
            out[n] = dict(r, v=c[0], a=c[1] if hit else a, how=how)
    json.dump(out, open(f"{here}/out/confirmed.json", "w"), indent=1)
    print(f"{len(ref) - len(none)} of {len(ref)} references checked independently; both OCCT values wrong: {wrong or 'none'}")
    print("known from OCCT only (structCAD's own kernel is then the second opinion):", ", ".join(none))
