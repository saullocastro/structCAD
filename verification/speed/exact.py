"""Independent values for bench.py, without a CAD kernel: closed formulas, or integrals written from the definition.

    python exact.py          # python with numpy and scipy; writes out/exact.json and prints how well the integrals converge

Volumes and areas are keyed by the name of the case, or by (name, n). The integrals are calculated on two grids; the difference is stored.
The section of the wing and the path of the sweep are defined here, as control points, so that both kernels get the same curves."""
import json
import math
import os
import sys
from math import pi, sin, sqrt, tan
import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.optimize import minimize
here = os.path.dirname(os.path.abspath(__file__))
unit = lambda v: np.array(v, float) / np.linalg.norm(v)
# requests of verification/blends/typical.py that take longest in structCAD, now or before they were made faster; also the ones in which OCCT is faster or refuses
TYPICAL = ("pocket_larger_floor", "pocket_ball_corners", "pocket_two_levels_flush", "corner_three_radii", "corner_four", "corner_four_three", "corner_five_three", "corner_six_two_radii",
           "boss_tangent_to_side", "boss_half_in_wall", "boss_on_skin_bored", "boss_inclined", "casting_boss", "rib_sloped_end", "ribs_crossing", "bracket_gusset", "step_convex_concave", "panel_curved_skin",
           "shell_open_through_blend", "shell_boss_and_step", "shell_thicker_than_blend", "bent_sheet_one_side", "offset_round_joints", "offset_blends_vanish")
GRID = {10: (5, 2), 100: (10, 10), 400: (20, 20), 1000: (40, 25), 3000: (60, 50)}             # holes of the plate
SIZES = (10, 100, 400, 1000)


def gauss(a, b, n, panels=1):
    x, w = np.polynomial.legendre.leggauss(n)
    e = np.linspace(a, b, panels + 1)
    h = np.diff(e)[:, None] / 2
    return (e[:-1, None] + h * (x + 1)).ravel(), (h * w).ravel()


# ---- the wing: every section is the unit section scaled by the chord c = 1 - y / 8 and shifted by y / 10, so the solid is a cone cut at y = 0 and 4
def unit_section(n=20):
    p = []
    for i in range(2 * n + 1):                              # from the trailing edge over the upper side back to it; the trailing edge is open
        x = (1 + math.cos(pi * i / n)) / 2
        t = .6 * (.2969 * sqrt(x) - .126 * x - .3516 * x**2 + .2843 * x**3 - (.1036 - .004) * x**4)
        p.append((x, t if i <= n else -t))
    p = np.array(p)
    u = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
    u /= u[-1]
    t = np.r_[[0] * 4, [u[i:i + 3].mean() for i in range(1, len(p) - 3)], [1] * 4]
    return make_interp_spline(u, p, 3, t=t)


SEC = unit_section()
KN = np.unique(SEC.t)
D1 = SEC.derivative()


def over_section(f, n=16):
    """Integral over the parameter of the section, interval by interval."""
    return sum((lambda x, w: w @ f(x))(*gauss(a, b, n)) for a, b in zip(KN[:-1], KN[1:]))


def section_area():
    p, q = SEC(1.), SEC(0.)
    return abs(over_section(lambda u: (lambda s, d: s[:, 0] * d[:, 1] - s[:, 1] * d[:, 0])(SEC(u), D1(u))) + p[0] * q[1] - p[1] * q[0]) / 2


A0 = section_area()


def wing_normal(u):
    """S_u x S_y divided by the chord: it does not depend on y."""
    s, d = SEC(u), D1(u)
    return np.cross(np.c_[d[:, 0], 0 * u, d[:, 1]], np.c_[.1 - s[:, 0] / 8, 1 + 0 * u, -s[:, 1] / 8])


def wing():
    lat = over_section(lambda u: np.linalg.norm(wing_normal(u), axis=1))
    edge = abs(SEC(0.)[1] - SEC(1.)[1]) * sqrt(1 + .025**2)                   # trailing edge: plane x = 1 - y / 40
    return A0 * 7 / 3, A0 * 1.25 + 3 * (lat + edge)


def cavity(t, y1, panels):
    """Volume inside of the parallel surfaces at the distance t, from y = t to y1. A point S(u, y) - t n(u) lies in the plane Y = y - t n_y."""
    side = np.sign(wing_normal(np.array([.25]))[0, 2])                        # outwards on the upper side is +z

    def curve(u, Y):
        n = side * wing_normal(u)
        n /= np.linalg.norm(n, axis=1)[:, None]
        y, s = Y + t * n[:, 1], SEC(u)
        c = 1 - y / 8
        return .1 * y + c * s[:, 0] - t * n[:, 0], c * s[:, 1] - t * n[:, 2]

    def area(Y):
        xt = 1 - .025 * Y - t * sqrt(1 + .025**2)                             # trailing edge moved forward
        ends = []
        for lo, hi in ((0., .4), (1., .6)):                                   # where the moved sides meet it
            for _ in range(60):
                m = (lo + hi) / 2
                lo, hi = (m, hi) if curve(np.array([m]), Y)[0][0] > xt else (lo, m)
            ends.append((lo + hi) / 2)
        k, a = np.r_[ends[0], KN[(KN > ends[0]) & (KN < ends[1])], ends[1]], 0.
        for p, q in zip(k[:-1], k[1:]):                                       # smooth between two knots: polynomials of degree 13
            T = np.polynomial.chebyshev.chebpts2(14)
            x, z = (np.polynomial.Chebyshev.fit(T, w, 13, domain=[-1, 1]) for w in curve(p + (q - p) * (T + 1) / 2, Y))
            g, w = gauss(-1, 1, 16)
            a += w @ (x(g) * z.deriv()(g) - z(g) * x.deriv()(g))
        (xa,), (za,) = curve(np.array([ends[0]]), Y)
        (xb,), (zb,) = curve(np.array([ends[1]]), Y)
        assert za > zb, "the sides meet before the trailing edge"
        return abs(a + xb * za - zb * xa) / 2
    x, w = gauss(t, y1, 6, panels)
    return w @ np.array([area(Y) for Y in x])


def on_wing(x, y, up):
    """Height and slopes of the upper or lower side over (x, y)."""
    q = (x - .1 * y) / (1 - y / 8)
    u = np.linspace(*((0, .5) if up else (.5, 1)), 4001)
    X = SEC(u)[:, 0]
    r = np.interp(q, X[::-1], u[::-1]) if up else np.interp(q, X, u)
    for _ in range(6):
        r = r - (SEC(r)[..., 0] - q) / D1(r)[..., 0]
    s, d = SEC(r), D1(r)
    Z, dZ = s[..., 1], d[..., 1] / d[..., 0]
    return (1 - y / 8) * Z, np.sqrt(1 + dZ**2 + (dZ * (q / 8 - .1) - Z / 8)**2)


def wing_holes(k):
    V, A = wing()
    for y0 in (.7, 1.6, 2.8):
        r, w = gauss(0, .05, 8, 5 * k)
        p = 2 * pi * np.arange(160 * k) / (160 * k)
        R, F = np.meshgrid(r, p)
        (zu, gu), (zl, gl) = (on_wing(.35 + R * np.cos(F), y0 + R * np.sin(F), s) for s in (True, False))
        disk = lambda f: 2 * pi * np.mean(f @ (w * r))
        e = [on_wing(.35 + .05 * np.cos(p), y0 + .05 * np.sin(p), s)[0] for s in (True, False)]
        V, A = V - disk(zu - zl), A - disk(gu + gl) + .05 * 2 * pi * np.mean(e[0] - e[1])
    return V, A


# ---- a round hole through a body F < 0, where every line along the hole crosses the surface transversally
def drill(F, grad, deg, o, a, r, k):
    """Volume of the body inside the hole, area of its surface inside the hole, area of the hole inside the body."""
    o, a = np.array(o, float), unit(a)
    e = unit(np.cross(a, (0, 0, 1) if abs(a[2]) < .6 else (0, 1, 0)))
    f = np.cross(a, e)

    def lines(s, p):
        P = o + s[..., None] * (np.cos(p)[..., None] * e + np.sin(p)[..., None] * f)
        T = 6 * np.cos(pi * (np.arange(deg + 1) + .5) / (deg + 1))            # F is a polynomial of this degree along a line
        c = np.linalg.solve(np.vander(T, deg + 1), np.stack([F(P + (5 + q) * a) for q in T]).reshape(deg + 1, -1))
        M = np.zeros((c.shape[1], deg, deg))
        M[:, 0], M[:, range(1, deg), range(deg - 1)] = -(c[1:] / c[0]).T, 1
        t = np.sort(np.linalg.eigvals(M).real, axis=1).reshape(s.shape + (deg,)) + 5
        X = P[..., None, :] + t[..., None] * a
        for _ in range(3):
            t = t - F(X) / (grad(X) @ a)
            X = P[..., None, :] + t[..., None] * a
        g = grad(X)
        return (t[..., 1::2] - t[..., ::2]).sum(-1), (np.linalg.norm(g, axis=-1) / abs(g @ a)).sum(-1)
    s, w = gauss(0, r, 20 * k)
    p = 2 * pi * np.arange(48 * k) / (48 * k)
    S, Q = np.meshgrid(s, p)
    h, g = lines(S, Q)
    return 2 * pi * np.mean(h @ (w * s)), 2 * pi * np.mean(g @ (w * s)), 2 * pi * r * np.mean(lines(r + 0 * p, p)[0])


def torus_f(R, r):
    F = lambda X: ((X**2).sum(-1) + R * R - r * r)**2 - 4 * R * R * (X[..., 0]**2 + X[..., 1]**2)
    return F, lambda X: 4 * ((X**2).sum(-1) + R * R - r * r)[..., None] * X - 8 * R * R * X * np.array([1, 1, 0]), 4


def cone_f(r0, k):                                                            # radius r0 - k z
    return lambda X: X[..., 0]**2 + X[..., 1]**2 - (r0 - k * X[..., 2])**2, lambda X: np.stack([2 * X[..., 0], 2 * X[..., 1], 2 * k * (r0 - k * X[..., 2])], -1), 2


def ball_f(r):
    return lambda X: (X**2).sum(-1) - r * r, lambda X: 2 * X, 2


def minus(V, A, d):
    return V - d[0], A - d[1] + d[2]


def crossed(R, r, d, n):
    """Common part of two long cylinders at a right angle with the distance d of their axes: volume, area of each inside the other."""
    lo, hi = max(-R, d - r), min(R, d + r)
    q, w = gauss(-pi / 2, pi / 2, n)
    y, w = (lo + hi) / 2 + (hi - lo) / 2 * np.sin(q), w * (hi - lo) / 2 * np.cos(q)
    a, b = np.sqrt(R * R - y * y), np.sqrt(r * r - (y - d)**2)
    return 4 * w @ (a * b), 4 * R * w @ (b / a), 4 * r * w @ (a / b)


def skew_union(n):
    v, a, b = crossed(1, .8, .35, n)
    return 6 * pi * (1 + .64) - v, 14 * pi + 2 * pi * .8 * 6 + 2 * pi * .64 - a - b


# ---- families
def plate(n, r=.3):
    a, b = GRID[n]
    return a * b * .3 - n * pi * r * r * .3, 2 * (a * b + .3 * (a + b)) - 2 * n * pi * r * r + n * 2 * pi * r * .3


def rim_fillets(n, R=.3, r=.05):
    V, A = plate(n)
    return (V - n * 2 * pi * ((R + r / 2) * r * r - pi * r * r / 4 * (R + r - 4 * r / (3 * pi))),
            A + n * (pi * pi * r * (R + r - 2 * r / pi) - pi * ((R + r)**2 - R * R) - 2 * pi * R * r))


def rim_chamfers(n, R=.3, d=.05):
    V, A = plate(n)
    return V - n * pi * d * d * (R + d / 3), A + n * (pi * (2 * R + d) * d * sqrt(2) - pi * ((R + d)**2 - R * R) - 2 * pi * R * d)


def panel(n, t=.04):
    return n * 4 * .05 + n * t * 4 * .3, 2 * (4 * n + .05 * n + .2) + n * 2 * (4 * .3 + t * .3)


def branches(n, k=1):
    L, r = n / 2 + 1, .4
    s, w = gauss(0, r, 20 * k)
    p = 2 * pi * np.arange(64 * k) / (64 * k)
    S, Q = np.meshgrid(s, p)
    h = np.sqrt(1 - (S * np.sin(Q))**2)
    v, a, b = 2 * pi * np.mean(h @ (w * s)), 2 * pi * np.mean((1 / h) @ (w * s)), 2 * pi * r * np.mean(np.sqrt(1 - (r * np.sin(p))**2))
    return pi * L + n * (2 * pi * r * r - v), 2 * pi * L + 2 * pi + n * (4 * pi * r - a - b + pi * r * r)


def star(n):
    """Corners of a star with n corners (n even), radii 1 and 0.8."""
    return [((1, .8)[i % 2] * math.cos(2 * pi * i / n), (1, .8)[i % 2] * sin(2 * pi * i / n)) for i in range(n)]


def poly(p):
    p = np.array(p)
    q = np.roll(p, -1, 0)
    L = np.linalg.norm(q - p, axis=1)
    return abs((p[:, 0] * q[:, 1] - p[:, 1] * q[:, 0]).sum()) / 2, L.sum(), (L * (p + q)[:, 0] / 2).sum()


def frustum(a, b, h):                                                         # rectangles or disks: areas and perimeters are quadratic in the height
    return h / 3 * (a * a + a * b + b * b) * pi, pi * (a * a + b * b) + pi * (a + b) * sqrt(h * h + (a - b)**2)


def tapered(f, h, slopes):
    """Solid with rectangular sections f(z) = (a, b) that are linear in z; slopes = sqrt(1 + (da/dz / 2)^2) of the walls."""
    (a, b), (c, d), (p, q) = f(0), f(h), f(h / 2)
    return h / 6 * (a * b + 4 * p * q + c * d), a * b + c * d + h * slopes * (a + b + c + d)


PATH = [(0, 0, 0), (1, 1, 0), (3, 1, 1), (4, 0, 2), (5, 1, 2)]                # cubic B-spline
PATH_KNOTS = [0, 0, 0, 0, .5, 1, 1, 1, 1]


def path_length(n):
    from scipy.interpolate import BSpline
    d = BSpline(np.array(PATH_KNOTS, float), np.array(PATH, float), 3).derivative()
    return sum((lambda x, w: w @ np.linalg.norm(d(x), axis=1))(*gauss(a, a + .5 - 1e-15, n)) for a in (0, .5))


tube = lambda r, L: (pi * r * r * L, 2 * pi * r * L + 2 * pi * r * r)


def to_wing(c, r):
    f = lambda q: np.linalg.norm([.1 * q[1] + (1 - q[1] / 8) * SEC(q[0])[0] - c[0], q[1] - c[1], (1 - q[1] / 8) * SEC(q[0])[1] - c[2]])
    s = min(((u, y) for u in np.linspace(.02, .98, 97) for y in np.linspace(.1, 3.9, 39)), key=f)
    return f(minimize(f, s, method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-15, maxiter=4000)).x) - r


def cloud(n, box, seed=1):
    return (np.random.default_rng(seed).random((n, 3)) * np.subtract(*box[::-1]) + box[0]).round(6)


def outside_torus(n):
    """Points around the torus R = 3, r = 1, none inside."""
    p = cloud(4 * n + 40, ((-5, -5, -2), (5, 5, 2)))
    d = np.hypot(np.hypot(p[:, 0], p[:, 1]) - 3, p[:, 2]) - 1
    return p[d > .01][:n], d[d > .01][:n]


def in_plate(n):
    p = cloud(n, ((-1, -1, -.1), (11, 11, .4)), 2)
    a = (p[:, :2] > 0).all(1) & (p[:, :2] < 10).all(1) & (p[:, 2] > 0) & (p[:, 2] < .3)
    return p, np.where(a & (np.hypot(*(p[:, :2] - np.floor(p[:, :2]) - .5).T) > .3), 1, -1)


def values():
    """{key: [volume, area] or a list of numbers}, {key: difference between two grids}"""
    E, conv = {}, {}

    def num(key, f, *grids):
        a, b = (np.array(f(g), float) for g in grids)
        E[key], conv[key] = b, float(np.max(abs(a / b - 1)))
    E["box"], E["cylinder"], E["cone"], E["sphere"], E["torus"] = (6, 22), (2 * pi, 6 * pi), frustum(1, .5, 2), (4 * pi / 3, 4 * pi), (pi * pi, 4 * pi * pi)
    E["block - cylinder"] = 12 - pi / 4, 38 + pi / 2
    E["box + box, one corner inside"] = 15, 42
    E["box & sphere"] = 4 / 3 * pi * 1.2**3 - 6 * pi * .04 * 3.4 / 3, 4 * pi * 1.44 - 6 * 2 * pi * 1.2 * .2 + 6 * pi * .44
    num("cylinder + skew cylinder", skew_union, 40, 80)
    num("torus - skew cylinder", lambda k: minus(6 * pi * pi, 12 * pi * pi, drill(*torus_f(3, 1), (-5, .2, .1), (1, .1, .05), .5, k)), 1, 2)
    num("cone - skew cylinder", lambda k: minus(*frustum(2, 1, 3), drill(*cone_f(2, 1 / 3), (-3, .2, 1.2), (1, .1, .05), .5, k)), 1, 2)
    num("sphere - cylinder off the centre", lambda k: minus(32 / 3 * pi, 16 * pi, drill(*ball_f(2), (.4, .3, -3), (0, 0, 1), .7, k)), 1, 2)
    E["equal cylinders, crossing"] = 12 * pi - 16 / 3, 28 * pi - 16
    E["block + boss tangent to its sides"] = 8 + pi, 24 + 2 * pi
    E["cylinder + sphere as its cap"] = 3 * pi + 2 * pi / 3, 9 * pi
    E["box + box, faces touching"] = 9, 28
    E["box + box, three common planes"] = 10, 32
    E["identical boxes"] = 8, 24
    E["cylinder + cylinder, stacked"] = 4 * pi, 10 * pi
    for n in SIZES:
        E["plate, holes one by one", n] = E["plate, holes together", n] = plate(n)
        E["panel, stiffeners together", n] = panel(n)
        E["row of cubes, general fuse", n] = n, None
        E["hole rims rounded", n], E["hole rims chamfered", n] = rim_fillets(n), rim_chamfers(n)
        a, p, m = poly(star(n))
        E["star with n corners, extruded", n] = 2 * a, 2 * a + 2 * p
        E["star with n corners, revolved", n] = 2 * pi * 3 * a, 2 * pi * (m + 3 * p)
        E["points to a torus, distances", n], E["points in a plate with 100 holes", n] = outside_torus(n)[1], in_plate(n)[1]
        E["spline through n points", n] = [0.]
        E["STEP, write", n] = E["STEP, read", n] = E["IGES, write", n] = E["IGES, read", n] = E["mass properties, plate", n] = plate(n)
        E["plate cut by a plane", n] = [GRID[n][0] * GRID[n][1] - n * pi * .09]
        num(("pipe with branches, together", n), lambda k: branches(n, k), 1, 2)
    n = 3000
    E["plate, holes together", n] = E["mass properties, plate", n] = E["STEP, write", n] = E["STEP, read", n] = plate(n)
    E["panel, stiffeners together", n] = panel(n)
    for n in (1000, 3000):
        E["plate with n holes, other radius", n], E["panel with n stiffeners, other thickness", n] = plate(n, .25), panel(n, .03)
        E["mass properties, panel", n] = panel(n)
        E["plate with n holes, checked", n] = E["panel with n stiffeners, checked", n] = [0.]
    a, b, c, r = 2.6, 1.6, .6, .2                                             # Steiner formula for the box moved in by r
    E["block, 12 edges rounded"] = a * b * c + 2 * r * (a * b + b * c + a * c) + pi * r * r * (a + b + c) + 4 / 3 * pi * r**3, 2 * (a * b + b * c + a * c) + 2 * pi * r * (a + b + c) + 4 * pi * r * r
    lid = tapered(lambda z: (3 - 2 * z, 2 - 2 * z), .2, sqrt(2))
    E["block, 4 edges chamfered"] = 6 * .8 + lid[0], lid[1] + 10 * .8
    q = tan(.1)
    E["box, 4 walls drafted"] = tapered(lambda z: (2 - 2 * q * (z - 1), 3 - 2 * q * (z - 1)), 4, sqrt(1 + q * q))
    E["cylinder, wall drafted"] = frustum(1 + .5 * q, 1 - 1.5 * q, 2)
    E["block with a hole, offset"] = (4.2 * 3.2 - pi * .16) * 1.2, 2 * (4.2 * 3.2 - pi * .16) + 2 * 7.4 * 1.2 + .8 * pi * 1.2
    E["box, open at the top"] = 12 - 3.8 * 2.8 * .9, 38 + 2 * 6.6 * .9
    E["cylinder, open at the top"] = 2 * pi - pi * .81 * 1.9, 6 * pi + 2 * pi * .9 * 1.9
    w = wing()
    for n in (3, 5):
        E[f"wing, {n} sections"] = w
    for n in (5, 20, 80, 320):
        E["wing, loft of n sections", n] = w
    num("wing - 3 holes", wing_holes, 1, 2)
    num("wing, hollow, open at the tip", lambda k: (w[0] - cavity(.001, 4, k),), 2, 4)
    num("wing, offset inwards", lambda k: (cavity(.001, 3.999, k),), 2, 4)
    sys.path.insert(0, os.path.join(here, "..", "reference"))
    import fillets
    E["crossing cylinders, joint rounded"] = fillets.tee(.15), None
    E["pipe with a bend"] = tube(.2, 4 + pi)
    num("tube along a spline", lambda n: tube(.2, path_length(n)), 24, 48)
    E["spring, 5 turns"] = tube(.1, 5 * sqrt((2 * pi)**2 + .25))
    E["frustum, ruled loft"] = frustum(1, .6, 2)
    E["skew cylinders, distance"] = [1.8]
    c = np.array([4., 1., 3.])
    E["torus and sphere, distance"] = [math.hypot(math.hypot(4, 1) - 3, 3) - 1 - .5]
    E["wing and sphere, distance"] = [to_wing((.5, 2, 1), .3)]
    E["plate with 100 holes and sphere, distance"] = [1.]
    E["mass properties, torus with a skew hole"], E["mass properties, wing with 3 holes"] = E["torus - skew cylinder"], E["wing - 3 holes"]
    E["mass properties, joint rounded"], E["mass properties, wing"] = E["crossing cylinders, joint rounded"], w
    E["mass properties, block rounded"] = E["block, 12 edges rounded"]
    E["torus cut by a plane"], E["wing cut by a plane"] = [12 * pi * sqrt(1 - .09)], [A0 * .5625]
    for k in ("STEP, write", "STEP, read", "IGES, write", "IGES, read"):
        E[k + ", wing with 3 holes"] = E["wing - 3 holes"]
    for d in (.05, .01, .002, .0005):
        E["triangles, torus", d] = E["torus - skew cylinder"]
    for n in SIZES:
        E["triangles, plate", n] = plate(n)
    E["triangles, wing with 3 holes"], E["triangles, block rounded"] = E["wing - 3 holes"], E["block, 12 edges rounded"]
    sys.path.insert(0, os.path.join(here, "..", "blends"))
    import typical
    import typical_table
    for name in TYPICAL:                                    # none for patches at corners, which every program closes in its own way
        v = typical.exact[name](**typical.CASES[name]["p"]) if name in typical.exact else typical_table.RAYS.get(name)
        E[name.replace("_", " ")] = v, None
    for p in (1, 4, 16, 64):
        E["derivatives of a volume, n parameters", p] = [-2 * pi * r_of(i) * .3 for i in range(p)]
    return E, conv


def r_of(i):                                                                  # radii of the plate with one parameter for every hole
    return .2 + .1 * (i % 8) / 8


def table():
    """What bench.py reads."""
    q = json.load(open(f"{here}/out/exact.json"))
    return {k: [None if x is None else np.array(x) for x in v] for k, v in q["values"].items()}, q


key = lambda name, n=None: name if n is None else f"{name} | {n:g}"
if __name__ == "__main__":
    os.makedirs(f"{here}/out", exist_ok=True)
    E, conv = values()
    fix = lambda k: k if isinstance(k, str) else key(*k)
    json.dump(dict(values={fix(k): [None if x is None else float(x) for x in v] for k, v in E.items()}, grids={fix(k): v for k, v in conv.items()},
                   section=dict(ctrl=SEC.c.tolist(), knots=SEC.t.tolist())), open(f"{here}/out/exact.json", "w"))
    for k, v in conv.items():
        print(f"{fix(k):40s} {[float(x) for x in E[k]]}  difference of two grids {v:.1e}")
    print(len(E), "values; largest difference of two grids", f"{max(conv.values()):.1e}")
