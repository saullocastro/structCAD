"""Volumes of the parts of --ends without a kernel, to decide when two kernels differ: python formula.py NEW.json [OCC.json]. The material that a blend
moves is integrated over its cross-section: at every point of the section the length (or angle) between the faces at the ends has a closed form. For an
outline whose edges are all blended, the section at a depth is the outline moved inwards, whose area is a sum over its lines and arcs."""
import math
import sys
import numpy as np
from compare import load
from blend_parts import parts

X, W = np.polynomial.legendre.leggauss(40)
X, W = (X + 1) / 2, W / 2


def section(r, op):
    """Points (a, b) and weights over the section of a blend between two faces at right angles: distances from the edge in the two faces."""
    for x, w in zip(X, W):
        if op == "fillet":                                  # rays from the edge to the arc
            t = math.pi / 2 * math.sin(math.pi / 2 * x)**2   # the distance of the arc has a square root at both ends
            c, s = math.cos(t), math.sin(t)
            R = r * (c + s - math.sqrt(2 * c * s))
            w *= math.pi / 2 * math.sin(math.pi * x)
            for y, v in zip(X, W):
                yield R * y * c, R * y * s, w * v * math.pi / 2 * R * R * y
        else:
            for y, v in zip(X, W):
                yield r * x * y, r * x * (1 - y), w * v * r * r * x


def roots(o, d, c, a, f):
    """Where the line o + t d meets the surface |p - c|^2 - ((p - c).a)^2 = f((p - c).a) with f a square of a linear function (cylinder, cone), or a sphere (a None)."""
    e = [x - y for x, y in zip(o, c)]
    if a is None:
        A, B, C = 1, sum(x * y for x, y in zip(e, d)), sum(x * x for x in e) - f**2
    else:
        ea, da = sum(x * y for x, y in zip(e, a)), sum(x * y for x, y in zip(d, a))
        g, h = f                                            # radius g + h s at the distance s along the axis
        A, B, C = 1 - da**2 - (h * da)**2, sum(x * y for x, y in zip(e, d)) - ea * da - (g + h * ea) * h * da, sum(x * x for x in e) - ea**2 - (g + h * ea)**2
    D = B * B - A * C
    return ((-B - math.sqrt(D)) / A, (-B + math.sqrt(D)) / A) if D > 0 else None


def surface(shape, v):
    if shape == "sphere":
        return v[:3], None, v[3]
    if shape == "axis":
        n = math.sqrt(sum(x * x for x in v[3:6]))
        return v[:3], [x / n for x in v[3:6]], (v[6], 0)
    if shape == "cyl":
        return v[:3], (0, 0, 1), (v[3], 0)
    return v[:3], (0, 0, 1), (v[3], (v[7] - v[3]) / (v[6] - v[2]))


def outline_area(P, M, d):
    """Area of the outline with its lines and arcs moved inwards by d."""
    n, curves = len(P), []
    for i in range(n):
        (x, y), (p, q), (u, v) = P[i], M[i], P[(i + 1) % n]
        D = 2 * (x * (q - v) + p * (v - y) + u * (y - q))
        if abs(D) < 1e-9:                                   # line: point, direction, normal to the left
            l = math.hypot(u - x, v - y)
            t = ((u - x) / l, (v - y) / l)
            curves.append(("line", (x - t[1] * d, y + t[0] * d), t))
        else:
            a, b, c = x * x + y * y, p * p + q * q, u * u + v * v
            C = ((a * (q - v) + b * (v - y) + c * (y - q)) / D, (a * (u - p) + b * (x - u) + c * (p - x)) / D)
            s = 1 if D > 0 else -1                          # anticlockwise arcs bulge outwards
            curves.append(("arc", C, (math.hypot(x - C[0], y - C[1]) - s * d, s)))

    def meet(a, b, near):
        """Crossing of two curves next to a point, by Newton steps on their distances."""
        x = np.array(near, float)
        for _ in range(60):
            g, J = [], []
            for kind, o, z in (a, b):
                e = x - o
                if kind == "line":
                    g.append(-z[1] * e[0] + z[0] * e[1])
                    J.append((-z[1], z[0]))
                else:
                    l = math.hypot(*e)
                    g.append(l - z[0])
                    J.append(e / l)
            x = x - np.linalg.solve(np.array(J), g)
        return x
    Q = [meet(curves[i - 1], curves[i], P[i]) for i in range(n)]
    A = 0
    for i, (kind, o, z) in enumerate(curves):
        a, b = Q[i], Q[(i + 1) % n]
        A += (a[0] * b[1] - a[1] * b[0]) / 2
        if kind == "arc":
            u, v = a - o, b - o
            w = abs(math.remainder(math.atan2(u[0] * v[1] - u[1] * v[0], u @ v), 2 * math.pi))
            A += z[1] * z[0]**2 * (w - math.sin(w)) / 2
    return A


def moved(p):
    """Volume added by the blends at scale 1, or None if there is no formula for the edges that were chosen."""
    s, r, op, kind = p["solids"], p["r"], p["op"], p["name"].split("-")[0]
    if kind == "notch":
        a, h, (c, z, f) = s[0][2][3], s[0][2][5], surface(*s[1][1:])
        V = 0
        for y, d, w in section(r, op):
            t = roots((0, y, h - d), (1, 0, 0), c, z, f)
            if t is None:
                return None
            V -= w * (t[0] + (a - t[1] if len(p["edges"]) == 2 else 0))
        return V
    if kind == "foot":
        a, t0, y1, y2, (c, z, f) = s[0][2][3], s[0][2][5], s[1][2][1], s[1][2][4], surface(*s[2][1:])
        V = 0
        for x, y, _ in p["edges"]:
            for d, e, w in section(r, op):
                t = roots((0, y - d if y < 1 else y + d, t0 + e), (1, 0, 0), c, z, f)
                if t is None:
                    return None
                V += w * (t[0] - .5 if x < 1 else a - .5 - t[1])
        return V
    if kind == "outline":
        P, M, h = s[0][2]
        if len(p["edges"]) < len(P):
            return None
        A, V = outline_area(P, M, 0), 0
        for x, w in zip(X, W):                              # the section at the depth z = r (1 - sin t) or r x
            t = x * math.pi / 2
            V += w * (r * math.cos(t) * math.pi / 2 * (outline_area(P, M, r * (1 - math.cos(t))) - A) if op == "fillet" else r * (outline_area(P, M, r * (1 - x)) - A))
        return V
    if kind == "rim":
        R, h, V = s[0][2][3], s[0][2][4], 0
        for d, e, w in section(r, op):
            q = R - d
            if s[1][1] == "box":
                g = math.acos(s[1][2][0] / q)
            else:
                b = s[1][2][6]**2 if s[1][1] == "axis" else s[1][2][3]**2 - e**2
                g = math.acos((q * q + R * R - b) / (2 * q * R))
            V -= w * q * (2 * math.pi - 2 * g)
        return V
    y, z0, R, h, V = s[1][2][1], s[1][2][2], s[1][2][3], s[0][2][5], 0      # tee: the part of the circle with y > 0
    for z in {e[2] for e in p["edges"]}:
        top = abs(z - h) < 1e-9
        for d, e, w in section(r, op):
            q = R + d if top else R - d
            V += (-1 if top else 1) * w * q * (math.pi + 2 * math.asin(y / q))
    return V


if __name__ == "__main__":
    files = [a for a in sys.argv[1:] if not a.startswith("--")]
    worst, bad, n = [0.] * len(files), [0] * len(files), 0
    res = [load(f) for f in files]
    for p in parts(ends=True):
        V = moved(p)
        q = [r.get(p["name"], {}).get("result", {}) for r in res]
        base = q[0].get("before")
        if V is None or base is None:
            continue
        n += 1
        d = [abs(x["volume"] / p["k"]**3 - base / p["k"]**3 - V) / abs(V) if "refused" not in x else math.nan for x in q]
        for i, x in enumerate(d):
            if x < 1e-6:
                worst[i] = max(worst[i], x)
            elif x == x:
                bad[i] += 1
        if d[0] > 1e-6 or "-v" in sys.argv:
            print("  ", p["name"], p["op"], *(f"{x:.1e}" for x in d))
    print(n, "parts with a formula")
    for f, w, b in zip(files, worst, bad):
        print(f"{f}: {b} differ by more than 1e-6 of the material moved, the others by at most {w:.1e}")
