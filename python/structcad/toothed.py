"""Involute splines of DIN 5480 and ISO 4156: the outline behind :meth:`structcad.Model.involute_spline`."""
import math
import re
import numpy as np
from .api import Expr, _frame, _val, asin, atan2, cos, sin, sqrt

# ISO 4156: angle and root (P flat, R fillet): over m, the major diameter of the hub less m z, that of the shaft, the minor one of the shaft (negative), form height and radius at the root
ISO = {(30, "P"): (1.5, 1., 1.5, .6, .2), (30, "R"): (1.8, 1., 1.8, .6, .4), (37.5, "R"): (1.4, .9, 1.4, .55, .3), (45, "R"): (1.2, .8, 1.2, .5, .25)}
# DIN 5480: sizes of the standard with an even number of teeth and more shift than others, up to 0.879 m: diameter, module, teeth (table of all sizes at files.engineering.com, "Internal and external spline teeth")
SHIFTED = {(40, .6, 64), (47, .6, 76), (47, .75, 60), (50, .75, 64), (50, .8, 60), (55, .8, 66), (58, .8, 70), (78, 1.25, 60), (100, 1.5, 64), (110, 1.75, 60), (120, 1.75, 66)}
DEGREE = 9


def parse(size):
    """Standard, internal, diameter, module, teeth, angle and root of a name."""
    n = r"(\d+(?:[.,]\d+)?)"
    if q := re.fullmatch(rf"\s*(?:DIN\s*5480\s*-?\s*)?([WN])\s*{n}\s*x\s*{n}(?:\s*x\s*30)?\s*x\s*(\d+)\s*", size):
        return "DIN", q[1] == "N", float(q[2].replace(",", ".")), float(q[3].replace(",", ".")), int(q[4]), 30.0, "R"
    if q := re.fullmatch(rf"\s*(?:ISO\s*4156\s*-?\s*)?(EXT|INT)\s*(\d+)\s*z\s*x\s*{n}\s*m\s*x\s*(30|37[.,]5|45)\s*([PR]?)\s*", size):
        a = float(q[4].replace(",", "."))
        if (a, q[5] or "R") in ISO and (q[5] or a != 30):
            return "ISO", q[1] == "INT", None, float(q[3].replace(",", ".")), int(q[2]), a, q[5] or "R"
    raise ValueError(f"involute_spline(): {size!r} is not known: write 'W30x2x14' or 'N30x2x14' (DIN 5480: reference diameter, module, teeth), or 'EXT 24z x 2.5m x 30P' or 'INT ...' (ISO 4156: 30P, 30R, 37.5 or 45)")


def _bezier():
    """Control points of the polynomial through its values at the places (1 - cos(pi k / n)) / 2, as rows of factors."""
    n = DEGREE
    t = (1 - np.cos(np.pi * np.arange(n + 1) / n)) / 2
    B = np.array([[math.comb(n, j) * x**j * (1 - x) ** (n - j) for j in range(n + 1)] for x in t])
    return t, np.linalg.inv(B)


def outline(z, base, half, tip, root, r_tip, r_root):
    """Pieces of one tooth of a shaft, from the middle of the gap before it to that after it, in the plane of its axis x: ("arc", three points) or ("flank", control points).

    `base`, `tip` and `root` are radii, `half` is half the angle of the tooth on the base circle, `r_tip` and `r_root` are the radii of the fillets, 0 for a corner. The hole in a hub is such a tooth, too."""
    at = lambda r, a: (r * cos(a), r * sin(a))
    roll = lambda r: sqrt(r * r - base * base)                            # length of the tangent from the base circle to a point of an involute
    turn = lambda L: half - (L / base - atan2(L, base))                    # angle of the flank there
    pieces = []
    # the circle of a fillet has its centre on the involute parallel to the flank: the same one, begun at another place of the base circle
    if _val(r_root) > 0:
        o = root + r_root
        if _val(o) ** 2 > _val(base) ** 2 + _val(r_root) ** 2:
            low = roll(o) - r_root
            ang, foot, first = turn(roll(o)) + r_root / base, None, turn(low)     # the centre is farther along the common tangent of the base circle
            touch = sqrt(base * base + low * low)
        else:                                                             # it touches below the base circle, where the flank is a line to the axis
            ang, low = half + asin(r_root / o), 0.0
            touch = sqrt(o * o - r_root * r_root)
            first, foot = half, touch
        end = ang
        if _val(ang) > math.pi / z * (1 - 1e-9):
            raise ValueError(f"involute_spline(): the gap between the teeth is too narrow at the diameter {2 * _val(root):.6g} for fillets of the radius {_val(r_root):.4g}")
        A, B, C = at(root, ang), at(touch, first), at(o, ang)
        pieces.append(("arc", A, _between(A, B, C, r_root), B))
    else:
        foot = root if _val(root) < _val(base) else None
        low = 0.0 if foot is not None else roll(root)
        end = half if foot is not None else turn(low)
        if _val(end) > math.pi / z * (1 - 1e-9):
            raise ValueError(f"involute_spline(): the gaps are so wide that no tooth is left between them at the diameter {2 * _val(root):.6g}")
    if foot is not None:
        pieces.append(("line", at(foot, half), at(base, half)))
    if _val(r_tip) > 0:
        o = tip - r_tip
        high = roll(o) + r_tip
        ang = turn(roll(o)) - r_tip / base
        last = ang
    else:
        high = roll(tip)
        last = turn(high)
    if not _val(last) > 0 or not _val(high) > _val(low):
        raise ValueError(f"involute_spline(): the teeth end in a point below the diameter {2 * _val(tip):.6g}")
    t, M = _bezier()
    X = []
    for k in t:
        L = low + (high - low) * float(k)
        a = half - L / base
        X.append((base * cos(a) - L * sin(a), base * sin(a) + L * cos(a)))
    P = [tuple(sum((float(f) * x[i] for f, x in zip(row, X)), 0.0) for i in (0, 1)) for row in M]
    P[0], P[-1] = X[0], X[-1]
    pieces.append(("flank", P))
    if _val(r_tip) > 0:
        A, B = X[-1], at(tip, ang)
        pieces.append(("arc", A, _between(A, B, at(o, ang), r_tip), B))
    return pieces, end, last


def _between(a, b, c, r):
    """The point of an arc in the middle between its ends."""
    d = [(p + q) / 2 - o for p, q, o in zip(a, b, c)]
    n = sqrt(d[0] * d[0] + d[1] * d[1])
    return tuple(o + x * r / n for o, x in zip(c, d))


def involute_spline(m, size, center, normal, xdir, teeth, module, diameter, internal, allowance):
    if size is not None:
        std, internal, diameter, module, teeth, angle, form = parse(size)
    else:
        std, angle = "DIN", 30.0
    z, M, D, allowance = teeth, *(x if x is None or isinstance(x, Expr) else float(x) for x in (module, diameter, allowance))     # a float32 would take the digits of all others
    if z < 6:
        raise ValueError(f"involute_spline(): at least 6 teeth are needed, not {z}")
    alpha = math.radians(angle)
    pitch = M * z / 2
    base = pitch * math.cos(alpha)
    if std == "DIN":
        x = (D / M - z - 1.1) / 2
        more = [k for d, q, k in SHIFTED if abs(d - _val(D)) < 1e-6 and abs(q - _val(M)) < 1e-6]
        if not -.05 - 1e-9 <= _val(x) <= .45 + 1e-9 and z not in more:
            lo, hi = math.ceil(_val(D / M) - 2 - 1e-9), math.floor(_val(D / M) - 1 + 1e-9)
            raise ValueError(f"involute_spline(): with the reference diameter {_val(D):.6g} and the module {_val(M):.6g} DIN 5480 has {' or '.join(map(str, sorted({*more, lo, max(lo, hi)})))} teeth, not {z}: the profile shift would be {_val(x):.4g} times the module, outside of -0.05 to 0.45")
        thick = M * (math.pi / 2 + 2 * x * math.tan(alpha))
        tip, root = (D / 2, D / 2 - M) if internal else (D / 2 - .1 * M, D / 2 - 1.1 * M)
        fillet = .16 * M
    else:
        major, outer, minor, form_height, rho = ISO[angle, form]
        thick, fillet = M * math.pi / 2, rho * M
        # the hub ends where the straight-sided rack of the form height touches the flank of the shaft for the last time, and 0.1 m of clearance
        form_radius = math.hypot(_val(base), _val(pitch) * math.sin(alpha) - form_height * _val(M) / math.sin(alpha))
        tip, root = (M * (z + major) / 2, form_radius + .1 * M) if internal else (M * (z + outer) / 2, M * (z - minor) / 2)
    half = (thick + (allowance if internal else -allowance)) / (2 * pitch) + math.tan(alpha) - alpha
    pieces, end, last = outline(z, base, half, tip, root, fillet if internal else 0.0, 0.0 if internal else fillet)
    ux, uy, _ = _frame(normal, xdir)

    def at(p, k):
        c, s = math.cos(2 * math.pi * k / z), math.sin(2 * math.pi * k / z)
        a, b = p[0] * c - p[1] * s, p[0] * s + p[1] * c
        return tuple(o + a * u + b * v for o, u, v in zip(center, ux, uy))
    round_ = lambda r, a: (r * cos(a), r * sin(a))
    edges = []
    for k in range(z):
        for side in (-1, 1):
            for what, *p in pieces if side < 0 else reversed(pieces):
                Q = [at((a, side * b), k) for a, b in (p[0] if what == "flank" else p)]
                Q = Q if side < 0 else Q[::-1]
                edges.append(m.bspline(Q, DEGREE) if what == "flank" else m.arc3(*Q) if what == "arc" else m.line(*Q))
            if side < 0:
                edges.append(m.arc3(at(round_(tip, -last), k), at((tip, 0.0), k), at(round_(tip, last), k)))
        gap = math.pi / z
        edges.append(m.arc3(at(round_(root, end), k), at((root * math.cos(gap), root * math.sin(gap)), k), at(round_(root, 2 * gap - end), k)))
    return m.face(m.wire(*edges)).tag("spline")._b
