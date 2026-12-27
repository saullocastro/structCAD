"""Keyways, grooves for rings, centre holes, undercuts and bolt circles: the work behind the methods of :class:`structcad.Shape`, and the sizes of the standards."""
import math
import re
import numpy as np
from .api import _frame, _unit, _val, cos, sin
from .features import _outward, circle
from .threads import _clear, _cylinders, _near

# DIN 6885-1: shaft over, up to; width and height of the key, depth in the shaft and in the hub (as listed at fasten.it)
KEYS = [(6, 8, 2, 2, 1.2, 1.), (8, 10, 3, 3, 1.8, 1.4), (10, 12, 4, 4, 2.5, 1.8), (12, 17, 5, 5, 3., 2.3), (17, 22, 6, 6, 3.5, 2.8), (22, 30, 8, 7, 4., 3.3), (30, 38, 10, 8, 5., 3.3), (38, 44, 12, 8, 5., 3.3),
        (44, 50, 14, 9, 5.5, 3.8), (50, 58, 16, 10, 6., 4.3), (58, 65, 18, 11, 7., 4.4), (65, 75, 20, 12, 7.5, 4.9), (75, 85, 22, 14, 9., 5.4), (85, 95, 25, 14, 9., 5.4), (95, 110, 28, 16, 10., 6.4)]
# retaining rings: diameter of the shaft or bore, diameter and least width of the groove (as listed in the data sheets of a supplier)
RINGS = {"DIN 471": {10: (9.6, 1.1), 12: (11.5, 1.1), 15: (14.3, 1.1), 16: (15.2, 1.1), 17: (16.2, 1.1), 20: (19., 1.3), 25: (23.9, 1.3), 30: (28.6, 1.6), 35: (33., 1.6), 40: (37.5, 1.85), 45: (42.5, 1.85), 50: (47., 2.15), 60: (57., 2.15)},
         "DIN 472": {10: (10.4, 1.1), 12: (12.5, 1.1), 15: (15.7, 1.1), 16: (16.8, 1.1), 17: (17.8, 1.1), 20: (21., 1.1), 25: (26.2, 1.3), 30: (31.4, 1.3), 35: (37., 1.6), 40: (42.5, 1.85), 45: (47.5, 1.85), 47: (49.5, 1.85),
                     50: (53., 2.15), 52: (55., 2.15), 60: (63., 2.15), 62: (65., 2.15)}}
# ISO 273:1979, medium series
HOLES = {1.6: 1.8, 2: 2.4, 2.5: 2.9, 3: 3.4, 3.5: 3.9, 4: 4.5, 5: 5.5, 6: 6.6, 8: 9., 10: 11., 12: 13.5, 14: 15.5, 16: 17.5, 18: 20., 20: 22., 22: 24., 24: 26., 27: 30., 30: 33., 33: 36., 36: 39., 39: 42., 42: 45., 48: 52.}

# centre holes: diameter of the pilot; of the cone, depth (forms A and R); diameter of the protecting chamfer (B); largest radius of the flank (R)
CENTERS = {1: (2.12, 1.9, 3.15, 3.15), 1.25: (2.65, 2.3, 4, 4), 1.6: (3.35, 2.9, 5, 5), 2: (4.25, 3.7, 6.3, 6.3), 2.5: (5.3, 4.6, 8, 8), 3.15: (6.7, 5.9, 10, 10), 4: (8.5, 7.4, 12.5, 12.5), 5: (10.6, 9.2, 16, 16),
           6.3: (13.2, 11.5, 18, 20), 8: (17, 14.8, 22.4, 25), 10: (21.2, 18.4, 28, 31.5)}
# undercuts of DIN 509, forms E and F: radius and depth: width, depth in the shoulder (F), diameters over and up to; the first one that holds a diameter is that of the preferred series
UNDERCUTS = {(.2, .1): (1, .1, 1.6, 3), (.4, .2): (2, .1, 3, 18), (.8, .3): (2.5, .2, 18, 80), (1.2, .4): (4, .3, 80, math.inf), (.6, .2): (2, .1, 10, 18), (.6, .3): (2.5, .2, 18, 80), (1, .4): (4, .3, 80, math.inf),
             (1, .2): (2.5, .1, 18, 50), (1.2, .2): (2.5, .1, 18, 50), (1.6, .3): (4, .2, 50, 80), (2.5, .4): (5, .3, 80, 125), (4, .5): (7, .3, 125, math.inf)}
# AS568: first number and inner diameters in 1/1000 inch of the rings with a section in inch, and their static grooves in inch: depth from the other part, width and least clearance of the diameters
# (radial), depth, width for liquids and for gases (face). Rings: tables of Apple Rubber, GT Weed and Global O-Ring, which agree but for two misprints (-391, -469), where two of them are against one.
# Grooves: ERIKS, tables AS.C1 and AS.C2 (o-ring.info), and Canyon Components (face, radial for the smaller sections), KasperCalc (face); GT Weed has the same widths for the sections .210 and .275
AS568 = {
    0.07: (4, "70 101 114 145 176 208 239 301 364 426 489 551 614 676 739 801 864 926 989 1051 1114 1176 1239 1301 1364 1489 1614 1739 1864 1989 2114 2239 2364 2489 2614 2739 2864 2989 3239 "
          "3489 3739 3989 4239 4489 4739 4989 5239",
          ((0.05, 0.052), (0.093, 0.098), 0.002, (0.05, 0.054), (0.101, 0.107), (0.084, 0.089))),
    0.103: (102, "49 81 112 143 174 206 237 299 362 424 487 549 612 674 737 799 862 924 987 1049 1112 1174 1237 1299 1362 1424 1487 1549 1612 1674 1737 1799 1862 1925 1987 2050 2112 2175 2237 "
          "2300 2362 2425 2487 2550 2612 2675 2737 2800 2862 2987 3237 3487 3737 3987 4237 4487 4737 4987 5237 5487 5737 5987 6237 6487 6737 6987 7237 7487 7737 7987 8237 8487 8737 8987 "
          "9237 9487 9737",
          ((0.081, 0.083), (0.14, 0.145), 0.002, (0.074, 0.08), (0.136, 0.142), (0.12, 0.125))),
    0.139: (201, "171 234 296 359 421 484 546 609 671 734 796 859 921 984 1046 1109 1171 1234 1296 1359 1421 1484 1609 1734 1859 1984 2109 2234 2359 2484 2609 2734 2859 2984 3109 3234 3359 3484 "
          "3609 3734 3859 3984 4109 4234 4359 4484 4609 4734 4859 4984 5109 5234 5359 5484 5609 5734 5859 5984 6234 6484 6734 6984 7234 7484 7734 7984 8234 8484 8734 8984 9234 9484 9734 "
          "9984 10484 10984 11484 11984 12984 13984 14984 15955 16955 17955",
          ((0.111, 0.113), (0.187, 0.192), 0.003, (0.101, 0.107), (0.177, 0.187), (0.158, 0.164))),
    0.21: (309, "412 475 537 600 662 725 787 850 912 975 1037 1100 1162 1225 1287 1350 1475 1600 1725 1850 1975 2100 2225 2350 2475 2600 2725 2850 2975 3100 3225 3350 3475 3600 3725 3850 3975 "
          "4100 4225 4350 4475 4600 4725 4850 4975 5100 5225 5350 5475 5600 5725 5850 5975 6225 6475 6725 6975 7225 7475 7725 7975 8225 8475 8725 8975 9225 9475 9725 9975 10475 10975 "
          "11475 11975 12975 13975 14975 15955 16955 17955 18955 19955 20955 21955 22940 23940 24940 25940",
          ((0.17, 0.173), (0.281, 0.286), 0.003, (0.152, 0.162), (0.27, 0.29), (0.239, 0.244))),
    0.275: (425, "4475 4600 4725 4850 4975 5100 5225 5350 5475 5600 5725 5850 5975 6225 6475 6725 6975 7225 7475 7725 7975 8475 8975 9475 9975 10475 10975 11475 11975 12475 12975 13475 13975 "
          "14475 14975 15475 15955 16455 16955 17455 17955 18455 18955 19455 19955 20955 21955 22940 23940 24940 25940",
          ((0.226, 0.229), (0.375, 0.38), 0.004, (0.201, 0.211), (0.342, 0.362), (0.309, 0.314))),
}


def _one(m, s, face, what, at=None):
    """The cylinder that is selected; of several the one beside `at`, as a groove divides a bore into two cylinders with the same tag."""
    r = _cylinders(m, s, face, what)
    if len(r) > 1 and at is not None:
        p = np.array([_val(c) for c in at], dtype=float)
        beside = [q for q in r if q.ends[0] < _val(_along(q, at)) < q.ends[1]]
        off = [abs(np.linalg.norm(np.cross(p - np.array(q.origin, dtype=float), q.axis)) - _val(q.radius)) for q in beside]
        near = [q for q, d in zip(beside, off) if d < min(off) + 1e-9 * _val(q.radius)]
        r = near if len(near) == 1 else r
    if len(r) != 1:
        some = "; ".join(f"radius {_val(q.radius):.6g} from {_near(q.origin + q.ends[0] * q.axis)} to {_near(q.origin + q.ends[1] * q.axis)}" for q in r[:4])
        raise ValueError(f"{what}(): one cylinder is needed, and {len(r)} are selected: {some}{'; ...' if len(r) > 4 else ''}. "
                         + ("Give a point beside one of them with at=(x, y, z)" if at is None else f"The point at={_near(p)} is beside none of them, or beside several"))
    return r[0]


def _along(r, at):
    """Coordinate on the axis of the cylinder: of a point, or of its middle."""
    if at is None:
        return (r._height(r.ends[0]) + r._height(r.ends[1])) / 2
    return sum((p - o) * z for p, o, z in zip(at, r._data[0], r._data[1]))


def _inside(r, lo, hi, what):
    e = 1e-9 * (r.ends[1] - r.ends[0])
    if _val(lo) < r.ends[0] - e or _val(hi) > r.ends[1] + e:
        raise ValueError(f"{what}(): it reaches from {_val(lo):.6g} to {_val(hi):.6g} along the axis, past the cylinder, which goes from {r.ends[0]:.6g} to {r.ends[1]:.6g} (measured from {_near(r.origin)})")


def _air(m, s, r, tool):
    """The part of the tool of a keyway on the open side of the cylinder must not meet anything."""
    h, L = r.ends[0], r.ends[1] - r.ends[0]
    round_ = m.cylinder(r.radius, 3 * L, origin=tuple(o + (h - L) * q for o, q in zip(r._data[0], r._data[1])), axis=r._data[1])
    _clear(s, tool & round_ if r.hollow else tool - round_, f"keyway(): the tool would cut what stands {'in the bore' if r.hollow else 'beside the shaft'} of the diameter {2 * _val(r.radius):.6g}")


def _ends(m, s, r, lo, hi, u, depth):
    """Refuse a keyway whose round end touches a free end of the cylinder: the wall between them would have no thickness along a line."""
    R, x, side = r.radii[0], np.array([_val(c) for c in u]), 1 if r.hollow else -1
    x = x / np.linalg.norm(x)
    for t, h, out in ((lo, r.ends[0], -1), (hi, r.ends[1], 1)):
        beyond = [r.origin + (h + 1e-4 * R * out) * r.axis + (R + side * f * _val(depth)) * x for f in (.25, .75)]
        if abs(_val(t) - h) <= 1e-6 * R and any(m._m.classify(s._b, tuple(p)) <= 0 for p in beyond):          # no collar there
            raise ValueError(f"keyway(): its round end touches the end of the cylinder at {_near(r.origin + h * r.axis)}, and no wall is left between them: make it shorter or move it with at")


def keyway(m, s, face, length, at, width, depth, direction):
    r = _one(m, s, face, "keyway", at)
    d = 2 * _val(r.radius)
    if width is None:
        row = next((q for q in KEYS if q[0] * (1 + 1e-9) < d <= q[1] * (1 + 1e-9)), None)
        if row is None:
            raise ValueError(f"keyway(): DIN 6885 has a key for diameters over {KEYS[0][0]} up to {KEYS[-1][1]} here, and the cylinder has {d:.6g}; give width and depth")
        width, depth = row[2], row[5] if r.hollow else row[4]
    z = tuple(r._data[1])
    if direction is None and at is not None:                        # a point beside the cylinder tells the side as well
        h = _along(r, at)
        away = tuple(a - o - h * q for a, o, q in zip(at, r._data[0], z))
        if np.linalg.norm([_val(c) for c in away]) > 1e-6 * _val(r.radius):
            direction = away
    if direction is None:
        u = r._data[2]
    else:
        if np.linalg.norm(np.cross([_val(c) for c in direction], r.axis)) < 1e-9 * np.linalg.norm([_val(c) for c in direction]):
            raise ValueError("keyway(): direction must not be along the axis")
        u = _frame(z, direction)[0]
    if _val(width) >= d or not r.hollow and _val(depth) >= d / 2:
        raise ValueError(f"keyway(): {_val(width):.6g} x {_val(depth):.6g} is too large for the diameter {d:.6g}")
    R, c = r.radius, r._data[0]
    if r.hollow and length is None:
        lo, hi = r._height(r.ends[0]), r._height(r.ends[1])
        foot = tuple(o + lo * q for o, q in zip(c, z))
        v = tuple(a * b - e * f for a, b, e, f in ((z[1], u[2], z[2], u[1]), (z[2], u[0], z[0], u[2]), (z[0], u[1], z[1], u[0])))
        P = [tuple(foot[i] + a * u[i] + b * v[i] for i in range(3)) for a, b in ((0.0, -width / 2), (R + depth, -width / 2), (R + depth, width / 2), (0.0, width / 2))]
        tool = m.polygon(P).extrude(tuple((hi - lo) * q for q in z)).tag("keyway")
        _air(m, s, r, tool)
        return s.cut(tool)._b
    if length is None:
        raise ValueError("keyway(): the keyway of a shaft needs a length")
    h = _along(r, at)
    _inside(r, h - length / 2, h + length / 2, "keyway")
    _ends(m, s, r, h - length / 2, h + length / 2, u, depth)
    lo = 0.0 if r.hollow else R - depth
    p = tuple(o + h * q + lo * w for o, q, w in zip(c, z, u))
    tool = m.slot(length, width, p, u, z).extrude(tuple((R + depth if r.hollow else 2 * depth) * w for w in u)).tag("keyway")
    _air(m, s, r, tool)
    return s.cut(tool)._b


def ring_groove(m, s, face, at, size, width, depth):
    r = _one(m, s, face, "ring_groove", at)
    R, d = r.radius, 2 * _val(r.radius)
    if size is not None:
        if size not in RINGS:
            raise ValueError(f"ring_groove(): {size!r} is not known: use 'DIN 471' for shafts or 'DIN 472' for bores, or give width and depth")
        if (size == "DIN 472") != r.hollow:
            raise ValueError(f"ring_groove(): {size} is for {'shafts' if r.hollow else 'bores'}, and the cylinder is a {'bore' if r.hollow else 'shaft'}")
        row = next((v for k, v in RINGS[size].items() if abs(k - d) < 1e-6 * k), None)
        if row is None:
            raise ValueError(f"ring_groove(): no size of {size} for the diameter {d:.6g}: known are {', '.join(map(str, RINGS[size]))}; give width and depth")
        width, depth = row[1], (row[0] / 2 - R) * (1 if r.hollow else -1)
    if not r.hollow and _val(depth) >= d / 2:
        raise ValueError(f"ring_groove(): the depth {_val(depth):.6g} reaches the axis of the shaft of the diameter {d:.6g}")
    return _ring(m, s, r, _along(r, at), width, depth, "ring_groove")


def _ring(m, s, r, h, width, depth, what):
    """Cut a rectangular groove round a cylinder, with its middle at the height h."""
    R, d = r.radius, 2 * _val(r.radius)
    _inside(r, h - width / 2, h + width / 2, what)
    side = 1 if r.hollow else -1
    a, b = R + side * depth, R - side * min(.5 * _val(depth), .5 * d / 2)
    x, z, c = r._data[2], r._data[1], r._data[0]
    ring = lambda a, b: m.polygon([tuple(c[i] + q * x[i] + (h + w) * z[i] for i in range(3)) for q, w in ((a, -width / 2), (b, -width / 2), (b, width / 2), (a, width / 2))]).revolve(axis=z, origin=c)
    _clear(s, ring(R, b), f"{what}(): the tool would cut what stands {'in the bore' if r.hollow else 'beside the shaft'} of the diameter {d:.6g}")
    out = s.cut(ring(a, b).tag("groove"))
    if len(out.solids) != len(s.solids):
        raise ValueError(f"{what}(): the depth {_val(depth):.6g} goes through the wall behind the cylinder of the diameter {d:.6g} at {_near(r.origin)}, so the part falls into pieces")
    return out._b


def bolt_circle(m, s, count, radius, size, center, axis, start, kw):
    if isinstance(size, str):
        try:
            d = HOLES[float(size[1:])] if size[:1] == "M" else None
        except (KeyError, ValueError):
            d = None
        if d is None:
            raise ValueError(f"bolt_circle(): {size!r} is not known; there are {', '.join(f'M{k:g}' for k in HOLES)}, or give the diameter of the holes")
    else:
        d = size
    wide = max([_val(d)] + [_val(kw[k][0]) for k in ("counterbore", "countersink") if kw.get(k) is not None])
    if count > 1 and wide >= 2 * _val(radius) * math.sin(math.pi / count):
        raise ValueError(f"bolt_circle(): {count} holes of the diameter {wide:.6g} on the radius {_val(radius):.6g} run into each other")
    x, y, _ = _frame(tuple(-c for c in axis))
    for k in range(count):
        a = start + 2 * math.pi * k / count
        s = s.hole(diameter=d, origin=tuple(c + radius * (cos(a) * p + sin(a) * q) for c, p, q in zip(center, x, y)), axis=axis, **kw)
    return s._b


def center_hole(m, s, size, origin, axis):
    q = re.fullmatch(r"\s*([ABR])\s*(\d+(?:\.\d+)?)(?:\s*[x/]\s*(\d+(?:\.\d+)?))?\s*", size)
    row = CENTERS.get(float(q[2])) if q else None
    if row is None:
        raise ValueError(f"center_hole(): {size!r} is not known: write the form A, B or R and the diameter of the pilot, as 'A2.5'; there are {', '.join(f'{k:g}' for k in CENTERS)}")
    form, r, (D, t, D3, flank) = q[1], float(q[2]) / 2, row
    if q[3] and float(q[3]) != (D3 if form == "B" else D):
        raise ValueError(f"center_hole(): {size!r}: the outer diameter of {form}{q[2]} is {D3 if form == 'B' else D:g}")
    R, up = D / 2, 0.0
    cone = (R - r) * math.sqrt(3)                                         # 60 degrees
    if form == "B":                                                       # 120 degrees above it
        up = (D3 / 2 - R) / math.sqrt(3)
    x, _, n = _frame(axis)
    at = lambda a, h: tuple(o + a * p + h * q for o, p, q in zip(origin, x, n))
    wide = D3 / 2 if form == "B" else R
    P = [(0.0, -wide), (wide, -wide), (wide, 0.0)] + ([(R, up)] if form == "B" else []) + [(r, up + cone), (r, up + t), (0.0, up + t)]
    if form == "R":                                                       # an arc through the ends of the flank of form A, bent towards the axis
        a, b = np.array(P[2]), np.array(P[3])
        c, u = np.linalg.norm(b - a), (b - a) / np.linalg.norm(b - a)
        mid = (a + b) / 2 + (flank - math.sqrt(flank**2 - c**2 / 4)) * np.array([-u[1], u[0]]) * (1 if -u[1] < 0 else -1)
        edges = [m.arc3(at(*a), at(*mid), at(*b)) if i == 2 else m.line(at(*P[i]), at(*P[(i + 1) % len(P)])) for i in range(len(P))]
        half = m.face(m.wire(*edges))
    else:
        half = m.polygon([at(*p) for p in P])
    tool = half.revolve(axis=n, origin=origin).tag("center")
    tip = [_val(c) for c in at(0.0, up + t)]
    if m._m.classify(s._b, tuple(tip)) <= 0:
        raise ValueError(f"center_hole(): its bottom at {_near(tip)} is not inside the part: check origin and axis, which points into the material")
    rim = [m._m.classify(s._b, tuple(_val(o) + wide * 1.0001 * (math.cos(a) * p + math.sin(a) * w) + h * wide * k for o, p, w, k in zip(origin, *map(_nums, _frame(axis))))) for a in np.arange(12) * math.pi / 6 for h in (1e-3, -1e-3)]
    if not all(i > 0 for i in rim[::2]) or any(i > 0 for i in rim[1::2]):
        raise ValueError(f"center_hole(): the rim of the diameter {2 * wide:g} at {_near(_nums(origin))} does not lie on a plane face square to the axis, or runs over its outline")
    return s.cut(tool)._b


def _nums(v):
    return [_val(c) for c in v]


def undercut(m, s, edge, form, size):
    sel = [e for e in s.edges if e.index in set(m._edges(s, edge))]
    for shaft in {tuple(sorted(f.index for f in e.faces if f.type == "plane")): e for e in sel}.values():
        s = _undercut(m, s, shaft, form, size)
    return s._b


def _undercut(m, s, e, form, size):
    plane = [f for f in e.faces if f.type == "plane"]
    side = [f for f in e.faces if f.type == "cylinder"]
    if len(plane) != 1 or len(side) != 1 or not e.concave:
        raise ValueError(f"undercut(): the edge at {_near(e.midpoint)} is not the inner corner between a cylinder and a plane shoulder")
    c, R, _ = circle(e)
    n, d = _outward(s, plane[0]), 2 * _val(R)
    if size is None:
        key = next((k for k, v in UNDERCUTS.items() if v[2] < d * (1 + 1e-9) and d <= v[3] * (1 + 1e-9)), None)
        if key is None:
            raise ValueError(f"undercut(): DIN 509 has sizes here for diameters over 1.6, and the cylinder has {d:.6g}; give size, as '0.8x0.3'")
    else:
        q = re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*x\s*(\d+(?:\.\d+)?)\s*", size)
        key = (float(q[1]), float(q[2])) if q else None
        if key not in UNDERCUTS:
            raise ValueError(f"undercut(): the size {size!r} is not known; there are {', '.join(f'{a:g}x{b:g}' for a, b in sorted(UNDERCUTS))} (radius x depth in mm)")
    (r, t), (f, t2, *_) = key, UNDERCUTS[key]
    out = np.array(side[0].normal) @ (np.array(side[0].point) - _nums(c)) > 0           # a shaft; else a bore
    u = _unit(tuple(p - o for p, o in zip(e.expr_at(0), c)))
    into = -1 if out else 1
    # x from the shoulder along the cylinder, y into the material of the cylinder
    slope = math.radians(15)
    if form == "E":
        x0, a1 = r, math.pi / 2
        top = [(0.0, t - r)]
    else:                                                                 # down to t2 in the shoulder, and out of it under 8 degrees
        x0, w = r - t2, math.radians(8)
        a1 = math.pi / 2 + w
        p = (x0 - r * math.cos(w), t - r - r * math.sin(w))
        top = [p, (0.0, p[1] + p[0] / math.tan(w))]
    high = -top[-1][1]                                                    # of the shoulder that is used up
    arc = [(x0 - r * math.sin(a), t - r + r * math.cos(a)) for a in (0.0, a1 / 2, a1)]
    at = lambda q: tuple(o + q[0] * k + (R + into * q[1]) * v for o, k, v in zip(c, n, u))
    line = [(f, 0.0), (f - t / math.tan(slope), t)]
    P = [line[0], line[1], arc[0]]
    ring = P + [arc[2]] + (top[1:] if form == "F" else []) + [(f, top[-1][1])]
    edges = [m.arc3(*map(at, arc)) if i == 2 else m.line(at(ring[i]), at(ring[(i + 1) % len(ring)])) for i in range(len(ring))]
    tool = m.face(m.wire(*edges)).revolve(axis=n, origin=c).tag("undercut")
    # the shoulder must be higher, and the cylinder longer than the undercut; nothing else may stand there
    for a in np.arange(8) * math.pi / 4:
        v = math.cos(a) * np.array(_nums(u)) + math.sin(a) * np.cross(_nums(n), _nums(u))
        C, N = np.array(_nums(c)), np.array(_nums(n))
        inside = lambda x, y: m._m.classify(s._b, tuple(C + x * N + (_val(R) + into * y) * v)) > 0
        if not inside(-1e-3 * r, -high * 1.001) or inside(1e-3 * r, -high * 1.001):
            raise ValueError(f"undercut(): the shoulder at {_near(e.midpoint)} is not {high:.4g} high all round, as the form {form} {r:g} x {t:g} needs")
        if not inside(f * 1.001, 1e-3 * t) or inside(f * 1.001, -1e-3 * t):
            raise ValueError(f"undercut(): the cylinder of the diameter {d:.6g} at {_near(e.midpoint)} is not {f:g} long, as the form {form} {r:g} x {t:g} needs")
    res = s.cut(tool)
    if len(res.solids) != len(s.solids):
        raise ValueError(f"undercut(): the depth {t:g} goes through the wall at {_near(e.midpoint)}")
    return res


def ring_sizes():
    """Inner diameter and section in mm of the rings of AS568, by number."""
    out = {}
    for c, (first, text, _) in AS568.items():
        for i, d in enumerate(text.split()):
            out[first + i] = float(d) * .0254, c * 25.4
    return out


def oring_groove(m, s, face, ring, at, clearance, pressure, medium):
    q, sizes = re.fullmatch(r"(?:AS568)?\s*[A-F]?-?(\d{3})", ring), ring_sizes()
    if not q or int(q[1]) not in sizes:
        raise ValueError(f"oring_groove(): {ring!r} is not known: write it as 'AS568-214'; there are " + ", ".join(f"-{a:03d} to -{a + len(t.split()) - 1:03d}" for a, t, _ in AS568.values()))
    d, w = sizes[int(q[1])]
    deep, wide, least, deep_f, liquid, gas = (np.array(v) * 25.4 for v in AS568[round(w / 25.4, 3)][2])
    mean = lambda v: float(np.mean(v))
    pick = [f for f in s.faces if f.index in set(m._faces(s, face))]
    if all(f.type == "plane" for f in pick):
        if len(pick) != 1:
            raise ValueError(f"oring_groove(): one plane face is needed, and {len(pick)} are selected")
        if clearance is not None:
            raise TypeError("oring_groove(): clearance is for cylinders; a face lies on its counterpart")
        return _face_groove(m, s, pick[0], at, d / 2 + (w if pressure == "inside" else 0.0), mean(liquid if medium == "liquid" else gas), mean(deep_f), pressure == "inside")
    r = _one(m, s, face, "oring_groove", at)
    c = mean(least) if clearance is None else clearance
    depth, D = mean(deep) - c / 2, 2 * _val(r.radius)
    if _val(depth) <= 0:
        raise ValueError(f"oring_groove(): the clearance {_val(c):.6g} of the diameters leaves no depth for a groove")
    inner = lambda D: D - _val(c) if r.hollow else D - 2 * _val(depth)          # on which the ring sits: the rod in a bore, or the bottom of the groove in a shaft
    fits = lambda d: 0 <= inner(D) - d <= max(.05 * d, .5)
    if not fits(d):
        good = [f"-{k:03d}" for k, v in sizes.items() if v[1] == w and fits(v[0])]
        better = [f"-{k:03d}" for k, v in sizes.items() if 0 <= (D - _val(c) if r.hollow else D - 2 * (AS568[round(v[1] / 25.4, 3)][2][0][0] * 25.4)) - v[0] <= .05 * v[0]]
        raise ValueError(f"oring_groove(): the ring {ring} has the inner diameter {d:.5g} and would sit on {inner(D):.5g}; it should be stretched by 0 to 5 %. "
                         + (f"With this section fit: {', '.join(good)}" if good else f"Of other sections fit: {', '.join(better)}" if better else "No ring of AS568 fits"))
    if not r.hollow and 2 * _val(depth) >= D:
        raise ValueError(f"oring_groove(): the depth {_val(depth):.6g} reaches the axis of the shaft of the diameter {D:.6g}")
    return _ring(m, s, r, _along(r, at), mean(wide), depth, "oring_groove")


def _face_groove(m, s, f, at, radius, width, depth, inwards):
    """Ring-shaped groove in a plane face, from `radius` inwards or outwards."""
    n = _outward(s, f)
    if at is None:
        round_ = [e for e in f.edges if e.type != "line"]
        try:
            c = circle(round_[0])[0]
        except (IndexError, ValueError):
            raise ValueError("oring_groove(): give the centre of the groove with at=(x, y, z), as the face has no circle for an edge") from None
    else:
        h = sum((p - q) * k for p, q, k in zip(at, f.edges[0].expr_at(0), n))
        c = tuple(p - h * k for p, k in zip(at, n))
    a, b = (radius - width, radius) if inwards else (radius, radius + width)
    if a <= 0:
        raise ValueError(f"oring_groove(): the ring is too small: the groove of the outer diameter {2 * b:.5g} is wider than its radius")
    x = _frame(n)[0]
    tool = m.polygon([tuple(o + q * i + h * k for o, i, k in zip(c, x, n)) for q, h in ((a, -depth), (b, -depth), (b, depth), (a, depth))]).revolve(axis=n, origin=c).tag("groove")
    C, N = np.array(_nums(c)), np.array(_nums(n))
    X, Y = np.array(_nums(x)), np.cross(_nums(n), _nums(x))
    for q in (a - 1e-3 * width, (a + b) / 2, b + 1e-3 * width):
        for t in np.arange(16) * math.pi / 8:
            p = C + q * (math.cos(t) * X + math.sin(t) * Y)
            if m._m.classify(s._b, tuple(p - 1e-3 * depth * N)) <= 0 or m._m.classify(s._b, tuple(p + 1e-3 * depth * N)) > 0:
                raise ValueError(f"oring_groove(): the groove from the diameter {2 * a:.5g} to {2 * b:.5g} leaves the face at {_near(p)}")
    out = s.cut(tool)
    if len(out.solids) != len(s.solids):
        raise ValueError(f"oring_groove(): the depth {depth:.5g} goes through the wall behind the face")
    return out._b
