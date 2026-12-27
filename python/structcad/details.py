"""Keyways, ring grooves and bolt circles: the work behind the methods of :class:`structcad.Shape`, and the sizes of the standards."""
import math
import numpy as np
from .api import _frame, _val, cos, sin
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
    h = _along(r, at)
    _inside(r, h - width / 2, h + width / 2, "ring_groove")
    side = 1 if r.hollow else -1
    a, b = R + side * depth, R - side * min(.5 * _val(depth), .5 * d / 2)
    x, z, c = r._data[2], r._data[1], r._data[0]
    ring = lambda a, b: m.polygon([tuple(c[i] + q * x[i] + (h + w) * z[i] for i in range(3)) for q, w in ((a, -width / 2), (b, -width / 2), (b, width / 2), (a, width / 2))]).revolve(axis=z, origin=c)
    _clear(s, ring(R, b), f"ring_groove(): the tool would cut what stands {'in the bore' if r.hollow else 'beside the shaft'} of the diameter {d:.6g}")
    out = s.cut(ring(a, b).tag("groove"))
    if len(out.solids) != len(s.solids):
        raise ValueError(f"ring_groove(): the depth {_val(depth):.6g} goes through the wall behind the cylinder of the diameter {d:.6g} at {_near(r.origin)}, so the part falls into pieces")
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
