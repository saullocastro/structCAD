"""Sheet metal: flanges, joggles and the flat blank. The work behind :meth:`structcad.Shape.flange`, :meth:`structcad.Shape.joggle` and :meth:`structcad.Shape.unfold`."""
import math
import numpy as np
from . import _core
from .api import Expr, Shape, _cross, _dot, _unit, _val, _vsub, _warn, atan2, cos, sin, sqrt, tan
from .features import _outward
from .reshape import same_side

num = lambda v: np.array([_val(c) for c in v])
add = lambda p, *terms: tuple(p[i] + sum(a * v[i] for a, v in terms) for i in range(3))
near = lambda x: "(" + ", ".join(f"{0.0 if abs(v) < 1e-12 else v:.6g}" for v in num(x)) + ")"


class _Bend:
    """One edge with the frame of its flange: `d` along the edge, `out` away from the plate and `up` to the inner side of the bend."""

    def __init__(self, m, s, e, angle):
        self.e, self.at = e, f"the edge at {near(e.midpoint)}"
        if e.type != "line":
            raise ValueError(f"flange(): {self.at} is a {e.type}; a bend needs a straight edge")
        around = [f for f in s.faces if any(e == q for q in f.edges)]
        self.p, q = (v.expr for v in e.vertices)
        self.d, self.L = _unit(_vsub(q, self.p)), sqrt(_dot(_vsub(q, self.p), _vsub(q, self.p)))
        if any(f.type != "plane" for f in around):
            raise ValueError(f"flange(): the faces at {self.at} must be plane")
        if s.solids:
            wide = [max(np.linalg.norm(np.cross(np.array(v.point) - num(self.p), num(self.d))) for g in f.edges for v in g.vertices) for f in around]
            # a flat piece behind a bend can be shorter than the sheet is thick: it is known by the bend into which it goes on, which the side of a plate never does
            goes = [any(g.type == "line" and g.smooth and g.index != e.index and np.linalg.norm(np.cross(np.subtract(*(v.point for v in g.vertices)), num(self.d))) < 1e-9 * g.length for g in s.edges if g in f.edges) for f in around]
            if goes[0] == goes[1] and abs(wide[0] - wide[1]) < 1e-9 * max(wide):
                raise ValueError(f"flange(): both faces at {self.at} are {wide[0]:.6g} wide, so it is not clear which one is the side of the plate")
            self.skin, side = (around if (goes[0] if goes[0] != goes[1] else wide[0] > wide[1]) else around[::-1])
            self.up, self.out = _outward(s, self.skin), _outward(s, side)
            if abs(num(self.up) @ num(self.out)) > 1e-9:
                raise ValueError(f"flange(): the side of the plate at {self.at} is not perpendicular to it")
            v = max((v for g in side.edges for v in g.vertices), key=lambda v: -(np.array(v.point) - num(self.p)) @ num(self.up))
            self.t = -_dot(_vsub(v.expr, self.p), self.up)
            if _val(angle) < 0:
                raise ValueError("flange(): the angle of a plate with thickness must be positive: it bends towards the face to which the edge belongs. Select the edge on the other side")
        else:
            if len(around) != 1:
                raise ValueError(f"flange(): {self.at} has {len(around)} faces; a sheet is bent at a free edge")
            self.skin, self.t = around[0], 0.0
            n = _outward(s, self.skin)
            self.up = n if _val(angle) > 0 else tuple(-c for c in n)
            self.out = _cross(self.d, n)
            size = 1e-4 * min(e.length, self.skin.area / e.length)
            if s.sheet([self.skin]).distances([tuple(np.array(e.midpoint) + size * num(self.out))]).value[0] < .5 * size:
                self.out = tuple(-c for c in self.out)

    def ends(self):
        return self.p, add(self.p, (self.L, self.d))


def _even(m, out, s):
    """Sheets with the upper side of all faces on one side, that of the sheet from which they were made."""
    b = out._b
    if out.solids or len(out.faces) == 1:
        return b
    b = same_side(m._m, b)[0]
    size = m._size(b)
    for f in s.faces:
        for i in b.free_faces:
            g = m._m.face_info(i)
            x = _core.Body.of([i], [], [])
            if f.type == g["type"] == "plane" and abs(num(m._m.face_normal(i)) @ np.array(f.normal)) > 1 - 1e-9 and Shape(m, x).distances([tuple(f.point)]).value[0] < 1e-9 * size:
                if num(m._m.face_normal(i)) @ np.array(f.normal) < 0:
                    return _core.body([], [_core.turned_face(m._m, k) for k in b.free_faces], list(b.free_edges), list(b.free_verts))
                return b
    return b


def _meet(p, u, q, v):
    """Where the line through p along u meets the one through q along v, both in one plane: the distance from p along u."""
    n = _cross(u, v)
    return _dot(_cross(_vsub(q, p), v), n) / _dot(n, n)


def flange(m, s, edges, length, radius, angle, measure, inside, trim, relief, gap, thickness=None):
    """The body with the flanges; see :meth:`structcad.Shape.flange` for the arguments."""
    pick = {e.index: e for e in s.edges}
    if isinstance(edges, str) or edges is None:                         # a tag means the straight free edges of the outline
        inner = {k for f in s.faces for loop in f._i["loops"][1:] for k, _ in loop}
        chosen = [pick[i] for i in m._edges(s, edges)] if edges is not None else s.edges
        chosen = [e for e in chosen if e.type == "line" and e.index not in inner and (s.solids or sum(e in f.edges for f in s.faces) == 1)]
        if not chosen:
            raise ValueError("flange(): no edges selected: " + (m._nothing(s, edges, "edge") if isinstance(edges, str) else "there is no straight free edge"))
        if s.solids and edges is None:
            raise ValueError('flange(): say which edges of a plate with thickness get a flange, e.g. "zmax" for those around its upper face')
    else:
        chosen = [pick[i] for i in m._edges(s, edges)]
    A = angle if _val(angle) > 0 else -angle
    if thickness is not None and (s.solids or gap is None):
        raise ValueError("flange(): thickness is that which a sheet gets afterwards, for the gap between its flanges: " + ("this part has a thickness, and its gap is that of the metal already" if s.solids else "give the gap as well"))
    if not 0 < _val(A) < 2 * math.pi:
        raise ValueError(f"flange(): the angle {_val(angle):.6g} must lie between 0 and 2 pi, and not be zero")
    B = [_Bend(m, s, e, angle) for e in chosen]
    H = []
    for b in B:
        if measure == "outside" or inside:
            if _val(A) > math.radians(170):
                raise ValueError(f"flange(): the outer faces of a bend by {math.degrees(_val(A)):.4g} degrees do not meet, so there is no outside to measure from: use measure=\"flat\"" + (" and inside=False" if inside else ""))
            set_back = (radius + b.t) * tan(A / 2)
        flat = length - set_back if measure == "outside" else length
        if _val(flat) <= 0:
            raise ValueError(f"flange(): the bend at {b.at} takes {_val(length - flat):.6g} of the length {_val(length):.6g}, so nothing is left behind it" + ("" if measure == "flat" else "; make it longer, or the radius smaller"))
        b.flat, b.back = flat, set_back if inside else 0.0
        b.o = add(b.p, (-b.back, b.out))                                # the line of the bend
        lo, hi = trim if isinstance(trim, tuple) else (trim, trim)
        b.lo, b.hi, b.cuts, b.corner = lo, b.L - hi, [], [False, False]
        if _val(b.hi - b.lo) <= 0:
            raise ValueError(f"flange(): trim leaves nothing of {b.at}, which is {_val(b.L):.6g} long")
        H.append(max(_val(radius + b.t), _val(b.flat)))
    reach = 4 * (max(H) + max(_val(b.L) for b in B))                    # of tools that only have to pass the part
    # corners: the nearest ends of two bends whose lines meet close to both
    ends = [(i, k) for i in range(len(B)) for k in (0, 1)]
    pairs = []
    for x, (i, k) in enumerate(ends):
        for j, l in ends[x + 1:]:
            a, b = B[i], B[j]
            if i == j or np.linalg.norm(np.cross(num(a.d), num(b.d))) < 1e-6 or abs((num(a.ends()[k]) - num(b.ends()[l])) @ np.cross(num(a.d), num(b.d))) > 1e-6 * _val(a.L):
                continue
            far = 3 * _val(radius + a.t) + (0 if gap is None else _val(gap))
            c = num(add(a.p, (_meet(a.p, a.d, b.p, b.d), a.d)))
            r = max(np.linalg.norm(num(q.ends()[z]) - c) for q, z in ((a, k), (b, l)))
            if r <= far * (1 + 1e-9):
                pairs.append((r, i, k, j, l))
    strips, notches, taken = [], [], set()
    short = lambda z: _val(trim[z] if isinstance(trim, tuple) else trim) > 0      # a flange that ends before the corner does not take part in it
    for r, i, k, j, l in sorted(pairs):
        if {(i, k), (j, l)} & taken:
            continue
        taken |= {(i, k), (j, l)}
        a, b = B[i], B[j]
        c = add(a.o, (_meet(a.o, a.d, b.o, b.d), a.d))
        away = [tuple(z * q for q in v.d) for v, z in ((a, 1 - 2 * k), (b, 1 - 2 * l))]
        shared = r <= 1e-9 * reach
        for v, z, mine, other in ((a, k, away[0], away[1]), (b, l, away[1], away[0])):
            if short(z):
                continue
            n = _unit(_vsub(mine, other))                               # of the plane that divides the corner, to the side of this flange
            v.corner[z] = (c, n)
            here = _dot(_vsub(c, v.o), v.d)
            if shared:
                setattr(v, ("lo", "hi")[z], here)
            edge = (v.lo, v.hi)[z]
            tips = [add(v.o, (edge, v.d), (q, v.out), (w, v.up)) for q, w in _outline(radius, v.t, A, v.flat)]
            low = min(num(n) @ (num(q) - num(c)) for q in tips)
            if gap is None:
                if low < -1e-7 * reach and not short((l, k)[v is b]):
                    raise ValueError(f"flange(): the flanges at the corner {near(c)} run into each other; give the gap that shall stay between them, and they are mitred")
                if relief is not None:
                    v.corner[z] = (c, None)
    for v in B:                                                         # the plate behind the bends, and the notches beside them
        t = v.t
        for z in (0, 1):
            e = (v.lo, v.hi)[z]
            sign = 2 * z - 1
            beside = short(z)
            if inside and beside and relief is None:
                raise ValueError(f"flange(): the bend at {v.at} ends beside the plate, which would stay in its way: give relief=(width, depth)")
            if relief is not None and (beside or v.corner[z] and v.corner[z][0] is not None):
                w, depth = relief
                x = (e, e + sign * w) if beside else (e, e - sign * w)
                notches.append((v, [add(v.o, (q, v.d), (h, v.out)) for q, h in ((x[0], -depth), (x[1], -depth), (x[1], v.back), (x[0], v.back))]))
                if not beside:
                    setattr(v, ("blo", "bhi")[z], x[1])
        if inside:
            q = []
            for z in (0, 1):
                if short(z):
                    q.append((v.lo, v.hi)[z])
                    continue
                w = next((g for g in v.skin.edges if g != v.e and v.e.vertices[z] in g.vertices), None)
                if w is None or w.type != "line":
                    raise ValueError(f"flange(): inside=True needs straight neighbours, and {v.at} ends at a {w.type if w else 'point'}")
                g = _vsub(w.vertices[1].expr, w.vertices[0].expr)
                q.append(_meet(v.o, v.d, w.vertices[0].expr, g))
                if not v.corner[z]:
                    setattr(v, ("lo", "hi")[z], q[z])
            P = [add(v.p, (q[z], v.d)) if short(z) else v.ends()[z] for z in (0, 1)]
            strips.append((v, [P[0], P[1], add(v.o, (q[1], v.d)), add(v.o, (q[0], v.d))]))
    tools = []
    for v, q in strips + notches:                                       # through the plate and past it on both sides
        h = v.t + radius
        tools.append(m.polygon([add(p, (-2 * h, v.up)) for p in q]).extrude(tuple(4 * h * c for c in v.up)))
    base = s.cut(*tools) if tools else s
    if inside and (len(base.solids) != len(s.solids) or not base.faces):
        raise ValueError("flange(): the bends do not leave a plate in one piece")
    parts = []
    for v in B:
        whole, split = [(v.lo, v.hi)] * 2, hasattr(v, "blo") or hasattr(v, "bhi")
        if split:
            whole[0] = (getattr(v, "blo", v.lo), getattr(v, "bhi", v.hi))
        if _val(whole[0][1] - whole[0][0]) <= 0 or _val(whole[1][1] - whole[1][0]) <= 0:
            raise ValueError(f"flange(): nothing is left of {v.at} between its two ends")
        for k, piece in enumerate(("bend", "flat") if split else ("both",)):
            lo, hi = whole[k]
            planes = []
            for z in (0, 1):
                if v.corner[z] and gap is not None and piece != "bend" or v.corner[z] and gap is not None and relief is None:
                    lo, hi = (-reach, hi) if z == 0 else (lo, _val(v.L) + reach)
                    planes.append(v.corner[z])
            body = _profile(m, v, radius, A, piece, lo).extrude(tuple((hi - lo) * c for c in v.d))
            for c, n in planes:
                x = _unit(_cross(n, v.up))
                y = _cross(n, x)
                o = add(c, (gap / 2 + (0.0 if thickness is None else _lean(v, n, A) * thickness / 2), n))
                R = 4 * reach
                body = body - m.polygon([add(o, (a * R, x), (b * R, y)) for a, b in ((-1, -1), (1, -1), (1, 1), (-1, 1))]).extrude(tuple(-R * q for q in n))
            parts.append(body)
    out = base.fuse(*parts)
    if len(out.solids) != len(s.solids):
        raise ValueError(f"flange(): the result falls into {len(out.solids)} solids: a flange does not touch the plate any more")
    crowd = lambda q: sum(sum(e in f.edges for f in q.faces) > 2 for e in q.edges)
    if s.solids:                                                        # what lies in two bodies at once shows in the volume; for sheets a line with more than two faces does
        lost = base.volume + sum(q.volume for q in parts) - out.volume
        hit = lost > 1e-8 * out.volume and next((x for i, q in enumerate(parts) for z in [base] + parts[:i] for x in [q & z] if x.solids and x.volume > .1 * lost / len(parts)), None)
        hit = near(hit.faces[0].point) if hit else None
    else:
        hit = near(next(e for e in out.edges if sum(e in f.edges for f in out.faces) > 2).midpoint) if crowd(out) > crowd(s) else None
    if hit:
        raise ValueError(f"flange(): a flange runs into the part or into another flange at {hit}; make it shorter, change the angle, or make room for it")
    out, mark = Shape(m, _even(m, out, s)), m._m
    for e in out.edges:                                                 # the free edges, for the next bend
        for v in B:
            for name, h in (("tip", 0.0),) + ((("tip_outside", v.t),) if s.solids else ()):
                q = num(add(v.o, *zip(_point(radius, v.t, A, v.flat, h), (v.out, v.up))))
                x = np.array([p.point for p in e.vertices]) - q
                if e.type == "line" and np.abs(np.cross(x, num(v.d))).max() < 1e-7 * reach and np.abs(x @ num(v.d)).max() < _val(v.L) + reach:
                    mark.tag_edge(e.index, name)
    return out._b


def _lean(v, n, A):
    """How far the walls of a thickened sheet, which are perpendicular to it, lean over the plane with the normal n that divides the corner: the largest cosine between n and the normals of bend and flange."""
    c = _dot(n, v.out)
    return (c if _val(c) > 0 else -c) * (sin(A) if _val(A) < math.pi / 2 else 1.0)


def _point(R, t, A, flat, h):
    """End of the flange at the depth h below its inner face, along (out, up)."""
    r = R + h
    return r * sin(A) + flat * cos(A), R - r * cos(A) + flat * sin(A)


def _outline(R, t, A, flat):
    """Points of the section, enough to see on which side of a plane it is."""
    q = [_point(R, t, A * f, 0.0, h) for f in (0, .125, .25, .375, .5, .625, .75, .875, 1) for h in (0.0, t)]
    return q + [_point(R, t, A, flat, h) for h in (0.0, t)]


def _profile(m, v, R, A, piece, at):
    """Section of a flange: a face, or a wire for a sheet; its bend, its flat part or both."""
    x = lambda q: add(v.o, (at, v.d), (q[0], v.out), (q[1], v.up))
    P = lambda f, h, flat=0.0: x(_point(R, v.t, A * f, flat, h))
    arcs = 2 if _val(A) > math.pi * (1 + 1e-9) else 1

    def side(h):
        c = [m.arc3(P(k / arcs, h), P((k + .5) / arcs, h), P((k + 1) / arcs, h)) for k in range(arcs)] if piece != "flat" else []
        return c + ([m.line(P(1, h), P(1, h, v.flat))] if piece != "bend" else [])
    if not isinstance(v.t, Expr):                                       # a sheet
        return m.wire(*side(0.0))
    f0, f1, end = 1.0 if piece == "flat" else 0.0, 1.0, 0.0 if piece == "bend" else v.flat
    return m.face(m.wire(*side(0.0), m.line(P(f1, 0.0, end), P(f1, v.t, end)), *side(v.t)[::-1], m.line(P(f0, v.t), P(f0, 0.0))))


def joggle(m, s, depth, length, origin, axis, radius):
    """The body with a step; see :meth:`structcad.Shape.joggle`."""
    n, D = _unit(axis), sqrt(_dot(depth, depth))
    if abs(num(n) @ num(depth)) > 1e-9 * _val(D):
        raise ValueError("joggle(): depth must be perpendicular to axis: it is the step to the side")
    e = tuple(c / D for c in depth)
    q = length * length + D * D - 4 * radius * D
    if _val(q) <= 0:
        raise ValueError(f"joggle(): two bends of the radius {_val(radius):.6g} do not fit into the length {_val(length):.6g} for the depth {_val(D):.6g}: the radius must be smaller than {(_val(length)**2 + _val(D)**2) / (4 * _val(D)):.6g}")
    flat = sqrt(q)
    a = atan2(length, 2 * radius - D) - atan2(flat, 2 * radius)
    R = 4 * m._size(s._b) + 4 * float(np.linalg.norm(num(origin) - np.mean(s.bbox, 0)))
    x, y = _cross(e, n), e
    half = lambda h, z: m.polygon([add(origin, (h, n), (p * R, x), (r * R, y)) for p, r in ((-1, -1), (1, -1), (1, 1), (-1, 1))]).extrude(tuple(z * R * c for c in n))
    # the step takes a piece of the straight part with it on both sides: there a cut goes through equal planes and cylinders, and at the bends it would join surfaces that only touch
    more = .1 * _val(length)
    origin = add(origin, (-more, n))
    first, last = s - half(0.0, 1), s - half(length + 2 * more, -1)
    if not (last.solids or last.faces) or not (first.solids or first.faces):
        raise ValueError(f"joggle(): the part must go on for a tenth of the length {_val(length):.6g} on both sides of the step")
    o = num(origin)
    flush = lambda pts: np.abs((np.array(pts) - o) @ num(n)).max() < 1e-9 * R
    part = lambda f: flush([v.point for g in f.edges for v in g.vertices] + [f.point])
    cut = [f for f in first.faces if part(f)] if s.solids else [g for g in first.edges if flush([v.point for v in g.vertices] + [g.midpoint])]
    if not cut:
        raise ValueError(f"joggle(): the plane through {near(origin)} does not cut the shape")
    at = lambda h, w, p: add(p, (h, n), (w, e))
    r = radius
    turn = lambda f: (more + r * sin(a * f), r * (1 - cos(a * f)))
    end = lambda f: (more + length - r * sin(a * f), D - r * (1 - cos(a * f)))

    def path(p):
        q = [at(*turn(0), p), at(*turn(.5), p), at(*turn(1), p), at(*end(1), p), at(*end(.5), p), at(*end(0), p)]
        return m.wire(m.line(p, q[0]), m.arc3(*q[:3]), m.line(*q[2:4]), m.arc3(*q[3:]), m.line(q[5], at(length + 2 * more, D, p)))
    mid = []
    for g in cut:
        if s.solids:
            mid.append(m.sweep(first.sheet([g]), path(origin), frame="fixed"))
            continue
        p, w = g.vertices[0].expr, _vsub(g.vertices[1].expr, g.vertices[0].expr)
        if g.type == "line" and abs(num(w) @ num(e)) < 1e-9 * g.length:   # a flat panel gets exact cylinders, which can be unfolded
            mid.append(path(p).extrude(w))
        elif g.type == "line" and np.linalg.norm(np.cross(num(w), num(e))) < 1e-9 * g.length:
            raise ValueError("joggle(): a sheet that stands along the step has to be sheared in its own plane; make the solid, or join the parts by hand")
        else:
            mid.append(m.sweep(m.line(p, add(p, (1.0, w))) if g.type == "line" else m.wire(*[first.outline(lambda k, g=g: k == g)]), path(p), frame="fixed"))
    out = first.fuse(*mid, last.translate(depth))
    size = "volume" if s.solids else "area"
    if s.solids:
        same = abs(out.volume / s.volume - 1) < 1e-8
    else:                                                               # a sheet that goes on unchanged has the length of its section times that of the step there
        there, want = s.area - first.area - last.area, sum(g.length for g in cut) * _val(length + 2 * more)
        same = abs(there - want) < 1e-8 * s.area
    if not same or len(out.solids) != len(s.solids):
        raise ValueError(f"joggle(): the section changes between {near(origin)} and {near(add(origin, (length + 2 * more, n)))}, so the parts beside the step do not fit together ({size} {getattr(out, size):.6g})")
    return _even(m, out, s)


def _thinner(s, faces, F):
    """Thickness of a solid behind the plane face F, and the faces with thinner walls, if they are larger than the plate that F would be a skin of.

    A sheet of the thickness h and the width w > h that is taken for a plate of the thickness w has the skins 2 L w there, and the plate the area L h."""
    h = s.thickness([tuple(F.point)] + [tuple(f.point) for f in faces]).value
    thin = [(f, x) for f, x in zip(faces, h[1:]) if x < h[0] * (1 - 1e-6)]
    if sum(f.area for f, _ in thin) <= s.volume / h[0]:
        return h[0], []
    return h[0], sorted(thin, key=lambda q: -q[0].area)


def unfold(m, s, neutral, thickness, face):
    """The flat blank; see :meth:`structcad.Shape.unfold`."""
    faces = s.faces
    if face is None:
        flat = [f for f in faces if f.type == "plane"]
        if not flat:
            raise ValueError("unfold(): there is no plane face to begin with")
        misread = None
        while True:
            big = max(flat, key=lambda f: f.area)
            t, thin = _thinner(s, faces, big) if s.solids and thickness is None else (0, [])
            if not thin:
                break
            flat = [f for f, _ in thin if f.type == "plane"]                  # a short piece of a bent strip: its cut faces are larger than its skin
            misread = misread or (f"unfold(): the largest plane face, at {near(big.point)}, is no skin of a sheet: the part is {t:.6g} thick there, but most of its walls are thinner, "
                                  f"{thin[0][1]:.6g} at {near(thin[0][0].point)}")
            if not flat:
                raise ValueError(f"{misread}, and none of these is plane, so there is no face to begin with: a tube or a rod has no blank here. If the part is a plate, name its face with face=")
        why = None
        for F in [f for f in flat if f.area > big.area * (1 - 1e-9)][:2]:     # both sides of a plate; in the outer one the strips of a mitred corner can overlap
            try:
                return unfold(m, s, neutral, thickness, [F])
            except ValueError as x:
                why = why or x
        raise ValueError(f"{misread}, and they cannot be unfolded ({why}). If the part is a plate, name its face with face=") if misread else why
    else:
        sel = m._faces(s, face)
        F = next(f for f in faces if f.index == sel[0])
        if len(sel) != 1 or F.type != "plane":
            raise ValueError(f"unfold(): one plane face is needed that stays in its place, not {len(sel)} faces, the first a {F.type}")
    size, solid = m._size(s._b), bool(s.solids)
    n = _outward(s, F)
    if solid:
        if thickness is not None:
            raise ValueError("unfold(): a solid has its own thickness; leave the argument out")
        t = s.thickness([tuple(F.point)]).value[0]
        back = [g for g in faces if g.type == "plane" and np.array(g.normal) @ num(n) < -1 + 1e-9 and abs((np.array(F.point) - np.array(g.point)) @ num(n) - t) < 1e-7 * size]
        if not back:
            raise ValueError(f"unfold(): the plate has no parallel face behind {near(F.point)}, so its thickness is not constant")
        t = _dot(_vsub(F.edges[0].vertices[0].expr, back[0].edges[0].vertices[0].expr), n)
        thin = _thinner(s, faces, F)[1]
        if thin:
            _warn(f"unfold(): the part is taken as a plate of the thickness {_val(t):.6g}, as the face says, but most of its walls are thinner, {thin[0][1]:.6g} at {near(thin[0][0].point)}")
    elif thickness is None:
        if abs(_val(neutral) - .5) > 0 or isinstance(neutral, Expr):
            raise ValueError("unfold(): a sheet has no thickness, which the place of the neutral line needs: give thickness")
        t = 0.0
    else:
        t = thickness
    at, own = {}, {e.index: e for e in s.edges}                         # an edge taken from a face does not know the shape, which its angle needs
    for f in faces:
        for e in f.edges:
            at.setdefault(e.index, []).append(f)

    class Flat:
        """A face laid into the plane: a point is measured from `a` along the edge `d` and across it, and both lengths go off from `M` along `D` and `W`."""

        def __init__(self, f, a, d, M, D, W):
            self.f, self.a, self.d, self.M, self.D, self.W = f, a, d, M, D, W
            x = np.array(f.point)
            if f.type == "plane":
                w = _cross(_outward(s, f), d)
                self.w, self.bend = w if (x - num(a)) @ num(w) > 0 else tuple(-c for c in w), None
                return
            _, o, _, _, z, r, _ = _core.surface_def(m._m, f.index)
            c = add(o, (_dot(_vsub(a, o), z), z))
            u = _unit(_vsub(a, c))
            w = _cross(d, u)
            w = w if (x - num(c)) @ num(w) > 0 else tuple(-q for q in w)
            hollow = np.array(f.normal) @ (x - num(c) - ((x - num(c)) @ num(z)) * num(z)) < 0
            inner = r if solid and hollow else r - t if solid else r - t / 2
            # angles are counted from the middle of the face, so that a half turn does not jump
            self.mid = math.atan2((x - num(c)) @ num(w), (x - num(c)) @ num(u))
            self.w, self.c, self.r, self.inner, self.bend, self.hollow = w, c, r, inner, inner + neutral * t, hollow
            k, q = math.cos(self.mid), math.sin(self.mid)
            self.u, self.v = tuple(k * i + q * j for i, j in zip(u, w)), tuple(k * j - q * i for i, j in zip(u, w))

        def turn(self, p):
            q = _vsub(p, self.c)
            return self.mid + atan2(_dot(q, self.v), _dot(q, self.u))

        def __call__(self, p):
            q = _vsub(p, self.a)
            return add(self.M, (_dot(q, self.d), self.D), (_dot(q, self.w) if self.bend is None else self.bend * self.turn(p), self.W))

    normal = lambda f, x: np.array(f.normal) if f.type == "plane" else (lambda o, z, q: q / np.linalg.norm(q) * (1 if np.array(f.normal) @ _off(np.array(f.point), o, z) > 0 else -1))(
        *(lambda k: (num(k[1]), num(k[4]), _off(x, num(k[1]), num(k[4]))))(_core.surface_def(m._m, f.index)))
    e = next((e for e in F.edges if e.type == "line"), None)
    a, d = (F.edges[0].vertices[0].expr, _frame_dir(n)) if e is None else (e.vertices[0].expr, _unit(_vsub(e.vertices[1].expr, e.vertices[0].expr)))
    first = Flat(F, a, d, a, d, None)
    first.W = first.w
    laid, todo, seen, bends = {F.index: first}, [first], set(), []
    while todo:
        A = todo.pop(0)
        for e in A.f.edges:
            for g in at[e.index]:
                if g == A.f:
                    continue
                x = np.array(e.midpoint)
                if g.type not in ("plane", "cylinder"):
                    if not solid or own[e.index].smooth:
                        raise ValueError(f"unfold(): the face at {near(g.point)} is a {g.type}, and only plane faces and cylinders are unfolded")
                    continue
                if abs(normal(A.f, x) @ normal(g, x)) < 1 - 1e-9 or solid and normal(A.f, x) @ normal(g, x) < 0:
                    if not solid:
                        raise ValueError(f"unfold(): the sheet has a sharp fold at {near(x)}; give the bend a radius")
                    continue
                if len(at[e.index]) > 2:
                    raise ValueError(f"unfold(): {len(at[e.index])} faces meet at {near(x)}")
                seen.add(e.index)
                if g.index in laid:
                    y = [tuple(e.expr_at(f)) for f in (.1, .6)]
                    if max(np.linalg.norm(num(A(p)) - num(laid[g.index](p))) for p in y) > 1e-7 * size:
                        raise ValueError(f"unfold(): the bends close a ring, which has no flat blank; cut it open, for example at {near(x)}")
                    continue
                if e.type != "line":
                    if A.f.type != g.type or g.type != "plane":
                        raise ValueError(f"unfold(): the bend at {near(x)} does not begin at a straight line")
                    B = Flat(g, A.a, A.d, A.M, A.D, A.W)
                    B.w = A.w
                else:
                    p, q = (v.expr for v in e.vertices)
                    M, N = A(p), A(q)
                    D = _unit(_vsub(N, M))
                    W = _cross(n, D)
                    W = W if (num(A(tuple(map(float, A.f.point)))) - num(M)) @ num(W) < 0 else tuple(-c for c in W)
                    B = Flat(g, p, _unit(_vsub(q, p)), M, D, W)
                if B.bend is not None:
                    far = max((v for k in g.edges for v in k.vertices), key=lambda v: _val(B.turn(v.expr)))
                    B.angle = B.turn(far.expr)
                    if A.bend is not None and np.linalg.norm(num(A.c) - num(B.c) - ((num(A.c) - num(B.c)) @ num(B.d)) * num(B.d)) < 1e-7 * size:      # the same bend, divided
                        A.group.append(B)
                        B.group = A.group
                    else:
                        B.group = [B]
                        bends.append(B.group)
                laid[g.index] = B
                todo.append(B)
    if solid:
        got = sum(f.f.area * (1 if f.bend is None else (f.inner + t / 2) / f.r) for f in laid.values())
        if abs(_val(got * t) / s.volume - 1) > .1:
            raise ValueError(f"unfold(): the faces that are reached over smooth bends make up {_val(got * t):.6g} of the volume {s.volume:.6g}: folds without a radius, steps or ribs cannot be unfolded")
        square = all(f.type in ("plane", "cylinder") for f in faces) and all(
            abs(normal(B.f, x) @ normal(g, x)) < 1e-6 for B in laid.values() for e in B.f.edges for x in [np.array(e.midpoint)] for g in at[e.index] if g.index not in laid)
        if square and abs(_val(got * t) / s.volume - 1) > 1e-6:
            _warn(f"unfold(): the blank times the thickness has the volume {_val(got * t):.6g}, and the part has {s.volume:.6g}: bosses, pockets, countersinks or chamfers are not in the blank")
        # what the walk did not reach must be the other skin or a cut face: else a part is missing in the blank
        rest = [f for f in faces if f.index not in laid and not any(g.index in laid for e in f.edges for g in at[e.index])]
        points = [v.point for f in rest for e in f.edges for v in e.vertices]
        if points:
            far = s.sheet([B.f for B in laid.values()]).distances(points).value
            if max(far) > 1.5 * _val(t):
                raise ValueError(f"unfold(): the part at {near(points[int(np.argmax(far))])} is not reached over smooth bends, so it would be missing in the blank")
        for B in laid.values():
            h = s.thickness([tuple(B.f.point)]).value[0]
            if abs(h / _val(t) - 1) > 1e-6:
                raise ValueError(f"unfold(): the thickness is {h:.6g} at {near(B.f.point)} and {_val(t):.6g} at {near(F.point)}; it must be constant")
    curves, error = [], 0.0
    for B in laid.values():
        for e in B.f.edges:
            if e.index not in seen:
                c, r = _laid_edge(m, B, e, size)
                curves.append((e.vertices[0].index, e.vertices[1].index, c))
                error = max(error, r)
    loops = _loops(m, curves)
    try:
        blank = m.face(*loops).unify()
    except (ValueError, RuntimeError) as x:
        raise ValueError(f"unfold(): parts of the blank overlap or touch, so it cannot be made of one piece ({x})") from None
    exact = sum(B.f.area * (1 if B.bend is None else _val(B.bend) / _val(B.r)) for B in laid.values())
    if abs(blank.area / exact - 1) > 1e-6:
        raise ValueError(f"unfold(): parts of the blank overlap: it covers {blank.area:.6g}, and its parts have {exact:.6g} together")
    info, marks = [], []
    for g in bends:
        angle = sum((B.angle for B in g[1:]), g[0].angle)
        B = g[0]
        o = add(B.M, (B.bend * angle / 2, B.W))
        x = [_dot(_vsub(k(v.expr), B.M), B.D) for k in g for e in k.f.edges for v in e.vertices]
        line = m.line(*(add(o, (h, B.D)) for h in (min(x, key=_val), max(x, key=_val))))
        for k in g:                                                     # within the bend: beside it the line can meet its neighbour
            part = m.face(*_loops(m, [(e.vertices[0].index, e.vertices[1].index, _laid_edge(m, k, e, size)[0]) for e in k.f.edges]))
            if line.distance(part).value < 1e-9 * size:
                marks.append(line & part)
        y = [v.expr for k in marks[-1:] for v in k.vertices]
        ends = [f(y, key=lambda p: num(_vsub(p, o)) @ num(B.D)) for f in (min, max)]
        up = num(_vsub(B.c, B.a)) @ normal(B.f, num(B.a)) > 0           # the centre lies on the side to which this skin looks
        info.append(dict(angle=angle if up else -angle, radius=B.inner, allowance=B.bend * angle, start=ends[0], end=ends[1]))
    if marks:
        blank = blank.fragment(*marks)
        for e in blank.edges:
            for q in info:
                a, b = num(q["start"]), num(q["end"])
                w = (b - a) / np.linalg.norm(b - a)
                if e.type == "line" and all(np.linalg.norm(np.cross(x - a, w)) < 1e-7 * size and -1e-7 * size < (x - a) @ w < np.linalg.norm(b - a) + 1e-7 * size for x in (np.array(e.point_at(0)), np.array(e.point_at(1)))):
                    m._m.tag_edge(e.index, "bend")
    return blank._b, dict(bends=info, error=error)


def _loops(m, curves):
    """Closed wires, the longest first, from edges given by the numbers of their vertices and the curve."""
    loops = []
    while curves:
        a, b, c = curves.pop()
        row = [c]
        while b != a:
            k = next((k for k, q in enumerate(curves) if b in q[:2]), None)
            if k is None:
                raise ValueError("unfold(): the outline of the blank is not closed")
            p, q, c = curves.pop(k)
            b = q if p == b else p
            row.append(c)
        loops.append(m.wire(*row))
    return sorted(loops, key=lambda w: -np.linalg.norm(np.subtract(*w.bbox)))


def _off(x, o, z):
    return x - o - ((x - o) @ z) * z


def _frame_dir(n):
    from .api import _frame
    return _frame(n)[0]


def _laid_edge(m, B, e, size):
    """An edge of the outline in the blank, and its error."""
    x = [B(tuple(e.expr_at(f))) for f in (0, .5, 1)]
    if B.bend is None and e.type == "line":
        return m.line(x[0], x[2]), 0.0
    if B.bend is None and e.type == "circle":
        return m.arc3(*x), 0.0
    f = (0, .21, .5, .83, 1)
    p = [B(tuple(e.expr_at(q))) for q in f]
    v, g = _core.expr_rates(m._m, [c for q in p for c in q])
    v, g = np.array(v).reshape(5, 3), np.array(g).reshape(5, 3, -1)
    d = v[-1] - v[0]
    n = np.cross(num(B.D), num(B.W))
    n = np.cross(n, d) / (d @ d)
    k = (v - v[0]) @ d / (d @ d)
    if np.abs((v - v[0]) @ n).max() * np.linalg.norm(d) < 1e-10 * size:
        rate = np.einsum("ijp,j->ip", g - g[0] - k[:, None, None] * (g[-1] - g[0]), n) * np.linalg.norm(d)
        if np.abs(rate).max(initial=0) < 1e-8 * max(1, np.abs(g).max(initial=0)):       # straight for all values of the parameters
            return m.line(p[0], p[-1]), 0.0
    k = 32
    while True:
        c = m.spline([B(tuple(e.expr_at(i / k))) for i in range(k + 1)])
        r = max(float(np.linalg.norm(np.array(_nearest(c, num(B(tuple(e.expr_at((i + .5) / k))))))) ) for i in (0, 1, k // 3, k // 2, k - 1))
        if r < 1e-8 * size or k >= 256:
            return c, r
        k *= 2


def _nearest(c, x):
    return c.distances([tuple(x)]).value[0]
