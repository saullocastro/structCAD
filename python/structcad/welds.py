"""Weld seams as solids and as lines: the work behind :meth:`structcad.Shape.fillet_weld`, :meth:`structcad.Shape.butt_weld` and :meth:`structcad.Shape.weld_line`."""
import math
from itertools import combinations
import numpy as np
from . import _core
from .api import Edge, _cross, _dot, _frame, _unit, _val, _vsub, atan2, cos, sin, sqrt, tan
from .arguments import warn as _warn
from .features import _outward, circle
from .threads import _near

KINDS = {"I": "square", "V": "v", "HV": "bevel", "X": "v"}                # and the names of the symbols in structcad.drawing


def _num(v):
    return np.array([_val(c) for c in v], dtype=float)


def _on(p, *steps):
    """The point p moved by (distance, direction) pairs."""
    return tuple(c + sum(a * d[i] for a, d in steps) for i, c in enumerate(p))


def _middles(m, s, edges, what):
    """Points in the middle of the edges that are meant, or None for a rule, which is asked again on the joined parts."""
    return None if edges is None or callable(edges) else [Edge(m, i).midpoint for i in m._edges(s, edges)]


def _picked(edges, rule, points, size):
    """Those of the edges that a rule or points in their middles choose."""
    if points is None:
        return [e for e in edges if rule is None or rule(e)]
    P = np.array(points)
    return [e for e in edges if np.linalg.norm(P - e.midpoint, axis=1).min() < 1e-6 * size]


def _own_corner(parts, e, size):
    """Is the edge of the joined parts an inner corner of one part alone? Then an edge of that part, an inner one too, runs through its middle and one further point."""
    P = [np.array(e.point_at(f)) for f in (0.5, 0.31)]
    for s in parts:
        lo, hi = s.bbox
        if (P[0] < np.array(lo) - 1e-6 * size).any() or (P[0] > np.array(hi) + 1e-6 * size).any():
            continue
        if all(any(o.concave and _on_edge(o, x, size) for o in s.edges) for x in P):
            return True
    return False


def _on_edge(e, x, size):
    a, b = np.array(e.point_at(0.0)), np.array(e.point_at(1.0))
    if e.type == "line":
        d = b - a
        t = min(1.0, max(0.0, (x - a) @ d / (d @ d)))
        return np.linalg.norm(a + t * d - x) < 1e-6 * size
    lo, hi = 0.0, 1.0                                                     # the nearest point in smaller and smaller intervals
    for _ in range(12):
        t = np.linspace(lo, hi, 17)
        k = np.linalg.norm(np.array([e.point_at(q) for q in t]) - x, axis=1).argmin()
        lo, hi = t[max(k - 1, 0)], t[min(k + 1, 16)]
    return np.linalg.norm(np.array(e.point_at((lo + hi) / 2)) - x) < 1e-6 * size


def _normal(m, s, f, e):
    """Outward normal of a face at the middle of an edge, as an expression, or None if it turns along the edge against the face in a way that is not known."""
    if f.type == "plane":
        return _outward(s, f)
    kind, o, x, y, z, a, b = _core.surface_def(m._m, f.index)
    if kind != "cone" or _val(b) != 0:                                     # a cylinder is a cone without a slope
        return None
    d = _vsub(e.expr_at(0.5), o)
    h = _dot(d, z)
    n = _unit(_on(d, (-h, z)))
    r = np.array(f.point) - _num(o)
    return n if np.dot(f.normal, r - (r @ _num(z)) * _num(z)) > 0 else tuple(-c for c in n)


def _half(m, s, e, what):
    """Cosine of half the angle in air between the two faces at a concave edge: the throat over the leg."""
    n = [_normal(m, s, f, e) for f in e.faces]
    steady = e.type == "line" or all(f.type == "plane" for f in e.faces)
    if not steady and None not in n:                                      # around a tube the angle stays only if the plate is square to it
        c, r, z = _circle(e)
        steady = c is not None and any(f.type == "plane" and np.linalg.norm(np.cross(_num(_outward(s, f)), _num(_unit(z)))) < 1e-9 for f in e.faces)
    if None in n or not steady:
        raise ValueError(f"{what}(): the angle between the faces changes along the edge at {_near(e.midpoint)}, and so does the throat: give leg instead")
    return sqrt((1 - _dot(*n)) / 2)


def _speeds(m, x):
    """Derivatives of a positive expression."""
    return () if getattr(x, "is_constant", True) else tuple(np.round(m.line((0, 0, 0), (x, 0, 0)).measure()["d_measure"], 9))


def _circle(e):
    if e.type == "line":
        return None, None, None
    try:
        return circle(e)
    except ValueError:
        return None, None, None


class Run:
    """A line or a circle along which a seam goes, from one edge or from the parts of one circle."""

    def __init__(self, e):
        self.edges = [e]
        self.c, self.r, self.z = _circle(e)
        self.straight = e.type == "line"
        self.known = self.straight or self.c is not None
        if self.c is not None:
            self.z = _unit(self.z)
        if self.straight:
            self._line(e.expr_at(0), e.expr_at(1))
        elif self.known:
            self._arc()

    def _line(self, p, q):
        self.p, self.q = p, q
        d = _vsub(q, p)
        self.length = sqrt(_dot(d, d))
        self.d = tuple(c / self.length for c in d)

    def goes_on(self, m, o):
        """Takes a line that continues this one, as where the edge of a plate goes on behind a butt weld, for all values of the parameters."""
        if not (self.straight and o.straight):
            return False
        L = _val(self.length) + _val(o.length)
        for a, b in ((self.p, self.q), (self.q, self.p)):
            for c, d in ((o.p, o.q), (o.q, o.p)):
                w = [x / L**2 for x in _cross(_vsub(b, a), _vsub(d, a))]
                if np.linalg.norm(_num(b) - _num(c)) < 1e-9 * L and np.dot(_num(b) - _num(a), _num(d) - _num(c)) > 0 and all(abs(_val(x)) < 1e-9 and not np.any(_speeds(m, 1 + x)) for x in w):
                    self._line(*((a, d) if a is self.p else (d, a)))
                    self.edges += o.edges
                    return True
        return False

    def _arc(self):
        """Start and turn of the arc; two or more edges that close the circle are a full turn."""
        e = self.edges[0]
        self.x = _unit(_vsub(e.expr_at(0), self.c))
        self.y = _cross(self.z, self.x)
        turn = 0.0
        for q in self.edges:                                              # the normal of circle() goes round as the edge does
            a, b = _vsub(q.expr_at(0), self.c), _vsub(q.expr_at(1), self.c)
            z = self.z if np.dot(np.cross(_num(a), _vsub(q.point_at(1e-3), q.point_at(0))), _num(self.z)) > 0 else tuple(-c for c in self.z)
            t = atan2(_dot(_cross(a, b), z), _dot(a, b))
            turn = turn + (t if _val(t) > 1e-9 else t + 2 * math.pi)
        self.full = abs(_val(turn) - 2 * math.pi) < 1e-6
        self.turn = 2 * math.pi if self.full else turn
        self.length = self.r * self.turn

    def joins(self, o):
        if self.c is None or o.c is None:
            return False
        R = _val(self.r)
        return np.linalg.norm(_num(self.c) - _num(o.c)) < 1e-6 * R and abs(R - _val(o.r)) < 1e-6 * R and np.linalg.norm(np.cross(_num(self.z), _num(o.z))) < 1e-6

    def pieces(self, length, pitch, at, what):
        """Starts and ends of the pieces along the run: as many as fit, in the middle or with one beside `at`."""
        L, l = _val(self.length), _val(length)
        full = not self.straight and self.full
        if l > L * (1 + 1e-9) or full and l > L * (1 - 1e-9):
            raise ValueError(f"{what}(): a piece of {l:.6g} is longer than the edge at {_near(self.edges[0].midpoint)}, which has {L:.6g}; leave length out for a seam from end to end, or choose other edges")
        if pitch is None:
            n, pitch = 1, 0.0
        elif _val(pitch) <= l:
            raise ValueError(f"{what}(): the pitch {_val(pitch):.6g}, from the middle of a piece to that of the next one, must be larger than the length {l:.6g} of a piece")
        elif full:
            n = max(int(L / _val(pitch) + 1e-9), 1)
            pitch = self.length / n                                       # all round in equal steps, not smaller than the pitch given
        elif at is None:
            n = int((L - l) / _val(pitch) + 1e-9) + 1
        if at is None:
            mid = self.length / 2 if not full else length / 2
            first = mid if full else mid - (n - 1) * pitch / 2
        else:
            first = self._place(at)
            if not full:
                a, b = _val(first) - l / 2, L - _val(first) - l / 2
                if min(a, b) < -1e-9 * L:
                    raise ValueError(f"{what}(): the piece at {_near(_num(at))} goes past the end of the edge at {_near(self.edges[0].midpoint)}")
                if _val(pitch) == 0:
                    n = 1
                else:
                    back = int(a / _val(pitch) + 1e-9)
                    n, first = back + int(b / _val(pitch) + 1e-9) + 1, first - back * pitch
        return [(first + k * pitch - length / 2, first + k * pitch + length / 2) for k in range(n)]

    def _place(self, at):
        d = _vsub(at, self.p if self.straight else self.c)
        if self.straight:
            return _dot(d, self.d)
        a = atan2(_dot(d, self.y), _dot(d, self.x))
        return self.r * (a if _val(a) > -1e-9 else a + 2 * math.pi)

    def point(self, t):
        if self.straight:
            return _on(self.p, (t, self.d))
        a = t / self.r
        return _on(self.c, (self.r * cos(a), self.x), (self.r * sin(a), self.y))

    def window(self, m, a, b, half):
        """The room round the run from a to b, `half` wide on each side."""
        if self.straight:
            u, v, _ = _frame(self.d)
            p = _on(self.p, (a, self.d))
            return m.polygon([_on(p, (i * half, u), (j * half, v)) for i, j in ((-1, -1), (1, -1), (1, 1), (-1, 1))]).extrude(tuple((b - a) * c for c in self.d))
        p, o = self.point(a), self.c
        u = tuple(c / self.r for c in _vsub(p, o))
        lo, hi = (0.0 if _val(half) >= _val(self.r) else self.r - half), self.r + half
        return m.polygon([_on(o, (q, u), (h, self.z)) for q, h in ((lo, -half), (hi, -half), (hi, half), (lo, half))]).revolve((b - a) / self.r, self.z, o)

    def line(self, m, a, b):
        return m.line(self.point(a), self.point(b)) if self.straight else m.arc3(self.point(a), self.point((a + b) / 2), self.point(b))


def _runs(m, edges):
    out = []
    for r in map(Run, edges):
        one = next((q for q in out if q.joins(r)), None)
        if one is None:
            out.append(r)
        else:
            one.edges.append(r.edges[0])
    for r in out:
        if len(r.edges) > 1:
            r._arc()
    done = []
    for r in out:
        while (one := next((q for q in done if r.goes_on(m, q)), None)) is not None:
            done.remove(one)
        done.append(r)
    return done


def _known(runs, what):
    for r in runs:
        if not r.known:
            raise ValueError(f"{what}(): pieces with a length are possible on straight edges and circles, and the edge at {_near(r.edges[0].midpoint)} is neither; leave length out for a seam from end to end")


def _total(runs, cuts):
    """Length of all pieces, and their number."""
    if cuts is None:
        return sum((r.length if r.known else r.edges[0].length for r in runs), 0.0), len(runs)
    return sum((b - a for q in cuts for a, b in q), 0.0), sum(map(len, cuts))


def _text(x):
    return f"{_val(x):.6g}"


def _record(kind, runs, cuts, length, pitch, throat, leg, of):
    """What a check of the seam needs, and the arguments of the symbol in a drawing."""
    total, n = _total(runs, cuts)
    size = "" if throat is None and leg is None else "a" + _text(throat) if of == "throat" else "z" + _text(leg)
    many = n / max(len(runs), 1)
    text = "" if cuts is None else f"{_text(length)}" if pitch is None else f"{many:.4g}x{_text(length)}({_text(pitch - length)})"
    return dict(kind=kind, throat=throat, leg=leg, length=total, pieces=n, area=None if throat is None else throat * total, symbol=dict(kind=KINDS.get(kind, kind), size=size, length=text))


def _away(a, b):
    """Direction in the face with the normal a, square to its edge with the face of the normal b, away from this edge in an inner corner."""
    return _unit(_on(b, (-_dot(a, b), a)))


def _prisms(m, s, r, z, cuts, size):
    """Beads with square ends along a straight run between plane faces, or None if it is no such run. cuts: starts and ends."""
    if not r.straight or any(f.type != "plane" for e in r.edges for f in e.faces):
        return None
    sides = []                                                            # the faces on both sides, one or more along the run
    for f in (f for e in r.edges for f in e.faces):
        q = next((q for q in sides if np.dot(q[0].normal, f.normal) > 1 - 1e-9), None)
        q.append(f) if q else sides.append([f])
    if len(sides) != 2:
        return None
    n = [_outward(s, q[0]) for q in sides]
    ways, out = (_away(*n), _away(*n[::-1])), []
    for a, b in cuts:
        p, along = r.point(a), tuple((b - a) * c for c in r.d)
        for q, w in zip(sides, ways):
            leg = m.polygon([p, _on(p, (z, w)), _on(p, (z, w), (1, along)), _on(p, (1, along))])
            if abs(leg.common(s.sheet(q)).area - leg.area) > 1e-9 * size**2:
                raise ValueError(f"fillet_weld(): the leg {_val(z):.6g} of the seam at {_near(r.edges[0].midpoint)} is too large for the face beside it")
        out.append(m.polygon([p, *(_on(p, (z, w)) for w in ways)]).extrude(along))
    return out


def _corners(m, s, groups, size):
    """Between beads of different legs that end at the same outer corner of a web: what the prisms of both, made longer, have in common. A bead by itself ends at the face of the web."""
    ends = {}
    for k, (z, sel) in enumerate(groups):
        for e in sel:
            for t in (0, 1):
                x = np.array(e.point_at(t))
                key = next((q for q in ends if np.linalg.norm(np.subtract(q, x)) < 1e-7 * size), tuple(x))
                ends.setdefault(key, []).append((k, z, e, t))
    out = []
    for x, q in ends.items():
        if len(q) != 2 or q[0][0] == q[1][0]:
            continue
        (_, z1, e1, t), (_, z2, e2, _) = q
        wall = next((f for f in e1.faces if f in e2.faces), None)
        if wall is None:
            continue
        webs = [next(f for f in e.faces if f != wall) for e in (e1, e2)]
        third = next((e for e in s.edges if webs[0] in e.faces and webs[1] in e.faces and min(np.linalg.norm(np.subtract(e.point_at(i), x)) for i in (0, 1)) < 1e-6 * size), None)
        if third is None or not third.convex:                             # in an inner corner the beads run into each other
            continue
        if any(e.type != "line" for e in (e1, e2)) or any(f.type != "plane" for f in (wall, *webs)):
            raise ValueError(f"fillet_weld(): at the corner {_near(x)} beads of different legs meet on faces that are not plane, and there is no mitre for them: give the leg instead of the throat")
        v, n = e1.expr_at(t), [_outward(s, f) for f in (wall, *webs)]
        toes = [(_on(v, (z, _away(n[0], b))), _on(v, (z, _away(b, n[0])))) for z, b in ((z1, n[1]), (z2, n[2]))]
        # the corners of the piece, to know how long the prisms must be and whether there is room for it: five planes n x <= c
        planes = [(-_num(a), -_num(a) @ x) for a in n]
        for (a, b), w in zip(toes, n[1:]):
            c = np.cross(_num(b) - _num(a), np.cross(_num(n[0]), _num(w)))
            c *= np.sign(c @ (_num(a) - x)) / np.linalg.norm(c)
            planes.append((c, c @ _num(a)))
        N, C = (np.array(q) for q in zip(*planes))
        points = []
        for i, j, k in combinations(range(5), 3):
            if abs(np.linalg.det(N[[i, j, k]])) > 1e-9:
                y = np.linalg.solve(N[[i, j, k]], C[[i, j, k]])
                if (N @ y - C).max() < 1e-9 * size:
                    points.append((y, i == 0))
        reach = 2 * max(np.linalg.norm(y - x) for y, _ in points)
        if any(on and np.linalg.norm(np.subtract(m.point(tuple(y)).distance(s.sheet([wall])).value, 0)) > 1e-7 * size for y, on in points):
            raise ValueError(f"fillet_weld(): the mitre of the beads at the corner {_near(x)} does not fit on the face beside it")
        one, two = (m.polygon([_on(v, (-reach, d)), _on(a, (-reach, d)), _on(b, (-reach, d))]).extrude(tuple(2 * reach * c for c in d))
                    for (a, b), d in ((toes[0], _unit(_cross(n[0], n[1]))), (toes[1], _unit(_cross(n[0], n[2])))))
        out.append(one.common(two))
    return out


def fillet_weld(m, s, edges, leg, throat, length, pitch, at):
    what, parts = "fillet_weld", s.solids
    if not parts:
        raise ValueError("fillet_weld(): the shape has no solids; for a model of sheets use weld_line()")
    points = _middles(m, s, edges, what)
    whole = m.fuse(parts) if len(parts) > 1 else s
    size = np.linalg.norm(np.subtract(*whole.bbox))
    found = _picked(whole.edges, edges, points, size)
    if points is not None:                                                # an edge at which a further part ends is divided in the joined parts: all pieces of it are meant
        have = np.array([e.midpoint for e in found]).reshape(-1, 3)
        rest = [i for i, p in zip(m._edges(s, edges), points) if not len(have) or np.linalg.norm(have - p, axis=1).min() > 1e-6 * size]
        for i in rest:
            old = Edge(m, i)
            pieces = [e for e in whole.edges if e not in found and _on_edge(old, np.array(e.midpoint), size)]
            if not pieces:
                _warn(f"fillet_weld(): the selected edge at {_near(old.midpoint)} is no edge of the joined parts and gets no seam")
            found += pieces
    inner = [e for e in found if e.concave]
    sel = [e for e in inner if not _own_corner(parts, e, size)]           # the inner corner of a tube or an angle joins nothing
    if inner and not sel:
        raise ValueError(f"fillet_weld(): every inner corner that is selected, such as the one at {_near(inner[0].midpoint)}, lies within one part, and a seam joins two. "
                         "Keep the parts together with collect() or fragment(), not with a union")
    if isinstance(edges, (list, tuple)) and (rest := [e for e in found if e not in sel]) and sel:
        _warn(f"fillet_weld(): {len(rest)} of the selected edges, such as the one at {_near(rest[0].midpoint)}, are no inner corners between two parts and get no seam")
    if not sel:
        raise ValueError("fillet_weld(): none of the edges is an inner corner between two faces: " + (f"{len(found)} edges are selected, all of them outer or flat ones" if found else "no edges are selected")
                         + ". Parts that do not touch have no such edge")
    groups = [(leg, sel)]
    if throat is not None:                                                # edges with the same angle in one group: their beads meet in mitres
        groups = {}
        for e in sel:
            c = _half(m, whole, e, what)
            key = round(_val(c), 9), _speeds(m, c)   # two angles may be equal only at the current values
            groups.setdefault(key, (throat / c, []))[1].append(e)
        groups = list(groups.values())
    runs = _runs(m, sel)
    cuts = None
    if length is not None:
        _known(runs, what)
        cuts = [r.pieces(length, pitch, at if at is None or len(runs) == 1 else _beside(at, r, runs), what) for r in runs]
    beads = []
    if cuts is None:
        for z, q in groups:
            try:
                beads.append(whole.chamfer(z, q).cut(whole))
            except (ValueError, RuntimeError):                            # a chamfer cannot end where a wide plate ends on a narrow one, a seam can: single seams with square ends
                lines = _runs(m, q)
                ends = np.array([_num(x) for r in lines if r.straight for x in (r.p, r.q)])
                alone = len(ends) == 2 * len(lines) and all(np.linalg.norm(ends[i + 1:] - x, axis=1).min(initial=size) > 1e-6 * size for i, x in enumerate(ends))
                own = [_prisms(m, whole, r, z, [(0.0, r.length)], size) for r in lines] if alone else [None]
                if None in own:
                    raise
                beads += sum(own, [])
        beads += _corners(m, whole, groups, size) if len(groups) > 1 else []
    else:
        for r, q in zip(runs, cuts):
            z = next(z for z, g in groups if r.edges[0] in g)
            own = _prisms(m, whole, r, z, q, size)
            beads += own if own is not None else [whole.chamfer(z, r.edges).cut(whole).common(m.fuse([r.window(m, a, b, 2 * z) for a, b in q]))]
    bead = (beads[0] if len(beads) == 1 else m.fuse(beads)).tag("weld")
    known = leg is not None
    if known:
        try:
            c = [_half(m, whole, e, what) for e in sel]
            throat = leg * c[0] if max(map(_val, c)) - min(map(_val, c)) < 1e-9 else None
        except ValueError:
            throat = None
    else:
        leg = groups[0][0] if len(groups) == 1 else None
    out = m.fragment([*parts, bead])
    if abs(out.volume - s.volume - bead.volume) > 1e-7 * out.volume:
        raise ValueError(f"fillet_weld(): the seam at {_near(bead.faces[0].point)} runs into another part of the shape")
    return out._b, {"welds": s.info.get("welds", []) + [_record("fillet", runs, cuts, length, pitch, throat, leg, "leg" if known else "throat")]}


def _beside(at, r, runs):
    """`at` for the run beside it and those parallel to that one, None for the others."""
    def off(q):
        x = _num(at) - (_num(q.p) if q.straight else _num(q.c))
        if q.straight:
            return np.linalg.norm(np.cross(x, _num(q.d)))
        h = x @ _num(q.z)
        return math.hypot(h, np.linalg.norm(x - h * _num(q.z)) - _val(q.r))
    o = min(runs, key=off)
    return at if r.straight and o.straight and np.linalg.norm(np.cross(_num(r.d), _num(o.d))) < 1e-9 or not r.straight and not o.straight and np.linalg.norm(np.cross(_num(r.z), _num(o.z))) < 1e-9 else None


def weld_line(m, s, edges, leg, throat, length, pitch, at):
    what = "weld_line"
    points = _middles(m, s, edges, what)
    sel = _picked(s.edges, edges, points, np.linalg.norm(np.subtract(*s.bbox)))
    if not sel:
        raise ValueError("weld_line(): no edges are selected")
    given = "leg" if throat is None else "throat"
    if throat is None:
        throat = leg / math.sqrt(2)                                       # sheets at a right angle
    elif leg is None:
        leg = throat * math.sqrt(2)
    runs = _runs(m, sel)
    if length is None:
        body, cuts = _core.Body.of([], [e.index for e in sel], []), None
        out = m.collect([type(s)(m, body)])
    else:
        _known(runs, what)
        cuts = [r.pieces(length, pitch, at if at is None or len(runs) == 1 else _beside(at, r, runs), what) for r in runs]
        out = m.collect([r.line(m, a, b) for r, q in zip(runs, cuts) for a, b in q])
    return out.tag("weld")._b, {"welds": [_record("fillet", runs, cuts, length, pitch, throat, leg, given)]}


class Butt:
    """The end face of a part at an edge, the end face of another part opposite to it, and the plate between: thickness, gap and directions."""

    def __init__(self, m, parts, point, size, what):
        self.why = "no plane end faces of two parts lie opposite to each other there"
        self.ok = False
        for i, a in enumerate(parts):
            for e in a.edges:
                if np.linalg.norm(np.subtract(e.midpoint, point)) > 1e-6 * size:
                    continue
                for f in e.faces:
                    if f.type == "plane" and self._try(m, parts, i, a, e, f, size):
                        return

    def _try(self, m, parts, i, a, e, f, size):
        n, tol = _outward(a, f), 1e-6 * size
        N = _num(n)
        run = Run(e)
        if not run.known:
            self.why = "the edge is neither straight nor a circle"
            return False
        far = self._across(f, run, tol)
        if far is None:
            self.why = "the end face is no rectangle and no ring"
            return False
        p, q = e.expr_at(0.5), far.expr_at(0.5)
        if run.straight:
            t = _vsub(q, p)
            t = _on(t, (-_dot(t, run.d), run.d))
            T = sqrt(_dot(t, t))
            t = tuple(c / T for c in t)
        else:
            r2 = Run(far).r
            s = 1 if _val(r2) > _val(run.r) else -1
            T, t = (r2 - run.r) * s, tuple(s * c for c in _unit(_vsub(p, run.c)))
        near = math.inf                                                       # a short part can have the end of another one behind it: the nearest end is meant
        for j, b in enumerate(parts):
            if j == i:
                continue
            for g in b.faces:
                if g.type != "plane":
                    continue
                k = _num(_outward(b, g))
                G = _dot(_vsub(g.edges[0].expr_at(0), p), n)
                if np.linalg.norm(k + N) > 1e-9 or not -tol < _val(G) < min(2 * _val(T), near):
                    continue
                mids = np.array([h.midpoint for h in g.edges])
                if all(np.linalg.norm(mids - (np.array(h.midpoint) + _val(G) * N), axis=1).min() < tol for h in f.edges):
                    self.ok, self.i, self.j, self.e, self.f, self.n, self.t, self.T, self.gap, self.run = True, i, j, e, f, n, t, T, G if _val(G) > tol else 0.0, run
                    near = _val(G)
                    continue
                self.why = "the end faces of the two parts are not equal; cut the thicker or longer one to the size of the other first"
        return self.ok

    @staticmethod
    def _across(f, run, tol):
        """The edge on the other side of the thickness."""
        if run.straight:
            D = _num(run.d)
            r = [h for h in f.edges if h != run.edges[0] and h.type == "line" and np.linalg.norm(np.cross(D, h.tangent)) < 1e-9]
            return r[0] if len(r) == 1 and len(f.edges) == 4 and abs(r[0].length * abs(np.linalg.norm(np.cross(np.subtract(r[0].midpoint, run.edges[0].midpoint), D))) - f.area) < 1e-9 * f.area else None
        for h in f.edges:
            c, r, _ = _circle(h)
            if c is None or np.linalg.norm(_num(c) - _num(run.c)) > tol:
                return None
        return next((h for h in f.edges if abs(_val(_circle(h)[1]) - _val(run.r)) > tol), None)


def _section(kind, T, g, c, angle, wide):
    """Outline of the seam: distance from the uncut side of the gap or from its middle, and depth from the outer side. Two of them if the halves of an X only touch."""
    if kind == "I":
        return [[(-g / 2, 0.0), (g / 2, 0.0), (g / 2, T), (-g / 2, T)]]
    open_ = _val(g) > 0
    h = T - c if kind != "X" else (T - c) / 2
    w = h * (tan(angle) if kind == "HV" else tan(angle / 2))
    l, r = (-g, 0.0) if kind == "HV" else (-g / 2, g / 2)
    top = [(l - w, 0.0), (r + (0.0 if kind == "HV" else w), 0.0)]
    neck = [(r, h), (l, h)] if open_ and kind != "HV" else [(l, h)]
    if kind == "X":
        if not open_:
            return [top + neck, [(x, T - y) for x, y in top + neck][::-1]]
        return [top + [(r, h), *([(r, h + c)] if wide else []), (r + w, T), (l - w, T), *([(l, h + c)] if wide else []), (l, h)]]
    return [top + ([(r, T), (l, T)] + ([(l, h)] if wide else []) if open_ and kind == "HV" else [(r, h), (r, T), (l, T), (l, h)] if open_ and wide else neck)]


def butt_weld(m, s, edges, kind, angle, gap, root, towards):
    what, parts = "butt_weld", s.solids
    if len(parts) < 2:
        raise ValueError("butt_weld(): two solids whose ends are opposite to each other are needed: keep the parts apart with collect() or fragment(), a union has no joint any more")
    size = np.linalg.norm(np.subtract(*s.bbox))
    points = _middles(m, s, edges, what) or [e.midpoint for e in s.edges if edges is None or edges(e)]
    if not points:
        raise ValueError("butt_weld(): no edges are selected")
    joints, seams = [], []
    for x in points:
        b = Butt(m, parts, x, size, what)
        if not b.ok:
            raise ValueError(f"butt_weld(): there is no butt joint at the edge at {_near(x)}: {b.why}")
        q = _num(b.e.midpoint) + _val(b.gap) / 2 * _num(b.n)
        if not any(np.linalg.norm(q - p) < 1e-6 * size or c is not None and b.run.c is not None and b.run.joins(c) for p, c in joints):      # the two parts of a circle, and the edges of both plates
            joints.append((q, b.run if not b.run.straight else None))
            seams.append(b)
    tools, area, length = [], 0.0, 0.0
    for b in seams:
        g = b.gap if gap is None else gap
        if _val(g) < _val(b.gap) - 1e-9 * size:
            raise ValueError(f"butt_weld(): the parts are {_val(b.gap):.6g} apart, more than the gap {_val(g):.6g} at the root; leave gap out to take the distance of the parts")
        if _val(root) >= _val(b.T) * (1 - 1e-9):
            raise ValueError(f"butt_weld(): the root face {_val(root):.6g} is not smaller than the thickness {_val(b.T):.6g}")
        if kind == "I" and _val(g) <= 0:
            raise ValueError("butt_weld(): a seam of the kind I fills a gap: leave one between the parts or give gap")
        n, shift = b.n, b.gap / 2
        if kind == "HV":
            d = _num(towards) @ _num(n)
            if abs(d) < 1e-6 * np.linalg.norm(_num(towards)):
                raise ValueError("butt_weld(): towards must point from the joint to the part with the bevel, not along the joint")
            n, shift = (tuple(-c for c in n), 0.0) if d > 0 else (n, b.gap)           # the outline has the bevel on its negative side; the origin is the face that stays
        r = b.run
        seam = []
        for q in _section(kind, b.T, g, root, angle, _val(root) > 0):
            at = lambda o: [_on(o, (x if n is b.n else x, n), (shift if n is b.n else 0.0, b.n), (y, b.t)) for x, y in q]
            if r.straight:
                tool = m.polygon(at(r.p)).extrude(tuple(r.length * c for c in r.d))
            else:
                tool = m.polygon(at(r.edges[0].expr_at(0.5))).revolve(axis=r.z, origin=r.c)
            seam.append(tool.tag("weld"))
        for k, p in enumerate(parts):
            for q in seam if k not in (b.i, b.j) else ():
                if (hit := p & q).solids and hit.volume > 1e-9 * q.volume:
                    raise ValueError(f"butt_weld(): the seam at {_near(b.e.midpoint)} would cut another part at {_near(hit.faces[0].point)}")
        parts[b.i], parts[b.j] = parts[b.i].cut(*seam), parts[b.j].cut(*seam)
        tools += seam
        a = b.T if _val(g) > 0 or _val(root) == 0 else b.T - root
        out = 1 if r.straight or _val(_dot(b.t, _vsub(b.e.expr_at(0.5), r.c))) > 0 else -1
        l = r.length if r.straight else 2 * math.pi * (r.r + out * (b.T if kind == "X" else a) / 2)
        area, length = area + a * l, length + l
    if not all(p.solids for p in parts):
        raise ValueError("butt_weld(): the seam is wider than one of the parts is long")
    out = m.fragment([*parts, *tools])
    rec = dict(kind=kind, throat=area / length, leg=None, length=length, pieces=len(seams), area=area, symbol=dict(kind=KINDS[kind], size="", length="", **({"other": "v"} if kind == "X" else {})))
    return out._b, {"welds": s.info.get("welds", []) + [rec]}
