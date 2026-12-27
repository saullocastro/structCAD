"""Fillets with a radius larger than the face beside the edge: the ball rolls on one face and on the far edge of the other.

Used by :meth:`structcad.api.Shape.fillet` after the ordinary blends have failed. If the contact line of the ball would lie beyond a face of height h, and the edge at
its far side bends away from the ball, the ball touches this edge instead of the face, and the contact line stays on it. The face disappears. The blend is an exact cylinder
or torus of the radius r; it is tangent to the other face and meets the face beyond the edge at an angle. In the plane across the edge, with b along the face that is
touched and n across it, the far edge at (q_b, q_n) and the centre of the ball at (c, r):

    (c - q_b)^2 + (r - q_n)^2 = r^2

The space between the edge and the ball is added (inner edges) or cut away (outer edges) by a Boolean. A place where the ball would touch anything else is refused.

If the far edge bends towards the ball, as at a chamfer, the ball rolls over the narrow face onto the next one (`swallow`).
"""
import numpy as np
from ._core import asin, sqrt
from .near import check


def _v(x):
    return np.array([float(getattr(q, "value", q)) for q in x])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _add(a, b, k=1.0):
    return tuple(x + k * y for x, y in zip(a, b))


def _unit(a):
    d = sqrt(_dot(a, a))
    return tuple(x / d for x in a)


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _shift(p, d):
    return tuple(x - y for x, y in zip(p, d))


class Frame:
    """Coordinates in the plane across a straight edge, or in the half plane through the axis of a circle: the edge is a point there, with all edges parallel to it."""

    def __init__(self, e):
        self.o, self.round = e.expr_at(0.0), e.type == "circle"
        if self.round:
            p, q = e.expr_at(0.3), e.expr_at(0.6)
            u, v = _shift(p, self.o), _shift(q, self.o)
            n = _cross(u, v)
            k = 1.0 / (2.0 * _dot(n, n))                    # centre of the circle through three points
            w = _add(tuple(x * _dot(u, u) for x in _cross(v, n)), tuple(x * _dot(v, v) for x in _cross(n, u)))
            self.c, self.t = tuple(x + k * y for x, y in zip(self.o, w)), _unit(n)
            self.x = _unit(_shift(self.o, self.c))
            self.y = self.t
        else:
            self.c, self.t = self.o, _unit(_shift(e.expr_at(1.0), self.o))
            self.x = self.y = None

    def axes(self, p):
        """For a straight edge: the first axis points to the point p."""
        d = _shift(p, self.o)
        self.x = _unit(_add(d, self.t, -_dot(d, self.t)))
        self.y = _cross(self.t, self.x)

    def flat(self, p):
        d = _shift(p, self.c)
        if not self.round:
            return _dot(d, self.x), _dot(d, self.y)
        z = _dot(d, self.t)
        d = _add(d, self.t, -z)
        return sqrt(_dot(d, d)), z

    def space(self, q):
        return tuple(c + q[0] * x + q[1] * y for c, x, y in zip(self.c, self.x, self.y))

    def same(self, e, tol):
        """The place of an edge parallel to this one (a circle about the same axis), else None."""
        if e.type != ("circle" if self.round else "line"):
            return None
        P = np.array([_v(self.flat(e.point_at(t))) for t in (0.0, 0.31, 0.62, 1.0)])
        return P[0] if np.abs(P - P[0]).max() < tol else None

    def range(self, e):
        """The part of a straight edge along this one."""
        c, t = _v(self.c), _v(self.t)
        return sorted(float((np.asarray(e.point_at(k)) - c) @ t) for k in (0.0, 1.0))


def one_edge(edges):
    """Are these the pieces of one straight edge or of one circle?"""
    if edges[0].type not in ("line", "circle"):
        return False
    F, size = Frame(edges[0]), 1e-7 * sum(e.length for e in edges)
    if not F.round:
        t = _v(F.t)
        return all(e.type == "line" and np.linalg.norm(np.cross(np.asarray(e.point_at(k)) - _v(F.o), t)) < size for e in edges for k in (0.0, 1.0))
    P = [F.same(e, size) for e in edges]
    return all(p is not None and np.abs(p - P[0]).max() < size for p in P)


def _full(edges):
    return sum(e.length for e in edges)


def _wedge(s, group, r, tol):
    """The space between one edge (all arcs of a full circle) and the ball, and what is to be done with it; None if the edge is no such case. Raises ValueError with the reason."""
    M, e = s.model, group[0]
    faces = e.faces
    if len(faces) != 2 or e.type not in ("line", "circle"):
        return None
    F = Frame(e)
    if F.round and abs(_full(group) - 2 * np.pi * _v(F.flat(F.o))[0]) > 10 * tol:
        return None
    if not F.round:
        a = next((q for g in faces[0].edges for q in (g.expr_at(0.0), g.expr_at(1.0)) if np.linalg.norm(np.cross(_v(_shift(q, F.o)), _v(F.t))) > 100 * tol), None)
        if a is None:
            return None
        F.axes(a)
    O, R, side = F.flat(F.o), float(_v([r])[0]), []
    o = _v(O)
    mine = {g.index for g in group}
    for f in faces:                                                     # direction of the face away from the edge, and the nearest edge parallel to it
        if f.type not in (("plane", "cylinder", "cone") if F.round else ("plane",)):
            return None
        P = [q for g in f.edges if g.index not in mine for q in (g.expr_at(0.0), g.expr_at(1.0))]
        far = max(P, key=lambda q: np.linalg.norm(_v(F.flat(q)) - o), default=None)
        if far is None:
            return None
        d = _shift((*F.flat(far), 0.0), (*O, 0.0))[:2]
        k = sqrt(d[0] * d[0] + d[1] * d[1])
        if not _v([k])[0] > 100 * tol:
            return None
        rows = {}
        for g in f.edges:
            q = None if g.index in mine else F.same(g, tol)
            if q is not None:
                rows.setdefault(round(float(np.linalg.norm(q - o)) / (10 * tol)), []).append(g)
        side.append((f, (d[0] / k, d[1] / k), rows))
    for q in group[1:]:                                                 # the other arcs of the circle: their faces are pieces of the same two surfaces
        for f in q.faces:
            if any(f.index == h.index for h in faces):
                continue
            P = max((_v(F.flat(g.point_at(t))) - o for g in f.edges for t in (0.0, 1.0)), key=np.linalg.norm)
            rows = max(side, key=lambda h: _v(h[1]) @ P)[2]
            for g in f.edges:
                z = None if g.index in mine else F.same(g, tol)
                if z is not None and g.index not in {i.index for h in rows.values() for i in h}:
                    rows.setdefault(round(float(np.linalg.norm(z - o)) / (10 * tol)), []).append(g)
    u, v = (_v(q[1]) for q in side)
    half = np.arccos(np.clip(u @ v, -1, 1)) / 2
    if not 1e-3 < half < np.pi / 2 - 1e-3:
        return None
    reach, on = R / np.tan(half), []
    for f, d, rows in side:                                             # the far edge inside of the reach of the ball
        near = [(k * 10 * tol, g) for k, g in sorted(rows.items()) if 10 * tol < k * 10 * tol < reach - 10 * tol]
        on.append(near[0][1] if near else None)
    if on == [None, None]:
        return None
    for q in on:
        if q is None:
            continue
        a, b = (sorted(F.range(g) for g in q), F.range(e)) if not F.round else (None, None)
        if F.round and abs(_full(q) - 2 * np.pi * _v(F.flat(q[0].expr_at(0.0)))[0]) > 10 * tol:
            return None
        if not F.round and not (len(a) == 1 and a[0][0] < b[0] + 10 * tol and a[0][1] > b[1] - 10 * tol):
            return None                                                 # it is only beside a part of the edge
    if None in on:
        i = on.index(None)
        b, w = side[i][1], side[1 - i][1]
        k = w[0] * b[0] + w[1] * b[1]
        n = (w[0] - k * b[0], w[1] - k * b[1])
        l = sqrt(n[0] * n[0] + n[1] * n[1])
        n = (n[0] / l, n[1] / l)
        Q = F.flat(on[1 - i][0].expr_at(0.0))
        d = (Q[0] - O[0], Q[1] - O[1])
        qb, qn = d[0] * b[0] + d[1] * b[1], d[0] * n[0] + d[1] * n[1]
        c = qb + sqrt(r * r - (r - qn) * (r - qn))
        C = (O[0] + c * b[0] + r * n[0], O[1] + c * b[1] + r * n[1])
        T = (O[0] + c * b[0], O[1] + c * b[1])                          # contact with the face
        if any(np.linalg.norm(_v(F.flat(g.expr_at(0.0))) - o) < _v([c])[0] - 10 * tol for g in side[i][0].edges if g.index not in mine and F.same(g, tol) is not None):
            return None
    else:
        T, Q = (F.flat(q[0].expr_at(0.0)) for q in on)
        d = (Q[0] - T[0], Q[1] - T[1])
        l = d[0] * d[0] + d[1] * d[1]
        if not _v([l])[0] < 3.9 * R * R:
            return None
        h = sqrt(r * r / l - 0.25)
        n = (-d[1] * h, d[0] * h)
        k = 1.0 if _v(n) @ ((_v(T) + _v(Q)) / 2 - o) > 0 else -1.0
        C = (0.5 * (T[0] + Q[0]) + k * n[0], 0.5 * (T[1] + Q[1]) + k * n[1])
    if F.round and min(_v(p)[0] for p in (O, T, Q)) < 10 * tol:
        return None
    # the outline of the wedge; the arc goes from Q to T
    x = tuple((a - b) / r for a, b in zip(F.space(Q), F.space(C)))
    y = tuple((a - b) / r for a, b in zip(F.space(T), F.space(C)))
    d = _shift(y, x)
    if not _v([_dot(d, d)])[0] < 4.0:                                   # no ball of this size touches both
        return None
    arc = M.arc(r, 0.0, 2.0 * asin(0.5 * sqrt(_dot(d, d))), F.space(C), normal=_unit(_cross(x, y)), xdir=x)
    w = M.face(M.wire(arc, M.line(F.space(T), F.space(O)), M.line(F.space(O), F.space(Q))))
    if F.round:
        w = M.revolve(w, axis=F.t, origin=F.c)
    else:
        w = M.extrude(w, _shift(e.expr_at(1.0), F.o))
    for f in w.faces:
        if f.type == ("torus" if F.round else "cylinder"):
            f.tag("fillet")
    # points of the outline and of its mirror image at the edge, a little inside: the wedge must be free, or full, all along
    tq, qq, cc = _v(T), _v(Q), _v(C)
    mid = cc + (0.5 * (tq + qq) - cc) / np.linalg.norm(0.5 * (tq + qq) - cc) * R
    g = (o + tq + qq + mid) / 4
    ring = [p + 0.01 * (g - p) for p in (o, tq, qq, mid)] + [g]
    size = np.linalg.norm(g - o)
    back = o - 1e-3 * size * (u + v) / np.linalg.norm(u + v)
    return F, w, ring, back, C, e, faces


def _free(s, W, R, tol):
    """Is the wedge outside of the solid (+1) or inside of it (-1), and how near does the path of the centre come to the faces? Refused if an end does not close."""
    F, w, ring, back, C, e, faces = W
    M, at = s.model, lambda q: _v(F.space(q))
    inside = lambda P: s.distances(np.array(P), signed=True).value < 0
    L = 0.0 if F.round else e.length
    t = _v(F.t)
    I = inside([at(q) + 0.5 * L * t for q in ring])
    if I.any() and not I.all():
        raise ValueError("the ball touches another face")
    sign = -1 if I.all() else 1
    lo, hi, skip = 0.0, L, lambda x: False
    if not F.round:
        shut = []
        for z in (-1, 1):                                               # behind the end: a wall that closes the wedge, or the end of the part
            p = _v(e.expr_at(0.0 if z < 0 else 1.0)) + z * 30 * tol * t - _v(F.c)
            I = inside([at(q) + p for q in (*ring, back)])
            I, b = (I[:-1], I[-1]) if sign > 0 else (~I[:-1], not I[-1])
            if not (I.all() or not I.any() and not b):
                raise ValueError("the blend is larger than the face beside the edge, and it has no end at (%.6g, %.6g, %.6g)" % tuple(_v(e.expr_at(0.0 if z < 0 else 1.0))))
            shut.append(bool(I.all()))
        # at a wall the ball stops when it touches it, and the blend goes on to the wall; faces at an open end or behind it do not count
        lo, hi = R if shut[0] else 0.0, L - R if shut[1] else L
        if lo > hi:
            raise ValueError("the ball does not fit between the walls at the ends of the edge")
        skip = lambda x: not shut[0] and x.max() < 10 * tol or not shut[1] and x.min() > L - 10 * tol
    if not F.round and not hi > lo + 10 * tol:
        hi = lo + 20 * tol
    rest = [f for f in s.faces if not skip(np.array([(np.asarray(g.point_at(k)) - _v(F.c)) @ t for g in f.edges for k in (0.0, 0.5, 1.0)] or [0.0]))]
    c = _v(C)
    if F.round:
        o, x, y = _v(F.c), _v(F.x), np.cross(_v(F.t), _v(F.x))
        path = M.circle(float(c[0]), center=tuple(o + c[1] * _v(F.t)), normal=tuple(_v(F.t)), xdir=tuple(x))
    else:
        path = M.line(tuple(at(c) + lo * t), tuple(at(c) + hi * t))
    return sign, float(path.distance(s.sheet(rest)))


def swallow(s, edges, r):
    """Fillet that runs over a narrow face onto the next one: the face is taken away, its neighbours meet in an edge, and the blend of this edge must leave nothing of the face.

    The ball then touches both neighbours and not the face: at an outer edge the result lies inside of the original, at an inner edge around it. None if there is no such face.
    """
    lo, hi = s.bbox
    tol = 1e-7 * float(np.linalg.norm(np.asarray(hi) - np.asarray(lo)))
    E = [e for e in s.edges if e.index in set(edges)]
    size = float(_v([r])[0])
    if not one_edge(E) or any(len(e.faces) != 2 for e in E):
        return None
    e, F, mine, small = E[0], Frame(E[0]), {q.index for q in E}, {}
    o, t = _v(F.flat(F.o)) if F.round else None, _v(F.t)
    for q in E:
        for f in q.faces:
            for g in f.edges:                                           # a far edge parallel to this one, and near
                if g.index in mine or g.type != e.type:
                    continue
                if F.round:
                    p = F.same(g, tol)
                    d = np.linalg.norm(p - o) if p is not None else 0.0
                else:
                    p = [np.cross(np.asarray(g.point_at(k)) - _v(F.o), t) for k in (0.0, 1.0)]
                    d = np.linalg.norm(p[0]) if np.linalg.norm(p[0] - p[1]) < tol else 0.0
                if tol < d < 3 * size:
                    small.setdefault(round(d / (10 * tol)), {})[f.index] = f       # the pieces of one face lie at one distance
    for _, F2 in sorted(small.items()):
        P = list(F2.values())
        try:
            try:
                n = s.defeature(P)
            except ValueError:                                          # seams in the plane of an end, as after a union of boxes
                q = s.unify()
                n = q.defeature([min(q.faces, key=lambda h: np.linalg.norm(np.asarray(h.centroid) - np.asarray(f.centroid)) + abs(h.area - f.area) / size) for f in P])
            mid = [q.midpoint for q in n.edges]
            far = s.distances(np.array(mid)).value
            along = lambda q: F.same(q, tol) is not None if F.round else q.type == "line" and np.linalg.norm(np.cross(np.asarray(q.tangent), t)) < 1e-7
            new = [q for q, z in zip(n.edges, far) if abs(z) > 10 * tol and along(q)]
            if not new or not one_edge(new):
                continue
            b = n.fillet(r, new)
            grown = n.volume > s.volume
            rest = b - s if grown else s - b                            # what lies on the wrong side of the original
            if rest.solids and rest.volume > 1e-9 * s.volume or b.check():
                continue
            return b._b
        except (ValueError, RuntimeError):
            continue
    return None


def _cliff(s, edges, r):
    """Body of the solid with fillets of the radius r at `edges`, some of which are wider than a face beside them; None if they are no such case."""
    lo, hi = s.bbox
    tol = 1e-7 * float(np.linalg.norm(np.asarray(hi) - np.asarray(lo)))
    E, groups, rest = [e for e in s.edges if e.index in set(edges)], [], []
    left = list(E)
    while left:
        e = left.pop(0)
        g = [e]
        if e.type == "circle":
            F = Frame(e)
            o = _v(F.flat(F.o))
            for q in list(left):
                p = F.same(q, tol)
                if p is not None and np.abs(p - o).max() < tol:
                    g.append(q)
                    left.remove(q)
        groups.append(g)
    tools, taken = [], []
    for g in groups:
        W = _wedge(s, g, r, tol)
        if W is None:
            rest.append(g)
            continue
        R = _v([r])[0]
        sign, d = _free(s, W, R, tol)
        if d < R - 10 * tol:
            raise ValueError(f"the ball touches another face: only {d:.6g} from the path of its centre")
        tools.append((sign, W[1]))
        taken += g
    if not tools:
        return None
    ends = {tuple(np.round(np.asarray(e.point_at(k)) / tol / 10)) for e in taken for k in (0.0, 1.0)}
    if any(tuple(np.round(np.asarray(e.point_at(k)) / tol / 10)) in ends for g in rest for e in g for k in (0.0, 1.0)):
        raise ValueError("a blend that covers a whole face meets one that does not")
    out = s
    if rest:
        out = s.fillet(r, [e for g in rest for e in g])
    for sign, w in tools:
        V, dv = s.volume, w.volume                                      # the wedge must be free, or full, everywhere
        one = s + w if sign > 0 else s - w
        if abs(one.volume - V - sign * dv) > 1e-9 * V + tol * w.area:
            raise ValueError("another part of the solid lies in the space of the blend")
        out = one if out is s else out + w if sign > 0 else out - w
    if left := check(out, kept=s):
        raise ValueError("the blend leaves " + str(left[0]))
    under = _underside(s, out, tol)
    if under is not None:
        raise ValueError("the blend would hang over the border of the face at (%.6g, %.6g, %.6g)" % tuple(under.centroid))
    return out._b


def _open_ends(s, group):
    """Point and outward normal of the plane faces that cross the ends of an arc."""
    at = [np.asarray(e.point_at(k)) for e in group for k in (0.0, 1.0)]
    tol, r = 1e-7 * sum(e.length for e in group), []
    ends = [p for p in at if sum(np.linalg.norm(p - q) < tol for q in at) == 1]
    for f in s.faces:
        if f.type != "plane" or any(f.index == g.index for e in group for g in e.faces) or not any(abs(np.dot(p - np.asarray(f.centroid), f.normal)) < tol and min(np.linalg.norm(np.asarray(g.point_at(k)) - p) for g in f.edges for k in (0.0, 1.0)) < tol for p in ends):
            continue
        p, m = [g.expr_at(0.0) for g in f.edges], np.asarray(f.normal)
        a = max(p, key=lambda q: np.linalg.norm(_v(q) - _v(p[0])))
        b = max(p, key=lambda q: np.linalg.norm(np.cross(_v(q) - _v(p[0]), _v(a) - _v(p[0]))))
        n = _unit(_cross(_shift(a, p[0]), _shift(b, p[0])))
        r.append((p[0], n if _v(n) @ m > 0 else tuple(-1.0 * x for x in n)))
    return r


def whole_ring(s, edges, r):
    """Fillets of arcs, each as a piece of the fillet of its full circle; None if an edge is no arc between coaxial planes, cylinders and cones.

    For arcs whose blend has no end on the face at their end, as where a flat cuts a rim and the contact line passes behind the flat. The space between the edge and the ball is turned about the
    axis, and the parts of it that touch the chosen arc are cut away or added. Nothing else than the blend may be new: with the faces of these parts that are no blend on the old surface,
    the area changes by the area of the blend less that of those faces; a ledge would add to it.
    """
    lo, hi = s.bbox
    tol = 1e-7 * float(np.linalg.norm(np.asarray(hi) - np.asarray(lo)))
    left, out, R, M = [e for e in s.edges if e.index in set(edges)], s, float(_v([r])[0]), s.model
    if any(e.type != "circle" for e in left):
        return None
    while left:
        e = left.pop(0)
        F, group = Frame(e), [e]
        o, ends = _v(F.flat(F.o)), [np.asarray(e.point_at(k)) for k in (0.0, 1.0)]
        same, grown = [q for q in s.edges if q.type == "circle" and q.index != e.index and one_edge([e, q])], True
        while grown:                                                    # a blend goes on along the smooth joints of the circle
            grown = [q for q in same if any(np.linalg.norm(np.asarray(q.point_at(k)) - p) < tol for k in (0.0, 1.0) for p in ends)]
            group += grown
            ends += [np.asarray(q.point_at(k)) for q in grown for k in (0.0, 1.0)]
            same = [q for q in same if q.index not in {g.index for g in grown}]
        left = [q for q in left if q.index not in {g.index for g in group}]
        O, way = F.flat(F.o), []
        if len(e.faces) != 2:
            return None
        for f in e.faces:
            P = [q for g in f.edges for q in (g.expr_at(0.0), g.expr_at(0.37), g.expr_at(1.0))]
            flat = [_v(F.flat(q)) - o for q in P]
            k = int(np.argmax([np.linalg.norm(q) for q in flat]))
            d = np.linalg.norm(flat[k])
            if f.type not in ("plane", "cylinder", "cone") or d < 100 * tol or any(abs(q[0] * flat[k][1] - q[1] * flat[k][0]) > 10 * tol * d or q @ flat[k] < -10 * tol * d for q in flat):
                return None                                             # not about the same axis
            p = F.flat(P[k])
            p = (p[0] - O[0], p[1] - O[1])
            l = sqrt(p[0] * p[0] + p[1] * p[1])
            way.append((p[0] / l, p[1] / l))
        c = way[0][0] * way[1][0] + way[0][1] * way[1][1]
        if abs(_v([c])[0]) > 1 - 1e-6:
            return None
        k = r * sqrt((1.0 + c) / (1.0 - c))                             # from the edge to the contact points
        A, B = ((O[0] + k * w[0], O[1] + k * w[1]) for w in way)
        h = r / sqrt(1.0 - c * c)
        C = tuple(O[i] + h * (way[0][i] + way[1][i]) for i in (0, 1))
        if min(_v(q)[0] for q in (A, B, C)) < 100 * tol:
            raise ValueError("the radius is larger than that of the circular edge at (%.6g, %.6g, %.6g) allows" % tuple(e.midpoint))
        x, y = (tuple((a - b) / r for a, b in zip(F.space(q), F.space(C))) for q in (A, B))
        d = _shift(y, x)
        arc = M.arc(r, 0.0, 2.0 * asin(0.5 * sqrt(_dot(d, d))), F.space(C), normal=_unit(_cross(x, y)), xdir=x)
        ring = M.revolve(M.face(M.wire(arc, M.line(F.space(B), F.space(O)), M.line(F.space(O), F.space(A)))), axis=F.t, origin=F.c)
        for f in ring.faces:
            if f.type == "torus":
                f.tag("fillet")
        X, a, t = np.asarray(e.midpoint), _v(F.c), _v(F.t)
        u, near = X - a - t * ((X - a) @ t), _v(way[0]) + _v(way[1])
        near = X + 1e-3 * R * (near[0] * u / np.linalg.norm(u) + near[1] * t) / np.linalg.norm(near)
        X = np.array([g.point_at(z) for g in group for z in np.linspace(0.0, 1.0, 33)]) - a      # all along the arc the ball must rest on both faces
        X = X - np.outer(X @ t, t)
        X /= np.linalg.norm(X, axis=1)[:, None]
        rest = np.abs(s.distances(np.concatenate([a + _v(q)[0] * X + _v(q)[1] * t for q in (A, B)]), signed=True).value)
        if rest.max() > 10 * tol:
            q = np.concatenate([X, X])[int(rest.argmax())]
            raise ValueError("the ball does not touch both faces beside the arc at (%.6g, %.6g, %.6g)" % tuple(a + _v(O)[0] * q + _v(O)[1] * t))
        cut = bool(s.distances(np.array([near]), signed=True).value[0] < 0)
        flush = [] if cut else _open_ends(s, group)            # what is added ends in the plane of an open side, as every blend does
        for p, n in flush:
            L = 8.0 * float(np.linalg.norm(np.asarray(hi) - np.asarray(lo)))
            x = _unit(_cross(n, tuple(np.eye(3)[int(np.argmin(np.abs(_v(n))))])))
            y = _cross(n, x)
            q = [_add(_add(p, x, i * L), y, j * L) for i, j in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
            ring = ring - M.polygon(q).extrude(tuple(L * z for z in n))
        parts = ring & out if cut else ring - out
        mine = [p for p in parts.solids if min(np.abs(p.distances(np.array([g.midpoint])).value[0]) for g in group) < tol]
        if not mine:
            raise ValueError("nothing is left of the edge at (%.6g, %.6g, %.6g)" % tuple(e.midpoint))
        want = out.area
        for p in mine:
            end = lambda f: f.type == "plane" and any(abs(abs(np.dot(f.normal, _v(n))) - 1) < 1e-9 and abs(np.dot(np.asarray(f.centroid) - _v(q), _v(n))) < tol for q, n in flush)
            want += sum(f.area * (1 if "fillet" in f.tags and f.type == "torus" or end(f) else -1) for f in p.faces)
            out = out - p if cut else out + p
        if abs(out.area - want) > 1e-8 * want or len(out.solids) != 1:
            raise ValueError("the blend of the full circle does not end on the faces beside the arc at (%.6g, %.6g, %.6g)" % tuple(e.midpoint))
    if left := check(out, kept=s):
        raise ValueError("the blend leaves " + str(left[0]))
    return out._b


def _underside(s, out, tol):
    """A face of `out` that lies in the plane of a face of `s` but looks the other way, and was not there: the blend reaches over the border of this face, or over the mouth of a hole in it."""
    old = [f for f in s.faces if f.type == "plane"]
    was = {f.index for f in old}
    if not old:
        return None
    n, x = np.array([f.normal for f in old]), np.array([f.centroid for f in old])
    for f in out.faces:
        if f.type != "plane" or f.index in was:
            continue
        flat = np.abs((x - np.asarray(f.centroid)) @ np.asarray(f.normal)) < 10 * tol
        way = n @ np.asarray(f.normal)
        if (flat & (way < -1 + 1e-9)).any():
            area = sum(g.area for g in out.faces if g.type == "plane" and np.dot(g.normal, f.normal) > 1 - 1e-9 and abs(np.dot(np.asarray(g.centroid) - np.asarray(f.centroid), f.normal)) < 10 * tol)
            if area > sum(old[i].area for i in np.flatnonzero(flat & (way > 1 - 1e-9))) + tol * area**.5:
                return f
    return None


def rolled(s, edges, r):
    """Fillets at the feet of round bosses beside the edge of their plate, where the ball rolls on over this edge (src/roll.cpp); None if there is no such foot. Raises ValueError with the reason."""
    left, feet, rest = [e for e in s.edges if e.index in set(edges)], [], []
    while left:
        g = [left.pop(0)]
        if g[0].type == "circle":
            c = _v(Frame(g[0]).c)
            far = lambda q: np.linalg.norm(q.midpoint - c)
            beside = lambda q: {f.index for f in q.faces if f.type == "plane"}                   # a boss as wide as its strip divides it: a foot on each part
            g += [q for q in s.edges if q.index != g[0].index and q.type == "circle" and abs(far(q) - far(g[0])) < 1e-6 * far(g[0]) and one_edge([g[0], q]) and beside(q) & beside(g[0])]      # a blend goes on along the smooth joints of the circle
            left = [q for q in left if q.index not in {h.index for h in g}]
        (feet if g[0].type == "circle" else rest).append([e.index for e in g])
    b, any_ = s, False
    for g in feet:
        q = s.model._m.roll(b._b, g, r)
        if q is None:
            rest.append(g)
            continue
        size = float(_v([r])[0])
        near = b.distances(np.array(q[1]), signed=True).value.min()
        lo, hi = s.bbox
        if near < size - 1e-7 * float(np.linalg.norm(np.asarray(hi) - np.asarray(lo))):
            raise ValueError(f"the ball that rolls over the edge of the face touches another face: only {near:.6g} from the path of its centre")
        b, any_ = type(s)(s.model, q[0]), True
    if not any_:
        return None
    rest = {i for g in rest for i in g}
    if rest:
        have = [e for e in b.edges if e.index in rest]
        if len(have) < len(rest):
            raise ValueError("the ball rolls over an edge that is blended in the same call: use several calls")
        b = b.fillet(r, have)
    if left := check(b, kept=s):
        raise ValueError("the blend leaves " + str(left[0]))
    return b._b


def wide(s, edges, r):
    """Body with fillets that are wider than a face beside their edge, by :func:`rolled`, :func:`_cliff`, :func:`swallow` or :func:`whole_ring`; None if none applies. Raises ValueError with the reason."""
    why = None
    for way in (rolled, _cliff, swallow, whole_ring):
        try:
            b = way(s, edges, r)
        except (ValueError, RuntimeError) as e:
            b, why = None, why or e
        if b is not None:
            return b
    if why is not None:
        raise why
    return None
