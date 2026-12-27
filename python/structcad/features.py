"""Round features found on a shape: common axes, holes with their steps, chamfers.

Everything is read from the surfaces of the shape and not from the operations that made it, so it works on imported shapes too. All sizes are
expressions (:class:`structcad.Expr`) with exact derivatives where the shape has parameters.
"""
import math
import numpy as np
from . import _core
from .api import _cross, _dot, _unit, _val, _vsub, acos, atan2, sin, sqrt

__all__ = ["Round", "Hole", "Chamfer", "rounds", "holes", "chamfers", "circle"]
FULL = 2 * math.pi - 1e-3


def _num(v):
    return np.array([_val(c) for c in v])


class Round:
    """Face or faces of one surface of revolution, made by :func:`rounds`.

    Parameters
    ----------
    shape : Shape
        Shape on which it was found.
    kind : str
        ``"cylinder"``, ``"cone"``, ``"sphere"`` or ``"torus"``.
    data : tuple
        Origin, axis and sizes of the surface as expressions.
    faces : list of Face
        The faces.
    hollow : bool
        True if the material is outside, as around a hole.

    Attributes
    ----------
    origin, axis : numpy.ndarray
        Point of the axis and unit vector along it, shape (3,).
    ends : tuple of float
        Smallest and largest coordinate along the axis, measured from `origin`.
    radii : tuple of float
        Radius at both ends.
    turn : float
        Part of a full turn that the faces cover, in radians.

    See Also
    --------
    rounds
    """

    def __init__(self, shape, kind, data, faces, hollow):
        self.shape, self.kind, self._data, self.faces, self.hollow = shape, kind, data, faces, hollow
        self.origin, self.axis = _num(data[0]), _num(data[1])
        X = [np.asarray(shape.model._m.facets(f.index)[0]) for f in faces]
        x, y = _num(data[2]), _num(data[3])
        self.turn = _turn([np.arctan2((q - self.origin) @ y, (q - self.origin) @ x) for q in X],
                          [math.atan2((np.array(f.point) - self.origin) @ y, (np.array(f.point) - self.origin) @ x) for f in faces])
        X = np.concatenate(X) - self.origin
        h = X @ self.axis
        r = np.linalg.norm(X - h[:, None] * self.axis, axis=1)
        self.ends = float(h.min()), float(h.max())
        self.radii = float(r[h.argmin()]), float(r[h.argmax()])
        self.widest = float(r.max())

    def __repr__(self):
        return f"<Round {self.kind} {'hole' if self.hollow else 'boss'} radii {self.radii[0]:.6g} {self.radii[1]:.6g}, {len(self.faces)} faces>"

    @property
    def radius(self):
        """Radius of a cylinder.

        Returns
        -------
        Expr
            Radius with its derivatives.

        Raises
        ------
        ValueError
            For the other kinds of surfaces.
        """
        if self.kind != "cylinder":
            raise ValueError(f"a {self.kind} has no single radius")
        return self._data[4]

    def _height(self, h):
        """Coordinate along the axis as an expression, of the vertex that is nearest to the height h."""
        v = min((v for f in self.faces for e in f.edges for v in e.vertices), key=lambda v: abs((np.array(v.point) - self.origin) @ self.axis - h))
        return _dot(_vsub(v.expr, self._data[0]), self._data[1])

    def _radius_at(self, h):
        """Radius of a cone at the vertex next to the height h, as an expression."""
        v = min((v for f in self.faces for e in f.edges for v in e.vertices), key=lambda v: abs((np.array(v.point) - self.origin) @ self.axis - h))
        w = _vsub(v.expr, self._data[0])
        h = _dot(w, self._data[1])
        return sqrt(_dot(w, w) - h * h)

    def _slope(self):
        """Half angle of a cone as an expression."""
        t = self._data[5] if self._data[6] == "cone" else None
        return self._data[4] if t is None else atan2(t if _val(t) >= 0 else -t, 1.0)


def _turn(angles, mids):
    """Total angle covered by faces, each less than a full turn; angles: of points of each face, mids: of a point inside each."""
    iv = []
    for a, m in zip(angles, mids):
        d = (a - m + math.pi) % (2 * math.pi) - math.pi
        lo, hi = m + d.min(), m + d.max()
        k = math.floor(lo / (2 * math.pi))
        lo, hi = lo - 2 * math.pi * k, hi - 2 * math.pi * k
        iv += [(lo, min(hi, 2 * math.pi))] + ([(0.0, hi - 2 * math.pi)] if hi > 2 * math.pi else [])
    total, end = 0.0, 0.0
    for lo, hi in sorted(iv):
        total += max(0.0, hi - max(lo, end))
        end = max(end, hi)
    return total


def _alike(rows, tol):
    """Numbers of the groups of equal rows. Rows are sorted along one oblique direction, so that only neighbours are compared."""
    rows = np.asarray(rows, float)
    w = np.array([1, 0.618034, 0.414214, 0.732051, 0.236068, 0.645751, 0.316625, 0.872983, 0.162278, 0.55][:rows.shape[1]])
    key, group = rows @ w, np.full(len(rows), -1)
    order = np.argsort(key, kind="stable")
    n = 0
    for k, i in enumerate(order):
        for j in order[k - 1::-1] if k else ():
            if key[i] - key[j] > 4 * tol:
                break
            if np.abs(rows[i] - rows[j]).max() <= tol:
                group[i] = group[j]
                break
        if group[i] < 0:
            group[i], n = n, n + 1
    return group


def _line_key(o, d, size):
    """The same six numbers for every point and either direction of a line."""
    k = next(i for i in range(3) if abs(d[i]) > 0.5)
    d = d if d[k] > 0 else -d
    return np.concatenate([(o - (o @ d) * d) / size, d])


def rounds(shape):
    """Surfaces of revolution of a shape: the faces of one surface that touch each other are one item.

    Parameters
    ----------
    shape : Shape
        Solids or sheets.

    Returns
    -------
    list of Round
        Cylinders, cones, spheres and tori. Surfaces of revolution that are splines are not among them.

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.features import rounds
    >>> m = sc.Model(r=3.0)
    >>> rounds(m.box(20, 20, 5) - m.cylinder(m["r"], 5, origin=(10, 10, 0)))
    [<Round cylinder hole radii 3 3, 2 faces>]
    """
    m, found = shape.model._m, []
    size = float(np.linalg.norm(np.subtract(*shape.bbox))) or 1.0
    for f in shape.faces:
        if f.type in ("plane", "nurbs"):
            continue
        kind, o, x, y, z, a, b = _core.surface_def(m, f.index)
        what = "cylinder" if kind == "cone" and abs(_val(b)) <= 1e-12 and (b.is_constant or np.abs(_core.expr_rates(m, [b])[1]).max(initial=0) <= 1e-12) else f.type
        O, Z = _num(o), _num(z)
        p = np.array(f.point) - O
        r = p - (p @ Z) * Z if what in ("cylinder", "cone") else p if what == "sphere" else p - _unit_num(p - (p @ Z) * Z) * _val(a)
        hollow = bool(np.array(f.normal) @ r < 0)
        # equal surfaces have equal keys: the line of the axis, and radius and height where they matter
        h = 0.0 if what == "cylinder" else O @ Z / size
        s = _val(b) if kind == "cone" else 0.0
        if what == "cone" and kind == "cone":                            # the tip does not depend on the point that describes the cone
            h, a_key, s = (O - Z * (_val(a) / s)) @ Z / size, 0.0, math.atan(s)
        elif kind == "apex":
            a_key, s = 0.0, _val(a)
        else:
            a_key, s = _val(a) / size, _val(b) / size if kind == "torus" else 0.0
        line = _line_key(O, Z, size) if what != "sphere" else np.r_[O / size, 0, 0, 0]
        turned = np.sign(Z @ line[3:]) if what == "cone" else 1.0
        found.append((np.r_[line, h * (np.sign(Z @ line[3:]) or 1.0), a_key, s * turned, ("cylinder", "cone", "sphere", "torus").index(what) + 0.5 * hollow],
                      what, (o, z, x, y, a, b, kind), f, hollow))
    out = []
    if not found:
        return out
    group = _alike([q[0] for q in found], 1e-7)
    for g in range(group.max() + 1):
        mine = [q for q, k in zip(found, group) if k == g]
        ids = [{e.index for e in q[3].edges} for q in mine]
        left = list(range(len(mine)))
        while left:                                         # faces that hang together
            part, edges = [left.pop(0)], set()
            edges |= ids[part[0]]
            more = True
            while more:
                more = [i for i in left if ids[i] & edges]
                for i in more:
                    left.remove(i)
                    part.append(i)
                    edges |= ids[i]
            q = mine[part[0]]
            out.append(Round(shape, q[1], q[2], [mine[i][3] for i in part], q[4]))
    return out


def _unit_num(v):
    n = np.linalg.norm(v)
    return v / n if n > 0 else v


class Hole:
    """Round hole of one or more steps, found by :func:`holes`.

    Parameters
    ----------
    shape : Shape
        Shape on which it was found.
    steps : list of Round
        Its surfaces from the entry inwards.
    forward : bool
        The hole goes in the direction of the axis of the first step.
    through : bool
        It is open at both ends.

    Attributes
    ----------
    steps : list of Round
        Surfaces from the entry inwards.
    through : bool
        Open at both ends.
    axis : numpy.ndarray
        Unit vector into the hole, shape (3,).
    point : numpy.ndarray
        Point of the axis at the entry, shape (3,).
    diameter : Expr
        Diameter of the narrowest cylinder, the hole itself.
    depth : Expr or None
        From the entry to the end of this cylinder, without the tip of the drill. None for a through hole.
    counterbore : tuple of Expr or None
        Diameter and depth of a wider cylinder at the entry.
    countersink : tuple of Expr or None
        Largest diameter and full angle of a cone at the entry.
    plain : bool
        The hole is described completely by these numbers. False for more steps, or steps at the far end.

    See Also
    --------
    holes
    structcad.drawing.View.hole : Callout in a drawing.
    """

    def __init__(self, shape, steps, forward, through):
        self.shape, self.steps, self.through = shape, steps, through
        a = steps[0]
        s = 1 if forward else -1
        self.axis = s * a.axis
        entry = a.ends[0] if forward else a.ends[1]
        self.point = a.origin + entry * a.axis
        self._entry = tuple(o + a._height(entry) * z for o, z in zip(a._data[0], a._data[1]))
        cyl = [q for q in steps if q.kind == "cylinder"]
        main = min(cyl, key=lambda q: _val(q.radius))
        self.main = main
        self.diameter = 2 * main.radius
        self._axis = tuple(s * z for z in a._data[1])

        def reach(q):                                       # far end of a step, measured from the entry
            t = np.sign(q.axis @ self.axis)
            h = q._height(q.ends[1] if t > 0 else q.ends[0])
            p = tuple(o + h * z for o, z in zip(q._data[0], q._data[1]))
            return _dot(_vsub(p, self._entry), self._axis)
        self.depth = None if through else reach(main)
        self.counterbore = self.countersink = None
        k = steps.index(main)
        before, after = steps[:k], steps[k + 1:]
        self.plain = len(before) <= 1 and (not after or not through and len(after) == 1 and after[0].kind in ("cone", "sphere") and after[0].widest <= _val(main.radius) * (1 + 1e-6))
        if before and before[0].kind == "cylinder":
            self.counterbore = 2 * before[0].radius, reach(before[0])
        elif before and before[0].kind == "cone":
            q = before[0]
            v = min((v for f in q.faces for e in f.edges for v in e.vertices), key=lambda v: (np.array(v.point) - self.point) @ self.axis)
            w = _vsub(v.expr, self._entry)
            h = _dot(w, self._axis)
            self.countersink = 2 * sqrt(_dot(w, w) - h * h), 2 * q._slope()
            self.plain = self.plain and abs(min(q.radii) - _val(main.radius)) <= 1e-6 * max(q.radii)
        elif before:
            self.plain = False

    def __repr__(self):
        return f"<Hole {self.text}>"

    @property
    def text(self):
        """Description in one line.

        Returns
        -------
        str
            For example ``"diameter 9 through, counterbore 15 x 5"``.
        """
        g = lambda e: f"{_val(e):.6g}"
        r = f"diameter {g(self.diameter)} " + ("through" if self.through else f"depth {g(self.depth)}")
        if self.counterbore:
            r += ", counterbore {} x {}".format(*map(g, self.counterbore))
        if self.countersink:
            r += f", countersink {g(self.countersink[0])} x {math.degrees(_val(self.countersink[1])):.6g} deg"
        return r + ("" if self.plain else ", more steps")

    def _spec(self):
        """Numbers that are equal for equal holes."""
        o = lambda q: [_val(x) for x in q] if q else [0.0, 0.0]
        return [_val(self.diameter), 0.0 if self.through else _val(self.depth), *o(self.counterbore), *o(self.countersink), float(self.plain)]

    def same_as(self, other):
        """The other hole has equal sizes and the same direction.

        Parameters
        ----------
        other : Hole
            Hole of any shape.

        Returns
        -------
        bool
            True if all sizes agree to 1e-7 of the diameter.
        """
        a, b = self._spec(), other._spec()
        return self.axis @ other.axis > 1 - 1e-9 and all(abs(x - y) <= 1e-7 * (a[0] + abs(x)) for x, y in zip(a, b)) and self.plain and other.plain


def holes(shape):
    """Round holes of a shape with their steps.

    Parameters
    ----------
    shape : Shape
        Solids.

    Returns
    -------
    list of Hole
        Holes that are open at one or both ends, sorted by diameter and place.

    Raises
    ------
    ValueError
        If the shape has no solids.

    See Also
    --------
    structcad.api.Shape.hole : Makes one.
    structcad.drawing.View.holes : Callouts for all of them.

    Notes
    -----
    A hole is a row of hollow cylinders and cones on one axis, each all the way around and beginning where the one before it ends. Two holes on one
    axis with a gap between them, as in the two lugs of a clevis, are two holes. Whether an end is open is decided by a point on the axis just beyond it: if it
    lies in the material the hole is blind there. A through hole counts from the end with the wider step. Slots and holes that are cut open at the side are not
    holes in this sense.

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.features import holes
    >>> m = sc.Model(d=8.0)
    >>> s = m.box(60, 40, 12).hole(m["d"] / 2, (15, 20, 12), depth=9).hole(4.5, (40, 20, 12), counterbore=(7.5, 5))
    >>> for h in holes(s):
    ...     print(h.text)
    diameter 8 depth 9
    diameter 9 through, counterbore 15 x 5
    """
    if not shape._b.n_solids:
        raise ValueError("holes are looked for in solids, and the shape has none")
    size = float(np.linalg.norm(np.subtract(*shape.bbox)))
    R = [q for q in rounds(shape) if q.hollow and q.kind in ("cylinder", "cone", "sphere") and (q.turn >= FULL or q.kind == "sphere")]
    out = []
    lines = [q for q in R if q.kind != "sphere"]
    if not lines:
        return out
    group = _alike([_line_key(q.origin, q.axis, size) for q in lines], 1e-7)
    for g in range(group.max() + 1):
        mine = [q for q, k in zip(lines, group) if k == g]
        o, d = mine[0].origin, mine[0].axis
        for q in R:                                         # a round end of the hole
            if q.kind == "sphere" and np.linalg.norm(np.cross(q.origin - o, d)) <= 1e-7 * size:
                mine.append(q)
        at = []
        for q in mine:
            if q.kind == "sphere":
                h = np.concatenate([np.asarray(shape.model._m.facets(f.index)[0]) for f in q.faces]) - o
                a, b = float((h @ d).min()), float((h @ d).max())
            else:
                a, b = sorted(float((q.origin + e * q.axis - o) @ d) for e in q.ends)
            at.append((a, b, q))
        at.sort(key=lambda z: (z[0], z[1]))
        rows, tol = [], 1e-6 * size
        for z in at:
            if rows and z[0] <= rows[-1][-1][1] + tol:
                rows[-1].append(z)
            else:
                rows.append([z])
        for r in rows:
            if not any(q.kind == "cylinder" for _, _, q in r):
                continue
            lo, hi = r[0][0], max(z[1] for z in r)
            closed = [shape.contains(tuple(o + h * d)) > 0 for h in (lo - 1e-5 * size, hi + 1e-5 * size)]
            if all(closed):
                continue                                    # a cavity
            forward = closed[1] or not closed[0] and r[0][2].widest >= r[-1][2].widest * (1 - 1e-9)
            steps = [q for _, _, q in (r if forward else r[::-1])]
            if steps[0].kind == "sphere":
                continue
            out.append(Hole(shape, steps, bool((steps[0].axis @ d > 0) == forward), not any(closed)))
    return sorted(out, key=lambda h: (round(_val(h.diameter) / size, 7), *(h.point / size).round(7)))


class Chamfer:
    """Chamfer with its measured size, found by :func:`chamfers`.

    Parameters
    ----------
    face : Face
        The plane or conical face.
    size : Expr
        Length along one of the neighbours, or along the axis of a cone.
    angle : Expr
        Angle between the chamfer and this neighbour, radians.
    other : Expr
        Length along the other neighbour.

    Attributes
    ----------
    face : Face
        The face.
    size, other : Expr
        Lengths along the neighbours.
    angle : Expr
        Angle at `size`, radians.

    See Also
    --------
    chamfers
    """

    def __init__(self, face, size, angle, other):
        self.face, self.size, self.angle, self.other = face, size, angle, other

    def __repr__(self):
        return f"<Chamfer {_val(self.size):.6g} x {math.degrees(_val(self.angle)):.6g} deg, face {self.face.index}>"


def chamfers(shape, faces=None):
    r"""Sizes of chamfers, measured on the faces.

    Parameters
    ----------
    shape : Shape
        Shape with the chamfers.
    faces : list of Face, optional
        The faces to measure. Default: the faces with the tag ``"chamfer"``, which :meth:`structcad.api.Shape.chamfer` gives.

    Returns
    -------
    list of Chamfer
        One for each face; the two halves of a cone are one.

    Raises
    ------
    ValueError
        If a given face is no chamfer between two planes or on the end of a cylinder.

    Notes
    -----
    A plane chamfer has the width :math:`w` between its two long edges and the angles :math:`\theta_1, \theta_2` with its neighbours. The lengths cut from them follow from the
    triangle with the lost edge: :math:`l_1 = w \sin\theta_2 / \sin(\theta_1 + \theta_2)`. For a cone the lengths are those along the axis and along the radius.

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.features import chamfers
    >>> m = sc.Model(c=2.0)
    >>> s = m.box(30, 20, 10).chamfer(m["c"], lambda e: abs(e.midpoint[2] - 10) + abs(e.midpoint[0] - 30) < 1e-6)
    >>> chamfers(s)[0].size.value
    2.0
    """
    pick = shape.faces_with("chamfer") if faces is None else [f for f in shape.faces if f in list(faces)]
    if faces is not None and len(pick) != len(list(faces)):
        raise ValueError("chamfers: a face does not belong to the shape")
    uses = {}
    for f in shape.faces:
        for e in f.edges:
            uses.setdefault(e.index, []).append(f)
    out, done, turned, own = [], set(), None, {f.index: f for f in shape.faces}
    for f in pick:
        if f.index in done:
            continue
        why = None
        if f.type == "cone":
            if turned is None:
                turned = {g.index: q for q in rounds(shape) for g in q.faces}
            q = turned[f.index]
            done |= {g.index for g in q.faces}
            a, h = q._slope(), q._height(q.ends[1]) - q._height(q.ends[0])
            r = [q._radius_at(h) for h in q.ends]
            d = r[1] - r[0]
            out.append(Chamfer(f, h, a, d if _val(d) > 0 else -d))
            continue
        if f.type != "plane":
            why = f"it is a {f.type}"
        else:
            nb = []
            for e in sorted((e for e in f.edges if e.type == "line"), key=lambda e: -e.length):
                g = [g for g in uses[e.index] if g != f]
                if len(g) == 1 and g[0].type == "plane":
                    nb.append((e, g[0]))
            pair = next(((a, b) for i, a in enumerate(nb) for b in nb[i + 1:] if np.linalg.norm(np.cross(_unit_num(np.array(a[0].tangent)), _unit_num(np.array(b[0].tangent)))) < 1e-9), None)
            if pair is None:
                why = "it has no two parallel edges with plane neighbours"
        if why:
            if faces is None:
                continue
            raise ValueError(f"face {f.index} is not a chamfer that can be measured: {why}")
        (e1, g1), (e2, g2) = pair
        p, t = e1.vertices[0].expr, _unit(_vsub(e1.vertices[1].expr, e1.vertices[0].expr))
        d = _vsub(e2.vertices[0].expr, p)
        along = _dot(d, t)
        w = _vsub(d, tuple(along * c for c in t))
        w = sqrt(_dot(w, w))
        n, n1, n2 = (_outward(shape, g, own) for g in (f, g1, g2))
        a1, a2 = acos(_dot(n, n1)), acos(_dot(n, n2))
        if not 1e-6 < _val(a1) + _val(a2) < math.pi - 1e-6:                              # its neighbours do not meet at an edge that could have been cut off
            if faces is None:
                continue
            raise ValueError(f"face {f.index} is not a chamfer that can be measured: its neighbours are parallel")
        s = sin(a1 + a2)
        l1, l2 = w * sin(a2) / s, w * sin(a1) / s
        out.append(Chamfer(f, l1, a1, l2) if _val(a1) <= _val(a2) * (1 + 1e-9) else Chamfer(f, l2, a2, l1))
    return out


def _outward(shape, face, own=None):
    """Outward unit normal of a plane face as an expression. own: the faces of the shape by number, if there are many questions."""
    n = _core.surface_def(shape.model._m, face.index)[4]
    own = next((f for f in shape.faces if f == face), face) if own is None else own.get(face.index, face)
    return n if np.dot(_num(n), own.normal) > 0 else tuple(-c for c in n)


def circle(e):
    """Centre, radius and a normal of a circular edge.

    Parameters
    ----------
    e : Edge
        Edge; its type may be "intersection", as that of a hole in a plane.

    Returns
    -------
    tuple
        Centre (three expressions), radius, and a normal (three expressions) that is not of unit length.

    Raises
    ------
    ValueError
        If the edge is not a circle or an arc of one.

    Notes
    -----
    The circle goes through three points of the edge, and four others are compared with it.
    """
    x = [e.expr_at(f) for f in (0, 0.5, 1)]
    p, q = _vsub(x[0], x[2]), _vsub(x[1], x[2])
    n = _cross(p, q)
    nn = _dot(n, n)
    if _val(nn) <= 1e-18 * _val(_dot(p, p)) ** 2:
        raise ValueError(f"edge {e.index} is straight: it has no radius")
    pp, qq = _dot(p, p), _dot(q, q)
    c = _cross(tuple(pp * b - qq * a for a, b in zip(p, q)), n)
    c = tuple(z + b / (2 * nn) for z, b in zip(x[2], c))
    d = _vsub(x[2], c)
    r = sqrt(_dot(d, d))
    C, R, N = np.array([_val(z) for z in c]), _val(r), np.array([_val(z) for z in n]) / math.sqrt(_val(nn))
    for f in (0.13, 0.3, 0.77, 0.9):
        y = np.array(e.point_at(f)) - C
        if abs(np.linalg.norm(y) - R) > 1e-6 * R or abs(y @ N) > 1e-6 * R:
            raise ValueError(f"edge {e.index} is not a circle")
    return c, r, n
