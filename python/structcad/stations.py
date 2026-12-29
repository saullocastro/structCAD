"""Places at given lengths along a wire: points, tangents and normals as expressions of the parameters.

:meth:`structcad.api.Shape.stations` and :meth:`structcad.api.Edge.stations` make them, :meth:`structcad.api.Shape.repeat` puts copies of a shape there.
"""
import math
import operator
from . import _core
from ._core import Expr, sqrt
from .arguments import value, warn

__all__ = ["Station", "Stations"]


def _val(x):
    return x.value if isinstance(x, Expr) else float(x)


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _across(v, t, least, message):
    """The part of v at right angles to the unit vector t, with length 1."""
    d = _dot(v, t)
    w = tuple(a - d * b for a, b in zip(v, t))
    n = sqrt(_dot(w, w))
    if not _val(n) > least * math.sqrt(sum(_val(q) ** 2 for q in v)):
        raise ValueError(message)
    return tuple(q / n for q in w)


def _place(x):
    from .api import _place as text
    return text([_val(q) for q in x])


class Station:
    """One place on a wire.

    An item of :class:`Stations`.

    Parameters
    ----------
    row : Stations
        The places it belongs to.
    k : int
        Its number among them.

    See Also
    --------
    Stations, structcad.api.Shape.stations

    Notes
    -----
    `tangent`, `normal` and `binormal` are a right-handed frame of unit vectors. :meth:`structcad.api.Shape.repeat` puts the x, y and z axes of a shape on them.

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model(r=2.0)
    >>> s = m.circle(m["r"]).stations(4)[1]
    >>> [round(float(x), 9) + 0.0 for x in (*s.point, *s.tangent, *s.normal)]
    [0.0, 2.0, 0.0, -1.0, 0.0, 0.0, 0.0, 1.0, 0.0]
    """

    def __init__(self, row, k):
        self._row, self._k = row, k

    @property
    def _root(self):
        return self._row._root

    @property
    def _i(self):
        return self._row._at[self._k]

    def __repr__(self):
        return f"<Station {self._k}: length {_val(self.distance):.6g}, at {_place(self.point)}>"

    @property
    def distance(self):
        """Length along the wire from its start to this place.

        Returns
        -------
        float or Expr
            Length. On a closed wire it goes on after a full turn if the places pass the start of the wire.
        """
        return self._root._length(self._i)

    @property
    def point(self):
        """The place.

        Returns
        -------
        tuple of Expr
            ``(x, y, z)``; a coordinate that no parameter moves can be a constant expression.
        """
        return self._root._frame(self._i)[0]

    @property
    def tangent(self):
        """Unit tangent in the direction of the wire.

        Returns
        -------
        tuple of Expr
            Direction. At a corner the argument `corner` of :meth:`structcad.api.Shape.stations` says which one.
        """
        return self._root._frame(self._i)[1]

    @property
    def turn(self):
        """Angle between the two edges of the wire at this place.

        Returns
        -------
        float
            Angle in radians; 0 unless the place lies in a corner.
        """
        return self._root._frame(self._i)[2]

    @property
    def normal(self):
        """Unit normal, at right angles to the tangent.

        Returns
        -------
        tuple of Expr
            Direction, see the arguments `side`, `face` and `up` of :meth:`structcad.api.Shape.stations`.

        Raises
        ------
        ValueError
            If the wire has no normal: it is straight or not plane, and neither `face` nor `up` was given.
        """
        return self._root._normal(self._i)

    @property
    def binormal(self):
        """The third direction, tangent x normal.

        Returns
        -------
        tuple of Expr
            Unit vector. On a plane wire it is the normal of the plane or its opposite.

        Raises
        ------
        ValueError
            As for :attr:`normal`.
        """
        return self._root._binormal(self._i)

    def _again(self, model):
        row = self._row._again(model)
        if not 0 <= self._k < len(row):
            raise ValueError(f"rebuild: the station {self._k} does not exist any more: there are {len(row)} now")
        return row[self._k]


class Stations:
    """Places on a wire, in the direction in which they were asked for.

    A sequence of :class:`Station`; a slice, ``stations[1:-1]``, is again an object of this class. Made by :meth:`structcad.api.Shape.stations`
    and :meth:`structcad.api.Edge.stations`.

    Parameters
    ----------
    root : object
        The wire and how the places lie on it.
    cuts : tuple, optional
        Slices that were taken from all places.

    See Also
    --------
    Station
    structcad.api.Shape.repeat : Copies of a shape at the places.

    Notes
    -----
    Every expression belongs to the wire. When a shape that uses it is rebuilt, the wire is rebuilt first and the places are found anew on it, with a new number of
    them if a spacing was given. So nothing is approximated, however far the parameters move. A slice is taken again as well: ``stations[1:-1]`` are all but the
    first and the last after the rebuild too.

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model(L=6.0)
    >>> row = m.line((0, 0, 0), (m["L"], 0, 0)).stations(4)
    >>> [round(s.point[0].value, 9) for s in row], len(row[1:-1])
    ([0.0, 2.0, 4.0, 6.0], 2)
    """

    def __init__(self, root, cuts=()):
        self._root, self._cuts = root, cuts
        self._at = range(len(root.at))
        for c in cuts:
            self._at = self._at[c]

    def __len__(self):
        return len(self._at)

    def __getitem__(self, k):
        if isinstance(k, slice):
            return Stations(self._root, (*self._cuts, k))
        k = operator.index(k)
        if not -len(self) <= k < len(self):
            raise IndexError(f"there are {len(self)} stations, not one with the number {k}")
        return Station(self, k % len(self))

    def __iter__(self):
        return (Station(self, k) for k in range(len(self)))

    def __repr__(self):
        return f"<Stations: {len(self)} on a wire of length {_val(self.length):.6g}" + (f", {_val(self[0].distance):.6g} to {_val(self[-1].distance):.6g}>" if len(self) else ">")

    @property
    def length(self):
        """Length of the whole wire.

        Returns
        -------
        Expr
            Length, with its derivatives.
        """
        return self._root.total

    @property
    def model(self):
        """Model of the wire.

        Returns
        -------
        Model
            The model that owns all expressions.
        """
        return self._root.model

    def _again(self, model):
        return Stations(self._root.again(model), self._cuts)


class _Root:
    """All places of one call. Expressions are made when they are asked for."""

    def __init__(self, source, how, name="stations"):
        self.source, self.how, self.model = source, how, source.model
        n, start, end, spacing, side, normal, face, up, corner = how
        self.track = _core.Track(self.model._m, *source.edges())
        self.corner = ("after", "before", "mean").index(corner)
        self.frames, self.normals, self.binormals, self.lengths, self.plane, self._why = {}, {}, {}, {}, None, None
        self.L = _val(self.track.length)
        self.total, = self.anchored(("total", 0), (self.track.length,))
        closed, tol = self.track.closed, 1e-9 * self.L
        a, b = self.length(start, "start"), self.length(end, "end")
        a = 0.0 if a is None else a
        ring = closed and (b is None or abs(_val(b) - _val(a)) <= tol)     # all around: the start is not taken twice
        if ring:
            b = a + self.track.length
        elif b is None:
            b = self.track.length
        elif _val(b) <= _val(a) + tol:
            if not closed:
                raise ValueError(f"stations: the end, at the length {_val(b):.6g}, must lie after the start, at {_val(a):.6g}; the wire runs from {self.point_at(0.0)} to {self.point_at(self.track.length)}. A slice turns the order round: stations[::-1]")
            b = b + self.track.length
        way = b - a
        if spacing is not None:
            k = _val(way) / _val(spacing)
            if k > 1e6:
                raise ValueError(f"stations: the spacing {_val(spacing):g} gives {k:.3g} places on the length {_val(way):.6g}, more than a million")
            k = math.floor(k + 1e-9)
            k += not (ring and k * _val(spacing) > _val(way) - tol)
            self.at = [a + spacing * i for i in range(max(k, 1))]
        elif isinstance(n, tuple):
            self.at = [a + way * f for f in n]
        elif n == 1:
            self.at = [a if ring else a + way / 2]
        else:
            self.at = [a + way * (i / (n if ring else n - 1)) if i else a for i in range(n)]

    def anchored(self, what, x):
        """The expressions as new ones of their own, which a rebuild asks this object for: see Replay in src/bind.cpp."""
        key, r = self.model._anchors.add(self.model._m, x)
        self.model._anchored[key] = (self, *what)
        return r

    def point_at(self, l):
        return _place(self.track.at(l, 0)[0])

    def length(self, x, what):
        """A length from the start of the wire, given as such or as a point."""
        if x is None:
            return None
        if not isinstance(x, tuple):
            if not -1e-9 * self.L <= _val(x) <= self.L * (1 + 1e-9):
                raise ValueError(f"stations: {what} = {_val(x):.6g} is not on the wire, which is {self.L:.6g} long")
            return x
        l, d, p = self.track.foot(x)
        if l is None:
            raise ValueError(f"stations: the {what}, {_place(x)}, is not on the wire but {d:.6g} away from it")
        if p >= 0:
            raise ValueError(f"stations: the {what}, {_place(x)}, is on the wire only for the present value of the parameter {self.model.names[p]!r}. Write the point with the parameters of the wire, or give a length")
        if self.track.closed and _val(l) >= self.L * (1 - 1e-9):
            l = l - self.track.length
        return l

    def local(self, i):
        """The length on the wire itself, less than a full turn."""
        l = self.at[i]
        return l - self.track.length if self.track.closed and _val(l) >= self.L * (1 - 1e-9) else l

    def _length(self, i):
        if i not in self.lengths:
            self.lengths[i], = self.anchored(("length", i), (self.at[i],))
        return self.lengths[i]

    def _frame(self, i):
        if i not in self.frames:
            x, t, turn, p = self.track.at(self.local(i), self.corner)
            if p >= 0:
                from .api import DegenerateTopologyWarning
                warn(f"stations: the place {i} lies in the corner at {_place(x)} only for the present value of the parameter {self.model.names[p]!r}, which takes it to one of the two edges: "
                     "its derivatives are those of one side", DegenerateTopologyWarning)
            r = self.anchored(("frame", i), (*x, *t))
            self.frames[i] = r[:3], r[3:], turn
        return self.frames[i]

    def _across(self, i, x, t):
        """The normal of place i."""
        from .api import Shape
        _, _, _, _, side, normal, face, up, _ = self.how
        if up is not None:
            return _across(up, t, 1e-6, f"stations: the wire runs along the direction up at the station {i}, {_place(x)}: there is no normal")
        if face is not None:
            p, near = [_val(q) for q in x], []
            for f in face.faces if isinstance(face, Shape) else [face]:
                d = Shape(self.model, _core.Body.of([f.index], [], [])).distances([p]).value[0]
                near.append((abs(d), f))
            d = min(q for q, _ in near)
            if d > 1e-6 * self.L:
                raise ValueError(f"stations: the station {i}, {_place(x)}, is not on the face but {d:.6g} away from it")
            all_ = [(f, tuple(q * (f._side * (-1 if side == "below" else 1)) for q in _core.face_normal_at(self.model._m, f.index, x))) for q, f in near if q <= d + 1e-9 * self.L]
            for f, n in all_[1:]:
                if (c := sum(_val(a) * _val(b) for a, b in zip(n, all_[0][1]))) < 1 - 1e-12:
                    raise ValueError(f"stations: the station {i}, {_place(x)}, lies between two faces whose normals differ by {math.acos(max(-1.0, c)):.3g} rad, {all_[0][0]!r} and {f!r}: give one of them")
            return _across(all_[0][1], t, 0.5, f"stations: the wire leaves the face at the station {i}, {_place(x)}")
        if self._why:
            raise ValueError(self._why)
        if self.plane is None:
            try:
                n, area = self.track.plane(normal)
                p = self.track.leaves([self.track.at(self.local(k), self.corner)[1] for k in range(0, len(self.at), max(1, len(self.at) // 8))], n)
                if p >= 0:
                    raise ValueError(f"the wire is plane only for the present value of the parameter {self.model.names[p]!r}")
            except ValueError as e:
                self._why = f"stations: no normal: {e}. Give face=, a sheet on which the wire lies, or up=, a direction whose part at right angles to the wire is the normal"
                raise ValueError(self._why) from None
            self.plane = n, (1 if area > 0 else -1) if self.track.closed else 1
        n, sense = self.plane
        side = side or ("outside" if self.track.closed else "left")
        q = _cross(t, n)                                                # to the right
        return q if (sense if side == "outside" else -sense if side == "inside" else 1 if side == "right" else -1) > 0 else tuple(-a for a in q)

    def _normal(self, i):
        if i not in self.normals:
            x, t, _ = self._frame(i)
            self.normals[i] = self.anchored(("normal", i), self._across(i, x, t))
        return self.normals[i]

    def _binormal(self, i):
        if i not in self.binormals:
            self.binormals[i] = self.anchored(("binormal", i), _cross(self._frame(i)[1], self._normal(i)))
        return self.binormals[i]

    def group(self, what, i):
        """The expressions of a call of anchored()."""
        if what == "total":
            return (self.total,)
        if i >= len(self.at):
            raise ValueError(f"rebuild: the shape uses the station {i}, but there are only {len(self.at)} at the new values")
        if what == "frame":
            x, t, _ = self._frame(i)
            return (*x, *t)
        return (self._length(i),) if what == "length" else self._normal(i) if what == "normal" else self._binormal(i)

    def again(self, model):
        """The same places on the rebuilt wire."""
        kept = model._stations
        if id(self) not in kept:
            kept[id(self)] = self, _Root(self.source.again(model), tuple(model._tr(q) for q in self.how))
        return kept[id(self)][1]


class _Wire:
    """Edges of a shape, all of them or those with a tag or by a rule."""

    def __init__(self, shape, rule):
        self.shape, self.rule, self.model = shape, rule, shape.model

    def edges(self):
        s = self.shape
        if self.rule is None:
            if s._b.n_solids or s._b.free_faces or not s._b.free_edges:
                raise ValueError(f"stations: a wire is needed, not {'a solid' if s._b.n_solids else 'a sheet' if s._b.free_faces else 'a shape without edges'}: choose edges of the shape with edges=, a tag or a rule")
            return list(s._b.free_edges), False
        if not isinstance(self.rule, str) and not callable(self.rule):
            raise TypeError(f"stations(): edges: a tag or a rule, lambda e: ..., is needed, not {type(self.rule).__name__}")
        e = s.edges_with(self.rule) if isinstance(self.rule, str) else [q for q in s.edges if self.rule(q)]
        if not e:
            raise ValueError("stations: no edges selected: " + self.model._nothing(s, self.rule, "edge"))
        return [q.index for q in e], False

    def again(self, model):
        return _Wire(model._replay(self.shape), model._tr(self.rule))


class _One:
    """One edge of a shape, in its own direction."""

    def __init__(self, edge, back=False):
        self.edge, self.back, self.model = edge, back, edge.model

    def edges(self):
        return [self.edge.index], self.back

    def again(self, model):
        from .api import Edge
        e = self.edge
        of = getattr(e, "_shape", None)
        if of is None or of._recipe is None:
            raise ValueError(f"rebuild: the stations lie on {e!r}, which was not taken from the edges of a shape that can be rebuilt: use shape.stations(n, edges=...) with a tag or a rule")
        new = model._replay(of)
        to = model._m.counterparts(e.model._m, False, e.index, new._b)
        old, fresh = of._ent()[1], new._ent()[1]
        if len(to) != 1 and len(old) == len(fresh):
            to = [fresh[list(old).index(e.index)]]
        if len(to) != 1:
            raise ValueError(f"rebuild: the stations lie on {e!r}, which has {len(to)} counterparts in the rebuilt shape: use shape.stations(n, edges=...) with a tag or a rule")
        q = Edge(model, to[0])
        q._shape = new
        same = len(old) == len(fresh) and list(old).index(e.index) == list(fresh).index(to[0])      # built in the same way, so with the same direction
        c = sum(a * b for a, b in zip(e.tangent, q.tangent))
        if not same and abs(c) < 0.5:
            raise ValueError(f"rebuild: the direction of {e!r}, on which the stations lie, is not clear in the rebuilt shape: use shape.stations(n, edges=...)")
        return _One(q, self.back != (not same and c < 0))


def make(source, n, start, end, spacing, side, normal, face, up, corner):
    """Check the arguments of `stations` and make the places."""
    if (n is None) == (spacing is None):
        raise TypeError("stations(): give the number of places n, a list of fractions, or a spacing" + ("" if n is None else ", not two of them"))
    if n is not None:
        if hasattr(n, "__len__"):
            n = tuple(n)
            if not n:
                raise ValueError("stations(): n: the list of fractions is empty")
            for i, f in enumerate(n):
                if not 0 <= value(f, f"stations(): n, item {i}") <= 1:
                    raise ValueError(f"stations(): n, item {i}: a fraction of the length must be from 0 to 1, not {_val(f):g}")
            n = tuple(f if isinstance(f, Expr) else float(f) for f in n)
        else:
            n = operator.index(n)
    if corner not in ("after", "before", "mean"):
        raise ValueError(f"stations(): corner must be 'after', 'before' or 'mean', not {corner!r}")
    if sum(q is not None for q in (normal, face, up)) > 1:
        raise TypeError("stations(): give only one of normal, face and up")
    own = ("above", "below") if face is not None else () if up is not None else None
    if side is not None and own is not None and side not in own:
        raise ValueError(f"stations(): side must be 'above' or 'below' with a face, not {side!r}" if own else f"stations(): side, {side!r}, has no meaning together with up")
    start, end, normal, up = (tuple(q) if q is not None and hasattr(q, "__len__") else q for q in (start, end, normal, up))
    source.model._own(((start, end, spacing, normal, up, n if isinstance(n, tuple) else None, face), {}))
    r = _Root(source, (n, start, end, spacing, side, normal, face, up, corner))
    if own is None and side is not None:
        ok = ("inside", "outside") if r.track.closed else ("left", "right")
        if side not in ok:
            raise ValueError(f"stations(): the wire is {'closed' if r.track.closed else 'open'}: side must be {ok[0]!r} or {ok[1]!r}, not {side!r}")
    return Stations(r)


def frames(at):
    """The items of the argument `at` of Shape.repeat as single stations."""
    r = []
    for q in at if isinstance(at, (tuple, list)) else [at]:
        if isinstance(q, Station):
            r.append(q)
        elif isinstance(q, Stations):
            r.extend(q)
        else:
            raise TypeError(f"repeat(): at: stations are needed, see Shape.stations, not {type(q).__name__}")
    return r
