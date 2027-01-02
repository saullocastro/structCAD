"""Parametric geometry: models, shapes and their faces, edges and vertices.

A :class:`Model` owns the design parameters. Every operation returns an immutable :class:`Shape` and records how it was
made (its recipe). A shape can therefore be rebuilt for other parameter values, with a new topology, by
:meth:`Shape.rebuild`, and its meshes can be moved with the same topology by :meth:`structcad.mesh.FEMesh.morph`.

Lengths have no unit: use one system throughout. Angles are in radians (see :func:`rad`). A point or a vector is a
sequence of three numbers or expressions (:class:`structcad.Expr`). Wherever a dimension is asked for, a number or an expression
can be given.
"""
import bisect as _bisect
import functools as _functools
import math as _math
import operator as _operator
import types as _types
import weakref as _weakref
import warnings as _warnings
import numpy as _np
from . import _core
from .arguments import no_attribute as _no_attribute, warn as _warn
from .cliff import one_edge, wide
from .reshape import _all_faces
from .stations import Station, Stations
from .swept import offset_without, thicken_parts
from ._core import Expr, sqrt, sin, cos, tan, asin, acos, atan2, exp, log
from ._core import atan, sinh, cosh, tanh, asinh, acosh, atanh, log10, hypot, minimum, maximum

__all__ = ["Model", "Shape", "Face", "Edge", "Vertex", "Expr", "sqrt", "sin", "cos", "tan", "asin", "acos", "atan2", "exp", "log", "rad",
           "atan", "sinh", "cosh", "tanh", "asinh", "acosh", "atanh", "log10", "hypot", "minimum", "maximum",
           "read_step", "read_iges", "DegenerateTopologyWarning"]


def rad(deg):
    """Convert degrees to radians.

    See :doc:`/guide/02_parameters`.

    Parameters
    ----------
    deg : float or Expr
        Angle in degrees.

    Returns
    -------
    float or Expr
        Angle in radians, of the same kind as the argument.

    Examples
    --------
    >>> import structcad as sc
    >>> print(round(sc.rad(180), 6))
    3.141593
    """
    return deg * (_math.pi / 180.0)


class DegenerateTopologyWarning(UserWarning):
    """Warning that a shape is exactly at a change of topology.

    Derivatives with respect to some of the parameters do not exist there. The message names these parameters and one point
    where the change happens.

    See :doc:`/guide/09_gradients`.

    See Also
    --------
    Shape.degenerate_parameters : The parameters concerned, without a warning.

    Examples
    --------
    >>> import warnings
    >>> import structcad as sc
    >>> m = sc.Model(h=1.0)
    >>> s = m.box(1, 1, 1) + m.box(1, 1, m['h'], origin=(1, 0, 0))      # two heights that are equal by accident
    >>> with warnings.catch_warnings(record=True) as w:
    ...     warnings.simplefilter('always')
    ...     q = s.measure()
    >>> w[0].category.__name__
    'DegenerateTopologyWarning'
    """


def _val(e):
    return e.value if isinstance(e, Expr) else float(e)


def _joint_angle(a):
    """Largest turn at a joint, checked."""
    if not 0 < float(a) <= 0.1:
        raise ValueError(f"chain_angle must be a number between 0 and 0.1 (radians), not {a!r}")
    return float(a)


def _least_angle(a):
    """Argument `min_angle` of the blends for `Model._new`; none if it is not given."""
    if a is None:
        return {}
    if isinstance(a, (bool, str, Expr)) or not hasattr(a, "__float__") or getattr(a, "ndim", 0) or not 0 < a < _np.pi:
        raise ValueError(f"min_angle must be a number between 0 and pi (radians), not {a!r}")
    return {"min_angle": float(a)}


def _many(a):
    return isinstance(a, (tuple, list)) or isinstance(a, _np.ndarray) and a.ndim > 0


def _finite(what, *x):
    if not _np.isfinite(_np.array(x, float)).all():
        raise ValueError(f"{what} is not finite")
    return x


def _pairs(a, what):
    r = [tuple(q) if _many(q) else () for q in a]
    if not r or any(len(q) != 2 for q in r):
        raise ValueError(f"{what} must be a list of pairs (place, value)")
    return r


def _both(tag):
    """The two or more tags of a selection such as "zmax & ymax", or None for a single tag."""
    t = {q.strip() for q in tag.split("&")}
    return t if len(t) > 1 and "" not in t else None


def _listed(shape, sel, kind):
    """Faces, edges or vertices given as a list: they must be parts of the shape."""
    sel = [None] if isinstance(sel, (int, float, Shape)) or not hasattr(sel, "__iter__") else list(sel)
    if not all(isinstance(q, kind) for q in sel):
        raise TypeError(f"{kind.__name__} objects of the shape are needed, or a rule")
    have = set(shape._ent()[(Face, Edge, Vertex).index(kind)])
    for q in sel:
        if q.index not in have:
            raise ValueError(f"{q!r} does not belong to the shape")
    return sel


def _touching_again(run):
    """For an operation that changes solids one by one: a line along which two of them only touch, and which it has made shorter on one, is made a common edge of both again."""
    @_functools.wraps(run)
    def op(self, s, *args, **kw):
        r = run(self, s, *args, **kw)
        if s._b.n_solids < 2 or not (old := set(self._m.thin_contacts(s._b)[0])):
            return r
        b, *info = r if isinstance(r, tuple) else (r,)
        now, length = set(self._m.thin_contacts(b)[0]), lambda e: sum(self._m.edge_info(i)["length"] for i in e)
        q = Shape(self, b)
        if old <= now or length(now - old) >= length(old - now) * (1 - 1e-9) or len(q.solids) < 2 or b.free_faces or b.free_edges:
            return r
        b = self._m.boolean_many(q.solids[0]._b, [p._b for p in q.solids[1:]], 3)
        return (b, *info) if info else b
    return op


def _shapes(what, *parts):
    """Refuse operands that are no shapes, before their parts are looked at."""
    for s in parts:
        if not isinstance(s, Shape):
            raise TypeError(f"{what} needs shapes, not {type(s).__name__}")
    return parts


def _materials(materials, n):
    """Rules of Model.cells as [(name, [(inside, outside), ...])] with tuples of numbers."""
    def numbers(x, name):
        r = tuple(_operator.index(i) for i in (x if isinstance(x, (tuple, list, set, frozenset, range)) else (x,)))
        for i in r:
            if not 0 <= i < n:
                raise ValueError(f"cells(): material {name!r} names shape {i}, but there are {n} shapes, counted from 0")
        return r
    out = []
    for name, rule in materials.items():
        pairs = rule if isinstance(rule, list) else [rule]
        if not all(isinstance(p, tuple) and len(p) == 2 for p in pairs):
            raise ValueError(f"cells(): the rule of material {name!r} must be a pair (inside, outside) or a list of such pairs, not {rule!r}")
        pairs = [(numbers(p, name), numbers(q, name)) for p, q in pairs]
        if not all(p for p, _ in pairs):
            raise ValueError(f"cells(): a rule of material {name!r} has no shape inside")
        out.append((name, pairs))
    return out


def _within(point, shape):
    """The point is in or on a solid, a sheet or a wire."""
    if shape._b.n_solids:
        return shape.model._m.classify(shape._b, point) >= 0
    return shape.dim > 0 and shape.distances([point]).value[0] <= 1e-6 * _np.linalg.norm(_np.subtract(*shape.bbox))


def _vsub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _radius(what, radius, diameter):
    """The radius, from one of both arguments."""
    if (radius is None) == (diameter is None):
        raise TypeError(f"{what}(): give a radius or a diameter" + ("" if radius is None else ", not both"))
    return radius if diameter is None else diameter / 2


def _corner(what, origin, center, half):
    """Where a body begins, from its origin or from its centre; half: vectors from the origin to the centre."""
    if center is None:
        return (0.0, 0.0, 0.0) if origin is None else tuple(origin)
    if origin is not None:
        raise TypeError(f"{what}(): give an origin or a center, not both")
    return tuple(c - sum(h[i] for h in half) for i, c in enumerate(center))


def _sized(shape, *sizes):
    """The shape, with those of its sizes (name, value) that must stay positive in a rebuild: what makes the shape would turn it over without a word."""
    shape._sizes = [q for q in sizes if isinstance(q[1], Expr)] or None
    return shape


def _unit(a):
    if len(a) != 3:
        raise ValueError(f"a direction needs three coordinates, not {len(a)}")
    if all(_val(x) == 0 for x in a):
        raise ValueError("a direction must not be zero")
    if all(not isinstance(x, Expr) for x in a):
        n = _math.sqrt(_dot(a, a))
        return tuple(x / n for x in a)
    n = sqrt(_dot(a, a))
    return tuple(x / n for x in a)


def _frame(normal, xdir=None):
    """Right-handed unit frame (x, y, n)."""
    n = _unit(normal)
    if xdir is None:
        v = [_val(c) for c in n]
        xdir = (1.0, 0.0, 0.0) if abs(v[0]) < 0.9 else (0.0, 1.0, 0.0)
    d = _dot(xdir, n)
    x = _unit(tuple(a - d * b for a, b in zip(xdir, n)))
    return x, _cross(n, x), n


def _place(x):
    """Coordinates in a text; what is only rounding is 0."""
    big = max(map(abs, x), default=0)
    return "(" + ", ".join(f"{0.0 if abs(q) < 1e-12 * big else q:.6g}" for q in x) + ")"


class _Entity:
    def __init__(self, model, index):
        self.model, self.index = model, index

    def __getattr__(self, name):                                        # only reached for names that do not exist
        raise _no_attribute(self, name, _PLACES.get(type(self).__name__, {}))

    def __eq__(self, o):
        return type(self) is type(o) and self.model is o.model and self.index == o.index

    def __hash__(self):
        return hash((type(self).__name__, self.index))

    def __repr__(self):
        return f"<{type(self).__name__} {self.index}: {self._text()}>"

    def _text(self):
        """What it is and where, for messages and notebooks."""
        tags = "" if isinstance(self, Vertex) or not self.tags else ", tags " + ", ".join(map(repr, self.tags))
        if isinstance(self, Vertex):
            return _place(self.point)
        if isinstance(self, Edge):
            return f"{self.type}, length {self.length:.6g}, middle {_place(self.midpoint)}{tags}"
        return f"{self.type}, area {self.area:.6g}, {'normal ' + _place(self.normal) + ' ' if self.type == 'plane' else ''}at {_place(self.point)}{tags}"


class Vertex(_Entity):
    """Vertex of a shape.

    Vertices are obtained from :attr:`Shape.vertices` or :attr:`Edge.vertices`. Two objects are equal if they stand for the
    same vertex of the same model.

    See :doc:`/guide/04_topology`.

    Parameters
    ----------
    model : Model
        Model that owns the vertex.
    index : int
        Number of the vertex in the model.

    See Also
    --------
    Edge, Face, Shape

    Examples
    --------
    >>> import structcad as sc
    >>> b = sc.Model().box(3, 2, 1)
    >>> max(tuple(v.point) for v in b.vertices)
    (3.0, 2.0, 1.0)
    """

    @property
    def point(self):
        """Coordinates at the current parameter values.

        Returns
        -------
        tuple of float
            ``(x, y, z)``.
        """
        return self.model._m.vertex_x(self.index)

    @property
    def expr(self):
        r"""Coordinates as expressions, usable to define further geometry.

        Returns
        -------
        tuple of Expr
            ``(x, y, z)``.

        Notes
        -----
        A vertex made by a construction has explicit coordinates. A vertex made by an intersection is known only implicitly, as
        the solution :math:`x(p)` of :math:`F(x, p) = 0`, where the rows of :math:`F` are the equations of the surfaces and curves
        that meet there. Its derivatives follow from the implicit function theorem,
        :math:`dx/dp = -(\partial F/\partial x)^{-1}\,\partial F/\partial p`.

        Expressions of implicit vertices cannot be carried to another model, so a shape built on them cannot be rebuilt with
        :meth:`Shape.rebuild`; those of explicit vertices can.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(a=2.0)
        >>> v = m.box(m["a"], 1, 1).vertices[1]
        >>> v.point
        (2.0, 0.0, 0.0)
        >>> print((2 * v.expr[0]).value)
        4.0
        """
        return self.model._m.vexpr(self.index)


class Edge(_Entity):
    """Edge of a shape.

    Edges are obtained from :attr:`Shape.edges` or :attr:`Face.edges`. Two objects are equal if they stand for the same edge
    of the same model.

    See :doc:`/guide/04_topology`.

    Parameters
    ----------
    model : Model
        Model that owns the edge.
    index : int
        Number of the edge in the model.

    See Also
    --------
    Vertex, Face, Shape

    Notes
    -----
    Every edge has two different ends. A full circle or ellipse therefore consists of two edges.

    Examples
    --------
    >>> import structcad as sc
    >>> b = sc.Model().box(3, 2, 1)
    >>> upright = [e for e in b.edges if abs(e.tangent[2]) > 0.99]
    >>> len(upright), round(upright[0].length, 9)
    (4, 1.0)
    """

    @property
    def _i(self):
        return self.model._m.edge_info(self.index)
    type = property(lambda s: s._i["type"], doc="""Kind of curve.

        Returns
        -------
        str
            ``"line"``, ``"circle"``, ``"ellipse"``, ``"nurbs"``, or ``"intersection"`` for any other curve in which two surfaces meet. An intersection
            that is a line or a circle has this name: the rim where a cylinder goes straight through a plane is a ``"circle"``, that of an inclined
            cylinder an ``"intersection"``. The position of the two surfaces decides, with 1e-9 for directions (radians) and relative distances, far above the rounding
            of a rebuild; planes that are given as splines are not recognised.
        """)
    midpoint = property(lambda s: s._i["mid"], doc="""Point at the middle of the parameter range.

        Returns
        -------
        tuple of float
            ``(x, y, z)``, the same as ``point_at(0.5)``. Except on lines and circles it is in general not halfway along the length.

        See Also
        --------
        Edge.centroid : Centre of the length, which on a curved edge is beside the curve.
        """)
    tags = property(lambda s: s._i["tags"], doc="""Tags of the edge.

        Returns
        -------
        list of str
            Names given by :meth:`Edge.tag` or :meth:`Shape.tag`.
        """)
    vertices = property(lambda s: [Vertex(s.model, i) for i in s._i["verts"]], doc="""Start and end of the edge.

        Returns
        -------
        list of Vertex
            The two ends, in the direction of the edge.
        """)

    @property
    def length(self):
        """Length of the edge.

        Returns
        -------
        float
            Length in the unit of the model.

        See Also
        --------
        Shape.measure : Lengths with their derivatives.

        Notes
        -----
        The integral of :math:`|dx/df|` over the edge, by the rules described in :meth:`Shape.measure`. An intersection edge is integrated on the exact curve
        and not on an approximation.
        """
        return self.model._m.measured(_core.Body.of([], [self.index], []), 1)[0]

    @property
    def centroid(self):
        r"""Centroid of the length.

        Returns
        -------
        tuple of float
            ``(x, y, z)``. On a line it is :attr:`midpoint`; on a curved edge it is in general not a point of the edge.

        See Also
        --------
        Edge.midpoint : A point on the edge.
        Edge.measure : The centroid with its derivatives.

        Notes
        -----
        The integral :math:`\frac{1}{L} \int x \, ds` over the edge, by the rules described in :meth:`Shape.measure`.

        Examples
        --------
        >>> import structcad as sc
        >>> tuple(sc.Model().line((0, 0, 0), (4, 2, 0)).edges[0].centroid)
        (2.0, 1.0, 0.0)
        """
        return tuple(self.model._m.measured(_core.Body.of([], [self.index], []), 1)[1:4])

    def measure(self):
        """Measure, centroid and second moments of this face or edge, with their derivatives.

        See :doc:`/guide/10_mass_properties`.

        Returns
        -------
        dict
            As :meth:`Shape.measure`: ``measure`` is the area of a face or the length of an edge; with ``centroid``, ``moments``, and ``d_measure``,
            ``d_centroid``, ``d_moments``, whose last axis stands for the parameters in the order of :attr:`Model.names`.

        See Also
        --------
        Shape.measure : Theory, and the same for a whole shape.

        Notes
        -----
        The derivatives hold for the edge or face as it moves with its ends or its outline.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=2.0)
        >>> arc = m.arc(m["r"], 0, sc.rad(180)).edges[0]
        >>> q = arc.measure()                                   # the centroid of a half circle is at 2 r / pi
        >>> print(round(arc.centroid[1], 6), q["d_centroid"][1].round(6), q["d_measure"].round(6))
        1.27324 [0.63662] [3.141593]
        """
        return Shape(self.model, _core.Body.of(*(([], [self.index]) if isinstance(self, Edge) else ([self.index], [])), [])).measure()

    def point_at(self, f):
        """Point at a fraction of the parameter range.

        Parameters
        ----------
        f : float
            Fraction, 0 at the start and 1 at the end; values outside are moved to the nearest end.

        Returns
        -------
        tuple of float
            ``(x, y, z)``.

        See Also
        --------
        Edge.expr_at : The same point as expressions.
        Edge.stations : Places at equal lengths.

        Notes
        -----
        On a curve the fraction divides the range between the parameters of both ends evenly. On an intersection of two surfaces the point is the common
        point of both and of a plane across the edge, whose place follows the fraction. The point at a given fraction moves with the ends when the
        parameters of the model change; the nodes of a mesh on the edge use the same rule.
        """
        return self.model._m.edge_point(self.index, f)

    @property
    def tangent(self):
        """Unit vector along the edge at :attr:`midpoint`, from start to end.

        Returns
        -------
        tuple of float
            Direction of length 1.

        See Also
        --------
        Edge.tangent_at : At other points.

        Examples
        --------
        Round the upright edges of a box.

        >>> import structcad as sc
        >>> sc.Model().box(4, 3, 2).fillet(0.5, lambda e: abs(e.tangent[2]) > 0.99)
        <Shape solids=1 faces=10 edges=24 vertices=16>
        """
        return self.tangent_at(0.5)

    def tangent_at(self, f):
        """Unit vector along the edge at a fraction of the parameter range.

        Parameters
        ----------
        f : float
            Fraction, 0 at the start and 1 at the end.

        Returns
        -------
        tuple of float
            Direction of length 1, from start to end.

        See Also
        --------
        Edge.point_at : The point there.
        """
        t = self.model._m.edge_tangent(self.index, f)
        n = _math.hypot(*t)
        return tuple(x / n for x in t) if n > 0 else tuple(t)

    @property
    def curvature(self):
        """Curvature at :attr:`midpoint`: one over the radius of the circle that fits best there, 0 on a line.

        Returns
        -------
        float
            Curvature, 1/length.

        See Also
        --------
        Edge.curvature_at : The vector, at any point.
        Edge.curvature_expr_at : With derivatives.

        Examples
        --------
        >>> import structcad as sc
        >>> [round(e.curvature, 12) for e in sc.Model().circle(4).edges]
        [0.25, 0.25]
        """
        return _math.hypot(*self.curvature_at(0.5))

    def curvature_at(self, f):
        r"""Curvature vector at a fraction of the parameter range.

        Parameters
        ----------
        f : float
            Fraction, 0 at the start and 1 at the end.

        Returns
        -------
        tuple of float
            Vector square to the edge that points to the centre of the circle that fits best. Its length is the curvature, 1/length.

        Raises
        ------
        ValueError
            On an intersection of two surfaces, where they have one tangent plane or one of them has no normal.

        See Also
        --------
        Edge.point_at, Edge.tangent_at

        Notes
        -----
        With the first two derivatives of the curve and the unit vector :math:`t` along it the vector is :math:`k = (x'' - t\,(t \cdot x'')) / |x'|^2`. An intersection of two surfaces has
        no curve of its own: there :math:`k` is the vector square to :math:`t` with the components :math:`k \cdot n_i = \kappa_i` along both normals, where :math:`\kappa_i` is the normal
        curvature of the surface :math:`i` in the direction :math:`t`, a quotient of its fundamental forms. Both are exact. At a joint of a spline the value is that of the side towards the end.

        Examples
        --------
        >>> import structcad as sc
        >>> e = sc.Model().arc3((3, 0, 0), (0, 3, 0), (-3, 0, 0)).edges[0]
        >>> [round(x, 9) + 0.0 for x in e.curvature_at(0.5)]
        [0.0, -0.333333333, 0.0]
        """
        return self.model._m.edge_curvature(self.index, f)

    def curvature_expr_at(self, f):
        """Curvature at a fraction of the parameter range, as an expression with derivatives.

        Parameters
        ----------
        f : float
            Fraction, 0 at the start and 1 at the end.

        Returns
        -------
        Expr or float
            Curvature, 1/length; 0.0 on a line.

        Raises
        ------
        ValueError
            If the edge is not a line, a circle or a whole spline: on other curves the place itself moves along the edge with the parameters.

        See Also
        --------
        Edge.curvature_at : Numbers for every edge.
        Edge.expr_at : The point.

        Notes
        -----
        On an interpolating spline whose points move, the place keeps its fraction between two of these points, as in :meth:`expr_at`.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=4.0)
        >>> k = m.circle(m["r"]).edges[0].curvature_expr_at(0.3)
        >>> round(float(k), 12), round(float(m.line((0, 0, 0), (k, 0, 0)).measure()["d_measure"][0]), 9)
        (0.25, -0.0625)
        """
        if self.type == "line":
            return 0.0
        k = self.model._m.edge_curvature_expr(self.index, f)
        if k is not None:
            return sqrt(_dot(k, k))
        from .features import circle
        try:
            r = circle(self)[1]
            # the edge may be a circle at the present values only: then circles through other points of it change differently
            x = [self.expr_at(q) for q in (0.1, 0.4, 0.8)]
            a, b = _vsub(x[1], x[0]), _vsub(x[2], x[0])
            n = _cross(a, b)
            c = _cross(tuple(_dot(a, a) * v - _dot(b, b) * u for u, v in zip(a, b)), n)
            d = self.model.line((0, 0, 0), (1 + (sqrt(_dot(c, c)) / (2 * _dot(n, n)) - r) / _val(r), 0, 0)).measure()["d_measure"]
            if max(map(abs, d), default=0) > 1e-7 * max(1, *map(abs, self.model.line((0, 0, 0), (r / _val(r), 0, 0)).measure()["d_measure"])):
                raise ValueError
            return 1 / r
        except ValueError:
            raise ValueError(f"curvature_expr_at(): the edge at {tuple(round(x, 6) for x in self.midpoint)} is no line, circle or whole spline: its curvature has no derivative here, curvature_at() gives the number") from None

    @property
    def faces(self):
        """Faces of the shape that meet at the edge.

        Returns
        -------
        list of Face
            Two for an edge of a solid, one at the free side of a sheet, none for a wire.

        Raises
        ------
        ValueError
            If the edge was not taken from a shape.

        See Also
        --------
        Face.edges

        Examples
        --------
        Round the edges around the top of a cylinder, whose tag is on the face and not on the edges.

        >>> import structcad as sc
        >>> pin = sc.Model().cylinder(3, 8)
        >>> pin.fillet(0.5, lambda e: any("end" in f.tags for f in e.faces))
        <Shape solids=1 faces=6 edges=10 vertices=6>
        """
        s = getattr(self, "_shape", None)
        if s is None:
            raise ValueError("the faces at an edge depend on the shape: take the edge from Shape.edges, or from a rule edge -> bool")
        if s._around is None:
            s._around = {}
            for f in s.faces:
                for loop in f._i["loops"]:
                    for e, _ in loop:
                        if f not in s._around.setdefault(e, []):
                            s._around[e].append(f)
        return list(s._around.get(self.index, ()))

    @property
    def angle(self):
        r"""Angle between the two faces of the shape that meet at the edge, 0 where they join smoothly.

        Returns
        -------
        float or None
            Largest angle between the tangent planes along the edge, in radians: 0 if one face continues the other, pi/2 at the edges of a box, pi
            where the surface turns back on itself. None if the edge does not have exactly two faces: edges of wires, borders of sheets, T joints.

        Raises
        ------
        ValueError
            If the edge does not come from a shape: which faces meet at it depends on the shape, so it has to be taken from :attr:`Shape.edges`.

        See Also
        --------
        Edge.smooth, Edge.concave

        Notes
        -----
        The angle is the one through which the direction turns when the edge is crossed, that is, :math:`\pi` minus the dihedral angle at convex and
        at concave edges alike; it is never negative, and :attr:`concave` tells the side. On a curved face it is taken at twelve points inside the edge, and the largest one counts.

        Examples
        --------
        >>> import math, structcad as sc
        >>> b = sc.Model().box(1, 1, 1)
        >>> print(max(abs(e.angle - math.pi / 2) for e in b.edges) < 1e-12)
        True
        """
        s = getattr(self, "_shape", None)
        if s is None:
            raise ValueError("the angle at an edge depends on the shape: take the edge from Shape.edges, or from a rule edge -> bool")
        if s._angles is None:
            s._angles = self.model._m.edge_angles(s._b)
        return s._angles.get(self.index)

    def _side(self):
        s = getattr(self, "_shape", None)
        if s is None:
            raise ValueError("the side of an edge depends on the shape: take the edge from Shape.edges, or from a rule edge -> bool")
        if s._sides is None:
            s._sides = self.model._m.edge_sides(s._b)
        return s._sides.get(self.index, 0)

    @property
    def concave(self):
        """Whether the solid has an inner corner at the edge, as where a boss stands on a plate.

        Returns
        -------
        bool
            True where a fillet adds material. False at convex and at smooth edges, and where there is no single answer: edges of wires and sheets, and
            edges at a face that two solids share.

        Raises
        ------
        ValueError
            As :attr:`angle`.

        See Also
        --------
        Edge.convex, Edge.angle

        Notes
        -----
        If the edge changes from convex to concave on its way, the place with the largest :attr:`angle` counts.

        Examples
        --------
        Round the foot of a boss, wherever it stands:

        >>> import structcad as sc
        >>> m = sc.Model()
        >>> part = m.box(40, 40, 5) + m.cylinder(8, 20, origin=(20, 20, 0))
        >>> sum(e.concave for e in part.edges)
        2
        >>> part = part.fillet(3, lambda e: e.concave)
        """
        return self._side() < 0

    @property
    def convex(self):
        """Whether the solid has an outer corner at the edge, as at the edges of a box.

        Returns
        -------
        bool
            True where a fillet removes material. False at concave and at smooth edges, and where :attr:`concave` has no answer either.

        Raises
        ------
        ValueError
            As :attr:`angle`.

        See Also
        --------
        Edge.concave, Edge.angle

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> part = m.box(4, 4, 1) + m.box(1, 4, 3)
        >>> sum(e.convex for e in part.edges), sum(e.concave for e in part.edges)
        (17, 1)
        """
        return self._side() > 0

    @property
    def smooth(self):
        """Whether the two faces at the edge continue each other without a corner.

        Returns
        -------
        bool
            True if :attr:`angle` is below 1e-6 rad. False also if the edge does not have exactly two faces.

        Raises
        ------
        ValueError
            As :attr:`angle`.

        Examples
        --------
        Edges of a rounded box: every fillet joins its two faces along two smooth edges.

        >>> import structcad as sc
        >>> b = sc.Model().box(2, 1, 1)
        >>> r = b.fillet(0.1, [e for e in b.edges if abs(e.tangent[2]) > 0.5])
        >>> sum(e.smooth for e in r.edges), len(r.edges)
        (8, 24)
        """
        a = self.angle
        return a is not None and a < 1e-6

    def expr_at(self, f):
        """Point at a fraction of the parameter range, as expressions.

        Parameters
        ----------
        f : float
            Fraction, 0 at the start and 1 at the end.

        Returns
        -------
        tuple of Expr
            ``(x, y, z)``, usable to define further geometry.

        See Also
        --------
        Vertex.expr : Coordinates of a vertex; the same limit holds for :meth:`Shape.rebuild`.
        Edge.stations : Places at fractions of the length, without this limit.

        Notes
        -----
        The derivatives follow a place on the curve. On an interpolating spline whose points move it keeps its fraction between two of these points,
        not the fraction `f` of the whole range; the two differ along the curve only.
        """
        return self.model._m.eexpr(self.index, f)

    def stations(self, n=None, start=None, end=None, *, spacing=None, side=None, normal=None, face=None, up=None):
        """Places at equal lengths along the edge, from its start to its end; see :meth:`Shape.stations` for the arguments.

        See :doc:`/stations`.

        Parameters
        ----------
        n : int or list of float or Expr, optional
            Number of places, both ends included, or fractions of the length from 0 to 1.
        start, end : float, Expr or tuple, optional
            First and last place: a length from the start of the edge, or a point on it. Default: the whole edge.
        spacing : float or Expr, optional
            Distance between the places along the edge (length), instead of `n`.
        side : {"left", "right", "above", "below"}, optional
            Side of the normals.
        normal : tuple, optional
            Normal of the plane of the edge.
        face : Face or Shape, optional
            Sheet on which the edge lies.
        up : tuple, optional
            Direction whose part at right angles to the edge is the normal.

        Returns
        -------
        structcad.stations.Stations
            Places with points, tangents and normals as expressions.

        See Also
        --------
        Shape.stations : Along a whole wire.
        Edge.expr_at : A place at a fraction of the parameter, which is in general not a fraction of the length.

        Notes
        -----
        The direction is that of the edge, from ``vertices[0]`` to ``vertices[1]``. For :meth:`Shape.rebuild` the edge must come from :attr:`Shape.edges` of a
        shape with a recipe; it is found again on the rebuilt curve as the tags are. If this is not clear, it is refused, and :meth:`Shape.stations` with ``edges=`` is the way.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(a=3.0)
        >>> e = m.box(m["a"], 1, 1).edges[0]
        >>> [round(s.distance.value / e.length, 9) for s in e.stations(3)]
        [0.0, 0.5, 1.0]
        """
        from .stations import _One, make
        return make(_One(self), n, start, end, spacing, side, normal, face, up, "after")

    def tag(self, name):
        """Add a tag to the edge.

        See :doc:`/guide/02_parameters`.

        Parameters
        ----------
        name : str
            Tag.

        Returns
        -------
        Edge
            The edge itself.

        See Also
        --------
        Shape.tag : Tag for all entities of a shape.

        Notes
        -----
        The tag belongs to the edge, so every shape that contains it has the tag. :meth:`Shape.rebuild` gives it to the edges at the
        same place on the rebuilt curve, see there.
        """
        self.model._m.tag_edge(self.index, name)
        self.model._mark(self, name)
        return self


class Face(_Entity):
    """Face of a shape.

    Faces are obtained from :attr:`Shape.faces` or :meth:`Shape.faces_with`. Two objects are equal if they stand for the same
    face of the same model.

    See :doc:`/guide/03_geometry`.

    Parameters
    ----------
    model : Model
        Model that owns the face.
    index : int
        Number of the face in the model.

    See Also
    --------
    Vertex, Edge, Shape

    Notes
    -----
    Every face is a part of one surface, laid out in a regular chart :math:`S(u, v)`. Faces that would go all the way around a
    surface of revolution are made of two halves, so a full cylinder has two side faces.

    Examples
    --------
    >>> import structcad as sc
    >>> b = sc.Model().box(3, 2, 1)
    >>> top = max(b.faces, key=lambda f: f.centroid[2])
    >>> top.type, round(top.area, 9), tuple(top.normal)
    ('plane', 6.0, (0.0, -0.0, 1.0))
    """

    @property
    def _i(self):
        return self.model._m.face_info(self.index)
    type = property(lambda s: s._i["type"], doc="""Kind of surface.

        Returns
        -------
        str
            ``"plane"``, ``"cylinder"``, ``"cone"``, ``"sphere"``, ``"torus"`` or ``"nurbs"``.
        """)
    tags = property(lambda s: s._i["tags"], doc="""Tags of the face.

        Returns
        -------
        list of str
            Names given by the operation that made the face, e.g. ``"xmin"`` for a box or ``"fillet"``, by :meth:`Face.tag`, by
            :meth:`Shape.tag`, or in an imported file. The tags are passed on by the operations.
        """)
    point = property(lambda s: s._i["point"], doc="""Point inside the face.

        Returns
        -------
        tuple of float
            ``(x, y, z)``, at which :attr:`normal` is given.
        """)
    _side = 1                                                          # -1 if the chart normal points into the solid the face was taken from

    @property
    def normal(self):
        r"""Unit normal at :attr:`point`.

        Returns
        -------
        tuple of float
            For a face taken from a solid (:attr:`Shape.faces`) the normal that points out of the solid; for a face between two
            solids of a shape, out of the first one. For a sheet, the direction of :math:`S_u \times S_v` of the chart.
        """
        n = self._i["normal"]
        return tuple(n) if self._side > 0 else tuple(0.0 - x for x in n)

    @property
    def edges(self):
        """Edges of the face.

        Returns
        -------
        list of Edge
            Edges of the outline, then those of the holes, each once.
        """
        return [Edge(self.model, e) for e in dict.fromkeys(e for loop in self._i["loops"] for e, _ in loop)]

    @property
    def area(self):
        """Area of the face.

        Returns
        -------
        float
            Area in the unit of the model, squared.

        See Also
        --------
        Shape.measure : Areas with their derivatives.
        """
        return self.model._m.measured(_core.Body.of([self.index], [], []), 2)[0]

    @property
    def centroid(self):
        """Centroid of the area.

        Returns
        -------
        tuple of float
            ``(x, y, z)``. On a curved face it is in general not a point of the face.

        See Also
        --------
        Face.point : A point on the face.
        Face.measure : The centroid with its derivatives.
        """
        return tuple(self.model._m.measured(_core.Body.of([self.index], [], []), 2)[1:4])

    measure = Edge.measure

    def spline(self, tol=None, box=False):
        """The face as one rational B-spline surface, with derivatives and trimming, for isogeometric analysis.

        Parameters
        ----------
        tol : float, optional
            Largest distance from an offset of a spline surface, the only surface without an exact rational form; default 1e-9 of the size of the face.
        box : bool, default False
            Plane and spherical faces: use the box of the outline in the chart of the surface, without regard to the edges.

        Returns
        -------
        structcad.splines.SplineFace
            Degrees, knots, control points and weights with their derivatives, the outline in the chart, and quadrature on cut elements.

        See Also
        --------
        structcad.splines.edge_quadrature : Coupling of faces along their edges.

        Notes
        -----
        See :class:`structcad.splines.SplineFace` for the form of the patch on every kind of surface.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(a=2.0)
        >>> s = m.rect(m["a"], 1).faces[0].spline()
        >>> s.degrees, s.whole, s.d_points[1, 0, :, 0].tolist()
        ((1, 1), True, [1.0, 0.0, 0.0])
        """
        from .splines import SplineFace
        return SplineFace(self, tol, box)

    def tag(self, name):
        """Add a tag to the face.

        See :doc:`/guide/02_parameters`.

        Parameters
        ----------
        name : str
            Tag.

        Returns
        -------
        Face
            The face itself.

        See Also
        --------
        Shape.tag : Tag for all entities of a shape.

        Notes
        -----
        The tag belongs to the face, so every shape that contains it has the tag. :meth:`Shape.rebuild` gives it to the faces at the
        same place on the rebuilt surface, see there.
        """
        self.model._m.tag_face(self.index, name)
        self.model._mark(self, name)
        return self


# names of other programs for operations of a shape
_ELSEWHERE = dict(union="fuse() or +", join="fuse() or +", subtract="cut() or -", difference="cut() or -", intersect="common() or &", intersection="common() or &", split="fragment() or |", move="translate()", moved="translate()",
                  rotated="rotate()", bounding_box="bbox", center_of_mass="centroid", center="centroid, or the middle of bbox", mass="volume and a density, or structcad.structural.mass_properties()", save="export()", to_step="export('part.step')",
                  round="fillet()", hollow="shell()", select="a tag or a rule as argument of the operation, faces_with(), or a comprehension over faces and edges", surface_area="area", is_valid="check(), a list that is empty for a sound shape")
# the same for the entities; other words are compared with the names that exist
_PLACES = dict(Edge=dict(center="centroid, or midpoint, which is on the edge", centre="centroid, or midpoint, which is on the edge", middle="midpoint", point="midpoint, or point_at(f)", start="vertices[0].point", end="vertices[1].point", direction="tangent", normal="tangent, or the normal of one of faces",
                         radius="1 / curvature", expr="expr_at(f)", bbox="centroid and vertices"),
               Face=dict(center="centroid, or point, which is on the face", centre="centroid, or point, which is on the face", midpoint="point, or centroid", vertices="edges, whose vertices they are", bbox="shape.sheet([face]).bbox"),
               Vertex={k: "point" for k in ("x", "y", "z", "position", "location", "coordinates", "centroid", "midpoint", "center")})
_MOVES = ("_translate", "_rotate", "_mirror", "_scale")


def _parts_of(a):
    """Shapes among the arguments of an operation."""
    if isinstance(a, dict):
        a = a.values()
    return [a] if isinstance(a, Shape) else [s for x in a for s in _parts_of(x)] if isinstance(a, (tuple, list, type({}.values()))) else []


class _Rule:
    """Rule of a rebuilt shape. The user wrote it with the parameters of the first model, e.g. ``lambda e: e.midpoint[2] > m["t"].value``; while it runs they have the values of the rebuild."""
    def __init__(self, rule, *through):
        self.rule, self.through = rule, through

    def __call__(self, *a):
        before = _core.look(self.through)
        try:
            return self.rule(*a)
        finally:
            _core.look(before)


class Shape:
    """Immutable set of solids, sheets, wires and points of one model.

    Shapes are made by the methods of :class:`Model` and by the operations of this class, which return new shapes. The
    operators ``+``, ``-``, ``&`` and ``|`` stand for :meth:`fuse`, :meth:`cut`, :meth:`common` and :meth:`fragment`.

    See :doc:`/guide/01_overview`.

    Parameters
    ----------
    model : Model
        Model that owns the shape.
    body : _core.Body
        Entities of the shape in the kernel.
    recipe : tuple, optional
        Operation that made the shape and its arguments. Without it, the default, the shape cannot be rebuilt.

    Attributes
    ----------
    info : dict
        What the operation that made the shape reports, for example the achieved error of an approximation.

    See Also
    --------
    Model : Parameters and constructions.
    structcad.mesh.FEMesh : Meshes of a shape.

    Notes
    -----
    All shapes that are combined must belong to the same model; others are refused with a ValueError. The same holds for
    expressions, and for faces, edges and vertices that select parts.

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model(r=0.5)
    >>> plate = m.box(4, 2, 0.5) - m.cylinder(m["r"], 1, origin=(2, 1, -0.25))
    >>> print(round(plate.volume, 6))
    3.607301
    >>> print(round(plate.rebuild(r=0.25).volume, 6))
    3.901825
    """

    def __init__(self, model, body, recipe=None):
        self.info = {}
        if isinstance(body, tuple):
            body, self.info = body
        self.model, self._b, self._recipe = model, body, recipe
        self._of, self._touch = None, None                              # shape that a solid was taken from; see _contacts()
        self._sizes = None                                              # see _sized()
        self._groups = None                                             # tools of a Boolean operation that were one operand
        self._angles = None                                             # angles at the edges, see Edge.angle
        self._sides = None                                              # convex or concave, see Edge.concave
        self._around = None                                             # faces at every edge, see Edge.faces
        self._sets = None                                               # numbers of the faces, edges and vertices, see _numbers()
        self._named = [None, None]                                      # faces and edges by tag, see _with_tag()

    # -- content
    @property
    def solids(self):
        """Solids of the shape.

        Returns
        -------
        list of Shape
            One shape per solid. They have no recipe, so they cannot be rebuilt; rebuild the whole shape and take its solids.
        """
        r = [Shape(self.model, self._b.solid(i)) for i in range(self._b.n_solids)]
        for s in r:
            s._of = self
        return r

    def _ent(self):
        return self.model._m.entities(self._b)

    def _numbers(self):
        """Numbers of the faces, edges and vertices as sets, listed once: what a shape consists of does not change."""
        if self._sets is None:
            self._sets = tuple(map(frozenset, self._ent()))
        return self._sets

    def _with_tag(self, kind, tag):
        """Faces or edges with this tag of their own. The table is made again after a new tag or shape in the model: both move its clock."""
        k = kind is Edge
        if self._named[k] is None or self._named[k][0] != self.model._time:
            table = {}
            for q in self.edges if k else self.faces:
                for t in q.tags:
                    table.setdefault(t, []).append((q.index, None if k else q._side))
            self._named[k] = self.model._time, table
        r = [(kind(self.model, i), side) for i, side in self._named[k][1].get(tag, ())]
        for q, side in r:
            if k:
                q._shape = self
            elif side < 0:
                q._side = -1
        return [q for q, _ in r]

    @property
    def faces(self):
        """Faces of the shape.

        See :doc:`/guide/04_topology`.

        Returns
        -------
        list of Face
            Faces of the solids and of the sheets, each once.

        Examples
        --------
        >>> import structcad as sc
        >>> b = sc.Model().box(3, 2, 1)
        >>> len(b.faces), sorted({round(f.area, 9) for f in b.faces})
        (6, [2.0, 3.0, 6.0])
        """
        b, side = self._b, {}
        for i in range(b.n_solids):
            for shell in b.shells(i):
                for f, s in shell:
                    side.setdefault(f, s)
        r = [Face(self.model, i) for i in self._ent()[0]]
        for f in r:
            if side.get(f.index, 1) < 0:
                f._side = -1
        return r

    @property
    def edges(self):
        """Edges of the shape.

        Returns
        -------
        list of Edge
            Edges of the faces and of the wires, each once.
        """
        r = [Edge(self.model, i) for i in self._ent()[1]]
        for e in r:
            e._shape = self
        return r

    @property
    def vertices(self):
        """Vertices of the shape.

        Returns
        -------
        list of Vertex
            Ends of the edges and single points, each once.
        """
        return [Vertex(self.model, i) for i in self._ent()[2]]

    @property
    def dim(self):
        """Highest dimension of the content.

        Returns
        -------
        int
            3 with solids, 2 with sheets, 1 with wires, 0 with points only or if the shape is empty.
        """
        return 3 if self._b.n_solids else 2 if self._b.free_faces else 1 if self._b.free_edges else 0

    def faces_with(self, tag):
        """Faces that have a tag.

        See :doc:`/guide/02_parameters`.

        Parameters
        ----------
        tag : str
            Tag, or several as in ``"lid & zmax"``: the faces that have all of them.

        Returns
        -------
        list of Face
            Possibly empty.

        Examples
        --------
        >>> import structcad as sc
        >>> top, = sc.Model().box(3, 2, 1).faces_with("zmax")
        >>> print(round(top.area, 9))
        6.0

        Those with two or more tags, here the top of a box that has a name of its own:

        >>> lid = sc.Model().box(3, 2, 1).tag("lid")
        >>> len(lid.faces_with("lid")), len(lid.faces_with("lid & zmax"))
        (6, 1)
        """
        r = self._with_tag(Face, tag)
        if not (two := _both(tag)):
            return r
        have = set.intersection(*({f.index for f in self._with_tag(Face, t)} for t in two)) | {f.index for f in r}
        return [f for f in self.faces if f.index in have] if have else []

    def edges_with(self, tag):
        """Edges that have a tag of their own; the tag of a face is not one of its edges.

        See :doc:`/guide/02_parameters`.

        Parameters
        ----------
        tag : str
            Tag, or several as in ``"zmax & ymax"``: the edges that belong to all of them, by a tag of their own or of a face at the edge, as in :meth:`fillet`.

        Returns
        -------
        list of Edge
            Possibly empty.

        See Also
        --------
        faces_with : The same for faces.
        Edge.tag : Give the tag.

        Examples
        --------
        >>> import structcad as sc
        >>> b = sc.Model().box(3, 2, 1)
        >>> _ = b.edges[0].tag("weld")
        >>> [round(e.length, 9) for e in b.edges_with("weld")]
        [3.0]
        >>> [round(e.length, 9) for e in b.edges_with("zmax & ymax")]
        [3.0]
        """
        own = self._with_tag(Edge, tag)
        if own or not (two := _both(tag)):
            return own
        of = {t: {e for f in self.faces if t in f.tags for loop in f._i["loops"] for e, _ in loop} for t in two}
        return [e for e in self.edges if all(e.index in of[t] or t in e.tags for t in two)]

    def sheet(self, faces=None):
        """Single faces of a solid or a sheet as a sheet of their own.

        See :doc:`/guide/04_topology`.

        Parameters
        ----------
        faces : list of Face, str or callable, optional
            Faces to take: a list, a tag, or a rule ``face -> bool``. Default: all. Tags and rules are evaluated again by :meth:`rebuild`; a list
            cannot be rebuilt.

        Returns
        -------
        Shape
            The faces as a sheet, with their tags. They keep their edges, so faces that were neighbours are still joined.

        Raises
        ------
        ValueError
            If no face is selected.

        See Also
        --------
        faces_with, thicken, midsurface, outline

        Notes
        -----
        The normals of faces of a solid point out of it, also in cavities, where they point into the hollow. The shape itself is not changed. A sheet
        is the starting point of a skin with :meth:`thicken`, of a mesh of shell elements and of a surface that cuts other shapes.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=2.0)
        >>> wall = m.cylinder(m["r"], 3).sheet("side")
        >>> print(wall, round(wall.thicken(0.1, side="above").volume, 6))
        <Shape solids=0 faces=2 edges=6 vertices=4> 3.864159
        """
        return self.model._new("_sheet", self, faces)

    def __getattr__(self, name):                                        # only reached for names that do not exist
        raise _no_attribute(self, name, _ELSEWHERE)

    def __repr__(self):
        f, e, v = self._ent()
        return f"<Shape solids={self._b.n_solids} faces={len(f)} edges={len(e)} vertices={len(v)}>"

    # -- Boolean operations
    def _bool(self, o, op, **kw):
        return self.model._new("_boolean", self, *_shapes("a Boolean operation", o), op, **kw)

    def fuse(self, *o, into=None, seams=False):
        r"""Union of two shapes; also ``a + b``.

        See :doc:`/guide/05_booleans`.

        Parameters
        ----------
        *o : Shape
            One or more shapes of the same model.
        into : int, optional
            Number of the solid in `solids` that the added material joins where it touches this solid. Faces that it has in common with other solids of this shape
            are then shared. Only needed if the added material touches several solids that share faces.
        seams : bool, optional
            If True, faces in one surface keep the edges between them, for example as places for loads. By default they are merged as described below.

        Returns
        -------
        Shape
            Union. Solids of this shape that share faces stay separate.

        Raises
        ------
        RuntimeError
            If the result could not be put together.
        ValueError
            If the added material touches several solids that share faces and `into` does not say which of them it joins, or if there is no solid `into`.

        Warns
        -----
        UserWarning
            If the answer was found with a larger tolerance only, because surfaces nearly touch or are nearly the same. The message gives the
            distance up to which they were taken as touching. Also if parts touch only along a line or in a point, with the place: they do not become one sound body there.

        See Also
        --------
        cut, common, fragment, unify
        Model.fuse : Union of many shapes.
        Model.cells : Choice of the parts to keep, by material.

        Notes
        -----
        The operation works on the boundaries of both operands, in the following order: coincident vertices; vertices on edges;
        crossings of edges; vertices and edges on faces; intersection curves of pairs of faces, which are followed step by step
        and corrected by Newton's method; division of every face in its chart by the curves found; union of faces that coincide;
        location of every piece inside, outside or on the boundary of the other operand; choice of the pieces that the operation
        keeps.

        *Tolerance.* Let :math:`d` be the diagonal of the bounding box of the operands and :math:`\tau = 10^{-7} d`. Entities closer than
        :math:`\tau` coincide, and so do two faces that are nowhere farther apart than :math:`2 \tau` where they overlap. A sliver between two
        surfaces thinner than about :math:`20 \tau` can be left out. The answer is then that for touching surfaces, and its volume is off by no more
        than the gap times the area of the smaller operand. All other results are exact up to rounding: the tolerance decides whether things meet and not where. A warning gives this
        bound for unions of shapes that overlap, or miss each other, by about the tolerance.

        *Several solids.* A shape made by :meth:`fragment` has solids that share faces. They stay separate, with their shared faces. Where `o` overlaps them, the
        material stays with the solid that is there. What `o` adds outside of them falls into connected parts, and each part joins the solid that it shares a piece of
        a face with. An edge or a point in common does not count. A part that touches no solid becomes a solid of its own. A part that touches several solids joins
        them into one only if no two of them hang together by shared faces, as a bridge between two separate bodies does. Otherwise a shared face
        would have to vanish, and the operation asks for `into`. The solids of `o` count as one body: faces that they share do not stay.

        *Seams.* Where faces of two operands lie in one surface, as the side of a block and the end of a cylinder of the same width, the edges of one would go on inside the other
        without dividing anything, and end in cusps that no mesh can fill well. Such an edge of a solid is left out and its faces become one, with the tags of both. It stays

        - if it divided the face of an operand already, as after :meth:`fragment` or a union with ``seams=True``;
        - if it has a tag, or if the faces have different tags or colours. The names of the sides of primitives and extrusions (``"xmin"`` to ``"zmax"``, ``"start"``, ``"end"``, ``"side"``) do not count here;
        - if the surfaces are the same only at the current values of the parameters: this is tested as in :meth:`unify`;
        - if the merged face of a cylinder or cone would go round by more than half a turn: a whole cylinder has two faces;
        - between sheets, where it is the joint of two panels, also of two in one plane; :meth:`unify` merges them.

        *Check.* Where entities a little apart were identified, the volumes of :math:`A \cap B`, :math:`A \setminus B` and, for a union, the result have to add up to
        those of the operands within this error, and 40 points of the space have to be on the right side. If this check or the operation fails, it is repeated
        with :math:`10 \tau` and :math:`100 \tau`. An answer found in this way comes with a warning. Only if all three fail, an error is raised.

        New vertices and curves are stored as the solutions of the equations of the surfaces that meet there and not as fitted
        splines. They stay exact when the parameters change, and their derivatives follow from the implicit function theorem.

        Operands may touch along faces, edges or vertices. If they do so only at the current parameter values, the result has no
        derivatives with respect to the parameters that separate them, see :meth:`degenerate_parameters`.

        With several shapes in one call, tools whose bounding boxes are apart are applied together: a plate with 100 holes needs
        one operation instead of 100. The result is the same as one after the other.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> print(round((m.box(1, 1, 1) + m.box(1, 1, 1, origin=(0.5, 0, 0))).volume, 9))
        1.5

        A rib on a plate with a boss of another material touches both, and joins the plate:

        >>> plate, boss = m.box(4, 4, 1), m.box(1, 1, 1, origin=(0, 0, 1))
        >>> rib = m.box(1, 1, 1, origin=(1, 0, 1))
        >>> [round(s.volume, 9) for s in (plate | boss).fuse(rib, into=0).solids]
        [17.0, 1.0]
        """
        if into is not None:
            return self.model._new("_fuse_into", self, list(_shapes("a Boolean operation", *o)), into, **({"seams": True} if seams else {}))
        return self._join(o, 0, seams)

    def _join(self, o, op, seams):
        kw = {"seams": True} if seams else {}
        return self._bool(o[0], op, **kw) if len(o) == 1 else self.model._new("_boolean_many", self, list(_shapes("a Boolean operation", *o)), op, **kw)

    def cut(self, *o, seams=False):
        """Difference of two shapes; also ``a - b``.

        See :doc:`/guide/05_booleans`.

        Parameters
        ----------
        *o : Shape
            One or more shapes of the same model, removed from this one.
        seams : bool, optional
            If True, new faces in one surface keep the edges between them, see :meth:`fuse`.

        Returns
        -------
        Shape
            The part of this shape outside of ``o``. Its new faces have the tags of the faces of ``o``, except for the names ``"xmin"`` to ``"zmax"`` of the sides of
            a box: the floor of a pocket is not the lowest face of anything. Every solid of this shape is cut on its own; what
            is left of the faces that they share stays shared.

        Raises
        ------
        RuntimeError
            If the result could not be put together.

        See Also
        --------
        fuse, common, fragment

        Notes
        -----
        The algorithm and the tolerance are those of :meth:`fuse`.
        If the shapes overlap by about the tolerance only, corners and faces there are taken for the same, and what is cut off is no larger than the error:
        a warning then gives the bound of the error of the volume, the tolerance times the smaller of the two surface areas.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> print(round((m.box(2, 2, 2) - m.box(1, 1, 1)).volume, 9))
        7.0
        """
        return self._join(o, 1, seams)

    def common(self, *o):
        """Intersection of shapes; also ``a & b``.

        See :doc:`/guide/05_booleans`.

        Parameters
        ----------
        *o : Shape
            Shapes of the same model, or one list of them. The result is what all have in common.

        Returns
        -------
        Shape
            The part that both shapes have in common; empty if they are apart. Every solid of this shape gives solids of its own, which keep their shared
            faces. The solids of `o` count as one body.

        Raises
        ------
        ValueError
            If no shape is given.
        RuntimeError
            If the result could not be put together.

        See Also
        --------
        fuse, cut, fragment

        Notes
        -----
        The algorithm and the tolerance are those of :meth:`fuse`. Where the common part is about as thin as this tolerance, the volume can depend on the order of the two shapes, as slivers are left out in one order and not in the other:
        both answers lie within the bound given there, the gap times the area of the smaller operand.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> print(round((m.box(2, 2, 2) & m.box(2, 2, 2, origin=(1, 1, 1))).volume, 9))
        1.0
        """
        if not o:
            raise ValueError("no shapes given")
        s = self
        for q in o:
            s = s._bool(q, 2)
        return s

    def fragment(self, *o):
        """Non-manifold union; also ``a | b``.

        All pieces are kept and share faces, edges and vertices. A mesh of the result is conforming across the pieces.
        A sheet inside a solid gives it nodes, but does not divide it into two solids, also where it goes all the way through: cut with a box, ``(s & half) | (s - half)``.

        See :doc:`/guide/05_booleans`.

        Parameters
        ----------
        *o : Shape
            One or more shapes of the same model.

        Returns
        -------
        Shape
            All pieces: the parts of either shape alone and their common part.

        Raises
        ------
        RuntimeError
            If the result could not be put together.

        Warns
        -----
        UserWarning
            If sheets are joined whose normals are on different sides, with the place. All faces keep their normals; ``heal(orient=True)`` turns them to one side.

        See Also
        --------
        fuse, cut, common
        Model.fragment : The same for many shapes.

        Notes
        -----
        The algorithm and the tolerance are those of :meth:`fuse`, but no piece is removed: the pieces of the faces are collected
        into the cells that they enclose. Free points, wires and sheets are kept as well; a point on a face or an edge becomes a vertex of it.

        Shapes that only touch, with one tangent plane, have no common curve that divides their faces, but share the line of contact as an edge, or the point as a vertex. This holds
        for planes with cylinders, cones, spheres and tori, for cylinders and cones along a common generator, for crossed cylinders, for spheres beside any of these, and for circles about a
        common axis. The place follows from the first of the two surfaces, so nodes there have derivatives with respect to all parameters under which the contact stays; a parameter that would open
        it gives a :class:`DegenerateTopologyWarning`. For other pairs, as an elliptic tube on a plate, a warning says where they touch without being joined; it is looked for once between two
        faces that have no common edge. Another warning says where shapes are apart by less than a hundred times the tolerance: they are joined below the tolerance, 1e-7 of the size, and not above it.

        Examples
        --------
        Two boxes that touch share one face:

        >>> import structcad as sc
        >>> m = sc.Model()
        >>> s = m.box(1, 1, 1) | m.box(1, 1, 1, origin=(1, 0, 0))
        >>> len(s.solids), len(s.faces)
        (2, 11)

        A pipe that lies on a plate shares a line with it:

        >>> pipe = m.cylinder(5, 40, origin=(20, 0, 5), axis=(0, 1, 0)).sheet("side")
        >>> r = pipe | m.rect(40, 40)
        >>> [e.length for e in r.edges if sum(e.index in {q.index for q in f.edges} for f in r.faces) == 4]
        [40.0]
        """
        return self._bool(o[0], 3) if len(o) == 1 else self.model._new("_boolean_many", self, list(_shapes("a Boolean operation", *o)), 3)
    __add__, __sub__, __and__, __or__ = fuse, cut, common, fragment

    def unify(self):
        """Merge neighbouring faces of one surface and collinear edges, whatever tags they have.

        See :doc:`/guide/05_booleans`.

        Returns
        -------
        Shape
            Same geometry with fewer faces and edges.

        See Also
        --------
        fuse

        Notes
        -----
        Faces and edges are merged only if they stay coplanar or collinear when the parameters change. This is tested at the
        current values and at two slightly changed sets of values. Curved faces are merged only if they are pieces of one and the
        same surface, or of equal cylinders, cones, spheres or tori. A merged face of a cylinder or cone covers at most half a turn. :meth:`fuse` and :meth:`cut` do
        this for the edges that they make, and leave those that were there before.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> s = m.box(1, 1, 1).fuse(m.box(1, 1, 1, origin=(1, 0, 0)), seams=True)
        >>> len(s.faces), len(s.unify().faces)
        (10, 6)
        """
        return self.model._new("_unify", self)

    # -- planar wires
    @property
    def loops(self):
        """Connected parts of a wire.

        Returns
        -------
        list of Shape
            One wire for each part.
        """
        return [self.model._new("_loop", self, k) for k in range(len(self._parts()))]

    def _parts(self):
        left, r = list(self._b.free_edges), []
        ends = {i: set(Edge(self.model, i)._i["verts"]) for i in left}
        while left:
            part, grown = [left.pop(0)], True
            while grown:
                v = set().union(*(ends[i] for i in part))
                new = [i for i in left if ends[i] & v]
                left, grown = [i for i in left if i not in new], bool(new)
                part += new
            r.append(part)
        return r

    def offset_wire(self, distance, joints="round", normal=None, *, whole=False):
        r"""Parallel wire at a distance from a planar wire, without the parts that would be too close to it.

        See :doc:`/curves_fill`.

        Parameters
        ----------
        distance : float or Expr
            Distance (length), not zero. Closed wire: positive outwards, negative inwards. Open wire: positive to the right of its
            direction, seen against `normal`.
        joints : {"round", "sharp", "natural"}, optional
            How the gaps at corners are closed: by arcs around the corner (default); by the tangents of both edges, up to their crossing; by
            the edges themselves, where lines go on as lines, arcs as circles and other curves as their tangents.
        normal : sequence of 3 float or Expr, optional
            Normal of the plane; needed for the side of an open wire and for a straight wire that is not in a plane z = const. Default: the
            normal with a positive largest component, as in `Model.face`.
        whole : bool, optional
            If True, a moved edge stays one edge wherever it is smooth, however far it turns. By default a curve other than a line or an arc is divided where it has turned by 1.6 rad.

        Returns
        -------
        Shape
            Wire in the direction of the original, on both sides of it. It can consist of several parts, ``info["loops"]`` tells how many and `loops` gives them. ``info["error"]`` is the
            largest distance found between an interpolated curve and the exact parallel, 0 for lines and arcs.

        Raises
        ------
        ValueError
            If the wire is not planar, nothing is left at this distance, the topology of the result changes at exactly this distance, or
            a joint is impossible.

        See Also
        --------
        fillet_corners, trim, offset : the same for solids

        Notes
        -----
        Lines and circles stay exact, other curves are interpolated with degree 9 to 1e-11 of the size, by halving the intervals between the knots; `whole` changes the number of edges and not this limit.
        The moved edges and joints form a closed chain.
        The number of its turns around the points next to it changes by one at each crossing; the border between one and zero is
        the result. For round joints this is the set of points at the given distance from a closed wire, which has the perimeter
        :math:`P + 2 \pi d` outside a convex wire of perimeter :math:`P` [1]_. Parts of edges with a smaller radius of curvature than the distance disappear.

        References
        ----------
        .. [1] J. Steiner, Ueber parallele Flaechen, Monatsbericht der Akademie der Wissenschaften zu Berlin, 1840, pp. 114-118.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(t=0.1)
        >>> w = m.polyline([(0, 0, 0), (4, 0, 0), (0, 3, 0)], closed=True)
        >>> frame = m.face(w, w.offset_wire(-m["t"]))

        A frame that follows an elliptic skin, as one edge:

        >>> skin = m.ellipse_arc(1120, 1000, -0.75, 0.75)
        >>> inner = skin.offset_wire(-1.4, whole=True)
        >>> len(skin.offset_wire(-1.4).edges), len(inner.edges), inner.info["error"] < 1e-8
        (2, 1, True)
        """
        if joints not in ("round", "sharp", "natural"):
            raise ValueError("joints must be 'round', 'sharp' or 'natural'")
        return self.model._new("_offset_wire", self, distance, ("round", "sharp", "natural").index(joints), None if normal is None else tuple(normal), *([True] if whole else []))

    def fillet_corners(self, radius, corners=None):
        """Round the corners of a planar wire with arcs tangent to both edges.

        Parameters
        ----------
        radius : float or Expr
            Radius of the arcs (length), positive.
        corners : callable or sequence of Vertex, optional
            Rule vertex -> bool, or vertices. Default: all corners.

        Returns
        -------
        Shape
            Wire with the arcs.

        Raises
        ------
        ValueError
            If no corner is selected, or an arc does not fit between the edges.

        See Also
        --------
        chamfer_corners, offset_wire, fillet : edges of solids

        Notes
        -----
        The centre is the crossing of both edges moved by the radius to the inner side of the corner, for lines, arcs and splines alike. The arc
        ends at the feet of the centre on the edges.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> w = m.polyline([(0, 0, 0), (4, 0, 0), (4, 3, 0), (0, 3, 0)], closed=True).fillet_corners(0.5)
        """
        return self.model._new("_corners", self, corners, radius, radius, False)

    def chamfer_corners(self, length, corners=None, length2=None):
        r"""Cut the corners of a planar wire with straight lines.

        Parameters
        ----------
        length : float or Expr
            Length taken off the edge that arrives at the corner, along the edge.
        corners : callable or sequence of Vertex, optional
            Rule vertex -> bool, or vertices. Default: all corners.
        length2 : float or Expr, optional
            Length taken off the edge that leaves the corner. Default: `length`.

        Returns
        -------
        Shape
            Wire with the chamfers.

        Raises
        ------
        ValueError
            If no corner is selected, or a chamfer is longer than an edge.

        See Also
        --------
        fillet_corners, chamfer : edges of solids

        Notes
        -----
        The cut runs between the two points at the given lengths from the corner, measured along the edges and not along their tangents. Between lines at
        the angle :math:`\alpha` it has the length :math:`\sqrt{a^2 + b^2 - 2 a b \cos\alpha}`.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> w = m.polyline([(0, 0, 0), (4, 0, 0), (4, 3, 0)]).chamfer_corners(0.5)
        """
        return self.model._new("_corners", self, corners, length, length if length2 is None else length2, True)

    def trim(self, start=None, end=None):
        """Shorten a planar wire at its ends.

        See :doc:`/curves_fill`.

        Parameters
        ----------
        start, end : float, Expr or Shape, optional
            Length to take off, measured along the wire, or a wire in the same plane where it has to stop. If that crosses the wire several times, the
            longest cut is made. Default: the end stays.

        Returns
        -------
        Shape
            Shorter wire, open.

        Raises
        ------
        ValueError
            If nothing is left, if the cutting wire does not cross the wire, or if the wire is closed with a corner at its first point.

        See Also
        --------
        extend

        Notes
        -----
        A length is the arc length: whole edges are taken off first, and the last one is divided where the integral of its speed reaches the rest. A
        cutting wire gives a vertex on both curves instead. Both places are expressions of the parameters. Which edge is divided is decided from the
        current values, and a cut exactly at a corner is refused, because it would divide another edge after a small change.

        A closed curve is opened at its first point: ``xdir`` of :meth:`Model.circle` and :meth:`Model.ellipse`, the first point of a closed spline.
        Both ends lie there, and the wire runs once around between them. A closed wire with a corner there, such as a polygon, is refused.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> w = m.line((0, 0, 0), (4, 0, 0)).trim(start=1, end=m.line((3, -1, 0), (3, 1, 0)))
        >>> round(w.length, 9)
        2.0

        An ellipse from its end on the x axis up to its first crossing with the y axis.

        >>> w = m.ellipse(2, 1, (0, 0, 0)).trim(end=m.line((0, 0, 0), (0, 2, 0)))
        >>> [round(x, 9) + 0.0 for x in w.vertices[-1].point]
        [0.0, 1.0, 0.0]
        """
        return self.model._new("_ends", self, start, end, None)

    def between(self, start=None, end=None):
        """The part of a wire between two places.

        See :doc:`/stations`.

        Parameters
        ----------
        start, end : Station, float, Expr or tuple, optional
            Where the part begins and ends: a station of :meth:`stations`, a length from the start of the wire, or a point ``(x, y, z)`` on it. Default: the ends of an open wire.
            On a closed wire both are needed, and an end that is not after the start is reached through the first point of the wire.

        Returns
        -------
        Shape
            Open wire from `start` to `end`, in the direction of this one. Whole edges in between are those of this wire, so meshes of both have common nodes there; divided edges keep their tags.

        Raises
        ------
        ValueError
            If a place is not on the wire (the message has its distance), the end does not lie after the start, or a place lies in a joint of the wire only for the present values of the parameters.

        See Also
        --------
        stations : Places, and the direction of a wire.
        trim : Lengths to take off, or another wire as the end.
        extend

        Notes
        -----
        The lengths are arc lengths, and the wire may be a curve in space. A place inside of an edge divides it, and its vertex follows the parameters exactly, as a station does. A place in a joint
        divides nothing: the part ends with the edge. This is only possible if the place stays in the joint for all parameters, as the first point of an edge or a fraction of
        the length of equal edges does; otherwise a small change would divide one of the two edges, and there would be no derivative.

        Examples
        --------
        One side of a frame, and a quarter of a circle across its first point:

        >>> import structcad as sc
        >>> m = sc.Model(a=4.0, r=2.0)
        >>> w = m.polyline([(0, 0, 0), (m["a"], 0, 0), (m["a"], 3, 0), (0, 3, 0)])
        >>> round(w.between(m["a"], (m["a"], 3, 0)).length, 9), len(w.between(1.0, 5.0).edges)
        (3.0, 2)
        >>> ring = m.circle(m["r"])
        >>> s = ring.stations(8)
        >>> q = ring.between(s[7], s[1])
        >>> print(round(q.length, 9), q.measure()["d_measure"].round(9))
        3.141592654 [0.         1.57079633]
        """
        if self._b.free_edges and start is None and end is None:
            raise ValueError("between(): give a start, an end or both")
        for q, what in ((start, "start"), (end, "end")):
            if isinstance(q, Station) and q._root.model is not self.model:
                raise ValueError(f"between(): the {what} is a station of another model: build both in one model, or carry() them")
        return self.model._new("_between", self, *(tuple(q) if q is not None and hasattr(q, "__len__") else q for q in (start, end)))

    def extend(self, start=None, end=None, natural=False):
        """Lengthen an open wire at its ends.

        Parameters
        ----------
        start, end : float, Expr or Shape, optional
            Length to add, or a wire in the same plane to reach. Default: the end stays. With lengths the wire may be a curve in space, such as a helix.
        natural : bool, optional
            Arcs go on as circles; otherwise, and for other curves, a tangent line is added. Lines get longer in both cases.

        Returns
        -------
        Shape
            Longer wire.

        Raises
        ------
        ValueError
            If the wire is closed or does not reach the target.

        See Also
        --------
        trim

        Notes
        -----
        The added part is a line along the tangent at the end, or with ``natural`` the rest of the same circle. Where it has to reach a wire, its end
        is the crossing of both curves, with exact derivatives.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> w = m.line((0, 0, 0), (1, 0, 0)).extend(end=m.line((3, -1, 0), (3, 1, 0)))
        >>> round(w.length, 9)
        3.0

        A torsion spring with two straight legs:

        >>> spring = m.sweep(1.5, m.helix(12, pitch=5, turns=4).extend(40, 40))
        >>> len(spring.solids)
        1
        """
        return self.model._new("_ends", self, start, end, bool(natural))

    # -- open sheets
    def outline(self, edges=None):
        """Wire of the free edges of a sheet: those with a single face.

        Parameters
        ----------
        edges : str or callable, optional
            Tag, or rule edge -> bool, that selects among the free edges, for sheets with several holes. Default: all free edges.

        Returns
        -------
        Shape
            Wire that shares its edges with the sheet.

        Raises
        ------
        ValueError
            If the shape is a solid or no free edge is selected.

        See Also
        --------
        fill_hole, Model.fill

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> tube = m.circle(1).extrude(2)
        >>> len(tube.outline().loops)
        2
        """
        return self.model._new("_outline", self, edges)

    def fill_hole(self, edges=None, continuity=1, points=()):
        """Close a hole of a sheet with a smooth patch.

        See :doc:`/curves_fill`.

        Parameters
        ----------
        edges : str or callable, optional
            Tag, or rule edge -> bool, that selects the free edges around the hole. Default: all free edges, which must form one loop.
        continuity : int, optional
            0: same edges; 1: same tangent planes (default); 2: same curvatures as the surrounding faces.
        points : sequence of points, optional
            Points the patch has to pass through (length), see `Model.fill`.

        Returns
        -------
        Shape
            The sheet with the patch, whose faces are tagged "fill"; a solid if no free edge is left. ``info`` as in `Model.fill`.

        Raises
        ------
        ValueError
            As `Model.fill`, and if the shape is not a sheet.

        See Also
        --------
        outline, Model.fill

        Notes
        -----
        The patch is that of :meth:`Model.fill`, with the faces around the hole as support. It shares its edges with them, so the result has no gaps and nothing
        has to be sewn.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> ball = m.arc(5, -1.5707963267948966, 1.0, (0, 0, 0), normal=(0, -1, 0)).revolve()   # open at the top
        >>> closed = ball.fill_hole(continuity=2)
        """
        return self.model._new("_fill_hole", self, edges, continuity, [tuple(p) for p in points])

    # -- blends: edges are given as Edge objects, a tag, or a rule edge -> bool; the rule is evaluated again in rebuild()
    def fillet(self, radius, edges=None, between=None, method=None, min_angle=None, chain_angle=None):
        r"""Round the given edges (default: all sharp ones) and the edges that continue them smoothly with a rolling ball.

        Material is removed at convex and added at concave edges. The new faces are tagged "fillet".

        See :doc:`/blends`.

        Parameters
        ----------
        radius : float, Expr, tuple of them, or dict
            Radius of the ball (length unit of the model). With `between`: one radius for each point. A dictionary
            ``{rule: radius}`` gives edges their own radii in one call. A rule is a tag, a function ``edge -> bool`` or a tuple of
            edges, the first rule that selects an edge counts, and the key ``None`` stands for all sharp edges that no other rule
            selects. Edges without a rule stay as they are, and `edges` is left out.
        edges : list of Edge, str or callable, optional
            Edges, a tag, or a rule ``edge -> bool``; tags and rules are evaluated again by `rebuild`. A tag selects the edges that have it and
            those around the faces that have it, and ``"zmax & ymax"`` the edges that belong to both tags. Tags and rules leave out smooth edges and seams, a list is taken as it is. Default: all sharp edges.
        between : tuple of points, optional
            Variable radius. Two points p1, p2: the radius changes linearly from r1 to r2 along the direction from p1 to p2; the
            points can lie anywhere. Three or more points: they lie on the edges, with one at every end and at every corner where
            edges meet; a closed chain needs two or more.
        method : {"exact", "general"}, optional
            "exact": cylinders, tori and spheres (straight edges between planes with their corners, circular edges between
            coaxial faces). "general": a rational surface accurate to 1e-9 of the size of the solid, for any edge between
            planes, cylinders, cones, spheres, tori and splines. Default: the exact one where possible.
        min_angle : float, optional
            Edges with a smaller :attr:`Edge.angle` (radians) are left out of the selection, also of a list, for example 0.01 for joints that
            are not quite smooth. Evaluated again by `rebuild`. Default: 1e-6 for tags and rules; a smooth edge in a list is an error.
        chain_angle : float, optional
            Largest angle (radians, at most 0.1) by which an edge and its faces may turn at a joint where the blend still goes on, for
            example 1e-3 for the joints of a loft that is not quite smooth. Not with method="exact". The blend is then not exactly
            that of a rolling ball near the joint (see Notes). Default: chains go on across smooth joints only.

        Returns
        -------
        Shape
            The solid with the fillets. ``info`` is empty unless a corner was closed by a patch. Then it has the largest errors of the
            patches: "position", the distance to the neighbours along the borders (length); "angle", the angle between the normals
            there; and "inner_angle", the angle between the normals of two faces of one patch (radians).

        Raises
        ------
        ValueError
            If the radius is too large: a blend leaves the neighbouring faces, the blends of different edges overlap, or a blend
            runs into another face. For a constant radius the message names the two edges that are too close and the largest radius for
            their distance, where that is the reason; at a curved edge the radius of its narrowest bend, above which no ball fits; if a blend changes a face
            that two solids share (see below); if a tangent edge or a seam is selected without `min_angle`; or if an option does not
            fit, as "exact" with a variable radius.

        Warns
        -----
        UserWarning
            If parts that nearly touch had to be taken as touching, as in `fuse`. The message gives their distance.

        See Also
        --------
        chamfer : straight cuts along edges.

        Notes
        -----
        The ball touches both faces at the distance of its radius from its centre :math:`x`; the blend is the envelope of all balls.
        A variable radius belongs to the position of the centre, so that blends which meet share the same ball. For two points

        .. math::

            r(x) = r_1 + (r_2 - r_1)\, \frac{(x - p_1) \cdot (p_2 - p_1)}{|p_2 - p_1|^2} .

        Through several points, with the plane through point i normal to the edge and the distances :math:`h_i` of :math:`x` from
        these planes, :math:`w = h_i / (h_i - h_{i+1})` runs from 0 to 1 between two points. The radius is the cubic of :math:`w`
        with the given values and with slopes at the points taken from the neighbouring intervals, so it is continuously
        differentiable and follows data on a line exactly. Each chain of edges has its own curve. At a corner where one ball touches all
        faces, that ball has the given radius, and the plane of the point goes through its centre.

        *Exact fillets* exist where the cross-section is constant: straight edges between planes and circular edges between
        coaxial planes, cylinders and cones. With the half angle :math:`\beta` between the faces, the ball touches them at the
        distance :math:`s = r \cot\beta` from the edge. The faces are cut back to the contact curves and the blend takes the place of the
        edge, in a time proportional to the number of edges; other faces do not change. The blend may end at a face of any type: its end is
        the intersection of both surfaces. If something else comes into the space between the edge and the blend, the section there is
        extruded or revolved, and cut from the solid or added to it. Solids that share faces after `fragment` can be blended. A shared
        face may change only where an exact blend runs on through it from one solid into the other.

        *General fillets* join planes, cylinders, cones, spheres, tori and spline surfaces along any edge. At a station of the
        edge the centre :math:`C` of the ball is the common point of both faces, moved by :math:`r` along their normals, and of a
        plane across the edge. For a constant radius the ball touches the fillet along the great circle normal to :math:`C'`. For a
        variable radius the circle of contact of the envelope is moved along the path to :math:`C - r r' C'/|C'|^2`. The arcs are
        the rows of a rational spline surface of degree 9 along the edge and 2 across. Stations are added until the surface is
        closer than :math:`10^{-9}` of the size, and then once more.

        *Corners.* Two fillets with a sharp third edge meet at their intersection. Where all edges of a corner are filleted, one
        ball touches all its faces and leaves a part of its surface there, provided that such a ball exists for all parameter values
        (three edges, or the tip of a regular pyramid). Where one of three edges is
        concave and two are convex, or the reverse, that one is filleted first and the others continue along its end. At all other
        corners, with any number of convex and concave edges, the fillets end before the corner. A curve on each face joins their
        contact curves smoothly, and a patch closes the hole. It consists of one Coons surface for each edge [1]_ and is tangent
        to all fillets and faces around it. Its shape is a choice, as in every CAD kernel: no ball rolls there.

        *Round bosses beside an edge.* If the fillet at the foot of a cylinder or a cone reaches a straight edge of the plate, the ball rolls on over
        this edge, or over its round or chamfer, and the fillet continues along it. With the axis at the distance :math:`d` from the edge and the radius
        :math:`R` of the boss, the ball leaves the plate at the angle :math:`\arccos(d / (R + r))`.

        *Holes and other features next to the edge.* If a blend runs into a hole, a pocket, a slot, a boss or a rib, the feature is taken away, the
        blend is made, and the feature is cut or added again with its walls continued through the blend. The result is that of the other
        order, first the blend and then the feature. This needs selected edges of a single solid, and a feature whose neighbours meet
        when they are continued.

        *Edges that change from convex to concave.* Where the sign of the angle changes, the two faces are tangent and a ball that
        touches both has no width between its contact points. The fillet of the convex part, which takes material away, and that of the concave
        part, which adds it, both end there in one point of the edge: two patches with three sides. The point follows the parameters.
        Near it the centre is found in planes across the edge, since the surfaces of the centres touch each other there.

        *Several radii.* At a corner of three edges of one kind a radius that is larger than the two others, if these are equal, is made first,
        and the others follow its end: a pocket with large upright corners and a small radius along the floor. Any other
        combination gets a patch. With a sharp third edge the two blends meet at their intersection.

        With `chain_angle`, the two blends at a joint of the angle :math:`\delta` end at one arc, the mean of the sections of their own
        balls, with its ends on the faces. Along an edge the difference to the rolling ball fades as :math:`(b / (a + b))^6`,
        with the distances :math:`a` and :math:`b` of the centre of the ball from its places at the joint and at the other end. The contact curves lie on the faces everywhere. ``info`` has the largest
        difference, "position" (about :math:`\delta / 2` times the radius), and "angle", the largest :math:`\delta`: the blend and its
        faces are tangent to about this angle.

        A blend can run through corners that were rounded with a smaller radius, as at the floor of a pocket with the floor radius 5 and
        the corner radius 3. Its ball does not fit there. The result is that of the other order: first the blend with sharp corners, then
        the corners, whose ball rolls on along the edge between the blends until it touches the floor.

        References
        ----------
        .. [1] S. A. Coons, Surfaces for computer-aided design of space forms, MIT Project MAC, report TR-41, 1967.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=0.1)
        >>> s = m.box(1, 1, 1).fillet(m["r"], lambda e: e.midpoint == (0.5, 0.0, 1.0))
        >>> round(1 - s.volume, 9)                       # r^2 (1 - pi/4)
        0.002146018

        Upright edges with the radius 0.2, the edges of the top with 0.05:

        >>> s = m.box(1, 1, 1).fillet({lambda e: abs(e.tangent[2]) > 0.9: 0.2, lambda e: e.midpoint[2] == 1.0: 0.05})
        >>> len(s.faces_with("fillet"))
        12

        A rule that also selects the tangent edges of a first fillet:

        >>> s = m.box(1, 1, 1).fillet(0.2, lambda e: abs(e.tangent[2]) > 0.9)
        >>> s = s.fillet(0.05, lambda e: e.midpoint[2] > 0.4, min_angle=0.01)
        >>> len(s.faces_with("fillet"))
        12
        """
        skip = _least_angle(min_angle)
        if method not in (None, "exact", "general"):
            raise ValueError("method must be 'exact' or 'general'")
        if chain_angle is not None:
            if method == "exact":
                raise ValueError("chain_angle needs the general method")
            skip["chain_angle"] = _joint_angle(chain_angle)
        if isinstance(radius, dict):
            if edges is not None or between is not None or method is not None:
                raise ValueError("a dictionary of radii names the edges itself: leave out edges, between and method")
            if not radius:
                raise ValueError("the dictionary of radii is empty")
            return self.model._new("_fillet", self, None, dict(radius), None, None, **skip)
        if between is not None and not _many(radius):
            raise ValueError("points (between) need one radius for each of them")
        if _many(radius):
            if between is None or len(radius) < 2 or len(between) != len(radius):
                raise ValueError("a variable radius needs radius=(r1, r2, ...) and between=(p1, p2, ...) with one radius for each point")
            if method == "exact":
                raise ValueError("a fillet with a variable radius has no exact form: use method='general' or leave it out")
            if any(len(p) != 3 for p in between):
                raise ValueError("the points (between) need three coordinates")
            return self.model._new("_fillet", self, edges, tuple(radius), tuple(tuple(p) for p in between), "general", **skip)
        return self.model._new("_fillet", self, edges, radius, None, method, **skip)

    def chamfer(self, length, edges=None, length2=None, angle=None, on=None, min_angle=None, chain_angle=None):
        """Chamfer the given edges (default: all sharp ones) and the edges that continue them smoothly.

        The edge is replaced by a ruled face between two curves, one on each neighbouring face. Material is removed at convex
        and added at concave edges. The new faces are tagged "chamfer".

        See :doc:`/blends`.

        Parameters
        ----------
        length : float, Expr or dict
            Distance from the edge to the new face (length unit of the model), on both neighbouring faces or, with `length2`
            or `angle`, on the faces selected by `on`. A dictionary ``{rule: length}`` gives edges their own distances in one call,
            with the rules of :meth:`fillet`; the other options are left out then, except `min_angle`.
        edges : list of Edge, str or callable, optional
            Edges, a tag, or a rule ``edge -> bool``; tags and rules are evaluated again by `rebuild`. A tag selects the edges that have it and
            those around the faces that have it, and ``"zmax & ymax"`` the edges that belong to both tags. Tags and rules leave out smooth edges and seams, a list is taken as it is. Default: all sharp edges.
        length2 : float or Expr, optional
            Distance on the other face. Default: `length`.
        angle : float or Expr, optional
            Angle in radians between the chamfer and the face selected by `on`; instead of `length2`.
        on : list of Face, str or callable, optional
            Faces on which `length` is measured: a list, a tag, or a rule ``face -> bool``. Exactly one of the two faces at an
            edge must be selected. Needed with `length2` or `angle`.
        min_angle : float, optional
            Edges with a smaller :attr:`Edge.angle` (radians) are left out of the selection, as in :meth:`fillet`.
        chain_angle : float, optional
            Largest angle (radians, at most 0.1) of the joints where a chamfer still goes on, as in :meth:`fillet`.

        Returns
        -------
        Shape
            The solid with the chamfers. With `chain_angle`, ``info`` has "position", the largest difference to the chamfer of the definition
            at the joints (length), and "angle", the largest angle of a joint.

        Raises
        ------
        ValueError
            If the selection is not clear, if an edge given with an `angle` changes from convex to concave, if a distance is too large for the neighbouring faces, if the chamfers of different
            edges overlap, or if chamfers of curved edges end at a corner of more than three edges of which some stay sharp. The message says which.

        Warns
        -----
        UserWarning
            If parts that nearly touch had to be taken as touching, as in `fuse`. The message gives their distance.

        See Also
        --------
        fillet : round edges.
        draft : tapered walls.

        Notes
        -----
        *Definition.* Let G be a point of the edge and P the plane through G normal to the edge. The contact point on a face is
        the point of that face in P at the straight distance `length` from G, not the distance along a curved face. The chamfer
        consists of the straight lines between the two contact points for all G. With `angle`, the line leaves the first contact
        point at this angle to the tangent plane of the face there, in P. OpenCASCADE uses the same definition.

        Along an edge that changes from convex to concave the chamfer cuts on one side and adds on the other, and passes through the edge at the change.

        *Surfaces.* The chamfer is a plane between two planes and along edges parallel to the axis of a cylinder, and a cone
        between faces with a common axis, provided that this holds for all parameter values. Otherwise it is a
        B-spline surface of degree 9 along the edge that passes through exact sections; sections are added until the error
        halfway between them is below 1e-9 of the size of the solid.

        Planes and cones are made in place, and holes, pockets and bosses next to the edge are treated, as described for :meth:`fillet`.

        *Joints* (`chain_angle`). Both chamfers end at one line between the means of their contact points, moved onto the third edge. The difference
        fades along each edge as for :meth:`fillet`; where the third edge leans, points of the contact curves also move along the chamfer.

        *Corners.* Two chamfers at a corner of three faces meet at their intersection. Three chamfers end at the plane through the
        three points where the contact curves cross on the faces, whether the edges are convex or concave. With more edges these
        points usually have no common plane. The corner is then a patch through the straight ends of the chamfers. Different distances
        may meet at a corner of convex edges of which one stays sharp; at other corners the result would depend on the order, and is refused.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(d=0.2)
        >>> s = m.box(1, 1, 1).chamfer(m["d"], lambda e: e.midpoint == (0.5, 0.0, 1.0))
        >>> round(s.volume, 12)
        0.98

        Two edges with their own distances; they meet at a corner whose upright edge stays sharp:

        >>> s = m.box(1, 1, 1).chamfer({lambda e: e.midpoint == (0.5, 0.0, 1.0): m["d"], lambda e: e.midpoint == (0.0, 0.5, 1.0): 0.1})
        >>> round(s.volume, 12)                          # 1 - d^2/2 - 0.1^2/2 + (common part)
        0.975833333333
        """
        skip = _least_angle(min_angle)
        if chain_angle is not None:
            skip["chain_angle"] = _joint_angle(chain_angle)
        if isinstance(length, dict):
            if any(x is not None for x in (edges, length2, angle, on)):
                raise ValueError("a dictionary of distances names the edges itself: leave out edges, length2, angle and on")
            if not length:
                raise ValueError("the dictionary of distances is empty")
            return self.model._new("_chamfer", self, None, dict(length), None, None, None, **skip)
        if length2 is not None and angle is not None:
            raise ValueError("chamfer: give length2 or angle, not both")
        if on is None and (length2 is not None or angle is not None):
            raise ValueError("chamfer: select the faces on which length is measured with on=...")
        return self.model._new("_chamfer", self, edges, length, length2, angle, on, **skip)

    def draft(self, angle, faces, neutral_plane, direction=None, other=None):
        r"""Give walls a draft angle, for example to release a casting or moulding.

        Every selected wall is turned about its intersection with the neutral plane, or with a curved parting surface, until it makes
        `angle` with `direction`. The slope it had before does not matter. Walls that join a selected one smoothly are drafted too;
        the other faces are trimmed or continued. With `other` the walls are divided at the parting line and open to both sides.

        See :doc:`/draft`.

        Parameters
        ----------
        angle : float or Expr
            Angle in radians between the walls and `direction`. If positive, the solid loses material on the side of the
            neutral plane to which `direction` points, and gains material on the other side. Zero gives upright walls, with
            valid derivatives.
        faces : list of Face, str or callable
            Walls: a list, a tag, or a rule ``face -> bool`` (evaluated again by `rebuild`). All types of
            faces are possible, as long as the face crosses the neutral plane and is nowhere normal to `direction`.
        neutral_plane : tuple, str, callable or Shape
            ``(point, normal)``; a tag or a rule that selects a plane face of the solid, for example ``"zmin"``; or a sheet, the parting surface of a mould. The
            section of the solid with it does not change. A
            sheet must cross every wall from side to side. Where it has an edge on a wall, the wall is divided there: every part gets
            its own surface through its part of the line, and they meet in a ridge or valley. A flat sheet means its plane.
        direction : tuple, optional
            Pull direction. Default: the normal of the neutral plane; from a face selected by a tag or a rule into the solid, so that a positive angle
            makes the part thinner away from this face. It may lean, as long as it does not lie in the plane. A
            sheet needs a direction.
        other : float or Expr, optional
            Angle in radians on the other side of the neutral plane or sheet, counted from the opposite direction: with two
            positive angles the solid loses material on both sides. The walls get an edge at the parting line. Default: each wall
            stays one surface.

        Returns
        -------
        Shape
            The drafted solid.

        Raises
        ------
        ValueError
            If a wall cannot be drafted, or if the angle is so large that edges vanish or walls meet. The message names the face:
            it does not reach the neutral plane, it is normal to `direction` somewhere (the top of a torus, the pole of a
            sphere), or its neutral curve is steeper than the angle allows, like the upright part of a step in the parting line.

        See Also
        --------
        chamfer : straight cuts along edges.

        Notes
        -----
        The new wall is the surface of constant slope through the neutral curve :math:`c(u)` in which the old wall meets the plane,

        .. math::

            S(u, h) = c(u) + h\,(d - \tan\alpha\; m(u)),

        with the angle :math:`\alpha`, the unit direction :math:`d`, the height :math:`h` along :math:`d` and a unit vector :math:`m(u)`
        normal to :math:`d`. Its normal is :math:`m \cos\alpha + d \sin\alpha` for all :math:`h`. This normal must also be normal to the
        tangent :math:`t` of the neutral curve. With the parts :math:`t_d` along :math:`d` and :math:`t_h` normal to :math:`d`, and
        :math:`e = t_h / |t_h|`,

        .. math::

            m = k\,e + \sqrt{1 - k^2}\,w, \qquad k = -\tan\alpha\; t_d / |t_h| ,

        where :math:`w` is the outward unit vector normal to :math:`d` and :math:`e`. If the neutral plane is normal to :math:`d`, then
        :math:`k = 0` and :math:`m` is the outward normal of the neutral curve. An angle with :math:`|k| \ge 1` is impossible.

        The wall is a plane for a plane, and a circular cone for a cylinder, cone, sphere or torus around an axis along :math:`d`
        with a neutral plane normal to :math:`d`; these are exact. In all other cases :math:`c` and :math:`m` are interpolated with degree 9 to
        1e-10 of the size of the solid. The points of :math:`c` are solved as intersections of the face and the plane or parting surface,
        so the derivatives hold for all parameters of both. Below a parting line with `other` the same formulas hold with
        :math:`-d` and the other angle. A plane wall that meets a curved parting surface in a straight line stays a plane. Seams between smooth walls stay on the rulings of the new wall; seams at a constant height,
        like the equator of a sphere, keep their height, or vanish where the neutral curve crosses them. Faces that go around the direction in
        one piece are divided by a plane along it. OpenCASCADE uses the same sign and also replaces an earlier slope; it drafts
        planes, and cylinders and cones along the direction, about a plane.

        Where all walls around a section are drafted, the section at the height :math:`h` is the one moved inwards by
        :math:`h \tan\alpha`.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(a=0.0)
        >>> s = m.cylinder(1, 1).draft(m["a"], lambda f: f.type != "plane", ((0, 0, 0), (0, 0, 1)))
        >>> v = s.measure()
        >>> [round(float(x), 6) for x in (v["measure"], v["d_measure"][0])]
        [3.141593, -3.141593]

        Open to both sides from the middle:

        >>> from math import tan
        >>> s = m.box(2, 2, 2).draft(0.1, "xmax", ((0, 0, 1), (0, 0, 1)), other=0.1)
        >>> round((8 - s.volume) / tan(0.1), 9)
        2.0
        """
        if isinstance(neutral_plane, Shape):
            if direction is None:
                raise ValueError("draft: a parting surface needs a direction")
            return self.model._new("_draft", self, angle, faces, neutral_plane, None, tuple(direction), other)
        if isinstance(neutral_plane, str) or callable(neutral_plane):
            return self.model._new("_draft", self, angle, faces, neutral_plane, None, None if direction is None else tuple(direction), other)
        o, n = neutral_plane
        return self.model._new("_draft", self, angle, faces, tuple(o), tuple(n), tuple(n if direction is None else direction), other)

    # -- sections and drawings
    def section(self, plane):
        """Cut face of the shape in a plane.

        See :doc:`/structural`.

        Parameters
        ----------
        plane : tuple
            ``(point, normal)``, numbers or expressions.

        Returns
        -------
        Shape
            Planar sheet for solids, with the normal of the plane and the tag "section"; wire for sheets.

        Raises
        ------
        ValueError
            If the plane does not meet the shape, or if a sheet has a face that lies in the plane.

        See Also
        --------
        project : visible and hidden edges.
        structcad.drawing.Drawing.section : section view on a sheet.

        Notes
        -----
        The section is the common part of the shape and the plane, calculated as in :meth:`common`, so its edges are exact and its measures have
        derivatives with respect to the plane as well as the part. If the plane contains a face of a solid, the result is that face; the
        derivative with respect to the position of the plane does not exist there.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(z=1.0)
        >>> v = m.cone(2, 0, 2).section(((0, 0, m["z"]), (0, 0, 1))).measure()          # area pi (2 - z)^2
        >>> [round(float(x), 6) for x in (v["measure"], v["d_measure"][0])]
        [3.141593, -6.283185]
        """
        return self.model._new("_section", self, *(tuple(x) for x in plane))

    def project(self, direction, up=None, perspective=None, origin=(0, 0, 0), seams=False):
        r"""Visible and hidden edges and outlines, seen in a direction.

        See :doc:`/hidden_lines_and_drawings`.

        Parameters
        ----------
        direction : str or tuple
            Direction of sight, from the eye to the part, as numbers or expressions; or "front" (+y), "rear", "right", "left", "top", "bottom", "iso".
        up : tuple, optional
            Direction that points upwards in the drawing. Default: z, or y if the direction of sight is parallel to z.
        perspective : float or Expr, optional
            Distance of the eye from the drawing plane. Default: parallel lines of sight.
        origin : tuple, optional
            Point of the drawing plane with the coordinates (0, 0). The plane is perpendicular to the direction of sight.
        seams : bool, default False
            Give the edges inside one surface too, such as those between the two halves of a cylinder.

        Returns
        -------
        structcad.drawing.Projection
            Curves by class, with points, lengths and derivatives; it can be written to SVG, PDF and DXF files.

        Raises
        ------
        ValueError
            If the shape has no edges, if `up` is parallel to the direction, or if the eye is not in front of the whole part.

        Warns
        -----
        UserWarning
            If solids overlap.

        See Also
        --------
        structcad.drawing.Drawing : views, sections and dimensions on a sheet.
        structcad.io.Assembly.project : the same for several parts.

        Notes
        -----
        Outlines are the places on curved faces where the normal n is perpendicular to the line of sight w, :math:`n \cdot w = 0`. They are lines and circles
        in closed form on cylinders, cones and spheres. On tori and spline surfaces the sign of the Bernstein coefficients of :math:`n \cdot w`
        shows which parts of the surface can have one; it is followed there with Newton's method, and divided at cusps, where the surface is
        curved like a straight line along w.

        The visibility of a curve can change only at its ends and where its image crosses that of an outline or of an edge. These places are solved for,
        and one ray to the eye decides about each piece between them [1]_. A piece is exact between its ends; only a crossing with a feature smaller than the
        tolerance 1e-7 of the size can be missed.

        References
        ----------
        .. [1] A. Appel, "The notion of quantitative invisibility and the machine rendering of solids", Proc. 22nd ACM
           National Conference, 1967, pp. 387-393.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> p = m.box(3, 2, 1).project("iso")
        >>> len(p.select(visible=True)), len(p.select(visible=False))
        (9, 3)
        """
        from .drawing import Projection
        return Projection(self, direction, up, perspective, origin, seams)

    # -- offsets
    def offset(self, distance, joints="sharp"):
        r"""Move the faces of a solid outwards or inwards.

        Faces, edges and vertices may appear or vanish: gaps close, small fillets and steps disappear, and a solid may fall into parts.

        See :doc:`/offset`.

        Parameters
        ----------
        distance : float, Expr or dict
            Distance; negative values move the faces inwards. A dictionary ``{rule: distance}`` gives every face its own. A
            rule is a tag or a function ``face -> bool``, the key ``None`` stands for all other faces, and the first rule that
            selects a face counts.
        joints : {"sharp", "round"}, optional
            What closes the gap where faces move apart at an edge. ``"sharp"``, the default, continues the faces until they meet.
            ``"round"`` gives all points within the distance: pipes along the edges and spheres at the corners.

        Returns
        -------
        Shape
            The moved solid, or several.

        Raises
        ------
        ValueError
            If no rule selects a face, if nothing is left, or if the kernel cannot build the result. The message names the face or
            the place, and gives the reasons for both ways that were tried (same topology, other topology).

        Warns
        -----
        UserWarning
            If parts that nearly touch had to be taken as touching, as in `fuse`. The message gives their distance.

        See Also
        --------
        shell, thicken

        Notes
        -----
        Every surface is replaced by its parallel surface :math:`S + d\,n`, where :math:`n` is the outward normal: planes move,
        cylinders, cones, spheres and tori change their radius, and a spline surface is evaluated together with its normal, so
        that it is not approximated. The vertices and edges are then solved again as the intersections of the moved surfaces.
        Spline surfaces are continued beyond their boundary as polynomials where the new edges need it.

        With round joints an edge gets a cylinder, a torus or a rational spline surface of radius :math:`|d|`, and a corner a
        sphere. For a convex body the volume then obeys Steiner's formula

        .. math::

            V(d) = V + A\,d + M\,d^2 + \tfrac{4}{3} \pi d^3

        with the area :math:`A` and the integral :math:`M` of the mean curvature. An edge of length :math:`l` with the angle
        :math:`\varphi` between its normals adds :math:`\varphi\,l / 2` to :math:`M`.

        If four or more faces meet at a corner, they usually have no common point after the move. The corner then opens into a
        few short edges. Which faces become neighbours is found by comparing all arrangements.

        If the topology changes, a layer is made for every face, with a joint for every edge and corner. The layers are added to the
        solid or cut from it, and the shells whose distance from the original is less than :math:`|d|` are dropped.

        If this fails as well and the joints are sharp, only the moved surfaces are used. They are continued, divided by each
        other, and a piece is kept if the offset lies on one side of it only. A point belongs to the space swept by a face if its
        foot is on the face, nearer than the distance. At an edge or a corner, it must lie between the normals there, nearer to
        every continued face than the distance of that face. So any number of faces may vanish, split or meet for the first time.
        Where such a joint ends without a surface, or the moved surface of another face cuts it off, this leaves a choice, and the solid ends
        at a moved surface.

        Refused, each with its place: offsets inwards that leave nothing; round joints where faces curved more than
        :math:`1 / |d|` end at a sharp edge, or at edges that change from convex to concave; spline faces and inward and outward
        distances together, where the topology changes; different distances for faces that join smoothly; parts whose moved faces
        do not close, for instance where a smooth edge ends at a step; a face that moves past what another feature stands on, which
        would be left without connection.

        Examples
        --------
        >>> import structcad as sc
        >>> b = sc.Model().box(1, 1, 1)
        >>> print(round(b.offset(0.5).volume, 9), round(b.offset(0.5, joints="round").volume, 9))
        8.0 6.879793266
        >>> print(round(b.offset({"xmax": 1.0, None: 0.0}).volume, 9))
        2.0
        """
        if joints not in ("sharp", "round"):
            raise ValueError("joints must be 'sharp' or 'round'")
        return self.model._new("_offset", self, distance, joints)

    def shell(self, thickness, open=None, outward=False):
        """Hollow a solid out to walls of constant thickness.

        See :doc:`/offset`.

        Parameters
        ----------
        thickness : float, Expr or dict
            Thickness of the walls, positive. A dictionary ``{rule: thickness}`` gives every face its own, as in :meth:`offset`.
        open : list of Face, str or callable, optional
            Faces to remove: a list, a tag, or a rule ``face -> bool``. Without any, the default, the cavity is closed. Tags and
            rules are evaluated again by :meth:`rebuild`; a list cannot be rebuilt.
        outward : bool, optional
            If True, the wall lies outside of the shape. By default it lies inside.

        Returns
        -------
        Shape
            Hollow solid.

        Raises
        ------
        ValueError
            If the thickness is not positive, if ``open`` selects no face, if the walls fill the whole part, so that no cavity is
            left, or if the faces cannot be moved by the thickness. If a smaller thickness is possible, the message gives the largest one, to 0.5 %, and the place that limits it.

        Warns
        -----
        UserWarning
            If parts that nearly touch had to be taken as touching, as in `fuse`. The message gives their distance.

        See Also
        --------
        offset : Conditions for moving the faces.
        thicken : Walls from a sheet.

        Notes
        -----
        The wall lies between the shape and its offset, in which the open faces stay in place. If the open faces are plane and do
        not touch each other, the wall is put together directly from both sets of faces and a rim. Otherwise one solid is
        subtracted from the other. An open face that joins a blend smoothly cannot stay in place. The wall is closed there first, then
        cut along the normals at the border of the face, so the blend keeps its full thickness up to the rim. At a sharp edge the
        neighbour itself is the wall of the opening, whatever the angle; so the side of a cone or of a cylinder can be opened too.
        Where such a blend is smaller than the thickness, the walls next to it keep theirs, and the opening is narrower than the
        face. Walls that meet close the cavity between them, so it may have several parts or a hole less.
        Joints are sharp; faces that join smoothly need the same thickness.

        Examples
        --------
        >>> import structcad as sc
        >>> b = sc.Model().box(1, 1, 1)
        >>> print(round(b.shell(0.1, open="zmax").volume, 9))
        0.424
        >>> print(round(b.shell({"zmin": 0.2, None: 0.1}, open="zmax").volume, 9))
        0.488
        """
        return self.model._new("_shell", self, thickness, open, outward)

    def thicken(self, thickness, side="mid", normal=None):
        r"""Make a solid of constant thickness from a sheet, or a plane strip from a planar wire.

        A strip is the section of a bent sheet, a corrugated web or a thin-walled profile: extrude or revolve it. The faces of a
        solid are tagged ``"above"``, ``"below"`` and ``"side"``.

        See :doc:`/offset`.

        Parameters
        ----------
        thickness : float or Expr
            Thickness, positive.
        side : {"mid", "above", "below"}, optional
            Where the solid lies: ``"mid"``, the default, makes the sheet the mid-surface; ``"above"`` puts the solid on the side of
            the normal of the first face, ``"below"`` on the other side. At an edge of three or more faces only those in one plane go on into each other; a web there
            lies on the side of its own normal. For a wire: ``"mid"``, ``"left"`` or ``"right"`` of the direction of an open one,
            seen against `normal`, and ``"mid"``, ``"inside"`` or ``"outside"`` for a closed one.
        normal : sequence of 3 float or Expr, optional
            Only for wires: normal of their plane, as in :meth:`offset_wire`. Needed for a straight wire that is not in a plane z = const.

        Returns
        -------
        Shape
            Solid, or a sheet of one face for a wire.

        Raises
        ------
        ValueError
            If ``side`` is unknown, if the thickness is not positive, if the sheet is curved too much for the thickness, or if its
            parts run into each other away from a common edge and ``side`` is not ``"mid"``. The message gives the place. A sheet in which a way
            leads from one side to the other, such as a Moebius strip, allows only ``"mid"``. Thicken its parts one by one there, each on the side wanted, and join them with `fuse`. If a wire branches, or bends more tightly
            than the thickness allows.

        See Also
        --------
        shell, offset, offset_wire, fillet_corners

        Notes
        -----
        The faces of both sides are the parallel surfaces of the sheet at the distances :math:`\pm t/2`, or 0 and :math:`t`, or
        :math:`-t` and 0. The side walls are made of the normals along the boundary.

        Any number of faces may share an edge (make it with :meth:`fragment`). Around such an edge, the sides that face each
        other are neighbours, and the solid is the union of the thick faces. A web may also end in the middle of a face. At the
        free end of a fold between faces that leave the fold in different directions, the two walls do not meet; a small
        triangle in the plane of the three corners closes the gap.

        Parts of a mid-surface that run into each other, as the flanges of a narrow channel, become one body, and a web may end at a
        fold, with a square end. The faces around every edge and corner are then thickened alone and united, so the tags
        ``"above"`` and ``"below"`` hold for each part by itself.

        A strip lies between two parallels of the wire (:meth:`offset_wire`). They have sharp corners where the wire has corners, and arcs with the same
        centre where it has arcs. The ends are cut square.

        Examples
        --------
        A bent sheet from its middle line, 2 thick, with the radius 4 in the middle of the sheet:

        >>> import structcad as sc
        >>> m = sc.Model(t=2.0)
        >>> line = m.polyline([(0, 0, 0), (30, 0, 0), (30, 40, 0)]).fillet_corners(4)
        >>> angle = line.thicken(m["t"]).extrude((0, 0, 50))
        >>> round(angle.volume / (line.length * 2 * 50), 9)
        1.0

        >>> import structcad as sc
        >>> s = sc.Model().rect(2, 1).thicken(0.1, "above")
        >>> print(round(s.volume, 9), [round(float(z), 9) for z in s.bbox[1]])
        0.2 [2.0, 1.0, 0.1]
        """
        if self.dim == 1:
            if side not in ("mid", "left", "right", "inside", "outside"):
                raise ValueError("the side of a wire must be 'mid', 'left' or 'right' (open wire), 'inside' or 'outside' (closed wire)")
            return self.model._new("_strip", self, thickness, side, None if normal is None else tuple(normal))
        if side not in ("mid", "above", "below"):
            raise ValueError("side must be 'mid', 'above' or 'below'")
        if normal is not None:
            raise ValueError("normal is only for wires: a sheet has its own")
        return self.model._new("_thicken", self, thickness, side)

    # -- transformations
    def translate(self, x, y=None, z=None):
        """Move the shape.

        Parameters
        ----------
        x : float, Expr or tuple
            Displacement along x, or the whole vector ``(x, y, z)``.
        y, z : float or Expr, optional
            Displacements along y and z, 0 by default.

        Returns
        -------
        Shape
            Moved copy with the same tags.

        Raises
        ------
        TypeError
            If numbers are given besides a vector.

        See Also
        --------
        rotate, mirror, scale
        """
        if _many(x):
            if y is not None or z is not None:
                raise TypeError("translate(): give one vector or three numbers, not both")
            return self.model._new("_translate", self, tuple(x))
        return self.model._new("_translate", self, (x, 0.0 if y is None else y, 0.0 if z is None else z))

    def repeat(self, n=None, step=None, *, at=None, name=None):
        r"""Copies of the shape as one shape: in a row, or at stations of a wire and turned with it.

        See :doc:`/stations`.

        Parameters
        ----------
        n : int, optional
            Number of copies, the shape itself included.
        step : tuple, optional
            Vector from one copy to the next, not zero (length).
        at : structcad.stations.Stations, Station or list of them, optional
            Places from :meth:`stations`, instead of `n` and `step`. The shape is drawn at the origin: its x axis goes along the tangent, its y axis along the normal and
            its z axis along the binormal of every place.
        name : str or list of str, optional
            Tags the copies: with ``name="rib"`` all faces of copy k have the tag ``"rib0"``, ``"rib1"``, ... as well; a list has one tag for each copy. Shapes
            without faces get the tags on their edges.

        Returns
        -------
        Shape
            All copies side by side and not joined, copy after copy: with k solids in the shape, ``solids[i * k:(i + 1) * k]`` are those of copy i; the same holds for sheets
            and wires. Tags are kept.

        Raises
        ------
        TypeError
            If neither `n` with `step` nor `at` is given, or both.
        ValueError
            If a station has no normal, the shape has nothing to tag, or the number of names is not the number of copies.

        See Also
        --------
        stations
        translate, rotate : One copy.
        Model.collect : Different shapes as one.
        faces_with, sheet : The faces of one copy, ``r.sheet("rib3")``, or some of them, ``r.faces_with("rib3 & zmax")``.
        fuse, fragment : Join a skin with all copies in one step.

        Notes
        -----
        A copy at a place with the point :math:`c`, the unit tangent :math:`t` and the unit normal :math:`n` has the points

        .. math::

            X = c + x\,t + y\,n + z\,(t \times n) .

        This is a rotation and a translation, never a reflection. The curves and surfaces are moved by their defining data, as in :meth:`rotate`, so nothing is
        approximated and the derivatives are exact. The curvature of the wire does not bend the shape. Copies may overlap; `interferes` and `check` do not look at that here.

        In a rebuild the copies are made again at the new places, and their number follows that of the stations. Weld seams in ``info["welds"]`` are not copied.

        Examples
        --------
        Four upright plates in a row, and the second of them by its name:

        >>> import structcad as sc
        >>> m = sc.Model(t=2.0, d=500.0)
        >>> r = m.box(m["t"], 30, 40).repeat(4, (m["d"], 0, 0), name="frame")
        >>> len(r.solids), round(min(f.centroid[0] for f in r.faces_with("frame1")), 9)
        (4, 500.0)

        Blades that stand on a circle, along its axis; the section is drawn in the plane of tangent and normal:

        >>> ring = m.circle(100)
        >>> blade = m.rect(m["t"], 10, origin=(-m["t"] / 2, 0, 0)).extrude(50)
        >>> b = blade.repeat(at=ring.stations(12), name="blade")
        >>> len(b.solids), round(b.volume, 6)
        (12, 12000.0)
        """
        if (at is None) == (n is None and step is None) or at is None and (n is None or step is None):
            raise TypeError("repeat(): give the number of copies n and a step, or stations with at=")
        if name is not None and not isinstance(name, str):
            name = list(name)
            for k in name:
                _arguments.tag(k, "repeat(): an item of name")
        if at is None:
            return self.model._new("_repeat", self, _operator.index(n), tuple(step), None, name)
        from .stations import frames
        if any(q._root.model is not self.model for q in frames(at)):
            raise ValueError("repeat(): the stations belong to another model than the shape: build or rebuild() them in one model")
        return self.model._new("_repeat", self, None, None, list(at) if isinstance(at, (tuple, list)) else at, name)

    def stations(self, n=None, start=None, end=None, *, spacing=None, side=None, normal=None, face=None, up=None, corner="after", edges=None):
        r"""Places at equal lengths along a wire, with point, tangent and normal as expressions.

        See :doc:`/stations`.

        Parameters
        ----------
        n : int or list of float or Expr, optional
            Number of places, at equal lengths from `start` to `end` with both included; a single one lies halfway. All around a closed wire the start is taken once, so the
            distance is the length divided by n. Or a list of fractions, from 0 at `start` to 1 at `end`.
        start, end : float, Expr or tuple, optional
            Where the places begin and end: a length from the start of the wire, or a point ``(x, y, z)`` on it. Default: the whole wire. On a closed wire an end that
            is not after the start is reached through the start of the wire; with the start alone, or if both are the same, the places go once around.
        spacing : float or Expr, optional
            Distance between the places along the wire (length), instead of `n`: places at `start`, `start` + `spacing`, ... as many as there is room for.
        side : str, optional
            Side of the normals. Plane wire: ``"left"`` (default) or ``"right"`` of an open one, looking along it with the normal of the plane upwards;
            ``"outside"`` (default) or ``"inside"`` of a closed one. With `face`: ``"above"`` (default), along the normal of the face, or ``"below"``.
        normal : tuple, optional
            Normal of the plane of the wire; needed for a straight wire that is not in a plane z = const. Default: the normal with a positive largest component, as in :meth:`offset_wire`.
        face : Shape or Face, optional
            Sheet or solid with the face on which the wire lies: the normals are those of the face. A single `Face` cannot be rebuilt, ``shape.sheet("tag")`` can.
        up : tuple, optional
            For any wire: the normal is the part of this direction at right angles to the tangent.
        corner : {"after", "before", "mean"}, optional
            Tangent at a place that lies in a corner of the wire: that of the edge after it (default), of the edge before it, or the mean direction of both. ``Station.turn`` is
            the angle of the corner. At the ends of an open wire there is one edge only.
        edges : str or callable, optional
            Tag or rule ``edge -> bool`` that chooses the edges of a solid or a sheet; they must form one wire.

        Returns
        -------
        structcad.stations.Stations
            A sequence of :class:`structcad.stations.Station`; slices are possible, ``stations[1:-1]``.

        Raises
        ------
        TypeError
            If not exactly one of `n` and `spacing` is given.
        ValueError
            If a length or a point is not on the wire (the message has its distance), the end lies before the start on an open wire, the edges are no single wire, or `side` does not fit.
            A normal that does not exist is refused when it is asked for.

        Warns
        -----
        DegenerateTopologyWarning
            If a place lies in a corner only for the present values, and a parameter takes it to one of the two edges.

        See Also
        --------
        repeat : Copies of a shape at the places.
        Edge.stations, Edge.point_at
        trim : Cut a wire at a length.

        Notes
        -----
        The wire runs in the direction of its first edge if it is closed or this edge begins at a free end, and from its other free end else; ``stations(2)`` shows where.

        A place at the length :math:`l` is the root :math:`u` of

        .. math::

            S(u) = \int_0^u |x'(v)|\,dv = l, \qquad \frac{du}{dp} = \frac{1}{|x'|}\left(\frac{dl}{dp} - \frac{\partial S}{\partial p}\right) ,

        the second equation by the implicit function theorem. With `n` places :math:`l_i = l_a + (l_b - l_a)\,i / (n - 1)`, where the length of the wire depends on the parameters as well.
        On lines and circles all this is a formula. On other curves the points and the speed are Chebyshev polynomials of degree 16 on pieces that
        are halved until the last coefficients of both are below 1e-12, relative to the length and to the mean speed, and :math:`S` is the exact integral of the polynomial of the speed.

        The expressions hold for other values of the parameters too, for :meth:`structcad.mesh.FEMesh.morph` for instance, as long as every place stays on its edge: on an ellipse whose axes change by
        30 % they are exact to 1e-10 of the size. On an intersection of two surfaces this holds near the present values only. :meth:`rebuild` finds the places anew, whatever the change. The number of places by `spacing` is a whole number and has no derivative.

        On a plane wire with the plane normal :math:`m` the normal to the right is :math:`t \times m`. The binormal :math:`t \times n` is then :math:`m` for normals to the left, and for those
        outside a wire that runs clockwise about :math:`m`; else it is :math:`-m`.

        Examples
        --------
        An ellipse divided into parts of the same length, while its half axes are parameters:

        >>> import structcad as sc
        >>> m = sc.Model(a=3.0, b=2.0)
        >>> w = m.ellipse(m["a"], m["b"])
        >>> s = w.stations(8)
        >>> round(float(s[2].point[1]), 9), round(float(s[1].distance) * 8 / w.length, 9)
        (2.0, 1.0)

        From a point to another one, and every 1.5 from a length on:

        >>> len(w.stations(5, start=(m["a"], 0, 0), end=(0, m["b"], 0))), len(w.stations(spacing=1.5, start=1.0, end=6.0))
        (5, 4)

        Pins at right angles to a sheet, along one of its edges:

        >>> tube = m.circle(m["a"]).extrude(5)
        >>> rim = tube.stations(6, edges=lambda e: e.midpoint[2] > 4.9, face=tube)
        >>> pins = m.cylinder(0.1, 1, axis=(0, 1, 0)).repeat(at=rim)
        >>> len(pins.solids)
        6
        """
        from .stations import _Wire, make
        return make(_Wire(self, edges), n, start, end, spacing, side, normal, face, up, corner)

    def rotate(self, angle, axis=(0, 0, 1), origin=(0, 0, 0)):
        r"""Turn the shape about an axis.

        Parameters
        ----------
        angle : float or Expr
            Angle in radians, positive by the right-hand rule.
        axis : tuple, optional
            Direction of the axis, of any length; z by default.
        origin : tuple, optional
            Point on the axis, the origin by default.

        Returns
        -------
        Shape
            Turned copy with the same tags.

        See Also
        --------
        translate, mirror, scale
        rad : Degrees to radians.

        Notes
        -----
        With the unit axis :math:`k`, the origin :math:`o` and :math:`y = x - o`, every point moves to

        .. math::

            o + y \cos\alpha + (k \times y) \sin\alpha + k\,(k \cdot y)(1 - \cos\alpha) .

        The angle, the axis and the origin can be expressions. The defining data of the curves and surfaces are turned, so nothing is approximated.
        """
        if not isinstance(angle, Expr) and abs(angle) > 2 * _math.pi and float(2 * angle).is_integer():
            _warn(f"rotate: the angle {angle:g} is taken in radians, which is more than a full turn; for degrees write sc.rad({angle:g})")
        return self.model._new("_rotate", self, angle, tuple(axis), tuple(origin))

    def mirror(self, normal, origin=(0, 0, 0)):
        r"""Reflect the shape in a plane.

        Parameters
        ----------
        normal : tuple
            Normal of the plane, of any length.
        origin : tuple, optional
            Point of the plane, the origin by default.

        Returns
        -------
        Shape
            Reflected copy, without the original.

        See Also
        --------
        translate, rotate, scale

        Notes
        -----
        With the unit normal :math:`n` every point moves to :math:`x - 2\,((x - o) \cdot n)\,n`. This turns the faces round; their direction is corrected, so that
        the volume of a mirrored solid is positive. The normals of a mirrored sheet stay turned: they are not the images of the normals of the original but opposite to them, see :meth:`flip`.
        """
        return self.model._new("_mirror", self, tuple(normal), tuple(origin))

    def flip(self, faces=None):
        """Turn the normals of sheets to the other side.

        See :doc:`/stations`.

        Parameters
        ----------
        faces : list of Face, str or callable, optional
            Faces to turn: a list, a tag, or a rule ``face -> bool``, as in :meth:`sheet`. Default: all.

        Returns
        -------
        Shape
            The same sheets with the same edges and tags. The normals of the chosen faces are opposite, and the nodes of their elements run around the other way.

        Raises
        ------
        ValueError
            If the shape has solids, whose normals always point outwards, if it has no faces, or if no face is selected.

        See Also
        --------
        orient : Normals towards a direction, a point or an axis.
        mirror : Turns the normals of sheets as well.
        thicken : Has a side that the normals decide.
        structcad.mesh.FEMesh.normals_at

        Notes
        -----
        The chart :math:`S(u, v)` is replaced by one that runs the other way, on the same surface, so nothing is approximated and all derivatives stay the same. Faces that were joined still are.

        Examples
        --------
        >>> import structcad as sc
        >>> s = sc.Model().rect(2, 1)
        >>> s.faces[0].normal[2], s.flip().faces[0].normal[2]
        (1.0, -1.0)
        """
        if self._b.n_solids:
            raise ValueError(f"flip(): the shape has {self._b.n_solids} solid{'s' * (self._b.n_solids > 1)}, whose normals always point outwards: a sheet is needed, for example shape.sheet(tag)")
        if not self._b.free_faces:
            raise ValueError("flip(): the shape has no faces")
        return self.model._new("_flip", self, faces)

    def scale(self, factor, origin=(0, 0, 0)):
        r"""Scale the shape about a point.

        Parameters
        ----------
        factor : float, Expr or tuple
            Factor, or one factor per axis. A single factor must be positive. Different factors are possible for planar faces
            with straight and spline edges, and for spline surfaces.
        origin : tuple, optional
            Point that stays in place, the origin by default.

        Returns
        -------
        Shape
            Scaled copy with the same tags.

        Raises
        ------
        ValueError
            If a single factor is negative, or if the factors differ and the shape has circles, ellipses, or curved surfaces that
            are not splines.

        See Also
        --------
        translate, rotate, mirror

        Notes
        -----
        Every point moves to :math:`o + s\,(x - o)`, with one factor per axis if there are three. The volume is multiplied by the product of the three. A circle
        scaled differently along two axes is no longer a circle, which is why such shapes are refused.

        Examples
        --------
        >>> import structcad as sc
        >>> round(sc.Model().box(3, 2, 1).scale(2).volume, 9)
        48.0
        """
        s = tuple(factor) if _many(factor) else (factor,) * 3
        return self.model._new("_scale", self, s, tuple(origin))

    def extrude(self, vector):
        """Extrude the shape; see :meth:`Model.extrude`.

        See :doc:`/sweeps_lofts_features`.

        Parameters
        ----------
        vector : float, Expr or tuple
            Vector, or a length along the global z axis.

        Returns
        -------
        Shape
            Solid from a sheet, or sheet from a wire.

        See Also
        --------
        Model.extrude

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(h=5.0)
        >>> s = m.rect(3, 2).extrude(m['h'])
        >>> round(s.volume, 9), s.measure()['d_measure'].round(9)
        (30.0, array([6.]))
        """
        return self.model.extrude(self, vector)

    def revolve(self, angle=None, axis=(0, 0, 1), origin=(0, 0, 0)):
        """Revolve the shape; see :meth:`Model.revolve`.

        See :doc:`/sweeps_lofts_features`.

        Parameters
        ----------
        angle : float or Expr, optional
            Angle in radians. A full turn by default.
        axis : tuple, optional
            Direction of the axis, z by default.
        origin : tuple, optional
            Point on the axis, the origin by default.

        Returns
        -------
        Shape
            Solid from a sheet, or sheet from a wire.

        See Also
        --------
        Model.revolve

        Examples
        --------
        >>> import structcad as sc
        >>> import math
        >>> s = sc.Model().rect(1, 2, origin=(3, 0, 0)).revolve(axis=(0, 1, 0))
        >>> round(s.volume / math.pi, 9)
        14.0
        """
        return self.model.revolve(self, angle, axis, origin)

    # -- features
    def until(self, other, through=False):
        """Part of this solid from its start face up to another body.

        See :doc:`/sweeps_lofts_features`.

        Parameters
        ----------
        other : Shape
            Solid at which this one ends.
        through : bool, default False
            False ends at the first contact. True passes through `other` and removes what lies beyond it; the result
            contains the part inside `other`.

        Returns
        -------
        Shape
            Solid. If this solid does not touch `other` it is returned complete.

        Raises
        ------
        ValueError
            If this solid has no start face, starts inside `other`, or, with `through`, does not pass through it.

        See Also
        --------
        Shape.extrude_to : extrusion of a face up to the surface of one face.

        Notes
        -----
        The solid is cut by `other` and the pieces that hold the start face are kept, so it works for extrusions,
        revolutions, sweeps and lofts. The start face is the face with the tag "start".

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=0.5)
        >>> leg = m.disk(m["r"]).extrude(9).until(m.sphere(1, (0, 0, 3)))
        >>> round(leg.volume, 6)
        1.622149
        """
        return self.model._new("_until", self, *_shapes("until()", other), bool(through))

    def extrude_to(self, face, direction=None, of=None):
        """Extrude this planar face up to the surface of another face.

        See :doc:`/sweeps_lofts_features`.

        Parameters
        ----------
        face : str, callable or Face
            Where the extrusion ends: a tag, a rule ``f(face) -> bool``, or a face. A rule or a tag is evaluated again by
            `rebuild`, a face object cannot be.
        direction : (3,) sequence of float or Expr, optional
            Direction; the length has no meaning. Default: perpendicular to this face, towards `face`.
        of : Shape, optional
            Shape in which a tag or a rule looks for the face.

        Returns
        -------
        Shape
            Solid with the tags "start", "side" and "end".

        Raises
        ------
        ValueError
            If a point of the outline does not reach the surface, the surface turns back along `direction`, the end would contain the
            tip of a cone, or the selection is empty or not a single surface.

        See Also
        --------
        Shape.until : ends at a whole body, also for revolutions and sweeps.

        Notes
        -----
        The end is a part of the surface of `face`, which counts without its outline: planes, cylinders, cones, spheres and
        tori are complete, a NURBS surface ends with its patch. The first point of the surface along `d` is taken.
        The edges of the end are intersections of the side surfaces with that surface, not approximations.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=0.7)
        >>> wall = m.cylinder(2, 4, origin=(-2, 0, 3), axis=(1, 0, 0))
        >>> s = m.rect(m["r"], 0.5).extrude_to(lambda f: f.type == "cylinder", (0, 0, 1), of=wall)
        """
        return self.model._new("_extrude_to", self, face, None if direction is None else tuple(direction), of)

    def hole(self, radius=None, origin=None, axis=(0, 0, -1), depth=None, counterbore=None, countersink=None, tip=None, *, diameter=None, tag=None):
        """Drill a round hole.

        See :doc:`/sweeps_lofts_features`.

        Parameters
        ----------
        radius : float or Expr
            Radius of the hole.
        origin : (3,) sequence of float or Expr
            Point on the axis from which depths are measured, usually on the surface. Material on the axis side above it is
            removed too.
        axis : (3,) sequence of float or Expr, default (0, 0, -1)
            Drilling direction, into the body.
        depth : float or Expr, optional
            Depth of the cylindrical part. Default: through the whole body.
        counterbore : (radius, depth), optional
            Wider flat-bottomed part at the start.
        countersink : (radius, angle), optional
            Cone at the start: radius at `origin` and full angle in radians.
        tip : float or Expr, optional
            Full angle of the conical tip in radians, below `depth`. Default: flat bottom.
        diameter : float or Expr, optional
            Instead of the radius. The first numbers of `counterbore` and `countersink` are then diameters too, as in a drawing.
        tag : str, optional
            Name for the cylinder of the hole, without its widening, tip and bottom: :meth:`thread` and
            :meth:`structcad.drawing.View.holes` find it by this name.

        Returns
        -------
        Shape
            The body without the hole.

        Raises
        ------
        TypeError
            If the origin is missing, or not exactly one of radius and diameter is given.
        ValueError
            If a size is not positive, the widening is not wider than the hole or deeper than it, or the hole does not meet
            the body.

        Warns
        -----
        UserWarning
            If the counterbore breaks out of the side of the body, with the place, or if the hole or its countersink do over less than a quarter of their circle: there a thin edge
            is left. No warning is given for a wider opening of a plain hole, which is a notch, for one into another hole or pocket, and for a slit that leads into the hole.

        Notes
        -----
        The tool is one half section revolved about the axis, so all faces are planes, cylinders and cones.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=0.2)
        >>> s = m.box(2, 2, 1).hole(m["r"], (1, 1, 1), counterbore=(0.4, 0.3))
        >>> round(s.volume, 6)
        3.761239
        >>> s = m.box(2, 2, 1).hole(diameter=2 * m["r"], origin=(1, 1, 1), counterbore=(0.8, 0.3))          # the same
        >>> round(s.volume, 6)
        3.761239

        A tapped hole:

        >>> s = m.box(40, 40, 20).hole(diameter=8.5, origin=(20, 20, 20), depth=16, tag="tap").thread("tap", "M10", 12)
        >>> round(sum(f.area for f in s.faces_with("tap")) / (3.141592653589793 * 8.5), 6)
        16.0
        >>> s.info["threads"][0]["name"]
        'M10'
        """
        if origin is None:
            raise TypeError("hole(): an origin is needed, the point on the axis from which depths are measured")
        radius = _radius("hole", radius, diameter)
        if diameter is not None:
            counterbore, countersink = (None if q is None else (q[0] / 2, *q[1:]) for q in (counterbore, countersink))
        if counterbore is not None and countersink is not None:
            raise ValueError("a hole has either a counterbore or a countersink")
        if tip is not None and depth is None:
            raise ValueError("only a hole of given depth has a tip")
        return self.model._new("_hole", self, radius, tuple(origin), tuple(axis), depth, None if counterbore is None else tuple(counterbore), None if countersink is None else tuple(countersink), tip, *([] if tag is None else [tag]))

    def thread(self, faces, size=None, length=None, start=None, *, pitch=None, profile=None, left=False, runout=None, chamfer=None, real=False):
        r"""Thread on shafts and in holes, by name or by pitch: as a mark on the cylinder, or cut.

        See :doc:`/sheet_metal_and_details`.

        Parameters
        ----------
        faces : callable, str or list of Face
            Cylinders that get the thread: a rule, a tag or faces. A solid cylinder gets an outside thread, a hole an inside one.
        size : str, optional
            Name of a metric thread with its size in mm: ``"M10"`` (coarse pitch), ``"M10x1"``, or trapezoidal ``"Tr20x4"``.
        length : float or Expr, optional
            Length with the full depth. Default: the whole cylinder; if it ends at a shoulder or at the bottom of a hole, a thread that is cut ends before it by the run-out.
        start : (3,) sequence of float, optional
            Point near the end of the cylinder at which the thread begins. Needed for a given length if both ends are open.
        pitch : float or Expr, optional
            Instead of the name, in the unit of the model. The diameter is then that of the cylinder: the major one of a shaft, the minor one of a hole.
        profile : (depth, angle, root), optional
            With `pitch`: depth of the groove, angle between its flanks in radians and width at its bottom. Default: the metric profile.
        left : bool, default False
            Left-handed.
        runout : float or Expr, optional
            Length behind the full thread over which the groove rises out of the material. Default: one pitch; 0 ends it at once. A thread that leaves the cylinder at an open end has none. The last turn is cut off at the plane of a shoulder or bottom, which stays whole.
        chamfer : float or Expr, optional
            Chamfer of 45 degrees at the open ends of the thread, made first.
        real : bool, default False
            Cut the thread. By default the geometry stays, and the threaded part of the cylinder is only named: few analyses need the flanks, and they multiply the elements.

        Returns
        -------
        Shape
            The solid with the thread. The threaded faces have the tags ``"thread"`` and, if it is not cut, ``"thread=M10"`` with the name, which the callout of a hole in a
            :class:`structcad.drawing.Drawing` shows. ``info["threads"]`` has a dictionary for each one: `name`, `major`, `minor`, `pitch`, `length`, `turns`.

        Raises
        ------
        TypeError
            If not exactly one of name and pitch is given, or a name with a profile.
        ValueError
            If the name is not known or does not fit the diameter, a face is no cylinder, the groove is wider than the pitch, the thread does not fit on the cylinder, its tool would cut something beside the cylinder, or it is not clear or not possible where it begins.

        See Also
        --------
        hole, Model.helix, Model.sweep

        Notes
        -----
        The metric profile is the basic one of ISO 68-1 [1]_ with flat roots: height of the triangle :math:`H = \sqrt{3}/2\,P`, depth :math:`5H/8`, width of the
        groove of a shaft :math:`P/4` at the minor diameter :math:`d - 5H/4`, and :math:`P/8` at the major diameter for that of a hole. The profile Tr is that of ISO 2904 without
        clearance, :math:`P/2` deep with flanks of 30 degrees. Tolerances and rounded roots are not part of it. A shaft may be thinner than the name says by 0.4, and a hole wider by 1.2 of the depth, as holes are after the usual drill.

        The groove keeps its section in the plane of the axis. With the area moment :math:`S = \int r\,dA` of its section it takes away the volume :math:`2 \pi S` in every full turn.

        References
        ----------
        .. [1] ISO 68-1:1998, ISO general purpose screw threads - Basic profile - Part 1: Metric screw threads.
           ISO 261:1998, ISO general purpose metric screw threads - General plan.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(l=20.0)
        >>> bolt = m.cylinder(5, 30).tag("shank") + m.cylinder(8, 6, origin=(0, 0, 30))
        >>> marked = bolt.thread("shank", "M10", m["l"])
        >>> print(round(sum(f.area for f in marked.faces_with("thread=M10")), 3), round(marked.volume - bolt.volume, 6) == 0)
        628.319 True
        >>> cut = bolt.thread("shank", "M10x1", m["l"], chamfer=0.8, real=True)
        >>> print(len(cut.solids), round(bolt.volume - cut.volume, 1))
        1 190.5
        """
        if (size is None) == (pitch is None):
            raise TypeError("thread(): give a name such as 'M10', or a pitch" + ("" if size is None else ", not both"))
        if profile is not None and pitch is None:
            raise TypeError("thread(): a name has its own profile; give a pitch with profile=(depth, angle, root)")
        return self.model._new("_thread", self, faces, size, pitch, length, None if start is None else tuple(start), None if profile is None else tuple(profile), bool(left), runout, chamfer, bool(real))

    def flange(self, edges, length, radius, angle=_math.pi / 2, *, measure="outside", inside=False, trim=0.0, relief=None, gap=None, thickness=None):
        r"""Bend up flanges at straight edges of a sheet or of a plate with thickness.

        See :doc:`/sheet_metal_and_details`.

        Parameters
        ----------
        edges : callable, str, list of Edge or None
            Straight edges. At a plate the flange bends towards the face to which the edge belongs, so ``"zmax"`` bends up all sides of a box; the edge between this
            face and the side of the plate is meant. A tag, or None for a sheet, means the straight edges of the outline and leaves out holes and rounded corners.
        length : float or Expr
            Height of the flange, measured as `measure` says.
        radius : float or Expr
            Inner radius of the bend; at a sheet the radius of the sheet itself.
        angle : float or Expr, default pi / 2
            Angle in radians by which the flange turns out of the plate, below 2 pi. At a sheet, a negative angle bends against the normal of the face.
        measure : {"outside", "flat"}, default "outside"
            From the point where the outer faces meet to the free edge, as in a drawing; or only the flat part behind the bend. A hem (180 degrees) has only the flat part.
        inside : bool, default False
            Cut the plate back so that the outer faces of plate and flange meet where the edge was: the outer size of a tray is then that of the plate.
        trim : float, Expr or (float, float), default 0
            How much shorter than the edge the flange is at its two ends, the first at ``e.vertices[0]``. At a corner such a flange ends there, without a mitre, whatever `gap` says.
        relief : (width, depth), optional
            Notches in the plate beside the ends of a trimmed bend, and at corners where two bends meet: `width` along the edge, `depth` from the bend into the plate.
        gap : float or Expr, optional
            Close the corners between flanges of this call: both are extended, or cut, to the plane that divides the corner, and stay apart by this gap. By default flanges end where the edge does.
            At a sheet it is the gap of the sheet itself, in the middle of the metal: :meth:`thicken` puts walls perpendicular to the sheet, whose edges come closer to each other by :math:`t/\sqrt{2}` at a corner of 90 degrees between
            flanges of 90 degrees. Give `thickness` to have the gap in the metal.
        thickness : float or Expr, optional
            Only for a sheet and with `gap`: the thickness it gets afterwards by ``thicken(thickness)``, as mid-surface. The gap is then the smallest distance of the thick flanges.

        Returns
        -------
        Shape
            The part. The free edges of the flanges have the tag ``"tip"`` (the inner edge of a plate) and ``"tip_outside"``, for the next bend: ``part.flange("tip", 8, 2)``.

        Raises
        ------
        ValueError
            If an edge is curved or not free, nothing is left of a flange behind its bend, flanges run into each other and no `gap` is given, a flange runs into the part, or a bend would tear the plate because `relief` is missing.

        See Also
        --------
        unfold, joggle, thicken

        Notes
        -----
        With the thickness :math:`t`, the inner radius :math:`R` and the angle :math:`\theta` the outer faces meet :math:`(R + t) \tan(\theta/2)` before the end of the bend. This is subtracted from
        `length`, and with `inside` from the plate. The volume of a bend of the width :math:`b` is :math:`b\,\theta\,t\,(R + t/2)`.

        The faces in a mitred corner lie in planes, through the whole thickness; a laser cuts them perpendicular to the sheet.

        Examples
        --------
        A tray, 200 x 120 x 30 outside, with closed corners:

        >>> import structcad as sc
        >>> m = sc.Model(t=1.5, r=2.0)
        >>> tray = m.box(200, 120, m["t"]).flange("zmax", 30, m["r"], inside=True, gap=0.5)
        >>> print(len(tray.solids), [round(float(b - a), 9) for a, b in zip(*tray.bbox)])
        1 [200.0, 120.0, 30.0]

        The same from a sheet, with 0.5 between the walls after it has got its thickness:

        >>> sheet = m.rect(193, 113).flange(None, 30, m["r"] + m["t"] / 2, gap=0.5, thickness=m["t"])
        >>> len(sheet.thicken(m["t"]).solids)
        1
        >>> hem = m.box(100, 40, 1).flange("zmax & ymax", 8, 0.5, sc.rad(180), measure="flat")
        """
        if measure not in ("outside", "flat"):
            raise ValueError(f"flange(): measure must be 'outside' or 'flat', not {measure!r}")
        return self.model._new("_flange", self, edges, length, radius, angle, measure, bool(inside), tuple(trim) if _many(trim) else trim, None if relief is None else tuple(relief), gap, *(() if thickness is None else (thickness,)))

    def joggle(self, depth, length, radius, origin, axis):
        r"""Step to the side in a sheet or a profile, for example over the edge of another part.

        See :doc:`/sheet_metal_and_details`.

        Parameters
        ----------
        depth : (3,) sequence of float or Expr
            Vector by which everything behind the step is moved, perpendicular to `axis`.
        length : float or Expr
            Length of the step along `axis`.
        radius : float or Expr
            Radius of both bends, of the sheet itself.
        origin : (3,) sequence of float or Expr
            Point at which the step begins.
        axis : (3,) sequence of float or Expr
            Direction along the part, from the step to the side that is moved.

        Returns
        -------
        Shape
            The part with the step.

        Raises
        ------
        ValueError
            If the bends do not fit into the length, the section changes within the step, or `depth` is not perpendicular to `axis`.

        See Also
        --------
        flange, thicken

        Notes
        -----
        Every section between the two planes is that of the part, moved sideways along two arcs and the straight line between them. So the volume stays, a web along `depth` stays
        plane, and a flange across it is thinner by the cosine of the slope. The slope :math:`\alpha` follows from :math:`L = 2 R \sin\alpha + s \cos\alpha` and :math:`D = 2 R (1 - \cos\alpha) + s \sin\alpha` with
        the straight part :math:`s = \sqrt{L^2 + D^2 - 4 R D}`. For a constant thickness make the step in the sheet and use :meth:`thicken`; the bends of a flat sheet are exact cylinders.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(d=2.0)
        >>> s = m.box(100, 20, 2).joggle((0, 0, m["d"]), 12, 3, origin=(40, 0, 0), axis=(1, 0, 0))
        >>> print(round(s.volume, 9), s.bbox[1][2])
        4000.0 4.0
        """
        return self.model._new("_joggle", self, tuple(depth), length, radius, tuple(origin), tuple(axis))

    def unfold(self, neutral=0.5, thickness=None, face=None):
        r"""Flat blank of a bent sheet or of a plate with bends, with the bend lines.

        See :doc:`/sheet_metal_and_details`.

        Parameters
        ----------
        neutral : float or Expr, default 0.5
            Place of the line that keeps its length in a bend, from the inner face (0) to the outer one (1) in parts of the thickness; often called the K factor. The default is the middle.
        thickness : float or Expr, optional
            Thickness of a sheet without one. Only needed if `neutral` is not 0.5. That of a solid is measured.
        face : callable, str or list of Face, optional
            Plane face that stays where it is. Default: the largest one that is a skin of the sheet, see Notes. At a solid it also says which of the two sides is unfolded; they differ at corners that are cut obliquely.

        Returns
        -------
        Shape
            Plane sheet, divided along the bend lines, which have the tag ``"bend"``; ``unify()`` of it gives the outline alone. ``info["bends"]`` has a dictionary for each bend: `angle` in radians
            (positive towards the normal of `face`), `radius` (inner), `allowance` (the length of the bend in the blank), and `start` and `end` of its line.

        Raises
        ------
        ValueError
            If a face is neither plane nor cylindrical, the bends close a ring, the thickness is not constant in the middle of a face, parts would overlap in the blank, or parts are not reached over smooth bends.
            Also if no plane face is a skin of the sheet, as at a tube or a rod.

        See Also
        --------
        flange

        Notes
        -----
        Every plane face is moved as it is, and a bend by the angle :math:`\theta` with the inner radius :math:`R` becomes a strip of the width :math:`\theta\,(R + k t)` with the factor :math:`k` = `neutral`.
        The thickness of a solid is that behind `face`. A solid can be read in two ways: a short tube is also a plate with the outline of a ring. Without `face` the thinner reading counts: if the walls thinner than the thickness behind
        the largest plane face have together more area than that plate would have, the largest plane face among them is taken, and without one the part is refused. A washer is thus a plate, and a tube longer than its wall is thick is refused.
        A given `face` is followed, with a warning in such a case; plates with bars narrower than their thickness, as gratings, need it.

        The part may come from any operation or file. Straight edges and arcs stay exact; the edge of a hole in a bend becomes a spline (``info["error"]`` is its largest distance).
        With :math:`k = 1/2` and cuts perpendicular to the sheet, area times thickness is the volume of the part. If it is not, a warning says that bosses, pockets, countersinks or chamfers are left out. DIN 6935 gives factors for steel that depend on :math:`R/t`.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(k=0.42)
        >>> angle = m.box(50, 30, 2).flange(lambda e: e.midpoint == (50, 15, 2), 40, 3)
        >>> blank = angle.unfold(m["k"])
        >>> print(round(blank.bbox[1][0], 4), round(50 + 35 + 3.84 * 3.141592653589793 / 2, 4), len(blank.edges_with("bend")))
        91.0319 91.0319 1
        """
        return self.model._new("_unfold", self, neutral, thickness, face)

    def keyway(self, face, length=None, at=None, *, width=None, depth=None, direction=None):
        """Keyway in a shaft, with round ends, or through the bore of a hub.

        See :doc:`/sheet_metal_and_details`.

        Parameters
        ----------
        face : callable, str or list of Face
            The cylinder: a rule, a tag or faces.
        length : float or Expr, optional
            Whole length with the round ends. In a bore the default is a groove from end to end.
        at : (3,) sequence of float or Expr, optional
            Point beside the middle of the keyway. Default: the middle of the cylinder.
        width, depth : float or Expr, optional
            Width, and depth from the outermost line of the cylinder. Default: those of DIN 6885-1 for the diameter in mm, 6 to 110.
        direction : (3,) sequence of float or Expr, optional
            From the axis to the keyway. Default: towards `at` if that point is not on the axis.

        Returns
        -------
        Shape
            The part with the keyway, whose faces have the tag ``"keyway"``.

        Raises
        ------
        TypeError
            If only one of width and depth is given.
        ValueError
            If the face is no single cylinder, there is no standard size, the keyway is longer than the cylinder, or its tool would cut something beside the shaft or in the bore.

        See Also
        --------
        ring_groove, Model.slot

        Notes
        -----
        The widths and depths are nominal, without tolerances. They were compared with the table of DIN 6885-1 at https://fasten.it/en/norms/norm/din_6885-1.
        The size follows the diameter at a :meth:`rebuild`; its derivative is that at a constant size of the key.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> shaft = m.cylinder(20, 80).keyway("side", 50)                  # 12 wide and 5 deep
        >>> hub = (m.cylinder(35, 40) - m.cylinder(20, 40).tag("bore")).keyway("bore", direction=(0, 1, 0))
        >>> print([round(b - a, 6) for a, b in zip(*shaft.sheet("keyway").bbox)][2], len(hub.solids))
        50.0 1
        """
        if (width is None) != (depth is None):
            raise TypeError("keyway(): give both width and depth, or none of them for the standard size")
        return self.model._new("_keyway", self, face, length, None if at is None else tuple(at), width, depth, None if direction is None else tuple(direction))

    def ring_groove(self, face, at=None, size=None, *, width=None, depth=None):
        """Groove around a shaft or in a bore, for a retaining ring by name, or by its sizes.

        See :doc:`/sheet_metal_and_details`.

        Parameters
        ----------
        face : callable, str or list of Face
            The cylinder: a rule, a tag or faces.
        at : (3,) sequence of float or Expr, optional
            Point beside the middle of the groove. Default: the middle of the cylinder.
        size : {"DIN 471", "DIN 472"}, optional
            Groove of a retaining ring for shafts or for bores, for the diameter of the cylinder in mm.
        width, depth : float or Expr, optional
            Instead of `size`, for example from the data sheet of the maker of a seal. For static O-rings by number see :meth:`oring_groove`.

        Returns
        -------
        Shape
            The part with the groove, whose faces have the tag ``"groove"``.

        Raises
        ------
        TypeError
            If neither a name nor both width and depth are given, or both.
        ValueError
            If the face is no single cylinder, the standard has no size for the diameter, the groove lies beside the cylinder or goes through the wall, or its tool would cut something else.

        See Also
        --------
        oring_groove, keyway, groove

        Notes
        -----
        The widths are the least ones of the normal rings. They were compared with the data sheets of DIN 471 and DIN 472 at https://www.aspenfasteners.com; the second one
        rounds 1.85 and 2.15 to one digit.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(x=30.0)
        >>> s = m.cylinder(10, 40).ring_groove("side", (0, 0, m["x"]), "DIN 471")
        >>> print(round((m.cylinder(10, 40).volume - s.volume) / 1.3, 4), round(3.14159265 * (10**2 - 9.5**2), 4))
        30.6305 30.6305
        """
        if (size is None) == (width is None and depth is None) or (width is None) != (depth is None):
            raise TypeError("ring_groove(): give size='DIN 471' (shafts) or 'DIN 472' (bores), or width and depth")
        return self.model._new("_ring_groove", self, face, None if at is None else tuple(at), size, width, depth)

    def oring_groove(self, face, ring, at=None, *, clearance=None, pressure="inside", medium="liquid"):
        """Groove for a static O-ring by its number in AS568, in a shaft, a bore or a plane face.

        See :doc:`/sheet_metal_and_details`.

        Parameters
        ----------
        face : callable, str or list of Face
            The cylinder in which the groove is cut (piston or bore), or a plane face.
        ring : str
            Number of the ring, as ``"AS568-214"``: -004 to -050, -102 to -178, -201 to -284, -309 to -395 and -425 to -475.
        at : (3,) sequence of float or Expr, optional
            On a cylinder a point beside the middle of the groove, by default the middle of the cylinder. On a face its centre, by default that of the round outline.
        clearance : float or Expr, optional
            Difference in mm between the diameters of the cylinder and its counterpart. Default: the least one of the table, 0.05 to 0.1 mm.
        pressure : {"inside", "outside"}, optional
            On a face: the ring lies against the outer wall of the groove if the pressure is inside of it, else against the inner wall.
        medium : {"liquid", "gas"}, optional
            On a face: grooves for vacuum and gases are narrower.

        Returns
        -------
        Shape
            The part with the groove, whose faces have the tag ``"groove"``. Its lengths are in mm.

        Raises
        ------
        TypeError
            If a clearance is given for a face.
        ValueError
            If the number is not known, the ring would be loose or stretched by more than 5 % (and 0.5 mm) on the diameter, the message then names those that fit, the groove leaves the face or the
            cylinder, or its tool would cut something else.

        See Also
        --------
        ring_groove

        Notes
        -----
        The depth is the middle of the range of the table, less half the clearance, and the width the middle of its range; edges are sharp. The ring sizes are the same in three tables: Apple Rubber,
        GT Weed and Global O-Ring. The radial grooves are those of the manual of ERIKS (tables AS.C1 and AS.C2, at o-ring.info); KasperCalc has the same values for faces, Canyon Components
        for cylinders and the sections up to 0.139 inch; for the two larger ones the depths agree with those of Apple Rubber, and the widths with those in the catalogue of GT Weed.
        The stretch was compared with the grooves of Apple Rubber for 207 rings. ISO 3601 has the same rings in its series of inches, and other tolerances. For high pressure, movement or uncommon
        materials take the sizes from the maker of the ring and use :meth:`ring_groove`.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> piston = m.cylinder(15, 40).oring_groove("side", "AS568-213")
        >>> depth, width = 0.112 * 25.4 - 0.003 * 25.4 / 2, 0.1895 * 25.4
        >>> round((m.cylinder(15, 40).volume - piston.volume) / (3.141592653589793 * width * (15**2 - (15 - depth)**2)), 9)
        1.0
        >>> cover = m.cylinder(30, 8).oring_groove("end", "AS568-128")
        >>> len(cover.faces_with("groove")) > 0
        True
        """
        if pressure not in ("inside", "outside") or medium not in ("liquid", "gas"):
            raise ValueError(f"oring_groove(): pressure is 'inside' or 'outside' and medium 'liquid' or 'gas', not {pressure!r} and {medium!r}")
        return self.model._new("_oring_groove", self, face, ring, None if at is None else tuple(at), clearance, pressure, medium)

    def undercut(self, edge, form="F", size=None):
        r"""Undercut of DIN 509 in the inner corner between a turned cylinder and its shoulder, so that a ground surface or a bearing meets no fillet.

        See :doc:`/sheet_metal_and_details`.

        Parameters
        ----------
        edge : callable, str or list of Edge
            Round edges between a cylinder, a shaft or a bore, and a plane shoulder.
        form : {"E", "F"}, optional
            ``"E"`` goes into the cylinder only, ``"F"`` also into the shoulder.
        size : str, optional
            Radius times depth in mm, as ``"1.2x0.2"``. Default: the preferred size for the diameter at normal load, from 1.6 mm on. The sizes 1x0.2, 1.2x0.2, 1.6x0.3, 2.5x0.4 and 4x0.5 are for
            higher alternating loads.

        Returns
        -------
        Shape
            The part with the undercuts, whose faces have the tag ``"undercut"``.

        Raises
        ------
        ValueError
            If an edge is no such corner, the size is not known, or the shoulder is too low or the cylinder too short for it.

        See Also
        --------
        ring_groove, fillet

        Notes
        -----
        With the radius :math:`r`, the depth :math:`t_1`, the width :math:`f` from the shoulder and the depth :math:`t_2` in the shoulder, the outline leaves the cylinder at :math:`f` under 15 degrees,
        follows the bottom at :math:`t_1`, turns up with :math:`r`, and ends tangent to the shoulder (E), or at :math:`t_2` in it and leaves under 8 degrees (F). Its height over the bottom is then

        .. math::

            g = r (1 + \sin 8°) + \frac{t_2 - r (1 - \cos 8°)}{\tan 8°} ,

        which gives the values of the published table for all twelve sizes to its last digit, 0.05 mm. Sizes: zencnc.com (all), dswerk.de (:math:`r, t_1, f`) and cad-markt.de (:math:`t_2`), which agree; the
        15 degrees are given by the first one and by a manual of Heidenhain for its controls (manualsdir.com), which has the same widths, depths and 8 degrees. The size follows the diameter at a :meth:`rebuild`; the derivative is that at a constant size.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> shaft = m.cylinder(20, 50) + m.cylinder(30, 20, origin=(0, 0, -20))
        >>> seat = shaft.undercut(lambda e: e.concave)                       # F 0.8 x 0.3
        >>> len(seat.faces_with("undercut")) > 0, seat.check()
        (True, [])
        """
        if form not in ("E", "F"):
            raise ValueError(f"undercut(): form {form!r} is not known: use 'E' or 'F'")
        return self.model._new("_undercut", self, edge, form, size)

    def center_hole(self, size, origin, axis=(0, 0, -1)):
        r"""Centre hole of ISO 6411 (DIN 332) for turning between centres.

        See :doc:`/sheet_metal_and_details`.

        Parameters
        ----------
        size : str
            Form and diameter of the pilot hole, as ``"A2.5"``, or with the outer diameter as in drawings, ``"B2.5x8"``. Form A has a cone of 60 degrees, B a protecting chamfer of 120 degrees above it,
            R a round flank. Pilots of 1, 1.25, 1.6, 2, 2.5, 3.15, 4, 5, 6.3, 8 and 10 mm.
        origin : (3,) sequence of float or Expr
            Centre on the end face. If the face moves with a parameter, give the same expression here: the rim lies on it only then for all values.
        axis : (3,) sequence of float or Expr, default (0, 0, -1)
            Drilling direction, into the body.

        Returns
        -------
        Shape
            The part with the hole, whose faces have the tag ``"center"``.

        Raises
        ------
        ValueError
            If the size is not known, or the hole does not lie with its whole rim on a plane face square to the axis.

        See Also
        --------
        hole

        Notes
        -----
        With the pilot :math:`d`, the outer diameter :math:`D` of the cone and the depth :math:`t` of form A, the hole is a cone of the depth :math:`(D - d) \sqrt{3} / 2` and a cylinder down to :math:`t`,
        the least depth, with a flat bottom. Form B lies deeper by the height of its chamfer, :math:`(D_3 - D) / (2 \sqrt{3})`. The flank of form R is an arc with the largest radius of the
        table between the ends of that of form A. Sizes: IS 2473:1975, open at https://law.resource.org, and cad-markt.de for A and B, fasten.it (DIN 333) and the open sample of ISO 2541:1972 at iteh.ai for the radii of R. Where the first one
        gives two different last digits of a depth, that of the second one is used.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> shaft = m.cylinder(10, 60).center_hole("A2.5", (0, 0, 60)).center_hole("R2.5", (0, 0, 0), axis=(0, 0, 1))
        >>> cone = (5.3 - 2.5) / 2 * 3**0.5
        >>> A = 3.141592653589793 * (cone / 12 * (5.3**2 + 5.3 * 2.5 + 2.5**2) + 2.5**2 / 4 * (4.6 - cone))
        >>> round((m.cylinder(10, 60).volume - m.cylinder(10, 60).center_hole("A2.5", (0, 0, 60)).volume) / A, 9)
        1.0
        """
        return self.model._new("_center_hole", self, size, tuple(origin), tuple(axis))

    def bolt_circle(self, count, radius, size, center=(0, 0, 0), axis=(0, 0, -1), start=0.0, **options):
        r"""Equal holes on a circle, for bolts by name.

        See :doc:`/sheet_metal_and_details`.

        Parameters
        ----------
        count : int
            Number of holes.
        radius : float or Expr
            Radius of the circle through their centres.
        size : str, float or Expr
            Name of the bolt, as ``"M10"``, for the clearance hole of the medium series of ISO 273 in mm; or the diameter of the holes.
        center : (3,) sequence of float or Expr, default (0, 0, 0)
            Middle of the circle, from which depths are measured, usually on the surface.
        axis : (3,) sequence of float or Expr, default (0, 0, -1)
            Drilling direction, into the body.
        start : float or Expr, default 0
            Angle of the first hole in radians, seen against `axis`; for ``axis=(0, 0, -1)`` from the direction x towards y.
        **options
            `depth`, `counterbore`, `countersink` and `tip` of :meth:`hole`, with diameters as there.

        Returns
        -------
        Shape
            The body with the holes.

        Raises
        ------
        TypeError
            If an option is not known.
        ValueError
            If the name is not known, the holes run into each other, or one does not meet the body.

        See Also
        --------
        hole, thread

        Notes
        -----
        The diameters were read in IS 1821:1987, which reprints ISO 273:1979 and is open at https://law.resource.org.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(R=40.0)
        >>> flange = m.cylinder(55, 10).bolt_circle(6, m["R"], "M10", center=(0, 0, 10))
        >>> print(round((m.cylinder(55, 10).volume - flange.volume) / 60 / 5.5**2, 6))
        3.141593
        """
        bad = set(options) - {"depth", "counterbore", "countersink", "tip"}
        if bad:
            raise TypeError(f"bolt_circle(): unknown option {sorted(bad)[0]!r}: there are depth, counterbore, countersink and tip")
        return self.model._new("_bolt_circle", self, count, radius, size, tuple(center), tuple(axis), start, options)

    def fillet_weld(self, edges=None, leg=None, *, throat=None, length=None, pitch=None, at=None):
        r"""Fillet welds in the inner corners between parts, each bead as a solid of its own.

        See :doc:`/welds`.

        Parameters
        ----------
        edges : callable, str or list of Edge, optional
            Lines of the root, where the surfaces of two parts meet in an inner corner. A rule is asked for the edges of the parts joined to one solid; outer edges are left out.
            An inner corner within one part, as in a tube, is not a root.
            Default: all inner corners between two parts.
        leg : float or Expr, optional
            Leg :math:`z`, along each of the two surfaces.
        throat : float or Expr, optional
            Throat thickness :math:`a` instead of the leg: height of the triangle over its root.
        length : float or Expr, optional
            Length of a piece of an interrupted seam. Default: from end to end.
        pitch : float or Expr, optional
            From the middle of a piece to the middle of the next one. Default: one piece.
        at : (3,) sequence of float or Expr, optional
            Point beside the middle of one of the pieces, also for the seams parallel to that one. Default: the pieces lie in the middle of the edge. Round a full circle the steps are equal and not smaller than `pitch`.

        Returns
        -------
        Shape
            The parts and the beads as solids that share their faces, so a mesh has common nodes. The faces of the beads have the tag ``"weld"``. ``info["welds"]`` has a dictionary for each
            seam: `kind`, `throat`, `leg`, `length` (of all pieces), `pieces`, `area` (throat times length) and `symbol`, the arguments for :meth:`structcad.drawing.Drawing.weld`.

        Raises
        ------
        TypeError
            If not exactly one of leg and throat is given, or a pitch without a length.
        ValueError
            If there is no inner corner between two parts, the angle between the surfaces changes along the edge and the throat is given, pieces are asked for on an edge that is neither a line nor a circle,
            a piece is too long, the leg is too large for a face, or the seam runs into another part.
        RuntimeError
            If the bead does not fit on the faces, as :meth:`chamfer`.

        See Also
        --------
        butt_weld, weld_line, structcad.drawing.Drawing.weld

        Notes
        -----
        The bead is what :meth:`chamfer` adds in the corner of the united parts: flat, with equal legs, with mitres where two beads meet. For the angle :math:`\gamma` between the surfaces

        .. math::

            a = z \cos(\gamma / 2) ,

        which is :math:`z / \sqrt{2}` at a right angle. With one throat the legs differ where the angles do, and beads between plane faces still meet in mitres. Pieces run on over edges in one line. The parts are also joined where they touch, as solids that share a face are; leave a gap between them if all force has to go through the bead,
        then bridge it, or set that contact in the solver. Penetration, excess metal and distortion are not modelled.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(a=4.0)
        >>> plates = m.collect(m.box(200, 80, 10), m.box(200, 8, 60, origin=(0, 36, 10)))
        >>> joint = plates.fillet_weld(throat=m["a"])
        >>> seam = joint.info["welds"][0]
        >>> len(joint.solids), round(joint.volume - plates.volume, 6), round(float(seam["area"]), 6)      # two beads: 2 a^2 200, a 400
        (4, 6400.0, 1600.0)
        >>> plates.fillet_weld(throat=4, length=30, pitch=60).info["welds"][0]["symbol"]
        {'kind': 'fillet', 'size': 'a4', 'length': '3x30(30)'}
        """
        if (leg is None) == (throat is None) or pitch is not None and length is None:
            raise TypeError("fillet_weld(): give either leg or throat" if (leg is None) == (throat is None) else "fillet_weld(): a pitch needs the length of the pieces")
        return self.model._new("_fillet_weld", self, edges, leg, throat, length, pitch, None if at is None else tuple(at))

    def butt_weld(self, edges, kind="V", *, angle=_math.pi / 3, gap=None, root=0.0, towards=None):
        r"""Butt welds between the ends of plates or tubes, each seam as a solid of its own.

        See :doc:`/welds`.

        Parameters
        ----------
        edges : callable, str or list of Edge
            Edge of the end of one of the two parts on the side from which it is welded: straight, or the outer or inner circle of a tube.
        kind : {"V", "HV", "X", "I"}, optional
            Both ends with a bevel, one end only, both ends from both sides, or none.
        angle : float or Expr, optional
            Angle of the opening in radians, between the two sides of the groove. Default: 60 degrees.
        gap : float or Expr, optional
            Width at the root. Default: the distance between the parts. More than this distance is cut from them.
        root : float or Expr, optional
            Height of the root face, the part of the ends without a bevel. Default 0. Without a gap it is not welded.
        towards : (3,) sequence of float or Expr, optional
            For ``"HV"``: from the joint to the part that gets the bevel.

        Returns
        -------
        Shape
            The parts with their ends cut to the groove and the seams, as solids that share their faces. The faces of a seam have the tag ``"weld"``. ``info["welds"]`` is that of :meth:`fillet_weld`;
            the throat is the thickness, less a root face that is not welded, and the length of a ring that at the middle of the throat.

        Raises
        ------
        TypeError
            If `towards` is missing for ``"HV"`` or given for another kind.
        ValueError
            If the shape has less than two solids, two equal plane ends do not lie opposite to each other at the edge, the gap is smaller than the distance of the parts, the root face is as high as
            the thickness, or the seam would cut another part.

        See Also
        --------
        fillet_weld, weld_line

        Notes
        -----
        The ends must be equal rectangles or rings. With the thickness :math:`t`, the gap :math:`b`, the root face :math:`c` and the angle :math:`\alpha` the section of the seam has the area

        .. math::

            A_V = b t + (t - c)^2 \tan\frac{\alpha}{2}, \qquad A_{HV} = b t + \frac{(t - c)^2}{2} \tan\alpha, \qquad A_X = b t + \frac{(t - c)^2}{2} \tan\frac{\alpha}{2} .

        Without a gap :math:`b t` is missing and the sides of a V meet in a line. Excess metal is not modelled.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(b=2.0)
        >>> plates = m.collect(m.box(100, 50, 10), m.box(100, 50, 10, origin=(100 + m["b"], 0, 0)))
        >>> joint = plates.butt_weld(lambda e: e.midpoint == (100, 25, 10), "V")
        >>> area = 2 * 10 + 10**2 * 3**-0.5
        >>> len(joint.solids), round(joint.solids[-1].volume / 50 / area, 9)
        (3, 1.0)
        """
        if kind not in ("V", "HV", "X", "I"):
            raise ValueError(f"butt_weld(): kind {kind!r} is not known: use 'V', 'HV', 'X' or 'I'")
        if (kind == "HV") != (towards is not None):
            raise TypeError("butt_weld(): towards=(x, y, z), from the joint to the part with the bevel, belongs to the kind 'HV'" + (" and is missing" if kind == "HV" else " only"))
        if not 0 < _val(angle) < (_math.pi / 2 if kind == "HV" else _math.pi):
            raise ValueError(f"butt_weld(): the angle {_val(angle):.6g} must be between 0 and {'pi / 2' if kind == 'HV' else 'pi'}, in radians")
        return self.model._new("_butt_weld", self, edges, kind, angle, gap, root, None if towards is None else tuple(towards))

    def weld_line(self, edges, leg=None, *, throat=None, length=None, pitch=None, at=None):
        r"""Fillet weld of a model of sheets as a line, for beam or link elements and for the check of the seam.

        See :doc:`/welds`.

        Parameters
        ----------
        edges : callable, str or list of Edge
            The lines of the seam.
        leg, throat, length, pitch, at : optional
            As for :meth:`fillet_weld`. Leg and throat are those of a right angle.

        Returns
        -------
        Shape
            Wire with the tag ``"weld"``, one edge or more for each piece. Without `length` its edges are those of the sheets. ``sheets.fragment(line)`` has common nodes; pieces divide the edges there. ``info["welds"]`` as for :meth:`fillet_weld`, for one bead.

        Raises
        ------
        TypeError
            If not exactly one of leg and throat is given, or a pitch without a length.
        ValueError
            If no edges are selected, or for pieces as :meth:`fillet_weld`.

        See Also
        --------
        fillet_weld, inertia

        Notes
        -----
        :attr:`inertia` of the line is the tensor :math:`J` below, and :meth:`measure` gives the length :math:`l`, the centroid :math:`c` and the second moments with their derivatives. A force :math:`F` with the moment :math:`M` about the centroid then gives the traction at the place :math:`r` of the seam

        .. math::

            f = \frac{F}{a\,l} + \frac{1}{a} \left(J^{-1} M\right) \times (r - c) , \qquad J = \int \left(|r - c|^2 I - (r - c)(r - c)^T\right) ds .

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(L=200.0)
        >>> sheets = m.rect(m["L"], 80).fragment(m.rect(m["L"], 60, origin=(0, 40, 0), normal=(0, 1, 0)))
        >>> line = sheets.weld_line(lambda e: len(e.faces) > 2, throat=4)
        >>> print(round(line.length, 6), round(float(line.info["welds"][0]["area"]), 6), line.measure()["d_measure"][0].round(6))
        200.0 800.0 1.0
        """
        if (leg is None) == (throat is None) or pitch is not None and length is None:
            raise TypeError("weld_line(): give either leg or throat" if (leg is None) == (throat is None) else "weld_line(): a pitch needs the length of the pieces")
        return self.model._new("_weld_line", self, edges, leg, throat, length, pitch, None if at is None else tuple(at))

    def rib(self, profile, thickness, direction):
        """Add a rib between a profile and the body.

        See :doc:`/sweeps_lofts_features`.

        Parameters
        ----------
        profile : Shape
            Open planar wire, the free side of the rib. Its ends must lie on or in the body.
        thickness : float or Expr
            Thickness, half on each side of the plane of the profile.
        direction : (3,) sequence of float or Expr
            Direction in the plane of the profile, from the profile to the body.

        Returns
        -------
        Shape
            The body with the rib.

        Raises
        ------
        ValueError
            If the profile is closed, not in one plane with `direction` or inside the body, if its ends are outside the body, or
            if the rib does not end at the body in the given direction.

        Warns
        -----
        UserWarning
            If an end of the rib touches the body along a line only, as a profile that ends exactly at the side of a round boss: let it reach into the boss.

        See Also
        --------
        Shape.groove : the same with material removed.

        Notes
        -----
        The web between the profile and a copy moved along `direction` is thickened, cut by the body, and the piece
        next to the profile is fused with it.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(t=0.1)
        >>> corner = m.box(3, 1, 0.2) + m.box(0.2, 1, 2)
        >>> s = corner.rib(m.line((0.2, 0.5, 1.2), (1.7, 0.5, 0.2)), m["t"], (-1, 0, -1))
        >>> round(s.volume, 6)
        1.035
        """
        return self.model._new("_rib", self, *_shapes("rib()", profile), thickness, tuple(direction))

    def groove(self, profile, width, depth):
        """Cut a groove along a planar profile.

        See :doc:`/sweeps_lofts_features`.

        Parameters
        ----------
        profile : Shape
            Open planar wire. It may extend past the body.
        width : float or Expr
            Width, half on each side of the plane of the profile.
        depth : (3,) sequence of float or Expr
            Vector from the profile to the bottom of the groove, in the plane of the profile.

        Returns
        -------
        Shape
            The body without the groove.

        Raises
        ------
        ValueError
            If the profile is closed or not in one plane with `depth`, or if the groove does not meet the body. For
            other profiles subtract a sweep.

        See Also
        --------
        Shape.rib, Model.sweep

        Notes
        -----
        The tool is the area between the profile and its copy moved by ``depth``, extruded by half the width to both sides. It is removed by :meth:`cut`.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(w=0.2)
        >>> s = m.box(3, 1, 1).groove(m.line((-1, 0.5, 1), (4, 0.5, 1)), m["w"], (0, 0, -0.2))
        >>> round(s.volume, 6)
        2.88
        """
        return self.model._new("_groove", self, *_shapes("groove()", profile), width, tuple(depth))

    def tag(self, name, faces=None):
        """Tag all faces, or all edges if there are no faces; or only the faces that a rule selects.

        See :doc:`/guide/02_parameters`.

        Parameters
        ----------
        name : str
            Tag.
        faces : callable, str or list of Face, optional
            Rule ``face -> bool``, a tag that the faces have already, or faces of this shape. A rule and a tag are looked at again by :meth:`rebuild`. By default all faces.

        Returns
        -------
        Shape
            The same shape with the tag. This one does not get it.

        Raises
        ------
        ValueError
            If there are only points, or if no face is selected.

        See Also
        --------
        faces_with
        tag_edges : The same for edges.
        Face.tag : Tag of one face, in place.
        Edge.tag : Tag of one edge, in place, e.g. for the supports of a sheet.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> hole = m.cylinder(0.2, 1, origin=(0.5, 0.5, 0)).tag("hole")
        >>> len((m.box(1, 1, 1) - hole).faces_with("hole"))
        2

        The faces of a support, for the loads and the node sets of a mesh:

        >>> bracket = (m.box(3, 2, 1) + m.box(1, 2, 3)).tag("support", lambda f: f.normal[0] < -0.9)
        >>> print(round(sum(f.area for f in bracket.faces_with("support")), 9))
        6.0
        """
        return self.model._new("_tag", self, name) if faces is None else self.model._new("_tag", self, name, faces)

    def tag_edges(self, name, edges=None):
        """Tag the edges that a rule selects, or all edges.

        See :doc:`/guide/02_parameters`.

        Parameters
        ----------
        name : str
            Tag.
        edges : callable, str or list of Edge, optional
            Rule ``edge -> bool``; or a tag, that of an edge or of the faces around which the edges are, as in :meth:`fillet`, or two as in ``"zmax & ymax"``; or edges of this shape. By
            default all edges. A rule and a tag are looked at again by :meth:`rebuild`; a list cannot be rebuilt.

        Returns
        -------
        Shape
            The same shape with the tag. This one does not get it.

        Raises
        ------
        ValueError
            If no edge is selected.

        See Also
        --------
        edges_with : The edges with a tag.
        tag : The same for faces.
        Edge.tag : Tag of one edge, in place.

        Notes
        -----
        A rule is taken at its word: smooth edges, such as the seam of a cylinder, get the tag if the rule is true for them. A tag means only the edges where its faces have a corner.

        Operations pass the tags of edges on as those of faces: to copies, to the parts of an edge that a Boolean divides, and to the edges that a blend, an offset or a draft moves. Two edges that
        become one have the tags of both. An edge that vanishes, as below a fillet, takes its tag with it, and the new edges beside it have none. In a union, an edge with a tag stays also where the faces
        beside it could be one, see :meth:`fuse`.

        In a mesh the tag is a name for :meth:`structcad.mesh.FEMesh.nodes_of` and for ``sizes``, in a file of Abaqus a set of nodes, in one of Gmsh a physical group of line elements. If faces have the same tag,
        ``nodes_of`` gives the nodes of the faces.

        Examples
        --------
        The clamped edge of a plate with a hole, also for another length:

        >>> import structcad as sc
        >>> m = sc.Model(L=4.0)
        >>> plate = m.rect(m["L"], 2).tag_edges("clamped", lambda e: e.midpoint[0] < 1e-9) - m.disk(0.3, (1, 0, 0))
        >>> mesh = plate.rebuild(L=6.0).mesh(0.5)
        >>> x = mesh.nodes[mesh.nodes_of("clamped")]
        >>> bool((x[:, 0] == 0).all()), round(float(x[:, 1].max()), 9)
        (True, 2.0)
        """
        return self.model._new("_tag_edges", self, name) if edges is None else self.model._new("_tag_edges", self, name, edges)

    # -- measures; each has a companion returning derivatives with respect to all parameters
    def _props(self, dim=None, about=(0.0, 0.0, 0.0)):
        dim = self.dim if dim is None else dim
        if dim not in (0, 1, 2, 3):
            raise ValueError("the dimension must be 0, 1, 2 or 3")
        if dim == 0:                                                    # points count, each with the weight 1
            x = _np.array([v.point for v in self.vertices]).reshape(-1, 3) - _np.array(about)
            if not len(x):
                raise ValueError("the shape is empty")
            dx = self.model._m.velocities(self._b, 0, x + _np.array(about), [])[1].transpose(0, 2, 1)
            q, n = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)], dx.shape[2]
            return (_np.array([len(x), *(x.mean(0) + _np.array(about)), *((x[:, i] * x[:, j]).sum() for i, j in q)]),
                    _np.array([_np.zeros(n), *dx.mean(0), *((x[:, i, None] * dx[:, j] + dx[:, i] * x[:, j, None]).sum(0) for i, j in q)]))
        v, d = self.model._m.props(self._b, dim, about)
        return _np.array(v), _np.array(d).reshape(10, -1)

    def _values(self, dim=None, about=(0.0, 0.0, 0.0)):
        """The values of _props without the derivatives."""
        dim = self.dim if dim is None else dim
        return self.model._m.measured(self._b, dim, about) if dim else self._props(0, about)[0].tolist()

    volume = property(lambda s: s._values(3)[0], doc="""Volume of the solids.

        See :doc:`/guide/10_mass_properties`.

        Returns
        -------
        float
            Volume in the unit of the model, cubed; 0 without solids.

        See Also
        --------
        measure : Theory, and derivatives.

        Examples
        --------
        >>> import structcad as sc
        >>> print(round(sc.Model().box(3, 2, 1).volume, 9))
        6.0
        """)
    area = property(lambda s: s._values(2)[0], doc="""Area of the faces.

        See :doc:`/guide/10_mass_properties`.

        Returns
        -------
        float
            Area of the sheets, or the surface area of the solids.

        See Also
        --------
        measure : Theory, and derivatives.

        Examples
        --------
        >>> import structcad as sc
        >>> print(round(sc.Model().box(3, 2, 1).area, 9))
        22.0
        """)
    length = property(lambda s: s._values(1)[0], doc="""Total length of the edges.

        See :doc:`/guide/10_mass_properties`.

        Returns
        -------
        float
            Length of all edges, also those of faces and solids, each once.

        See Also
        --------
        measure : Theory, and derivatives.

        Examples
        --------
        >>> import structcad as sc
        >>> print(round(sc.Model().polyline([(0, 0, 0), (3, 0, 0), (3, 4, 0)]).length, 9))
        7.0
        """)
    centroid = property(lambda s: _np.array(s._values()[1:4]), doc="""Centroid of the entities of the highest dimension.

        Returns
        -------
        numpy.ndarray
            Coordinates, shape (3,): centroid of the volume of solids, of the area of sheets, of the length of wires, or the mean of
            points.

        See Also
        --------
        measure : Theory, and derivatives.
        """)

    def degenerate_parameters(self):
        """Parameters for which the topology is accidental.

        Any change of such a parameter changes the topology, for example when two faces are coplanar only at the current values.
        Derivatives with respect to them are not valid.

        See :doc:`/guide/09_gradients`.

        Returns
        -------
        dict
            ``{name: (mismatch, point)}``; empty if all derivatives are valid.

        See Also
        --------
        measure, structcad.mesh.FEMesh.jacobian

        Notes
        -----
        Every vertex and edge must stay on the surfaces of all faces that contain it. Their velocities :math:`dx/dp` are compared
        with those of the surfaces, normal to the surface. A difference above :math:`10^{-6}` is reported, with the point where it
        occurs. Shapes that touch when they are joined are found as well: a face of one on a face of the other, with different
        velocities normal to it. A change in one direction separates them there, and one in the other direction makes them overlap.
        So are fillets and chamfers whose contact curves touch each other, or an edge of the face, and move at different speeds.
        The remedy is to express the dimensions that must stay together by the same parameter, or to change a value.

        Examples
        --------
        A box as long as the parameter ``a`` is joined to another that starts at the fixed position 2:

        >>> import structcad as sc
        >>> m = sc.Model(a=2.0)
        >>> s = m.box(m["a"], 1, 1) + m.box(1, 1, 2, origin=(2, 0, 0))
        >>> s.degenerate_parameters()
        {'a': (1.0, (2.0, 0.0, 1.0))}
        """
        if not hasattr(self, "_deg"):
            n = self.model._m.param_names
            self._deg = dict(self._contacts())
            for k, (d, x) in {n[k]: (d, x) for k, d, x in self.model._m.degenerate(self._b)}.items():
                if k not in self._deg or self._deg[k][0] <= d * (1 + 1e-9):      # a vertex at a contact lies between what moves apart: the larger speed is that of the two sides
                    self._deg[k] = (d, x)
        return self._deg

    def _contacts(self):
        """Parameters that move faces apart which only touched when shapes were joined, here or in the shapes this one is made of."""
        if self._touch is None:
            op, args, kw = self._recipe or ("", (self._of,), {})
            joined, r = op in ("_boolean", "_boolean_many", "_fuse_into", "_cells"), {}
            if op == "_defeature":
                r = {k: q[-1] for k in args[0]._contacts() if (q := [(d, x) for d, x in args[0]._places(k) if self.model._m.classify(args[0]._b, x) == self.model._m.classify(self._b, x)])}     # the others went with the features
                self._touch = r
                return r
            for s in _parts_of((args, kw)):
                for k, (d, x) in s._contacts().items():
                    if op in _MOVES:
                        x = self.model._new("_point", x)
                        x = self.model._new(op, x, *args[1:]).vertices[0].point
                    if not (joined or self._of) or _within(x, self):     # it can have been cut away
                        r[k] = (d, x)
            if joined:
                n = self.model._m.param_names
                r.update({n[k]: (d, x) for k, d, x in self.model._m.contacts([s._b for s in _parts_of(args)])})
            elif op == "_chamfer" or op == "_fillet" and not _many(args[2]):
                n = self.model._m.param_names
                least = kw.get("min_angle")
                if isinstance(args[2], dict):
                    sets, sizes = self.model._radii(args[0], args[2], least)
                else:
                    sets, sizes = [self.model._edges(args[0], args[1], least)], [args[2]]
                r.update({n[k]: (d, x) for k, d, x in self._touching(op, args[0], sets, sizes, *args[3:])} if any(sets) else {})
            self._touch = r
        return self._touch

    def _places(self, name):
        """All contacts of one parameter, as `_contacts()`, which gives one for each: ``[(mismatch, point)]``. The faces of the later operands that touch at a known place are left out until nothing is found any more."""
        op, args, kw = self._recipe or ("", (self._of,), {})
        r = [q for s in _parts_of((args, kw)) for q in s._places(name)] if op not in _MOVES else [self._contacts()[name]] if name in self._contacts() else []
        if op in ("_boolean", "_boolean_many", "_fuse_into", "_cells"):
            first, *rest = _parts_of(args)
            i, m = self.model._m.param_names.index(name), self.model._m
            while rest and (q := [(d, x) for k, d, x in m.contacts([first._b, *(s._b for s in rest)]) if k == i]):
                r += q
                left = [[f for f in s.faces if s.sheet([f]).distances([q[0][1]]).value[0] > 1e-6 * _np.linalg.norm(_np.subtract(*s.bbox))] for s in rest]
                if sum(map(len, left)) == sum(len(s.faces) for s in rest):
                    break
                rest = [s.sheet(f) for s, f in zip(rest, left) if f]
        elif name in self._contacts() and not r:
            r = [self._contacts()[name]]
        return r

    def _touching(self, op, s, sets, sizes, second=None, angle=None, on=None):
        """Parameters that separate two blends which touch along a contact curve now: a size for each set of edges, see :meth:`Model._chamfer_` for the other arguments."""
        m = self.model
        other = None if op == "_fillet" else angle if angle is not None else sizes[0] if second is None else second
        return m._m.touching(s._b, sets, sizes, other, other is not None and angle is not None, [] if on is None else m._faces(s, on))

    def _warn_degenerate(self):
        d = self.degenerate_parameters()
        if d:
            k, (_, x) = next(iter(d.items()))
            _warn(f"the topology is accidental for {sorted(d)} (e.g. {k} at ({x[0]:.6g}, {x[1]:.6g}, {x[2]:.6g})): derivatives "
                           "with respect to these parameters are not valid; tie them together or change a value", DegenerateTopologyWarning)

    def measure(self, dim=None):
        r"""Measure, centroid and second moments, with their derivatives.

        See :doc:`/guide/10_mass_properties`.

        Parameters
        ----------
        dim : {0, 1, 2, 3}, optional
            Dimension: 0 number of the vertices, 1 length of the edges, 2 area of the faces, 3 volume of the solids. By default the highest one present,
            see :attr:`dim`.

        Returns
        -------
        dict
            ``measure`` (float); ``centroid``, shape (3,); ``moments``, shape (3, 3), second moments about the origin; and
            ``d_measure``, ``d_centroid`` and ``d_moments``, which have one more axis at the end for the parameters, in the order
            of :attr:`Model.names`.

        Raises
        ------
        ValueError
            If the shape is empty.
        RuntimeError
            If the volume does not agree with that of a triangulation of the boundary.

        Warns
        -----
        DegenerateTopologyWarning
            If derivatives with respect to some parameters are not valid.

        See Also
        --------
        inertia, degenerate_parameters

        Notes
        -----
        With :math:`m = \int d\Omega` the results are

        .. math::

            c_i = \frac{1}{m} \int x_i \, d\Omega, \qquad M_{ij} = \int x_i x_j \, d\Omega .

        Volume integrals are reduced to integrals over the faces by the divergence theorem, e.g.
        :math:`V = \frac{1}{3} \oint x \cdot n \, dA`. Integrals over a face are reduced to its boundary in the chart
        :math:`S(u, v)` by Green's theorem. The remaining integrals along lines use Gauss rules with 10 points on panels, which are
        doubled until the result changes by less than :math:`10^{-11}` in relation to the size. Nothing is triangulated. The volume
        is compared at the end with that of a coarse triangulation, to find faces with a wrong orientation.

        The derivatives are those of the same sums, by forward differentiation with dual numbers through the coordinates of the
        vertices, curves and surfaces [1]_. They are exact to rounding.

        References
        ----------
        .. [1] A. Griewank and A. Walther, *Evaluating Derivatives: Principles and Techniques of Algorithmic Differentiation*,
           2nd ed., SIAM, 2008. doi:10.1137/1.9780898717761

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=2.0)
        >>> q = m.sphere(m["r"]).measure()
        >>> print(round(float(q["measure"]), 6), round(float(q["d_measure"][0]), 6))
        33.510322 50.265482
        """
        self._warn_degenerate()
        v, d = self._props(dim)
        ix = _np.array([[4, 7, 8], [7, 5, 9], [8, 9, 6]])
        return dict(measure=v[0], centroid=v[1:4], moments=v[ix], d_measure=d[0], d_centroid=d[1:4], d_moments=d[ix])

    @property
    def inertia(self):
        r"""Inertia tensor about the centroid for unit density.

        See :doc:`/guide/10_mass_properties`.

        Returns
        -------
        numpy.ndarray
            Symmetric tensor about axes parallel to the global ones, shape (3, 3).

        See Also
        --------
        measure : Second moments about the origin, and derivatives.

        Notes
        -----
        With the second moments :math:`M` about the origin, the measure :math:`m` and the centroid :math:`c`,

        .. math::

            S = M - m\, c\, c^T, \qquad I = \mathrm{tr}(S)\, 1 - S .

        The moments are integrated about a point near the shape, so the tensor keeps its digits for shapes far from the origin.
        The products of inertia have the minus sign, :math:`I_{xy} = -\int x y \, d\Omega`. For sheets and wires the integrals run
        over the area and the length.

        Examples
        --------
        >>> import structcad as sc
        >>> print(sc.Model().box(3, 2, 1).inertia.diagonal().round(9))
        [2.5 5.  6.5]
        """
        self._warn_degenerate()
        c = self._values()[1:4]
        S = _np.array(self._values(about=c))[_np.array([[4, 7, 8], [7, 5, 9], [8, 9, 6]])]      # integrated about a point nearby: no digits are lost far from the origin
        return _np.trace(S) * _np.eye(3) - S

    @property
    def bbox(self):
        """Axis-aligned bounding box.

        Returns
        -------
        tuple of numpy.ndarray
            Lower and upper corner, each of shape (3,).

        Raises
        ------
        ValueError
            If the shape is empty.

        Notes
        -----
        The farthest points are found on the exact geometry: corners, places on edges and on spline faces where the coordinate is stationary, and the
        poles and circles of spheres and tori in the directions of the axes. It has no derivatives; those of a dimension come from :meth:`distance`.
        """
        lo, hi = self.model._m.extent(self._b)
        if lo[0] > hi[0]:
            raise ValueError("the shape is empty")
        return _np.array(lo), _np.array(hi)

    def contains(self, point):
        r"""Locate a point relative to the solids.

        Parameters
        ----------
        point : sequence of float
            Point, numbers only.

        Returns
        -------
        int
            1 inside, 0 on the boundary, -1 outside. Sheets and wires contain no point.

        Notes
        -----
        Next to a face the side of the point relative to the normal decides. A point closer than :math:`10^{-7}` of the
        diagonal of the bounding box is on the boundary. Farther from the faces than their triangles are, the crossings of a ray with the
        triangulated boundary are counted: their number is odd inside and even outside. At a tip, where no normal decides, the question is
        asked at a point farther from the tip, with no boundary in between.

        Examples
        --------
        >>> import structcad as sc
        >>> b = sc.Model().box(1, 1, 1)
        >>> [b.contains(p) for p in ((0.5, 0.5, 0.5), (0, 0.5, 0.5), (2, 0, 0))]
        [1, 0, -1]
        """
        return self.model._m.classify(self._b, _finite("the point", *(float(x) for x in point)))

    # -- distances
    def distance(self, other):
        r"""Smallest distance to another shape, with the two nearest points.

        Works between any two shapes of one model: points, wires, sheets and solids. Shapes that touch or intersect have the distance 0 and a
        common point; a shape inside a solid intersects it.

        See :doc:`/distance`.

        Parameters
        ----------
        other : Shape or sequence of 3 numbers or Expr
            The other shape, or the coordinates of a point.

        Returns
        -------
        Distance
            With `value`, `points`, `entities` (the Vertex, Edge or Face of each point) and the proven lower `bound`. `solutions` lists all pairs of
            nearest points, `gradient` the derivatives with respect to the parameters; both are computed when they are first used.

        Raises
        ------
        ValueError
            If the shapes belong to different models or one of them is empty.

        Warns
        -----
        DegenerateTopologyWarning
            When `gradient` is used and the topology of a shape is accidental.

        See Also
        --------
        distances : of many points, signed for solids.
        interferes : do the shapes have material in common?
        Model.clearance : pairs of an assembly that are too close.

        Notes
        -----
        *Bounds.* The faces are covered by the triangles of their facets, the edges by segments. For a triangle with the ranges
        :math:`\Delta u` and :math:`\Delta v` in the chart, a point of the surface :math:`S` is within

        .. math::

            e = \tfrac{1}{8} \left( \max|S_{uu}|\, \Delta u^2 + 2 \max|S_{uv}|\, \Delta u\, \Delta v + \max|S_{vv}|\, \Delta v^2 \right)

        of the plane triangle. The maxima are closed formulas for planes, cones, spheres and tori, and come from the differences of the control
        points for NURBS faces. Where a triangle ends at a curved edge, 1.5 times the distance of the edge from the middle of its chord is added. The
        distance of two triangles less both deviations is a lower bound for the pieces of the faces. The best pair of boxes or triangles is
        divided first (branch and bound), until no lower bound is below the best solution. Two bounds are sharp for smooth minima: :math:`|x - y| \ge n \cdot (x - y)`
        with the direction :math:`n` of the best solution, and the distance between the centres, axes and planes of analytic surfaces.
        For edges and for offset NURBS faces (sampled second derivatives) the bound relies on samples and is not a strict proof.

        *Solutions.* From the best triangles Newton's method minimises :math:`|x - y|` on the exact surfaces and curves; a point that leaves the outline of its face
        continues on the edge, and the other way round. Next to contact, where this minimum is flat, the direction :math:`n` and the distance :math:`t` are unknowns as
        well: all tangents perpendicular to :math:`n`, :math:`x - y = t\,n`, :math:`|n| = 1`. This system stays regular at :math:`t = 0`. Distances below 1e-13 of the size count as 0.

        *Derivatives.* The distance is a minimum over the places of both points, so these places may be held (envelope theorem):

        .. math::

            \frac{dD}{dp} = n \cdot \left( \frac{\partial x}{\partial p} - \frac{\partial y}{\partial p} \right), \qquad n = \frac{x - y}{D},

        with :math:`x` and :math:`y` at fixed chart coordinates or edge fractions. With several solutions, :math:`D` is
        differentiable only if all of them give the same value (Danskin's theorem [1]_); otherwise, and at contact, the derivative is NaN and
        `not_differentiable` says why. Shapes with common material have the derivative 0. Sets of solutions, as between parallel faces, are
        checked at the corners of their overlap.

        References
        ----------
        .. [1] J. M. Danskin, "The Theory of Max-Min and its Application to Weapons Allocation Problems", Springer, 1967, chapter "The directional
           derivative".

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=1.0, x=3.0)
        >>> d = m.sphere(m["r"]).distance(m.box(1, 1, 1, origin=(m["x"], -0.4, -0.3)))
        >>> d.value, d.gradient                             # x - r
        (2.0, array([-1.,  1.]))
        """
        from .near import distance
        return distance(self, self._other(other))

    def _other(self, o):
        return o if isinstance(o, Shape) else self.model.point(o)

    def distances(self, points, signed=None, gradient=False):
        """Distances of many points from the shape.

        See :doc:`/distance`.

        Parameters
        ----------
        points : (n, 3) array
            Coordinates, plain numbers.
        signed : bool, default: True for solids
            Negative inside the solids.
        gradient : bool, default False
            Also the derivatives with respect to the parameters, for points that stay in place.

        Returns
        -------
        PointDistances
            Named tuple with `value` (n,), `foot` (n, 3), `entity` (list) and `gradient` (n, n_parameters) or None.

        Raises
        ------
        ValueError
            If signed distances of a shape without solids are asked for, or a point is not finite.

        See Also
        --------
        distance : between two shapes.

        Notes
        -----
        The method is that of `distance` with one of the points fixed. The sign comes from the normal where the foot is inside a face, else from the
        position relative to the solid. The gradient is that of the solution found: on the medial axis, where several feet are equally near, it is
        one of several values; it is NaN for points on the boundary, where the sign changes.

        Examples
        --------
        >>> import structcad as sc
        >>> sc.Model().sphere(1.0).distances([(3, 0, 0), (0, 0, 0.5)]).value
        array([ 2. , -0.5])
        """
        from .near import distances
        return distances(self, points, signed, gradient)

    def interferes(self, other, touching=False):
        r"""True if the shapes have material in common.

        See :doc:`/distance`.

        Parameters
        ----------
        other : Shape or sequence of 3 numbers or Expr
        touching : bool, default False
            Count shapes that only touch (common points, but no common volume) as well.

        Returns
        -------
        bool
            If neither shape has solids, True for every common point.

        See Also
        --------
        distance, Model.clearance

        Notes
        -----
        Two solids have common volume if a part of the boundary of one lies inside the other, if two faces cross at an angle inside their outlines, or
        if two faces coincide with their material on the same side. Faces that cross at the angle :math:`\theta` with the sum
        :math:`\kappa` of their curvatures are :math:`\theta^2 / (2 \kappa)` deep in each other; less than 1e-9 of the size counts as touching.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> a, b = m.box(1, 1, 1), m.box(1, 1, 1, origin=(1, 0, 0))
        >>> a.interferes(b), a.interferes(b, touching=True)
        (False, True)
        """
        from .near import interferes
        return interferes(self, self._other(other), touching)

    def thickness(self, points, measure="ray"):
        r"""Wall thickness of a solid at points of its boundary.

        See :doc:`/distance`.

        Parameters
        ----------
        points : (n, 3) array
            Points on the boundary; others are moved to the nearest boundary point.
        measure : {"ray", "ball"}, default "ray"
            "ray": length of the inward normal inside the solid. "ball": diameter of the largest ball inside the solid that touches the boundary
            at the point.

        Returns
        -------
        Thickness
            Named tuple with `value` (n,), `foot` (n, 3), `opposite` (n, 3) and `facing` (n,), the cosine between the outward normal at
            the foot and the direction in which the other wall is met: -1 for parallel walls, 0 next to a square corner, 1 if the ball is limited by the curvature at the point itself.

        Raises
        ------
        ValueError
            If the shape has no solid or the point is not next to a face that bounds one solid.

        See Also
        --------
        min_thickness : smallest value over a mesh.

        Notes
        -----
        The ball at the point :math:`x` with the inward normal :math:`n` reaches the boundary point :math:`y` if its radius is
        :math:`|y - x|^2 / (2\, n \cdot (y - x))`. Starting with half the ray length or the smallest radius of curvature at :math:`x`, the boundary point nearest to the centre gives the next, smaller radius, until none is
        inside the ball [1]_. The ball is never thicker than the ray. Next to a sharp convex edge it shrinks to zero, although no wall is thin there; `facing` tells
        these places from thin walls. At an edge the normal of one of its faces is used.

        References
        ----------
        .. [1] J. Ma, S. W. Bae, S. Choi, "3D medial axis point approximation using nearest neighbors and the normal field", The Visual Computer 28
           (2012) 7-19.

        Examples
        --------
        >>> import structcad as sc
        >>> sc.Model().box(4, 4, 0.3).thickness([(2, 2, 0.3)]).value
        array([0.3])
        """
        from .near import thickness
        return thickness(self, points, measure)

    def min_thickness(self, mesh, measure="ray", facing=-0.5):
        """Smallest wall thickness of a solid at the centres of the surface triangles of a mesh.

        See :doc:`/distance`.

        Parameters
        ----------
        mesh : FEMesh or float
            A mesh of this solid, or the element size of a surface mesh made for the purpose.
        measure : {"ray", "ball"}, default "ray"
            See `thickness`.
        facing : float, default -0.5
            Only walls that face the point count: the cosine explained at `thickness` must not be larger. 1 takes all points.

        Returns
        -------
        Thickness
            Of the thinnest point.

        Raises
        ------
        ValueError
            If the shape has no solid or no wall faces any of the points.

        Notes
        -----
        This is the smallest of the sampled values, so an upper bound of the true minimum, which it approaches as the mesh is refined.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> round(float((m.box(4, 4, 1) - m.box(2, 2, 1, origin=(1, 1, 0.2))).min_thickness(0.5).value), 12)
        0.2
        """
        from .near import min_thickness
        return min_thickness(self, mesh, measure, facing)

    # -- defects
    def check(self, tol=None):
        """Lists the defects of the shape.

        See :doc:`/distance`.

        Parameters
        ----------
        tol : float, default 1e-6 of the size
            Lengths below it are tiny, gaps above it are defects.

        Returns
        -------
        list of Defect
            Named tuples (`kind`, `entities`, `value`, `point`); empty for a sound shape. The kinds, with the meaning of `value`, are

            - "open shell": edge of a solid with only one face (1); "crowded edge": with more than two (their number);
            - "orientation": two neighbours have their normals on different sides; "inside out": a shell encloses the outside (its volume);
              "lost cavity": a cavity outside of the solid, or inside another cavity (its volume);
            - "unsewn edge": free edges of sheets that lie on each other without being joined (their distance);
            - "tiny edge" (length), "tiny face" (extent), "sliver face" (mean width);
            - "vertex off its edge", "edge off its face", "open outline" (the largest gap);
            - "outline crosses itself", "faces cross" (the remaining distance at the point; solids that only touch each other do not cross); "faces touch": two faces of sheets touch along a line or in a point without a common edge, also after :meth:`Model.fragment`, and a mesh is not joined there; "no triangulation": the outline cannot be filled;
              "loose outline": a hole of a face that is not inside of it, or inside another hole.

        See Also
        --------
        heal

        Notes
        -----
        Edges are compared with their faces at 13 points. Faces cross if they have a common point inside both outlines, away from common edges and
        vertices; it is searched like in `interferes`, with pieces down to 1e-4 of the size, so a contact smaller than this can be missed. Free edges of a
        sheet are no defect.

        Examples
        --------
        >>> import structcad as sc
        >>> sc.Model().box(1, 1, 1).check()
        []
        """
        from .near import check
        return check(self, tol)

    def heal(self, tol=None, holes=None, orient=False, small=None, trim=False):
        """Sews faces that meet within a tolerance into sheets and solids, and repairs more if it is asked to.

        See :doc:`/distance`.

        Parameters
        ----------
        tol : float, optional
            Vertices closer than this are merged, edges closer than three times this are joined. By default the smallest of 1e-7, 1e-6, 1e-5 and
            1e-4 of the size that leaves the fewest open edges (length).
        holes : float, True, "plane" or "smooth", optional
            Close the holes of open sheets: a number is the largest extent of a hole to be closed (length), True closes all, with a plane where the outline is plane and
            with a patch of `Model.fill` elsewhere, tangent to the neighbours if they allow it. "plane" and "smooth" close all of them in one way.
            The border of a plate is no hole. Default: none.
        orient : bool, optional
            Turn faces of open sheets, so that neighbours have their normals on the same side. In each part the smaller area is turned, of equal ones that without the first face.
        small : float, optional
            Remove holes, pockets, bosses and blends smaller than this from the result with :meth:`defeature` (length).
        trim : bool, optional
            Divide faces that run through each other and cut off the pieces that stick out, if exactly one closed part is left.

        Returns
        -------
        Shape
            Closed parts become solids, with their cavities; open ones stay sheets. Faces, tags and expressions are kept. ``info["changes"]`` lists in words everything
            that was changed and what could not be repaired.

        Raises
        ------
        ValueError
            If the outline of a face has a gap larger than the tolerance, or an option is not valid.

        Warns
        -----
        DegenerateTopologyWarning
            From `measure` and meshes of the result, if faces that continue each other smoothly do so only at the present parameter values.

        See Also
        --------
        check, crossings, defeature, fill_hole, Model.collect

        Notes
        -----
        It is the sewing of `Model.read_iges`: vertices within the tolerance form groups (chains included), edges are divided at the vertices of others, and
        parts of edges between the same groups are joined if they are close to each other. Each group keeps one of its vertices and each joined edge one of its curves, with their
        expressions. If this curve misses one of its two faces, or would for other parameter values, and the faces cross at an angle, the edge becomes their exact
        intersection, and its ends the common points of the surfaces around them. Faces that continue each other smoothly can miss their
        common edge by up to the tolerance. Edges shorter than four times the tolerance disappear, and so do faces whose outline collapses. Shells with faces
        turned round or that enclose the outside are put right.

        The order is: sewing, trimming, holes, orientation, small features. Trimming keeps the faces that are left after all pieces with a free edge were taken away, one
        after the other. This is unique if every edge then has two faces; otherwise nothing is trimmed and ``info["changes"]`` says so. Without `trim` self-intersections
        are only reported, by `check`, and `crossings` gives their curves. Without `orient` faces of open sheets keep their normals, so `check` can report "orientation".

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(a=2.0)
        >>> s = m.collect([m.rect(m["a"], 1, normal=(0, 0, -1), xdir=(1, 0, 0), origin=(0, 1, 0)), m.rect(m["a"], 1, xdir=(1, 0, 0), origin=(0, 0, 1)),
        ...                m.polyline([(0, 0, 0), (m["a"], 0, 0), (m["a"], 1, 0), (0, 1, 0)], closed=True).extrude(1)])
        >>> h = s.heal()
        >>> len(h.solids), round(h.volume, 12)
        (1, 2.0)
        >>> h.info["changes"]
        ['20 edges became 12: edges and vertices up to 0 apart were joined', '1 closed shells became 1 solid']
        >>> tube = m.circle(1).extrude(2)
        >>> closed = tube.heal(holes=True)
        >>> closed.info["changes"][-1], round(closed.volume, 6)
        ('a closed part became a solid', 6.283185)
        """
        return self.model._new("_heal", self, tol, holes, orient, small, trim)

    def orient(self, direction=None, *, away=None, towards=None, faces=None, whole=False):
        r"""Turn the faces of open sheets so that their normals point to a chosen side.

        See :doc:`/stations`.

        Parameters
        ----------
        direction : tuple, optional
            Direction to which the normals shall point: the angle between them is less than a right angle.
        away, towards : tuple, optional
            Instead of a direction: a point ``(x, y, z)``, or an axis ``(point, direction)``. The normals point away from it, or towards it.
        faces : callable, str or list of Face, optional
            Rule ``face -> bool``, a tag, or faces. The other faces keep their normals. By default all faces of the sheets.
        whole : bool, default False
            False: every face is decided by itself, and refused if it has no clear side. True: connected faces are first turned to one side
            together, and each connected sheet is then decided as a whole by its projected area.

        Returns
        -------
        Shape
            The shape with turned faces; their places, tags and expressions stay. ``info["turned"]`` is the list of the faces that were turned, as faces of the new shape,
            ``info["changes"]`` says it in words, also if nothing was turned.

        Raises
        ------
        TypeError
            If not exactly one of `direction`, `away` and `towards` is given.
        ValueError
            If a face or a sheet has no clear side: the message names it. If there is no open sheet, or a sheet has only one side, like a Moebius strip.

        See Also
        --------
        heal : ``heal(orient=True)`` makes neighbours agree, but does not choose the side.
        thicken, offset : Their sides are those of the normals.
        Face.normal

        Notes
        -----
        With the unit normal :math:`n` and the wanted unit direction :math:`v` at every point, :math:`c = n \cdot v` must have one sign on the whole face. :math:`v` is `direction`; for a
        point :math:`q` it is that of :math:`x - q`, for an axis that of its part at right angles to the axis. The sign is looked at in the points of a fine triangulation. A face is refused if :math:`|c|` stays below
        1e-6 (at right angles to the direction, or a plane through the point), or if there are points with :math:`c > 10^{-6}` and others with :math:`c < -10^{-6}` (a half
        cylinder about an axis that is not its own, a sphere around a point outside of it).

        With `whole` the sign of :math:`\int c\,dA` over the connected sheet decides, for a direction the difference of the areas that are seen from both sides. It is refused if it is
        less than 1e-3 of the area. Faces are connected by edges that belong to two faces: where three meet, as at a stiffener on a skin after `fragment`, the sheet ends.

        Faces of solids are not touched: their normals point outwards. A rebuild decides again, so a normal can change its side against the first shape only together
        with the geometry. The thickness of a shell with an offset, contact and pressure in a finite element model depend on the side.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=2.0)
        >>> tube = m.circle(m["r"]).extrude(5)
        >>> inside = tube.orient(towards=((0, 0, 0), (0, 0, 1)))
        >>> [round(sum(a * b for a, b in zip(f.point, f.normal)), 9) for f in inside.faces], inside.info["changes"]
        ([-2.0, -2.0], ['2 of 2 faces were turned'])
        """
        if sum(q is not None for q in (direction, away, towards)) != 1:
            raise TypeError("orient(): give one of direction, away and towards")
        q = direction if direction is not None else away if away is not None else towards
        if direction is None:
            what = f"orient(): {'towards' if away is None else 'away'}"
            _arguments.point_or_axis(q, what)
            q = tuple(q) if len(q) == 3 else (tuple(q[0]), tuple(q[1]))
        return self.model._new("_orient", self, "direction" if direction is not None else "away" if away is not None else "towards", tuple(q), faces, bool(whole))

    def crossings(self):
        """Curves in which faces of the shape run through each other.

        See :doc:`/distance`.

        Returns
        -------
        Shape
            Wire of the exact intersections, without edges if there are none. ``info["pairs"]`` has the numbers of the two faces for each edge.

        See Also
        --------
        check : Finds the pairs of faces.
        heal : Cuts off what sticks out, with ``trim=True``.

        Notes
        -----
        The pairs come from `check`, with its limits. Each pair is then divided by the Boolean operation of the kernel; the edges with more than two pieces of faces are
        the curves. Faces that share a part of their surface have no such curves and are not listed.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> s = m.collect([m.rect(2, 2, origin=(0, 0, 0)), m.rect(2, 2, normal=(1, 0, 0), xdir=(0, 1, 0), origin=(0.5, 0, -1))])
        >>> c = s.crossings()
        >>> len(c.edges), len(c.info["pairs"])
        (1, 1)
        """
        return self.model._new("_crossings", self)

    def defeature(self, faces=None, size=None):
        r"""Removes holes, pockets, bosses and blends, and continues the faces around them until they meet.

        See :doc:`/mesh_import`.

        Parameters
        ----------
        faces : tag, callable, Face or list of Face, optional
            All faces of the features: walls and floor of a pocket, or the cylinders and corners of a rounded edge.
        size : float, optional
            Instead of `faces`: remove every hole and boss with a diameter or an extent up to this, and every blend with twice its radius up to this (length).

        Returns
        -------
        Shape
            The shape without them. ``info["removed"]`` and ``info["kept"]`` describe the features that were removed, and with `size` those that could not be, with the reason.

        Raises
        ------
        ValueError
            If the neighbours do not meet when they are continued, if they continue each other smoothly, if the choice is not unique, or if the result would not be sound.
            The message names the place.

        See Also
        --------
        heal, dimension, unify, offset

        Notes
        -----
        If the faces fill inner outlines of their neighbours, these are dropped. Otherwise the neighbours :math:`F_1 \ldots F_n` around the gap are taken as the corners of a
        polygon. A division of the polygon into triangles is a way to close the gap: each triangle is a corner where three faces meet, and each diagonal an edge between
        two faces. All divisions are tried, up to 8 neighbours, those with the shortest way of the corners first, and the first sound result is taken. The new corners and edges are
        the intersections of the surfaces, so they follow the parameters exactly.

        Blends that hang together over corners go in one step. Each blend joins two faces, which meet in a new edge, and what lies between the new edges becomes a corner.

        Spline surfaces are not continued past their border. A groove that divides a plane into two faces is filled, but the edges along it stay, and the derivatives
        can be missing there, with a :class:`DegenerateTopologyWarning`; a groove around a shaft is refused. Make such a part without the groove instead.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> b = m.box(4, 3, 1)
        >>> part = b.fillet(0.2, lambda e: e.midpoint[2] > 0.9) - m.cylinder(0.25, 1, origin=(2, 1.5, 0))
        >>> plain = part.defeature(size=0.5)
        >>> len(part.faces), len(plain.faces), round(plain.volume, 12)
        (12, 6, 12.0)
        """
        return self.model._new("_defeature", self, faces, size)

    def dimension(self, value, faces, to=None, move="to"):
        r"""Give a radius or a distance between faces another value, for example a parameter of the model.

        It makes a shape without parameters, such as one read from a STEP file or a triangle mesh, depend on them.

        See :doc:`/mesh_import`.

        Parameters
        ----------
        value : float or Expr
            New value (length).
        faces : tag, callable, Face or list of Face
            Without `to`: faces with one radius, which are cylinders, spheres, tori (radius of the section) or the faces of a blend.
            With `to`: a plane, an axis (cylinder, cone, torus) or a sphere from which the distance is measured. Tags and rules are evaluated again in `rebuild()`.
        to : tag, callable, Face or list of Face, optional
            The other side: a parallel plane, a parallel axis, or a centre. All faces given here move together.
        move : {"to", "from", "both"}, optional
            Which side moves; "both" moves each by half of the change. Default "to".

        Returns
        -------
        Shape
            The changed shape. ``info["old"]`` is the value before, ``info["moved"]`` has the numbers of the faces that changed.

        Raises
        ------
        ValueError
            If the faces have no such dimension, are not parallel for all parameters, or if an edge or face would vanish. The message names it.

        See Also
        --------
        offset, defeature, fillet, fit, rebuild
        Model.from_triangles : Recognised faces have the tags "region 0", "region 1", ...

        Notes
        -----
        *Distance.* With the direction :math:`n` between the two sides and the present distance :math:`d_0`, an expression of the parameters, the faces move by
        :math:`(d - d_0)\,n`. Faces that continue them smoothly, such as the blends around a plate, move too. A neighbour whose surface goes into itself in this
        direction only becomes longer or shorter: a wall along :math:`n`, or a rounded corner with its axis along :math:`n`. Edges between moved faces and such
        neighbours are moved with their curves, all others are solved again as intersections.

        *Radius.* Faces with sharp edges become parallel surfaces, see `offset`. A blend is removed as in `defeature` and made again on the same edges with `fillet`.

        *Limits.* The topology of the faces has to stay. What is measured is a first value: if the shape depends on other parameters, they still act on it, and this dimension
        keeps its value.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(t=1.0, r=0.5)
        >>> part = m.box(4, 3, 1).fillet(0.1, lambda e: e.midpoint[2] > 0.9) - m.cylinder(0.5, 1, origin=(2, 1.5, 0))
        >>> s = part.dimension(m["t"], "zmin", to="zmax")
        >>> s = s.dimension(m["r"], lambda f: f.type == "cylinder" and f.area > 1)
        >>> a, b = s.rebuild(t=2.0), s.rebuild(r=0.6)
        >>> round(max(v.point[2] for v in a.vertices), 12), round((s.volume - b.volume) / (0.6**2 - 0.5**2), 6)
        (2.0, 3.141593)
        """
        return self.model._new("_dimension", self, value, faces, to, move)

    # -- deformed geometry
    def deformed(self, field, scale=1.0, tol=None):
        r"""Shape after a displacement, e.g. from a finite element analysis.

        See :doc:`/deformed`.

        Parameters
        ----------
        field : NodalField, SmoothField or callable
            Displacements: ``mesh.field(U)`` for nodal displacements of a mesh of this part, or a function that takes points of shape (n, 3) and
            returns displacements of the same shape. A function may have a method ``gradient`` that returns the shape (n, 3, 3).
        scale : float or Expr, optional
            Factor of the displacements, 1 by default.
        tol : float, optional
            Largest distance between the smooth displacement and the given nodal values, after scaling. By default a thousandth of the largest
            displacement, without its linear part, or up to a hundredth for fields with local details, see :meth:`structcad.deformed.NodalField.smooth`.

        Returns
        -------
        Shape
            Solids, sheets and wires with the same topology and tags, in the same model. ``info`` has the measured errors:

            - ``kind``: ``"rigid"``, ``"similarity"``, ``"affine"`` or ``"spline"``;
            - ``field_error``, ``field_error_at``: largest distance from the nodal displacements and its place;
            - ``field_error_between``: the same at the centres of the elements;
            - ``surface_error``: largest distance of the splines from the displaced surfaces and edges;
            - ``edge_gap``: largest distance of an edge from its faces;
            - ``control_points``: number of control points of all faces.

        Raises
        ------
        ValueError
            If the deformation folds the part, with the place, if the field is no displacement, or if no smooth map comes close to it, for example where a
            slit opens, and no ``tol`` was given.
        RuntimeError
            If a face cannot be fitted.

        Warns
        -----
        UserWarning
            If the tolerance of the field is not reached, if the shape reaches beyond the mesh, or if parts pass through each other.

        See Also
        --------
        structcad.mesh.FEMesh.deformed : Deformed mesh.
        structcad.deformed.SmoothField : The smooth displacement.
        structcad.deformed.jig_shape : Unloaded shape for a wanted form under load.

        Notes
        -----
        Every point of the part moves by the same smooth function :math:`\tilde u` of space, so faces, edges and corners stay together:

        .. math::

            S'(u, v) = S(u, v) + s \, \tilde u(S(u, v)) .

        *Linear displacements* are applied exactly. Rigid motions keep the kinds of all surfaces. Other linear maps keep planes, lines and splines; circles,
        cylinders, cones, spheres and tori become rational splines, which represent the result exactly.

        *Other displacements* give a spline of degree 5 for each face on the box of its outline in the chart, interpolated at the
        Greville points [1]_ and divided until its error is below :math:`10^{-9}` of the size of the part. It keeps the continuity of the
        surface at its knots. The tip of a cone becomes a side of the patch that is a single point. Edges between faces that meet at an angle are the
        exact intersections of the new faces, the others are splines fitted in the same way.

        *Parameters.* The displacement is fixed in space and moves the material that is there: for other parameter values, and in :meth:`rebuild`, the
        same function acts on the changed part. The derivatives are those of this map,

        .. math::

            \frac{dS'}{dp} = (I + s \nabla \tilde u) \frac{\partial S}{\partial p} + \frac{ds}{dp} \tilde u
            + s \frac{\partial \tilde u}{\partial p} .

        The last term exists if the field was made with ``dvalues``, the derivatives of the analysis. Then the derivatives are total, and :meth:`rebuild` uses the
        displacements continued linearly. The control points depend on the parameters to first order, so
        :meth:`structcad.mesh.FEMesh.morph` of a mesh of the deformed shape is a linear prediction.

        *Folding.* The deformation is refused where the determinant of its gradient is not positive, where an element is turned inside out,
        or where a face is folded. Parts that pass through each other are only reported.

        References
        ----------
        .. [1] C. de Boor, *A Practical Guide to Splines*, revised ed., Springer, 2001.

        Examples
        --------
        A bar bent to an arc of radius 10 keeps the volume of its middle line times its section:

        >>> import numpy as np
        >>> import structcad as sc
        >>> def bend(X, R=10.0):
        ...     x, y, z = X.T
        ...     return np.c_[(R - z) * np.sin(x / R) - x, 0 * y, R - (R - z) * np.cos(x / R) - z]
        >>> bar = sc.Model().box(5, 1, 1, origin=(0, 0, -0.5))
        >>> bent = bar.deformed(bend)
        >>> print(bent.info["kind"], round(bent.volume, 8))
        spline 5.0
        """
        return self.model._new("_deformed", self, field, scale, tol)

    def control_points(self, counts, degree=None, origin=None, size=None, xdir=None, normal=None, fixed=()):
        """Control points in a box around the shape, for :meth:`free_form`.

        See :doc:`/fit_and_free_form`.

        Parameters
        ----------
        counts : tuple of int
            Number of points along the three axes of the box; 1 for no variation along an axis.
        degree : int or tuple of int, optional
            Degree of the splines, 1 to 5. By default the number of points less one, at most 5, and 5 along axes with a fixed side.
        origin, size : tuple of float or Expr, optional
            Corner and lengths of the box. By default it just surrounds the shape, and follows the design parameters with it.
        xdir, normal : tuple of float or Expr, optional
            Directions of the first and the third axis; those of the coordinates by default.
        fixed : iterable of str, optional
            Sides of the box, ``"xmin"`` to ``"zmax"``, where the displacement fades out. What lies beyond them does not move.

        Returns
        -------
        structcad.freeform.ControlPoints
            The points, with the matrix that drives a mesh and the declaration of design parameters.

        See Also
        --------
        structcad.freeform.ControlPoints : Theory.

        Examples
        --------
        >>> import structcad as sc
        >>> print(sc.Model().cylinder(1, 5).control_points((2, 2, 4)))
        <ControlPoints 2 x 2 x 4, degree (1, 1, 3)>
        """
        from .freeform import ControlPoints
        return ControlPoints(self, counts, degree, origin, size, xdir, normal, fixed)

    def free_form(self, control, moves):
        r"""Shape moved by control points.

        See :doc:`/fit_and_free_form`.

        Parameters
        ----------
        control : structcad.freeform.ControlPoints or tuple of int
            Control points of :meth:`control_points`, or only their numbers along the axes, with the default options.
        moves : array_like, list or dict
            Displacements of the points in space: an array of shape (n, 3) in the order of ``control.points``, a list with three numbers or expressions for each
            point, for example from :meth:`structcad.freeform.ControlPoints.variables`, or ``{(i, j, k): (dx, dy, dz)}`` for some of them. The others stay.

        Returns
        -------
        Shape
            Moved copy. ``info`` has ``kind``, ``surface_error`` and ``edge_gap`` as in :meth:`deformed`; ``kind`` is ``"unchanged"`` if all
            displacements are the number zero.

        Raises
        ------
        ValueError
            If the shape reaches beyond a side of the box that is not fixed, if the material is folded, or if an argument is not valid.

        See Also
        --------
        deformed : Shape moved by a field of an analysis or a function.
        fit : Displacements that bring the shape closest to a target.

        Notes
        -----
        The displacement is the sum of splines described at :class:`structcad.freeform.ControlPoints`. It is applied to the exact surfaces as in :meth:`deformed`:
        faces, edges and corners move with one function and stay joined, and the result is a shape like any other.

        The displacements come on top of the design parameters. The derivatives contain both:

        .. math::

            \frac{dS'}{dp} = (I + \nabla u) \frac{\partial S}{\partial p} + \sum_i B_i \frac{dc_i}{dp} + \nabla_\xi u \cdot \frac{\partial \xi}{\partial p} .

        The last term is the motion of the box. A box that is not given surrounds the shape for all parameter values. A box given by numbers stays where it is, one
        given by expressions follows them.

        :meth:`rebuild` is exact for any values. :meth:`structcad.mesh.FEMesh.morph` of a mesh of the moved shape is a linear prediction,
        since the control points of its surfaces depend on the parameters to first order.

        Examples
        --------
        The middle of a bar is lifted. The volume does not change, as every section only slides:

        >>> import structcad as sc
        >>> bar = sc.Model().box(4, 1, 1)
        >>> f = bar.free_form((3, 1, 1), {(1, 0, 0): (0, 0, 1)})
        >>> print(round(f.volume, 9), round(max(e.point_at(0.5)[2] for e in f.edges), 9))
        4.0 1.5
        """
        from .freeform import ControlPoints
        if not isinstance(control, ControlPoints):
            control = ControlPoints(self, control)
        if control.shape is not self and control._spec[2] is None:
            raise ValueError("the box of these control points surrounds another shape: make them with control_points() of this shape, or give origin and size")
        return self.model._new("_free_form", self, control._spec, control._moves(moves))

    def fit(self, target, parameters=None, start=None, bounds=None, motion=False, weights=None, partners=True, size=None, regularization=0.0,
            tol=1e-10, max_iterations=100):
        r"""Find the design parameters for which this shape comes closest to a target.

        See :doc:`/fit_and_free_form`.

        Parameters
        ----------
        target : FEMesh, NodalField, Shape or array_like
            What is wanted:

            - a deformed mesh of this shape, or a displacement field on such a mesh: the wanted place of every node is known;
            - a mesh of another part: its surface nodes count as points;
            - another shape, for example from a STEP file: distances between both surfaces, in both directions;
            - points, shape (n, 3): their distances from this shape.
        parameters : list of str, optional
            Parameters that can change; all of the model by default.
        start : dict or list of dict, optional
            Start values ``{name: value}``, by default those of the model. With a list all starts are tried and the best result is returned.
        bounds : dict, optional
            ``{name: (lowest, highest)}``; None for an open side.
        motion : bool or tuple, optional
            If True, the shape can also move as a rigid body. A pair ``(rotation matrix, translation)`` is a start value for it. False by default.
        weights : array_like, optional
            One factor for each point or node, 1 by default. Nodes of meshes are weighted with their area as well, points all alike.
        partners : bool, optional
            If False, the nodes of a mesh of this shape are only points: material that slides along a surface does not count. True by default.
        size : float, optional
            Element size of the sampling points on both shapes, if the target is a shape; a thirtieth of its diagonal by default.
        regularization : float or dict, optional
            Length :math:`\rho`, 0 by default: a change of a parameter by its start value (by 1 if that is zero) costs as much as this distance at all points.
            A dict has the lengths per unit of single parameters.
        tol : float, optional
            The iteration ends when a step moves the surface by less than this fraction of the size of the target, 1e-10 by default.
        max_iterations : int, optional
            Largest number of steps, 100 by default.

        Returns
        -------
        structcad.fit.Fit
            Parameters, rebuilt shape, remaining distances, uncertainty, and the combinations of parameters that cannot be told apart.

        Raises
        ------
        KeyError
            If a parameter is unknown.
        TypeError
            If the target is of an unknown kind.
        ValueError
            If the shape has no recipe or cannot be built at the start, if an argument is not valid, or if nodes lose their partners because the
            topology of the result is another one.

        Warns
        -----
        UserWarning
            If the iteration ends before a minimum, or if the moved nodes do not lie on the rebuilt shape.

        See Also
        --------
        free_form : More freedom than the parameters have.
        deformed : The deformed shape itself, without parameters.

        Notes
        -----
        The parameters :math:`p`, and the motion with the rotation :math:`R` and the translation :math:`t`, minimise

        .. math::

            F = \sum_i w_i \, | y_i - R \, x_i(p) - t |^2 + \sum_k \rho_k^2 \, (p_k - p_k^0)^2 , \qquad \sum_i w_i = 1 .

        *Partners.* On a mesh of this shape :math:`x_i(p)` is the node itself, moved by :meth:`structcad.mesh.FEMesh.morph`.

        *Points.* Otherwise :math:`x_i(p)` is the point of the exact shape nearest to :math:`y_i`, found again in every step on the rebuilt
        shape. To first order only its velocity towards the point changes the distance, so the derivatives are projected on the normal of the face at
        the foot, or on the plane across an edge [1]_. Points inside a sheet say nothing about where it ends. For two shapes the distances of points of this
        shape from the target are therefore added, with half of the weight each.

        *Iteration.* The method of Levenberg and Marquardt [2]_ solves

        .. math::

            (J^T J + \lambda D) \, \Delta z = -J^T r

        with the exact derivatives :math:`J` and the largest squares :math:`D` of the lengths of its columns, so the units of the parameters do not matter. The
        damping :math:`\lambda` falls if a step reduces the distances as predicted (Gauss-Newton) and grows otherwise. Unknowns that reach a bound are held there
        as long as the slope points outwards. The result is a local minimum: from a bad start it can be another one than the best.
        Several starts, partners, or a start for the motion help.

        *Topology.* With points or a shape as target, every step uses a new shape, so holes can appear or leave; the changes are listed in the result. A
        step to values for which the shape cannot be built is shortened. With partners the topology must be the same at the end, else the result is refused.

        *What the data determine.* The singular values of :math:`J` with columns of unit length show which parameters act alike; values below
        :math:`10^{-5}` of the largest count as zero. Such combinations stay close to their start values because of the damping.

        References
        ----------
        .. [1] W. Wang, H. Pottmann and Y. Liu, "Fitting B-spline curves to point clouds by curvature-based squared distance minimization", *ACM Transactions
           on Graphics* 25(2), 214-238, 2006. doi:10.1145/1138450.1138453
        .. [2] D. W. Marquardt, "An algorithm for least-squares estimation of nonlinear parameters", *Journal of the Society for Industrial and
           Applied Mathematics* 11(2), 431-441, 1963. doi:10.1137/0111030

        Examples
        --------
        A plate with a hole is measured at some points; which radius and place has the hole?

        >>> import numpy as np
        >>> import structcad as sc
        >>> m = sc.Model(r=0.5, x=2.0)
        >>> plate = m.box(4, 2, 0.5) - m.cylinder(m["r"], 1, origin=(m["x"], 1, -0.25))
        >>> a = np.linspace(0, 5, 7)
        >>> measured = np.c_[2.2 + 0.6 * np.cos(a), 1 + 0.6 * np.sin(a), 0.25 + 0 * a]
        >>> f = plate.fit(measured)
        >>> print({k: round(v, 8) for k, v in f.parameters.items()}, f.rms < 1e-9)
        {'r': 0.6, 'x': 2.2} True
        """
        from .fit import fit_shape
        return fit_shape(self, target, parameters, start, bounds, motion, weights, partners, size, regularization, tol, max_iterations)

    # -- meshing, rebuilding
    def mesh(self, size, **kw):
        """Mesh the shape with finite elements; see :func:`structcad.mesh.mesh_shape`.

        See :doc:`/guide/08_meshing`.

        Parameters
        ----------
        size : float
            Largest wanted length of element sides; single ones come out longer.
        **kw
            Other arguments of :func:`structcad.mesh.mesh_shape`, e.g. ``element="hex"`` or ``order=2``.

        Returns
        -------
        FEMesh
            Mesh whose nodes are differentiable functions of the parameters.

        See Also
        --------
        structcad.mesh.mesh_shape : All options, and the theory.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(L=4.0)
        >>> mesh = m.box(m['L'], 2, 1).mesh(1.0, element='hex')
        >>> mesh
        <FEMesh 30 nodes, 8 hex8>
        >>> round(float(mesh.sensitivity('L').max()), 9)
        1.0
        """
        from .mesh import mesh_shape
        return mesh_shape(self, size, **kw)

    def tessellate(self, deflection=None, angle=0.35):
        """Triangles for display and export: few, closed along the edges, with a guaranteed distance from the shape.

        See :doc:`/export`.

        Parameters
        ----------
        deflection : float, optional
            Largest distance between the triangles and the shape; default 1/500 of the diagonal of the bounding box.
        angle : float, default 0.35
            Largest turn of the normal along the side of a triangle, radians.

        Returns
        -------
        structcad.tess.Facets
            Triangles, points, normals of the exact surfaces and the guaranteed distance.

        See Also
        --------
        mesh : Elements of good shape, for analysis.
        structcad.tess.tessellate : The method, and what is refused.

        Examples
        --------
        >>> import structcad as sc
        >>> F = sc.Model().sphere(1).tessellate(0.01)
        >>> F.deviation <= 0.01
        True
        """
        from .tess import tessellate
        return tessellate(self, deflection, angle)

    def rebuild(self, **params):
        """Repeat the construction for other parameter values.

        See :doc:`/guide/02_parameters`.

        Parameters
        ----------
        **params
            New values by parameter name; the others keep their values.

        Returns
        -------
        Shape
            Shape of a new model. The topology is computed again and can differ.

        Raises
        ------
        KeyError
            If a parameter is unknown.
        ValueError
            If the shape has no recipe, or if edges or faces were selected by a list. Also for values that the functions which made the shape would refuse, such as a negative length of a box.

        Warns
        -----
        UserWarning
            If a face or an edge with a tag has no counterpart.

        See Also
        --------
        structcad.mesh.FEMesh.morph : Other values with the same topology and mesh.
        Model.at

        Notes
        -----
        All operations that led to the shape are repeated in their order, with the expressions evaluated at the new values. Rules
        and tags that select faces and edges are evaluated again on the new geometry.
        A rule may compare with a parameter, ``lambda e: e.midpoint[2] > m["t"].value``: while it runs, ``.value`` gives the new value.
        A number that was taken before, ``t = m["t"].value``, stays as it was.

        Tags given by :meth:`Face.tag` and :meth:`Edge.tag` are carried over as if they had been given right after the operation
        that made the shape. The old surface or curve is evaluated at the new values, and points of the old face are looked for in
        the new shape. Every face there that holds a good part of them gets the tag, since a face can be divided. If there is
        none, but the new shape has the same numbers of faces and edges, the face at the same place of the list gets it.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(h=1.0)
        >>> b = m.box(1, 1, m["h"])
        >>> print(round(b.rebuild(h=3).volume, 9), round(b.volume, 9))
        3.0 1.0
        """
        return self.model.at(**params)._replay(self)

    def export(self, path, **kw):
        """Write the shape to a file; see :func:`structcad.io.export`.

        See :doc:`/export`.

        Parameters
        ----------
        path : str or path-like
            File; its extension gives the format: ``.step``, ``.stp``, ``.igs``, ``.iges``, ``.glb``, ``.gltf``, ``.obj``, ``.wrl`` or
            ``.stl``.
        **kw
            Options of the writer of that format, see :func:`structcad.io.export`.

        Returns
        -------
        str or path-like
            ``path``.

        See Also
        --------
        structcad.io.export

        Examples
        --------
        >>> import structcad as sc
        >>> import tempfile, os
        >>> d = tempfile.TemporaryDirectory()
        >>> path = os.path.join(d.name, 'part.step')
        >>> _ = sc.Model().box(3, 2, 1).export(path)
        >>> round(sc.read_step(path).volume, 9)
        6.0
        >>> d.cleanup()
        """
        from .io import export
        return export(self, path, **kw)

    def show(self, **kw):
        """Interactive view in a notebook or a web page, see :func:`structcad.view.show`.

        See :doc:`/guide/01_overview`.

        Parameters
        ----------
        **kw
            Options of that function.

        Returns
        -------
        structcad.view.View
            Page; notebooks show it by themselves, `save` writes it to a file.

        Examples
        --------
        >>> import structcad as sc
        >>> view = sc.Model().box(3, 2, 1).show()                 # the last line of a cell of a notebook draws it
        """
        from .view import show
        return show(self, **kw)


def read_step(path, units="mm"):
    """Read a STEP file into a new model.

    See :doc:`/guide/07_import_export`.

    Parameters
    ----------
    path : str or path-like
        File.
    units : {"mm", "cm", "m", "um", "in", "ft"}, optional
        Unit of the model, ``"mm"`` by default.

    Returns
    -------
    Shape
        Imported geometry; its model is ``shape.model``.

    See Also
    --------
    Model.read_step : The same into an existing model, with parameters for example; all details are given there.
    read_iges

    Examples
    --------
    >>> import structcad as sc
    >>> import tempfile, os
    >>> d = tempfile.TemporaryDirectory()
    >>> path = os.path.join(d.name, 'a.step')
    >>> _ = sc.Model().box(3, 2, 1).export(path)
    >>> s = sc.read_step(path, units='cm')
    >>> round(s.volume * 1000, 9)
    6.0
    >>> d.cleanup()
    """
    return Model().read_step(path, units)


def read_iges(path, units="mm", tol=None):
    """Read an IGES file into a new model.

    See :doc:`/guide/07_import_export`.

    Parameters
    ----------
    path : str or path-like
        File in the fixed ASCII format.
    units : {"mm", "cm", "m", "um", "in", "ft"}, optional
        Unit of the model, ``"mm"`` by default.
    tol : float, optional
        Largest distance between edges that are sewn, found from the file by default.

    Returns
    -------
    Shape
        Imported geometry; its model is ``shape.model``.

    See Also
    --------
    Model.read_iges : The same into an existing model; all details are given there.
    read_step

    Examples
    --------
    >>> import structcad as sc
    >>> import tempfile, os
    >>> d = tempfile.TemporaryDirectory()
    >>> path = os.path.join(d.name, 'a.igs')
    >>> _ = sc.Model().box(3, 2, 1).export(path)
    >>> round(sc.read_iges(path).volume, 9)
    6.0
    >>> d.cleanup()
    """
    return Model().read_iges(path, units, tol)


class Model:
    """Design parameters, and the constructions that use them.

    See :doc:`/guide/02_parameters`.

    Parameters
    ----------
    **params
        Initial parameters, ``name=value``; more can be added with :meth:`param`. ``model["name"]`` returns a parameter as an
        expression.

    See Also
    --------
    Shape : Results of the constructions, and operations on them.
    structcad.Expr : Arithmetic with parameters.

    Notes
    -----
    Expressions form a graph of elementary operations on the parameters. Coordinates, radii and the other dimensions of the
    geometry are nodes of this graph. Derivatives are propagated forward through it with dual numbers, for up to eight
    parameters in one pass [1]_.

    References
    ----------
    .. [1] A. Griewank and A. Walther, *Evaluating Derivatives: Principles and Techniques of Algorithmic Differentiation*,
       2nd ed., SIAM, 2008. doi:10.1137/1.9780898717761

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model(a=2.0, b=1.0)
    >>> s = m.box(m["a"], m["b"], m["a"] * m["b"] / 2)
    >>> print(round(s.volume, 9))
    2.0
    >>> print(s.measure()["d_measure"].round(9))
    [2. 4.]
    """

    def __init__(self, **params):
        self._m = _core.Model()
        self._p = {}
        self._cache = {}
        self._anchors, self._anchored, self._stations = _core.Anchors(), {}, {}      # expressions of places on wires, which a rebuild finds anew, see stations.py
        self._tagged = {}                                               # tags of single faces and edges, for rebuild(), with the time
        self._marked = []                                               # the times of these tags; time counts shapes and tags
        self._time = 0
        self._groups = None                                             # see _boolean_many_
        for k, v in params.items():
            self.param(k, v)

    # -- parameters
    def param(self, name, value):
        """Declare a design parameter.

        Parameters
        ----------
        name : str
            Name, unique in the model.
        value : float
            Current value.

        Returns
        -------
        Expr
            The parameter as an expression.

        Raises
        ------
        ValueError
            If the name is already used.
        TypeError
            If the value is an expression: a parameter of its own would not follow it.
        """
        if name in self._p:
            raise ValueError(f"parameter {name!r} already exists")
        if isinstance(value, Expr):
            raise TypeError(f"the value of the parameter {name!r}: a number is needed, not an expression, whose derivatives would be lost: use the expression itself, or float() of it")
        self._p[name] = self._m.param(name, *_finite(f"the value of the parameter {name!r}", float(value)))
        return self._p[name]

    def __getitem__(self, name):
        if name not in self._p:
            raise KeyError(f"unknown parameter {name!r}: the model has " + (", ".join(self._p) or "no parameters"))
        return self._p[name]

    def __getattr__(self, name):                                        # only reached for names that do not exist
        raise _no_attribute(self, name)

    def __repr__(self):
        v = self.values
        return "<Model: " + (", ".join(f"{k}={x:.6g}" for k, x in list(v.items())[:12]) + (f", ... ({len(v)} parameters)" if len(v) > 12 else "") if v else "no parameters") + ">"

    @property
    def names(self):
        """Names of the parameters.

        See :doc:`/guide/02_parameters`.

        Returns
        -------
        list of str
            Names in the order of declaration, which is the order of all arrays of derivatives.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(L=4.0, t=0.1)
        >>> m.names
        ['L', 't']
        """
        return list(self._p)

    @property
    def values(self):
        """Current values of the parameters.

        Returns
        -------
        dict
            ``{name: value}``.
        """
        return {k: e.value for k, e in self._p.items()}

    # -- derivatives of expressions
    def gradient(self, x):
        """Derivatives of expressions with respect to all parameters.

        See :doc:`/guide/02_parameters`.

        Parameters
        ----------
        x : Expr, float, or nested list, tuple or array of them
            Expressions of this model, e.g. a mass, a thickness or the coordinates of a point. The derivatives of a plain number are zero.

        Returns
        -------
        numpy.ndarray
            Shape of `x` and one more axis at the end for the parameters, in the order of :attr:`names`.

        Raises
        ------
        TypeError
            If something in `x` is neither a number nor an expression.
        ValueError
            If an expression belongs to another model, or has no derivative at the current values, such as ``sqrt(a)`` at ``a = 0``.

        See Also
        --------
        sensitivity : With respect to one parameter, or some of them.
        Shape.measure : Derivatives of volumes, areas, lengths and centroids.
        structcad.mesh.FEMesh.jacobian : Of the nodes of a mesh.

        Notes
        -----
        The expressions are evaluated with dual numbers for eight parameters at a time, together, so that what they have in common is evaluated once [1]_. The derivatives are exact to rounding.
        Coordinates that were measured on a shape, as :attr:`Vertex.expr`, are included. Where ``minimum``, ``maximum`` or ``abs`` have a kink, the derivative is that of one side.

        References
        ----------
        .. [1] A. Griewank and A. Walther, *Evaluating Derivatives: Principles and Techniques of Algorithmic Differentiation*,
           2nd ed., SIAM, 2008. doi:10.1137/1.9780898717761

        Examples
        --------
        The mass of a tube, by its radius and its thickness:

        >>> import math
        >>> import structcad as sc
        >>> m = sc.Model(r=100.0, t=2.0)
        >>> mass = 2 * math.pi * m["r"] * m["t"] * 1500 * 2.7e-6
        >>> print(mass, m.gradient(mass).round(6))
        <Expr 5.089380099> [0.050894 2.54469 ]
        >>> print(m.gradient([m["r"] / m["t"], m["r"] * 2]))
        [[  0.5 -25. ]
         [  2.    0. ]]
        """
        return self._rates(x, "gradient")

    def sensitivity(self, x, name):
        """Derivatives of expressions with respect to one parameter, or some of them.

        See :doc:`/guide/02_parameters`.

        Parameters
        ----------
        x : Expr, float, or nested list, tuple or array of them
            Expressions of this model, as for :meth:`gradient`.
        name : str or list of str
            Name of a parameter, or several.

        Returns
        -------
        float or numpy.ndarray
            For one name an array with the shape of `x`, or a float for a single expression. For a list of names one more axis at the end, in the order of the list.

        Raises
        ------
        KeyError
            If a name is unknown.
        TypeError, ValueError
            As for :meth:`gradient`.

        See Also
        --------
        gradient : All parameters.
        structcad.mesh.FEMesh.sensitivity : The same for the nodes of a mesh.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(a=3.0, b=4.0)
        >>> d = sc.hypot(m["a"], m["b"])
        >>> round(m.sensitivity(d, "a"), 9), m.sensitivity(d, ["b", "a"]).round(9)
        (0.6, array([0.8, 0.6]))
        """
        one = isinstance(name, str)
        names = [name] if one else list(name) if isinstance(name, (list, tuple)) else None
        if names is None or not all(isinstance(n, str) for n in names):
            raise TypeError(f"sensitivity(): name must be the name of a parameter or a list of them, not {name!r}")
        if bad := [n for n in names if n not in self._p]:
            raise KeyError(f"unknown parameters {bad}: the model has {', '.join(self._p) or 'none'}")
        have = self.names
        r = self._rates(x, "sensitivity", names)[..., [have.index(n) for n in names]]
        return r if not one else r[..., 0] if r.ndim > 1 else float(r[0])

    def _rates(self, x, what, names=None):
        try:
            a = _np.array(x, object)                                    # an expression is no sequence
        except ValueError:
            a = None
        q = [] if a is None else a.ravel().tolist()
        if a is None or any(isinstance(e, (list, tuple)) for e in q):
            raise ValueError(f"{what}(): the rows of x have different lengths")
        for i, e in enumerate(q):
            _arguments.value(e, f"{what}(): " + ("x" if a.ndim == 0 else f"x, item {i}"))
        self._own(q)
        d = _np.asarray(_core.expr_rates(self._m, [e if isinstance(e, Expr) else Expr(float(e)) for e in q])[1]).reshape(len(q), len(self._p))
        for i, k in _np.argwhere(~_np.isfinite(d)):
            if names is None or self.names[k] in names:
                raise ValueError(f"{what}(): " + ("x" if a.ndim == 0 else f"x, item {i}") + f", {q[i]!r}, has no finite derivative with respect to {self.names[k]!r} at the current values of the parameters")
        return d.reshape(*a.shape, len(self._p))

    # -- recipes
    def _new(self, op, *args, **kw):
        self._own((args, kw))
        s = Shape(self, getattr(self, op + "_")(*args, **kw), (op, args, kw))
        s._groups, self._groups = self._groups, None
        self._time += 1
        s._at = self._time
        return s

    def _own(self, a):
        """Refuse shapes, entities and expressions of other models: they are numbers of places in the arrays of their model."""
        if _core.all_owned(self._m, self, a, None):
            return
        self._refuse(a)

    def _refuse(self, a):
        if isinstance(a, (Shape, _Entity)):
            if a.model is not self:
                raise ValueError("the shapes, faces or edges belong to different models: build or rebuild() them in one model")
        elif isinstance(a, Expr):
            if not self._m.owns(a):
                raise ValueError("an expression belongs to another model: use the parameters of the model in which the shape is built")
        elif isinstance(a, (tuple, list)):
            for x in a:
                if type(x) is not float and type(x) is not int:
                    self._refuse(x)
        elif isinstance(a, dict):
            self._refuse(list(a.values()))

    def _mark(self, entity, name):
        """Keep the tag of a single face or edge for rebuild()."""
        self._time += 1
        self._marked.append(self._time)
        self._tagged.setdefault(entity, []).append((self._time, name))

    def _retag(self, shape, new, start, end):
        """Give the entities of a rebuilt shape the tags that single faces and edges of the original got between two times."""
        src = shape.model
        old, fresh = shape._ent(), new._ent()
        for kind, a, b in ((Face, old[0], fresh[0]), (Edge, old[1], fresh[1])):
            for k, i in enumerate(a):
                names = [n for t, n in src._tagged.get(kind(src, i), ()) if start < t < end]
                if not names:
                    continue
                to = self._m.counterparts(src._m, kind is Face, i, new._b)
                if not to and [len(q) for q in old] == [len(q) for q in fresh] and kind(src, i).type == kind(self, b[k]).type:
                    to = [b[k]]                                          # it moved off its surface, but the shape is built in the same way
                if not to:
                    _warn(f"rebuild: the {kind.__name__.lower()} with the tag {names[0]!r} has no counterpart in the new shape")
                for j in to:
                    for n in names:
                        kind(self, j).tag(n)

    def at(self, **params):
        """Make an empty model with the same parameters at other values.

        See :doc:`/guide/02_parameters`.

        Parameters
        ----------
        **params
            New values by parameter name; the others keep their values.

        Returns
        -------
        Model
            Model without shapes.

        Raises
        ------
        KeyError
            If a parameter is unknown.

        See Also
        --------
        carry : Repeat expressions and shapes in the new model.
        Shape.rebuild : Repeat a construction in such a model.

        Notes
        -----
        Expressions of this model cannot be used in the new one directly: :meth:`carry` repeats them there, and shapes too. :meth:`Shape.rebuild` does this for one shape.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(L=4.0, t=0.1)
        >>> m.at(t=0.2).values
        {'L': 4.0, 't': 0.2}
        """
        bad = set(params) - set(self._p)
        if bad:
            raise KeyError(f"unknown parameters {sorted(bad)}: the model has {', '.join(self._p) or 'none'}")
        self._own(params)
        for k, v in params.items():
            _arguments.value(v, f"the value of the parameter {k!r}")
        m = Model()
        for k, v in self.values.items():
            m.param(k, params.get(k, v))
        m._src = self
        asked = _weakref.ref(m)

        def again(key):
            root, what, i = self._anchored[key]
            return root.again(asked()).group(what, i)
        m._map = _core.Replay(m._m, self._m, self._anchors, again)      # every expression is copied once
        return m

    def _replay(self, shape):
        """Repeat the operations that made a shape, in the order in which they were called: a tag that was put on a part after a union does not divide the union."""
        if id(shape) in self._cache:
            return self._cache[id(shape)]
        todo, seen, src = [shape], {id(shape): shape}, shape.model
        while todo:
            s = todo.pop()
            for q in _parts_of(s._recipe[1:]) if s._recipe else ():
                if id(q) not in seen and id(q) not in self._cache:
                    seen[id(q)] = q
                    todo.append(q)
        done, last = [], 0

        def catch_up(end):
            if _bisect.bisect_left(src._marked, end) > _bisect.bisect_right(src._marked, last):
                for s in done:
                    self._retag(s, self._cache[id(s)], last, end)
        for s in sorted(seen.values(), key=lambda q: getattr(q, "_at", 0)):
            if s._recipe is None:
                raise ValueError("this shape was not created by a recorded operation (e.g. an item of .solids)")
            catch_up(s._at)
            last = s._at
            op, args, kw = s._recipe
            sizes = s._sizes and [(what, self._map.get(x)) for what, x in s._sizes]
            for what, x in sizes or ():
                _arguments.positive(x, what)
            args, kw = [self._tr(a) for a in args], {k: self._tr(v) for k, v in kw.items()}
            self._groups = s._groups                                    # the same order of faces as in the original
            r = self._new(op, *args, **kw)
            r._sizes = sizes
            if src._marked:
                self._retag(s, r, 0, last)
            self._cache[id(s)] = r
            self._keep = getattr(self, "_keep", []) + [s]
            done.append(s)
        catch_up(float("inf"))
        return self._cache[id(shape)]

    def carry(self, x):
        """Repeat expressions or shapes of the original model in a model made by :meth:`at`.

        See :doc:`/guide/02_parameters`.

        Parameters
        ----------
        x : Expr, Shape, Station, Stations, Model, or a container or dataclass with them
            Of the model on which :meth:`at` was called. Containers are tuples, named tuples, lists, sets, dicts and arrays of objects, also inside each other. Numbers, texts, None and
            objects that hold nothing of a model stay as they are; a rule, such as ``lambda e: ...``, sees the new values of the parameters. The model itself becomes this one.

        Returns
        -------
        object
            The same for this model, with the values of its parameters. Containers and dataclasses are new ones of the same class.

        Raises
        ------
        ValueError
            If this model was not made by :meth:`at`, if `x` belongs to a third model, or for a shape without a recipe and for single faces, edges and vertices, which cannot be repeated.
            Also for other objects that hold something of the old model, such as a mesh or an assembly, for iterators, and for a dataclass that cannot be made again. The message
            says where in `x` it is.

        See Also
        --------
        at
        Shape.rebuild : One shape in a model of its own.

        Notes
        -----
        :meth:`Shape.rebuild` is ``shape.model.at(...).carry(shape)``. With one model for many shapes and expressions, they can be combined afterwards, and what they have in common is made
        once: a shape that is carried twice, or that is a part of two others, is the same object.

        A dataclass is made again from its fields, with its ``__post_init__``, so that numbers which it computes there follow the new values. Numbers that were given stay: a ``float(m["a"])``
        in a field is the old value. A ``functools.cached_property`` is computed again when it is asked for.

        Examples
        --------
        A description with a plate and the distance of its holes, for another width:

        >>> import structcad as sc
        >>> m = sc.Model(w=4.0)
        >>> part = {"plate": m.rect(m["w"], 2), "pitch": m["w"] / 4, "n": 3}
        >>> n = m.at(w=6.0)
        >>> new = n.carry(part)
        >>> round(new["plate"].area, 9), new["pitch"].value, new["n"]
        (12.0, 1.5, 3)
        >>> hole = n.circle(new["pitch"] / 4)                    # new shapes with them
        """
        from .carrying import Carrier
        src = getattr(self, "_src", None)
        if src is None:
            raise ValueError("carry(): this model was not made by Model.at(): there is no model from which something could be repeated")
        return Carrier(src, self)(x)[0]

    def _tr(self, a):
        if isinstance(a, Shape):
            return self._replay(a)
        if isinstance(a, Expr):
            return self._map.get(a)
        if isinstance(a, (Station, Stations)):
            return a._again(self)
        if isinstance(a, _Entity):
            raise ValueError(f"rebuild: select the {type(a).__name__.lower()} with a tag or a rule, e.g. lambda f: ..., not as an object of the old model")
        if _many(a):
            return type(a)(self._tr(x) for x in a)
        if isinstance(a, dict):
            return {self._tr(k): self._tr(x) for k, x in a.items()}
        if isinstance(a, (_types.FunctionType, _types.MethodType, _functools.partial, _Rule)):     # not every callable object: a nodal field is one, and keeps its type
            return _Rule(a.rule, *a.through, self._map) if isinstance(a, _Rule) else _Rule(a, self._map)
        return a

    # -- curves
    def point(self, p):
        """Make a single point.

        Parameters
        ----------
        p : tuple
            Coordinates.

        Returns
        -------
        Shape
            One vertex.
        """
        return self._new("_point", tuple(p))

    def line(self, a, b):
        """Make a straight line between two points.

        See :doc:`/guide/03_geometry`.

        Parameters
        ----------
        a, b : tuple
            Start and end.

        Returns
        -------
        Shape
            Wire of one edge.

        Raises
        ------
        ValueError
            If the points coincide.

        See Also
        --------
        polyline, wire

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(L=4.0)
        >>> e = m.line((0, 0, 0), (m['L'], 3, 0))
        >>> round(e.length, 9)
        5.0
        """
        return self._new("_polyline", [tuple(a), tuple(b)], False)

    def polyline(self, points, closed=False):
        """Make straight lines through a list of points.

        See :doc:`/guide/03_geometry`.

        Parameters
        ----------
        points : list of tuple
            At least two points; consecutive points must differ.
        closed : bool, optional
            If True, the last point is joined to the first; do not repeat the first one. False by default.

        Returns
        -------
        Shape
            Wire.

        Raises
        ------
        ValueError
            If there are less than two points, or if consecutive points coincide.

        See Also
        --------
        polygon : The face enclosed by a closed polyline.

        Examples
        --------
        >>> import structcad as sc
        >>> w = sc.Model().polyline([(0, 0, 0), (2, 0, 0), (2, 3, 0)])
        >>> len(w.edges), round(w.length, 9)
        (2, 5.0)
        """
        return self._new("_polyline", [tuple(p) for p in points], closed)

    def circle(self, radius=None, center=(0, 0, 0), normal=(0, 0, 1), xdir=None, *, diameter=None):
        r"""Make a full circle.

        See :doc:`/guide/03_geometry`.

        Parameters
        ----------
        radius : float or Expr
            Radius, positive.
        center : tuple, optional
            Centre, the origin by default.
        normal : tuple, optional
            Normal of the plane, of any length; z by default. The circle runs around it by the right-hand rule.
        xdir : tuple, optional
            Direction of the start point; only its part normal to ``normal`` counts. By default x, or y if the normal is within
            about 26 degrees of the x axis.
        diameter : float or Expr, optional
            Instead of the radius.

        Returns
        -------
        Shape
            Closed wire of two half circles.

        Raises
        ------
        ValueError
            If the radius is not positive.

        See Also
        --------
        arc, disk, ellipse

        Notes
        -----
        With the unit vectors :math:`e_x` (``xdir``) and :math:`e_y` = ``normal`` x :math:`e_x` the points are
        :math:`c + r (\cos t\, e_x + \sin t\, e_y)`. The halves meet at :math:`t = 0` and :math:`t = \pi`, because every edge has two different ends.

        Examples
        --------
        >>> import structcad as sc
        >>> import math
        >>> c = sc.Model().circle(2.0)
        >>> len(c.edges), round(c.length / math.pi, 9)
        (2, 4.0)
        """
        x, y, _ = _frame(normal, xdir)
        return self._new("_circle", tuple(center), x, y, _radius("circle", radius, diameter))

    def ellipse(self, a, b, center=(0, 0, 0), normal=(0, 0, 1), xdir=None):
        r"""Make a full ellipse.

        Parameters
        ----------
        a, b : float or Expr
            Semi-axes along ``xdir`` and normal to it; either can be the larger one.
        center : tuple, optional
            Centre, the origin by default.
        normal, xdir : tuple, optional
            Frame of the plane, as in :meth:`circle`.

        Returns
        -------
        Shape
            Closed wire of two halves.

        Raises
        ------
        ValueError
            If a semi-axis is not positive.

        See Also
        --------
        circle

        Notes
        -----
        The points are :math:`c + a \cos t\, e_x + b \sin t\, e_y`, with the frame of :meth:`circle`. The curve is exact and not a spline. The
        parameter :math:`t` is not the angle seen from the centre, unless ``a`` equals ``b``.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> print(round(m.face(m.ellipse(2, 1, (0, 0, 0))).area, 6))
        6.283185
        """
        x, y, _ = _frame(normal, xdir)
        return self._new("_ellipse", tuple(center), x, y, a, b)

    def ellipse_arc(self, a, b, start, end, center=(0, 0, 0), normal=(0, 0, 1), xdir=None, polar=False):
        r"""Make an arc of an ellipse.

        See :doc:`/guide/03_geometry`.

        Parameters
        ----------
        a, b : float or Expr
            Semi-axes along ``xdir`` and normal to it; either can be the larger one.
        start, end : float or Expr
            Parameters :math:`t` of the ends in radians, see the notes. With ``end < start`` the arc runs backwards.
        center : tuple, optional
            Centre, the origin by default.
        normal, xdir : tuple, optional
            Frame of the plane, as in :meth:`circle`.
        polar : bool, optional
            If True, `start` and `end` are the angles from ``xdir`` at which the ends are seen from the centre.

        Returns
        -------
        Shape
            Wire of one edge, or of two edges for more than half a turn.

        Raises
        ------
        ValueError
            If a semi-axis is not positive, or if the arc is empty or a full turn or more.

        See Also
        --------
        ellipse, arc
        trim : Shorten a wire by a length or up to another wire.

        Notes
        -----
        The points are :math:`c + a \cos t\, e_x + b \sin t\, e_y` for :math:`t` between `start` and `end`, as in :meth:`ellipse`. The end seen at
        the angle :math:`\theta` has :math:`\tan t = (a/b) \tan\theta`. Both agree at multiples of :math:`\pi/2` and nowhere else, unless ``a``
        equals ``b``. The edge is the exact curve, with derivatives with respect to all numbers.

        Examples
        --------
        A quarter of an ellipse and its sector.

        >>> import math, structcad as sc
        >>> m = sc.Model(a=2.0)
        >>> w = m.ellipse_arc(m["a"], 1, 0, math.pi / 2, (0, 0, 0))
        >>> f = m.face(m.wire(w, m.polyline([(0, 1, 0), (0, 0, 0), (m["a"], 0, 0)])))
        >>> v = f.measure()
        >>> [round(float(x) / math.pi, 9) for x in (v["measure"], v["d_measure"][0])]
        [0.5, 0.25]
        """
        x, y, _ = _frame(normal, xdir)
        return self._new("_ellipse_arc", tuple(center), x, y, a, b, start, end, bool(polar))

    def arc(self, radius, start, end, center=(0, 0, 0), normal=(0, 0, 1), xdir=None):
        """Make a circular arc between two angles.

        See :doc:`/guide/03_geometry`.

        Parameters
        ----------
        radius : float or Expr
            Radius, positive.
        start, end : float or Expr
            Angles in radians from ``xdir``, positive around ``normal``. With ``end < start`` the arc runs backwards.
        center : tuple, optional
            Centre, the origin by default.
        normal, xdir : tuple, optional
            Frame of the plane, as in :meth:`circle`.

        Returns
        -------
        Shape
            Wire of one edge, or of two edges for more than half a turn.

        Raises
        ------
        ValueError
            If the radius is not positive, or if the angle of the arc is zero or a full turn or more.

        See Also
        --------
        arc3, circle

        Notes
        -----
        The arc is the part of the curve of :meth:`circle` between the two angles. Both angles can depend on the parameters, so the ends move
        with them; the number of edges is decided from the current values.

        Examples
        --------
        >>> import structcad as sc
        >>> import math
        >>> a = sc.Model().arc(2.0, 0, math.pi / 2)
        >>> round(a.length / math.pi, 9)
        1.0
        """
        x, y, _ = _frame(normal, xdir)
        return self._new("_arc", tuple(center), x, y, radius, start, end)

    def arc3(self, a, b, c):
        r"""Make a circular arc through three points.

        Parameters
        ----------
        a, b, c : tuple
            Start, a point on the way, and end.

        Returns
        -------
        Shape
            Wire.

        Raises
        ------
        ValueError
            If the points are collinear.

        See Also
        --------
        arc

        Notes
        -----
        With :math:`u = b - a`, :math:`v = c - a` and :math:`n = u \times v` the centre is

        .. math::

            a + \frac{|v|^2\,(n \times u) + |u|^2\,(v \times n)}{2\,|n|^2} .

        It is an expression of the three points. The points count as collinear if the sine of the angle between :math:`u` and
        :math:`v` is below :math:`10^{-9}`, whatever the size of the arc.

        Examples
        --------
        >>> import structcad as sc
        >>> print(round(sc.Model().arc3((1, 0, 0), (0, 1, 0), (-1, 0, 0)).length, 6))
        3.141593
        """
        return self._new("_arc3", tuple(a), tuple(b), tuple(c))

    def spline(self, points, closed=False, tangents=None):
        """Make a cubic spline through given points.

        See :doc:`/curves_fill`.

        Parameters
        ----------
        points : list of tuple
            Points: at least two, or four for a closed curve.
        closed : bool, optional
            If True, the curve returns to the first point; do not repeat it. False by default.
        tangents : tuple, optional
            Derivatives ``(start, end)`` at the ends with respect to a parameter that runs from 0 to 1 over the curve. An end with
            None is free, as both are by default. Of a closed curve they are the derivatives at the first point, where the curve
            leaves it and where it comes back. If one of them is None the other one holds for both sides; two that differ in
            direction make a corner.

        Returns
        -------
        Shape
            Wire: one edge, or two for a closed curve.

        Raises
        ------
        ValueError
            If there are too few points, if consecutive points coincide, or if ``tangents`` is not a pair.

        See Also
        --------
        bspline : Curve from control points.

        Notes
        -----
        The curve is a B-spline of degree 3, or less if there are less than four points. The parameters of the points follow the
        chord lengths, and the interior knots are averages of consecutive parameters, as in the global interpolation of Piegl and
        Tiller [1]_. The control points solve a linear system whose matrix depends on the points as well, and its derivatives are
        included. With one given tangent the second derivative vanishes at the other end.

        A closed curve is the periodic cubic spline: its first and second derivatives with respect to the chord length are
        continuous at every point, so the curvature is as well. All points enter one cyclic system. With tangents given at the first point,
        the curvature may jump there, and only there. The curve is stored as two edges, because every edge has two different ends.

        References
        ----------
        .. [1] L. Piegl and W. Tiller, *The NURBS Book*, 2nd ed., Springer, 1997. doi:10.1007/978-3-642-59223-2

        Examples
        --------
        >>> import structcad as sc
        >>> import math
        >>> s = sc.Model().spline([(math.cos(k / 4), math.sin(k / 4), 0) for k in range(5)])
        >>> abs(s.length - 1) < 1e-3
        True
        >>> ring = sc.Model().spline([(math.cos(k * math.pi / 4), math.sin(k * math.pi / 4), 0) for k in range(8)], closed=True)
        >>> len(ring.edges), abs(ring.length / (2 * math.pi) - 1) < 1e-3
        (2, True)
        """
        t = (None, None) if tangents is None else tuple(tangents)
        if len(t) != 2:
            raise ValueError("tangents must be a pair (start, end); None leaves an end free")
        return self._new("_spline", [tuple(p) for p in points], closed, *(None if d is None else tuple(d) for d in t))

    def bspline(self, control, degree=3, knots=(), weights=()):
        r"""Make a B-spline or NURBS curve from control points.

        Parameters
        ----------
        control : list of tuple
            Control points, at least ``degree + 1``.
        degree : int, optional
            Degree, 1 to 12; 3 by default.
        knots : sequence, optional
            Sorted knots, ``len(control) + degree + 1`` of them, with the first and the last one repeated ``degree + 1`` times. Uniform
            by default.
        weights : sequence, optional
            One positive weight per control point. All equal by default.

        Returns
        -------
        Shape
            Wire of one edge from the first to the last control point.

        Raises
        ------
        ValueError
            If the numbers of points, knots and weights or the degree do not fit.

        See Also
        --------
        spline, nurbs_face

        Notes
        -----
        With the basis functions :math:`N_{i,p}` of the knots, the curve is

        .. math::

            C(t) = \frac{\sum_i N_{i,p}(t)\, w_i P_i}{\sum_i N_{i,p}(t)\, w_i} .

        Examples
        --------
        >>> import structcad as sc
        >>> c = sc.Model().bspline([(0, 0, 0), (1, 1, 0), (2, 0, 0)], degree=2)
        >>> c.edges[0].midpoint
        (1.0, 0.5, 0.0)
        """
        return self._new("_bspline", [tuple(p) for p in control], degree, list(knots), list(weights))

    def parabola(self, focal, start, end, vertex=(0, 0, 0), axis=(1, 0, 0), normal=(0, 0, 1)):
        r"""Arc of a parabola, exact.

        Parameters
        ----------
        focal : float or Expr
            Distance from the vertex to the focus (length), positive.
        start, end : float or Expr
            Distances of the end points from the axis (length), signed.
        vertex : sequence of 3 float or Expr, optional
            Vertex of the parabola (length), the origin by default.
        axis : sequence of 3 float or Expr, optional
            Direction in which the parabola opens. Default x.
        normal : sequence of 3 float or Expr, optional
            Normal of its plane. Default z. Positive distances lie on the side normal x axis.

        Returns
        -------
        Shape
            Wire of one edge.

        Raises
        ------
        ValueError
            If `focal` is not positive or the arc has no length.

        See Also
        --------
        hyperbola, ellipse, arc

        Notes
        -----
        With the unit vectors :math:`e_1` along the axis and :math:`e_2` = normal x axis, the vertex :math:`q` and the focal length
        :math:`f`, the points are :math:`q + t^2 / (4 f)\, e_1 + t\, e_2` for :math:`t` from `start` to `end`. A parabola is a polynomial of degree 2 in :math:`t`, so three control points represent it exactly [1]_.

        References
        ----------
        .. [1] L. Piegl, W. Tiller, The NURBS Book, 2nd ed., Springer, 1997, chapter 7.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(f=1.0)
        >>> c = m.parabola(m["f"], -2, 2)
        """
        x, y, _ = _frame(normal, axis)
        return self._new("_parabola", tuple(vertex), x, y, focal, start, end)

    def hyperbola(self, a, b, start, end, center=(0, 0, 0), axis=(1, 0, 0), normal=(0, 0, 1)):
        r"""Arc of one branch of a hyperbola, exact.

        Parameters
        ----------
        a, b : float or Expr
            Semi-axes (length), positive: the vertex is at the distance `a` from the centre, the asymptotes have the slopes b / a.
        start, end : float or Expr
            Distances of the end points from the axis (length), signed.
        center : tuple, optional
            Centre, the origin by default.
        axis : sequence of 3 float or Expr, optional
            Direction from the centre to the vertex. Default x.
        normal : sequence of 3 float or Expr, optional
            Normal of its plane. Default z.

        Returns
        -------
        Shape
            Wire of one edge.

        Raises
        ------
        ValueError
            If a semi-axis is not positive or the arc has no length.

        See Also
        --------
        parabola, ellipse, arc

        Notes
        -----
        The points are :math:`c + a \cosh t\, e_1 + b \sinh t\, e_2` with :math:`b \sinh t` from `start` to `end`. An arc from
        :math:`t_0` to :math:`t_1` is a rational curve of degree 2 with the weights 1, :math:`\cosh((t_1 - t_0)/2)`, 1, because of the
        addition theorem of cosh. It is the same construction as for circles with cos [1]_.

        References
        ----------
        .. [1] L. Piegl, W. Tiller, The NURBS Book, 2nd ed., Springer, 1997, chapter 7.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(a=1.0)
        >>> c = m.hyperbola(m["a"], 0.5, 0, 2, (0, 0, 0))
        """
        x, y, _ = _frame(normal, axis)
        if not (_val(a) > 0 and _val(b) > 0):
            raise ValueError("the semi-axes of a hyperbola must be positive")

        def asinh(q):
            return log(q + sqrt(q * q + 1.0)) if _val(q) >= 0 else -log(sqrt(q * q + 1.0) - q)
        return self._new("_hyperbola", tuple(center), x, y, a, b, asinh(start / b), asinh(end / b))

    def helix(self, radius=None, pitch=None, turns=None, height=None, end_radius=None, origin=(0, 0, 0), axis=(0, 0, 1), xdir=None, left=False, *, diameter=None):
        r"""Helix, or a conical spiral with two different radii.

        Parameters
        ----------
        radius : float or Expr
            Radius at the start (length).
        pitch, turns, height : float or Expr
            Rise per turn (length), number of turns, total rise (length); give two of them.
        end_radius : float or Expr, optional
            Radius at the end (length). The radius changes linearly with the angle. Default: constant radius.
        origin : sequence of 3 float or Expr, optional
            Point of the axis at the height of the start.
        axis, xdir : sequence of 3 float or Expr, optional
            Direction of the axis, and direction from the axis to the start.
        left : bool, optional
            Left-handed helix. Default False.
        diameter : float or Expr, optional
            Instead of the radius, for a coil spring the mean diameter.

        Returns
        -------
        Shape
            Wire of one edge; ``info["error"]`` is the largest distance from the exact helix (length).

        Raises
        ------
        ValueError
            If not exactly two of `pitch`, `turns` and `height` are given, or for a helix without turns or radius.

        See Also
        --------
        sweep : a profile along the helix

        Notes
        -----
        A helix has no rational representation. Every sixth of a turn is a polynomial of degree 9 through ten points at the Chebyshev
        abscissae of the angle. For a segment that turns by :math:`h = \pi/3` at the radius :math:`r` the remainder of the interpolation is
        :math:`r\, h^{10} / (10!\; 2^{19}) = 8 \cdot 10^{-13}\, r` [1]_, a little more with the end points included; it does not depend on the pitch.

        References
        ----------
        .. [1] P. J. Davis, Interpolation and Approximation, Dover, 1975, chapter III.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(p=2.0)
        >>> spring = m.sweep(0.5, m.helix(10, pitch=m["p"], turns=3))
        """
        radius = _radius("helix", radius, diameter)
        if sum(q is not None for q in (pitch, turns, height)) != 2:
            raise ValueError("give two of pitch, turns and height")
        sizes = [("helix(): turns", turns), ("helix(): end_radius", end_radius)]
        if turns is None:
            if _val(pitch) == 0:
                raise ValueError("the pitch is zero: give the number of turns")
            turns = height / pitch
        elif height is None:
            height = pitch * turns
        x, y, n = _frame(axis, xdir)
        return _sized(self._new("_helix", tuple(origin), x, y, n, radius, radius if end_radius is None else end_radius, height, -turns if left else turns), *sizes)

    def approximate(self, points, tol=None, degree=3, n_control=None, params=None):
        """B-spline curve near given points (least squares), from the first point to the last.

        See :doc:`/curves_fill`.

        Parameters
        ----------
        points : sequence of points
            At least 2 points; every coordinate is a float or Expr (length).
        tol : float, optional
            Largest distance allowed between a point and the curve at its parameter (length). The number of control points grows
            until it is met.
        degree : int, optional
            Degree, 1 to 12. Default 3.
        n_control : int, optional
            Fixed number of control points instead of `tol`, from degree + 1 to the number of points.
        params : sequence of float or Expr, optional
            Parameters of the points, increasing from 0 to 1. Default: chord length.

        Returns
        -------
        Shape
            Wire of one edge. ``info`` has "error", the largest distance at the points (length), and "n_control".

        Raises
        ------
        ValueError
            If not exactly one of `tol` and `n_control` is given, points coincide, or the parameters do not increase.

        See Also
        --------
        spline : curve through the points
        approximate_surface : the same for a grid of points

        Notes
        -----
        The control points minimise the sum of the squared distances at the parameters of the points, with the end points kept
        [1]_, section 9.4.1. Parameters and knots are expressions of the points, so the derivatives contain their motion too. The
        number of control points is a discrete choice: `rebuild` with `tol` can choose another one, which changes the curve
        by about `tol`. Give `n_control` where the shape must depend smoothly on the parameters.

        References
        ----------
        .. [1] L. Piegl, W. Tiller, The NURBS Book, 2nd ed., Springer, 1997, chapter 9.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> c = m.approximate([(x, x * x, 0) for x in range(20)], tol=1e-3, params=[x / 19 for x in range(20)])
        >>> c.info["n_control"]
        4
        """
        if (tol is None) == (n_control is None):
            raise ValueError("give either tol or n_control")
        return self._new("_approx", [tuple(p) for p in points], degree, 0.0 if tol is None else tol, n_control or 0, list(() if params is None else params))

    def surface_through(self, points, degree=3, params=(None, None)):
        """Surface through a grid of points.

        See :doc:`/curves_fill`.

        Parameters
        ----------
        points : sequence of rows of points
            ``points[i][j]``, at least 2 x 2, every coordinate a float or Expr (length). A side of the grid may be a single point.
        degree : int or (int, int), optional
            Degrees along i and j, reduced for few points. Default 3.
        params : (sequence, sequence), optional
            Parameters of the rows and of the columns, increasing from 0 to 1. Default: averaged chord lengths.

        Returns
        -------
        Shape
            Sheet of one face.

        Raises
        ------
        ValueError
            If the points do not form a grid, neighbouring rows coincide, or the grid closes or ends in a single point.

        See Also
        --------
        approximate_surface, gordon, nurbs_face

        Notes
        -----
        Global interpolation with averaged knots, first along the rows and then across them [1]_, section 9.2.5. Parameters and
        knots are expressions of the points.

        References
        ----------
        .. [1] L. Piegl, W. Tiller, The NURBS Book, 2nd ed., Springer, 1997, chapter 9.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> s = m.surface_through([[(x, y, x * y) for y in range(4)] for x in range(5)])
        """
        return self._grid(points, degree, 0.0, (0, 0), params)

    def approximate_surface(self, points, tol=None, degree=3, n_control=None, params=(None, None)):
        """B-spline surface near a grid of points (least squares).

        The points on the border of the grid are approximated by the border curves; the four corners are kept.

        See :doc:`/curves_fill`.

        Parameters
        ----------
        points : sequence of rows of points
            ``points[i][j]``, at least 2 x 2, every coordinate a float or Expr (length).
        tol : float, optional
            Largest distance allowed at the points (length).
        degree : int or (int, int), optional
            Degrees along i and j. Default 3.
        n_control : (int, int), optional
            Fixed numbers of control points instead of `tol`.
        params : (sequence, sequence), optional
            Parameters of the rows and of the columns, increasing from 0 to 1. Default: averaged chord lengths.

        Returns
        -------
        Shape
            Sheet of one face. ``info`` has "error", the largest distance at the points (length), and "n_control".

        Raises
        ------
        ValueError
            If not exactly one of `tol` and `n_control` is given, the points do not form a grid, or the grid closes or ends in a single point.

        See Also
        --------
        surface_through, approximate

        Notes
        -----
        The curves along the rows are fitted first, then their control points across the rows [1]_, section 9.4.3. With `tol`,
        control points are added in the direction that reduces the error more. The remark on `rebuild` in `approximate` holds.

        References
        ----------
        .. [1] L. Piegl, W. Tiller, The NURBS Book, 2nd ed., Springer, 1997, chapter 9.

        Examples
        --------
        >>> grid = [[(x, y, (x * y) ** 0.5) for y in range(1, 9)] for x in range(1, 9)]
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> s = m.approximate_surface(grid, tol=0.01)
        >>> s.info["error"] <= 0.01
        True
        """
        if (tol is None) == (n_control is None):
            raise ValueError("give either tol or n_control")
        if tol is not None and not tol > 0:
            raise ValueError("the tolerance must be positive")
        if n_control is not None and _np.min(n_control) < 2:
            raise ValueError("at least two control points are needed in each direction")
        return self._grid(points, degree, tol or 0.0, (0, 0) if n_control is None else n_control if _many(n_control) else (n_control, n_control), params)

    def _grid(self, pts, degree, tol, n, params):
        nu, nv = len(pts), len(pts[0]) if len(pts) else 0
        if nu < 2 or nv < 2 or any(len(r) != nv for r in pts):
            raise ValueError("the points must form a grid of at least 2 x 2: rows of equal length")
        pu, pv = degree if _many(degree) else (degree, degree)
        return self._new("_approx_surf", [tuple(p) for r in pts for p in r], nu, nv, pu, pv, tol, *n, *(list(() if q is None else q) for q in params))

    def wire(self, *parts):
        """Join curves whose ends coincide.

        Parameters
        ----------
        *parts : Shape
            Wires in any order and direction.

        Returns
        -------
        Shape
            One set of edges with common vertices.

        Raises
        ------
        ValueError
            If no curves are given, if a shape has faces, or if the curves do not meet; the message gives the gap and its place.
        TypeError
            If a part is not a shape.

        See Also
        --------
        face, sweep

        Notes
        -----
        Ends closer than :math:`10^{-7}` of the size of the largest part become one vertex. A single curve that ends where it starts is
        divided in the middle, because every edge has two different ends.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> half = m.wire(m.arc(1, 0, sc.rad(180), (0, 0, 0)), m.line((-1, 0, 0), (1, 0, 0)))
        >>> print(round(m.face(half).area, 6))
        1.570796
        """
        if not parts:
            raise ValueError("no curves given")
        return self._new("_wire", list(_shapes("wire()", *parts)))

    # -- faces and sheets
    def face(self, outer, *holes):
        """Make a planar face from closed wires.

        Parameters
        ----------
        outer : Shape
            Outline: a closed planar wire.
        *holes : Shape
            Outlines of holes, in the same plane and inside the outer one, apart from each other.

        Returns
        -------
        Shape
            Sheet of one face.

        Raises
        ------
        ValueError
            If a wire is not closed or not planar, if it crosses or touches itself or another one, or if a hole lies in another
            plane, outside the outline or in another hole. The message gives the place.

        See Also
        --------
        polygon, rect, disk
        nurbs_face : Curved face.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> ring = m.face(m.circle(2), m.circle(1))
        >>> print(round(ring.area, 6))
        9.424778
        """
        return self._new("_face", list(_shapes("face()", outer, *holes)))

    def polygon(self, points):
        """Make a planar face from its corners.

        Parameters
        ----------
        points : list of tuple
            Corners in order; do not repeat the first one.

        Returns
        -------
        Shape
            Sheet of one face.

        Raises
        ------
        ValueError
            If consecutive points coincide or the points are not in one plane.

        See Also
        --------
        rect, face
        """
        return self.face(self.polyline(points, closed=True))

    def rect(self, a, b, origin=None, normal=(0, 0, 1), xdir=None, *, center=None):
        """Make a rectangle.

        See :doc:`/guide/03_geometry`.

        Parameters
        ----------
        a, b : float or Expr
            Lengths along ``xdir`` and normal to it.
        origin : tuple, optional
            First corner, the origin by default.
        normal, xdir : tuple, optional
            Frame of the plane, as in :meth:`circle`.
        center : tuple, optional
            Centre of the rectangle, instead of `origin`.

        Returns
        -------
        Shape
            Sheet of one face.

        Raises
        ------
        ValueError
            If a length is zero.

        See Also
        --------
        polygon, box

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(b=3.0)
        >>> r = m.rect(m['b'], 2)
        >>> round(r.area, 9), r.measure()['d_measure'].round(9)
        (6.0, array([2.]))
        """
        x, y, _ = _frame(normal, xdir)
        o = _corner("rect", origin, center, ([a / 2 * q for q in x], [b / 2 * q for q in y]))
        P = [tuple(o[i] + s * a * x[i] + t * b * y[i] for i in range(3)) for s, t in ((0, 0), (1, 0), (1, 1), (0, 1))]
        return _sized(self.polygon(P), ("rect(): a", a), ("rect(): b", b))

    def disk(self, radius=None, center=(0, 0, 0), normal=(0, 0, 1), xdir=None, *, diameter=None):
        """Make a circular disk.

        See :doc:`/guide/03_geometry`.

        Parameters
        ----------
        radius : float or Expr
            Radius, positive.
        center : tuple, optional
            Centre, the origin by default.
        normal, xdir : tuple, optional
            Frame of the plane, as in :meth:`circle`.
        diameter : float or Expr, optional
            Instead of the radius.

        Returns
        -------
        Shape
            Sheet of one face.

        Raises
        ------
        ValueError
            If the radius is not positive.

        See Also
        --------
        circle, cylinder

        Examples
        --------
        >>> import structcad as sc
        >>> import math
        >>> d = sc.Model().disk(2.0)
        >>> len(d.faces), round(d.area / math.pi, 9)
        (1, 4.0)
        """
        return self.face(self.circle(_radius("disk", radius, diameter), center, normal, xdir))

    def slot(self, length, width, center=(0, 0, 0), normal=(0, 0, 1), xdir=None):
        """Plane sheet with two parallel sides and round ends.

        See :doc:`/sheet_metal_and_details`.

        Parameters
        ----------
        length : float or Expr
            Whole length with the round ends.
        width : float or Expr
            Distance of the sides, the diameter of the ends.
        center : (3,) sequence of float or Expr, default (0, 0, 0)
            Middle of the slot.
        normal : (3,) sequence of float or Expr, default (0, 0, 1)
            Normal of the sheet.
        xdir : (3,) sequence of float or Expr, optional
            Direction of the length.

        Returns
        -------
        Shape
            The sheet; extrude it for the tool of a cut.

        Raises
        ------
        ValueError
            If it is not longer than wide.

        See Also
        --------
        rect, disk, Shape.keyway

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(l=30.0)
        >>> plate = m.box(60, 30, 5) - m.slot(m["l"], 10, (30, 15, 0)).extrude(5)
        >>> print(round(60 * 30 - plate.volume / 5, 4), round(20 * 10 + 3.14159265 * 25, 4))
        278.5398 278.5398
        """
        if not _val(length) > _val(width):
            raise ValueError(f"slot(): the length {_val(length):.6g} must be larger than the width {_val(width):.6g}; use disk() for a circle")
        x, y, _ = _frame(normal, xdir)
        a, r = (length - width) / 2, width / 2
        at = lambda p, q: tuple(c + p * u + q * v for c, u, v in zip(center, x, y))
        s = self.face(self.wire(self.line(at(-a, -r), at(a, -r)), self.arc3(at(a, -r), at(a + r, 0.0), at(a, r)), self.line(at(a, r), at(-a, r)), self.arc3(at(-a, r), at(-a - r, 0.0), at(-a, -r))))
        return _sized(s, ("slot(): width", width), ("slot(): the length less the width", 2 * a))

    def involute_spline(self, size=None, center=(0, 0, 0), normal=(0, 0, 1), xdir=None, *, teeth=None, module=None, diameter=None, internal=False, allowance=0.0):
        r"""Cross-section of an involute spline of DIN 5480 or ISO 4156, of a shaft or of the hole in its hub.

        See :doc:`/sheet_metal_and_details`.

        Parameters
        ----------
        size : str, optional
            DIN 5480: ``"W30x2x14"`` for a shaft and ``"N30x2x14"`` for a hub, with the reference diameter, the module and the number of teeth. ISO 4156: ``"EXT 24z x 2.5m x 30P"`` and
            ``"INT 24z x 2.5m x 30P"``, with a flat root (30P) or a round one (30R, 37.5, 45).
        center : (3,) sequence of float or Expr, default (0, 0, 0)
            Point on the axis.
        normal : (3,) sequence of float or Expr, default (0, 0, 1)
            Direction of the axis.
        xdir : (3,) sequence of float or Expr, optional
            Direction from the axis to the middle of a tooth of the shaft, or of a gap of the hub.
        teeth, module, diameter : optional
            Instead of `size`: whole number, and two lengths that may be expressions, for the proportions of DIN 5480.
        internal : bool, default False
            Without `size`: the hole in a hub.
        allowance : float or Expr, default 0
            Clearance of the flanks on the pitch circle: the teeth of the shaft are thinner, or the gaps of the hub wider, by this length.

        Returns
        -------
        Shape
            Sheet with the tag ``"spline"``: extrude it to a shaft, or to the tool for a hub.

        Raises
        ------
        TypeError
            If neither a size nor all of teeth, module and diameter are given, or both.
        ValueError
            If the size is not known, DIN 5480 has another number of teeth for the diameter and the module, there are less than 6 teeth, or the allowance leaves no tooth or no room for the fillets.

        See Also
        --------
        slot, Shape.keyway

        Notes
        -----
        With the module :math:`m`, the number of teeth :math:`z`, the angle :math:`\\alpha`, the base circle :math:`r_b = \\frac{1}{2} m z \\cos\\alpha` and the thickness :math:`s` of the teeth on the pitch
        circle, half the angle of a tooth at the radius :math:`r` is

        .. math::

            \\theta(r) = \\frac{s}{m z} + \\mathrm{inv}\\,\\alpha - \\mathrm{inv}\\,\\arccos\\frac{r_b}{r} , \\qquad \\mathrm{inv}\\,x = \\tan x - x .

        DIN 5480 has :math:`\\alpha = 30°` and reaches the reference diameter :math:`d_B` by the shift :math:`x m = (d_B - m z - 1.1 m) / 2`, so :math:`s = m (\\pi / 2 + 2 x \\tan\\alpha)`. Shaft: from
        :math:`d_B - 2.2 m` to :math:`d_B - 0.2 m`; hub: from :math:`d_B - 2 m` to :math:`d_B`; fillets of :math:`0.16 m`. The root is that of a broach, :math:`0.55 m`
        below the pitch line; a hob leaves :math:`0.6 m`, a shaft :math:`0.1 m` smaller there. The shift is -0.05 to 0.45, and up to 0.88 for eleven sizes of the standard, as W50x0.8x60. ISO 4156 has no shift. The diameters are the nominal ones of its class H/h, and the
        minor diameter of the hub is the form diameter of the shaft and :math:`0.2 m`. The fillets are arcs, as those of the basic rack, not the curve that a hob leaves. Each flank is one polynomial of
        degree 9 in the angle of roll, within :math:`10^{-9} r_b` of the involute. Below the base circle it goes on as a line to the axis.

        Proportions of DIN 5480: manuals of eAssistant (chapter 16) and HEXAGON (info letter 187); the diameters agree with those in the catalogue of Maedler. All 697 sizes of an open table of the series (files.engineering.com) can be made, with its reference diameters less the parts of the module given above.
        ISO 4156: roymech.co.uk, and the open samples at iteh.ai: ISO 4156-1:2021 for the major diameters, ISO 4156:1981 for the minor ones, the form heights and the radii at the root. Tolerances, fits and tip chamfers are not included.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(b=30.0)
        >>> shaft = m.involute_spline("W30x2x14").extrude(m["b"])
        >>> hub = m.cylinder(25, m["b"]) - m.involute_spline("N30x2x14").extrude(m["b"])
        >>> tip = max(f.area for f in shaft.faces if f.type == "cylinder" and abs(sum(x * x for x in f.point[:2]) ** .5 - 14.8) < 1e-9)
        >>> len(hub.solids), tip > 0, m.involute_spline("W30x2x14").area < m.involute_spline("N30x2x14").area
        (1, True, True)
        """
        given = [x is not None for x in (teeth, module, diameter)]
        if (size is None) != all(given) or size is not None and (any(given) or internal):
            raise TypeError("involute_spline(): give a size, as 'W30x2x14', or teeth, module and diameter, with internal=True for a hub")
        return self._new("_involute_spline", size, tuple(center), tuple(normal), None if xdir is None else tuple(xdir), teeth, module, diameter, internal, allowance)

    def nurbs_face(self, control, degree=3, knots=(None, None), weights=None):
        r"""Make a B-spline or NURBS surface from control points.

        Parameters
        ----------
        control : list of list of tuple
            Control points; ``control[i][j]`` has the index ``i`` along u and ``j`` along v.
        degree : int or (int, int), optional
            Degrees along u and v, 3 by default. They are reduced to the number of points in the direction minus one.
        knots : (list, list), optional
            Clamped knots along u and v, as in :meth:`bspline`; None in the pair for the default. Uniform on 0 to 1 by default.
        weights : list of list, optional
            Positive weights in the layout of ``control``. All equal by default.

        Returns
        -------
        Shape
            Sheet of one face.

        Raises
        ------
        ValueError
            If the numbers of points, knots and weights do not fit, if a weight is not positive, if the knots are not sorted and
            clamped, if a number is not finite, or if the grid closes or ends in a single point.

        See Also
        --------
        bspline, loft

        Notes
        -----
        The surface is the tensor product

        .. math::

            S(u, v) = \frac{\sum_{ij} N_{i,p}(u)\, N_{j,q}(v)\, w_{ij} P_{ij}}{\sum_{ij} N_{i,p}(u)\, N_{j,q}(v)\, w_{ij}} .

        Examples
        --------
        >>> import structcad as sc
        >>> s = sc.Model().nurbs_face([[(i, j, 0) for j in range(4)] for i in range(4)])
        >>> print(round(s.area, 9))
        9.0
        """
        pu, pv = degree if _many(degree) else (degree, degree)
        ku, kv = knots
        nu, nv = len(control), len(control[0]) if len(control) else 0
        if nu < 2 or nv < 2 or any(len(r) != nv for r in control):
            raise ValueError("the control points must form a grid of at least 2 x 2: rows of equal length")
        if weights is not None and (len(weights) != nu or any(len(r) != nv for r in weights)):
            raise ValueError(f"the weights must form a grid of {nu} x {nv} like the control points")
        pu, pv = min(pu, nu - 1), min(pv, nv - 1)
        if min(pu, pv) < 1:
            raise ValueError("the degrees must be at least 1")

        def kn(p, n):
            return [0.0] * p + [i / (n - p) for i in range(n - p + 1)] + [1.0] * p
        w = [] if weights is None else [x for r in weights for x in r]
        return self._new("_nurbs", pu, pv, nu, nv, *(kn(p, n) if k is None else list(k) for k, p, n in ((ku, pu, nu), (kv, pv, nv))), [tuple(p) for r in control for p in r], w)

    def coons(self, *curves):
        """One face through 3 or 4 boundary curves (bilinearly blended Coons patch).

        See :doc:`/curves_fill`.

        Parameters
        ----------
        *curves : Shape
            Wires of one edge each, in their order around the patch, in any direction. With three curves the patch shrinks to
            a point between the second and the third.

        Returns
        -------
        Shape
            Sheet of one face. ``info["position"]`` is the largest distance between its sides and the curves (length).

        Raises
        ------
        ValueError
            If the curves are not a closed loop of 3 or 4 edges in order, or the surface would fold.

        See Also
        --------
        gordon : more curves inside
        fill : any number of sides, tangent to neighbours

        Notes
        -----
        With opposite sides C0(u), C1(u) and D0(v), D1(v) the patch is the sum of the two ruled surfaces between them minus the bilinear
        surface of the corners [1]_, all by the arc length of the sides. The result does not depend on how the curves are
        parametrised. Sides that are polynomials of the arc length (lines) are exact, others are interpolated with degree 9 to 1e-11 of the size.

        References
        ----------
        .. [1] G. Farin, Curves and Surfaces for CAGD, 5th ed., Morgan Kaufmann, 2002, chapter 22.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> s = m.coons(m.line((0, 0, 0), (1, 0, 0)), m.line((1, 0, 0), (1, 1, 1)), m.line((1, 1, 1), (0, 1, 0)), m.line((0, 1, 0), (0, 0, 0)))
        """
        return self._new("_coons", [self._one_edge(c, "a Coons patch") for c in curves])

    def gordon(self, us, vs):
        """One face through a net of curves that cross each other (Gordon surface).

        See :doc:`/curves_fill`.

        Parameters
        ----------
        us, vs : sequence of Shape
            Two families of at least 2 wires of one edge each, in order. Every curve of one family meets every curve of the other;
            the curves start and end on the first and last ones of the other family. Their directions do not matter.

        Returns
        -------
        Shape
            Sheet of one face. ``info`` has "position", the interpolation error along the curves, and "gap", the largest distance
            between two crossing curves (length).

        Raises
        ------
        ValueError
            If curves miss each other by more than 1e-6 of the size, cross in different orders, overhang, or the surface would fold.

        See Also
        --------
        coons, surface_through, loft

        Notes
        -----
        The surface is the sum of a loft through each family minus the surface through the crossing points [1]_. The lofts use splines of
        degree 3 (less for 2 or 3 curves). For the sum to contain the curves, the crossings have to have the same parameters on all curves of
        a family: each curve is run through by arc length with a smooth map that brings its crossings to even spacing.

        References
        ----------
        .. [1] L. Piegl, W. Tiller, The NURBS Book, 2nd ed., Springer, 1997, section 10.5.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> us = [m.spline([(x, y, 0.1 * x * y) for x in range(4)]) for y in range(3)]
        >>> vs = [m.spline([(x, y, 0.1 * x * y) for y in range(3)]) for x in range(4)]
        >>> s = m.gordon(us, vs)
        """
        return self._new("_gordon", [self._one_edge(c, "a net of curves") for c in us], [self._one_edge(c, "a net of curves") for c in vs])

    @staticmethod
    def _one_edge(c, what):
        n = len(_shapes(what, c)[0]._b.free_edges)
        if n != 1:
            raise ValueError(f"{what} needs wires of one edge each; one of them has {n} edges")
        return c

    def fill(self, boundary, support=None, continuity=None, points=()):
        r"""Smooth surface through a closed boundary.

        See :doc:`/curves_fill`.

        Parameters
        ----------
        boundary : Shape
            Closed wire, planar or not. It may have corners, but none that turns inwards, and at most 128 of them, or 8 with
            `continuity` 2.
        support : Shape, optional
            Sheet or solid whose faces the patch continues. Its edges must be those of the wire: take the wire from `Shape.outline`.
        continuity : int, optional
            0: the edges only; 1: tangent to the faces of `support`; 2: with their curvature too. Default: 1 with `support`, else 0.
        points : sequence of points, optional
            Up to 20 points inside the boundary that the surface has to pass through (length); for at most 11 corners, or 10 with
            `continuity` 1.

        Returns
        -------
        Shape
            Sheet of one face per edge, which meet at a point in the middle; the faces are tagged "fill". ``info`` has the achieved
            errors: "position" (length), "angle" (rad) and "curvature" (1/length) are the largest deviations along the boundary,
            "inner_angle" and "inner_curvature" those between the faces of the patch, "points" the largest distance to a given point.

        Raises
        ------
        ValueError
            If the wire is not closed, has too many corners or one that turns inwards, if the patch would fold, or if a point does
            not lie above the inside of the patch.

        See Also
        --------
        Shape.fill_hole : fill a hole of a sheet
        coons, gordon : one face from boundary curves
        face : planar boundary

        Notes
        -----
        In polar coordinates around its centre, with :math:`r = 1` at the boundary, the patch is

        .. math::

            S = F + H_0(r)\,(C - F) + H_1(r)\,(D - F_r) + H_2(r)\,(E - F_{rr}) .

        :math:`F` is a polynomial of degree 8 to 15 of two variables that minimises the bending energy
        :math:`\int |\nabla^2 F|^2 dA` (third derivatives for `continuity` 2) while it follows the boundary data closely, in the manner of
        thin plate splines [1]_. :math:`C` is the boundary, :math:`D` the derivative of :math:`F` across it turned into the tangent plane of
        the neighbour, :math:`E` the second derivative with the neighbour's normal curvature. The Hermite function :math:`H_i` has the i-th
        derivative one and the others zero at the boundary [2]_ and vanishes with :math:`r^3` at the centre, so the faces join there and
        along their common edges as smoothly as :math:`F`.

        The curves along the edges are interpolated with degree 9 to about 1e-11 of the size. The conditions are met along the
        whole boundary, up to that error, if the data at the corners agree. With more than 11 corners (10 with `continuity` 1)
        :math:`F` only comes close to them, and terms along the lines between the faces keep the patch tangent there; its curvature then jumps a little. They cannot at a corner where the neighbours have
        different normals or a different twist; the achieved errors tell. `continuity` 2 is approximate near corners.

        Edges enter by their arc length and the matrices depend on the number of edges and corners only. The control points are
        therefore expressions of the boundary, with exact derivatives.

        References
        ----------
        .. [1] J. Duchon, Splines minimizing rotation-invariant semi-norms in Sobolev spaces, Lecture Notes in Mathematics 571, Springer, 1977,
           pp. 85-100.
        .. [2] G. Farin, Curves and Surfaces for CAGD, 5th ed., Morgan Kaufmann, 2002, chapter 22.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> w = m.polyline([(0, 0, 0), (2, 0, 0.3), (2, 2, 0), (0, 2, 0.3)], closed=True)
        >>> s = m.fill(w, points=[(1, 1, 0.5)])
        """
        if continuity is None:
            continuity = 0 if support is None else 1
        if continuity and support is None:
            raise ValueError("continuity 1 or 2 needs the faces to continue (support)")
        return self._new("_fill", *_shapes("fill()", boundary), support, continuity, [tuple(p) for p in points])

    # -- files
    def read_step(self, path, units="mm"):
        """Read solids and sheets from a STEP file.

        Assemblies are read with their placements. Faces are tagged with the names of the products, their uses, the solids and the
        faces, and with ``"color=#rrggbb"`` and ``"layer=NAME"`` for colours and layers.

        See :doc:`/guide/07_import_export`.

        Parameters
        ----------
        path : str or path-like
            File in one of the application protocols AP203, AP214 or AP242.
        units : {"mm", "cm", "m", "um", "in", "ft"}, optional
            Unit of the model, ``"mm"`` by default. Lengths are converted to it from the unit of the file.

        Returns
        -------
        Shape
            Imported geometry. It has no parameters of its own, but can be moved, cut, etc. with parametric dimensions. Its ``info`` has, if the file has them,
            ``"pmi"``: dimensions, tolerances, datums, notes and materials as :class:`structcad.pmi.Pmi`; and ``"validation"``: volume, area and centroid that the file states (``"file"``), those of the shape
            (``"here"``) and the relative differences (``"error"``, that of the centroid divided by the diagonal of the box).

        Raises
        ------
        ValueError
            If the unit is unknown, or if the file cannot be read or contains unsupported curves, surfaces or topology.

        Warns
        -----
        UserWarning
            For content that was skipped or repaired, and if volume, area or centroid differ from those in the file by more than 1e-4.

        See Also
        --------
        structcad.step_in : The reader, and how the topology is made.
        read_iges
        Shape.export : Write a STEP file.

        Notes
        -----
        The surfaces and curves are kept as they are in the file, without approximation. Closed faces are cut into regular charts, and an edge that lies
        beside its faces is replaced by their intersection; :mod:`structcad.step_in` describes both.

        Examples
        --------
        >>> import structcad as sc
        >>> import tempfile, os
        >>> d = tempfile.TemporaryDirectory()
        >>> path = os.path.join(d.name, 'a.step')
        >>> _ = sc.Model().box(3, 2, 1).export(path)
        >>> s = sc.Model().read_step(path)
        >>> round(s.volume, 9), len(s.faces_with('zmax'))
        (6.0, 1)
        >>> d.cleanup()
        """
        from .step_in import read_step
        b = read_step(path, units)
        s, f = self._new("_import", b), b.source
        b.source = None                                                 # the recipe of the shape does not keep the text of the file
        for t in f.pmi.attach(s, f) if f.pmi else ():
            _warn(t)
        return s

    def read_iges(self, path, units="mm", tol=None):
        """Read solids and sheets from an IGES file.

        Trimmed surfaces, the usual content, are sewn where their edges meet. Closed shells become solids.

        See :doc:`/guide/07_import_export`.

        Parameters
        ----------
        path : str or path-like
            File in the fixed ASCII format.
        units : {"mm", "cm", "m", "um", "in", "ft"}, optional
            Unit of the model, ``"mm"`` by default. Lengths are converted to it from the unit of the file.
        tol : float, optional
            Largest distance between edges that are sewn, in the unit of the model. By default the smallest of :math:`10^{-7}` to
            :math:`10^{-4}` of the size that leaves the fewest open edges.

        Returns
        -------
        Shape
            Imported geometry, without parameters of its own.

        Raises
        ------
        ValueError
            If the file cannot be read, if the unit is unknown, or if the content is not supported.

        Warns
        -----
        UserWarning
            For content that was skipped or repaired.

        See Also
        --------
        structcad.iges_in : The reader, and how the faces are sewn.
        read_step

        Notes
        -----
        Files of trimmed surfaces do not say which faces are neighbours. This is found again from the positions of the outlines, within ``tol``;
        :mod:`structcad.iges_in` describes how. After that the import is the same as that of STEP files.

        Examples
        --------
        >>> import structcad as sc
        >>> import tempfile, os
        >>> d = tempfile.TemporaryDirectory()
        >>> path = os.path.join(d.name, 'a.igs')
        >>> _ = sc.Model().box(3, 2, 1).export(path)
        >>> s = sc.Model().read_iges(path)
        >>> round(s.volume, 9)
        6.0
        >>> d.cleanup()
        """
        from .iges_in import read_iges
        b = read_iges(path, units, tol)
        try:
            return self._new("_import", b)
        except (ValueError, RuntimeError) as e:
            raise ValueError("; ".join([str(e)] + b.notes)) from None if b.notes else e

    def read_stl(self, path, recognize=True, tol=None, join=None, angle=0.7, rest="triangles", rest_tol=None):
        """Read an STL file, text or binary, and turn its triangles into exact faces.

        See :doc:`/mesh_import`.

        Parameters
        ----------
        path : str or path-like
            File.
        recognize : bool, optional
            If True, the default, planes, cylinders, cones, spheres and tori are recognised. If False, every triangle becomes a plane face.
        tol, join : float, optional
            As for `from_triangles`.
        angle : float, optional
            As for `from_triangles`.
        rest : {"triangles", "spline"}, optional
            As for `from_triangles`.
        rest_tol : float, optional
            As for `from_triangles`.

        Returns
        -------
        Shape
            Solids, and sheets where the surface is open. ``info`` has "recognition" and "messages", see `from_triangles`. STL has no unit: the numbers are kept.

        Raises
        ------
        ValueError
            If the file is damaged or empty; the message gives the line or the numbers of bytes.

        Warns
        -----
        UserWarning
            For defects of the mesh, for what was changed, and for faces whose kind is not certain.

        See Also
        --------
        from_triangles : The method, its options and its limits.
        read_obj, read_gltf
        structcad.mesh_in.read_triangles : The triangles only.
        Shape.export : Write an STL file.

        Notes
        -----
        A file that begins with the word "solid" can be binary all the same; the length of the file decides. The names of the solids become tags.

        Examples
        --------
        >>> import structcad as sc
        >>> import tempfile, os
        >>> d = tempfile.TemporaryDirectory()
        >>> path = os.path.join(d.name, 'a.stl')
        >>> _ = sc.Model().box(3, 2, 1).export(path)
        >>> s = sc.Model().read_stl(path)
        >>> len(s.faces), round(s.volume, 6)
        (6, 6.0)
        >>> d.cleanup()
        """
        return self._mesh_file(path, (".stl",), {}, recognize, tol, join, angle, rest, rest_tol)

    def read_obj(self, path, recognize=True, tol=None, join=None, angle=0.7, rest="triangles", rest_tol=None):
        """Read a Wavefront OBJ file and turn its polygons into exact faces.

        See :doc:`/mesh_import`.

        Parameters
        ----------
        path : str or path-like
            File.
        recognize : bool, optional
            If True, the default, planes, cylinders, cones, spheres and tori are recognised. If False, every triangle becomes a plane face.
        tol, join : float, optional
            As for `from_triangles`.
        angle : float, optional
            As for `from_triangles`.
        rest : {"triangles", "spline"}, optional
            As for `from_triangles`.
        rest_tol : float, optional
            As for `from_triangles`.

        Returns
        -------
        Shape
            Solids, and sheets where the surface is open. ``info`` has "recognition" and "messages", see `from_triangles`. OBJ has no unit: the numbers are kept.

        Raises
        ------
        ValueError
            If the file is damaged or empty, or names a material file outside its folder.

        Warns
        -----
        UserWarning
            For defects of the mesh, for what was changed or ignored, and for faces whose kind is not certain.

        See Also
        --------
        from_triangles : The method, its options and its limits.
        read_stl, read_gltf

        Notes
        -----
        Names of objects, groups and materials become tags, and so do the diffuse colours of the material file (``"color=#rrggbb"``). A face gets the tags
        of the group with most of its triangles. Free-form curves and surfaces of the format are ignored.

        Examples
        --------
        >>> import structcad as sc
        >>> import tempfile, os
        >>> d = tempfile.TemporaryDirectory()
        >>> path = os.path.join(d.name, 'a.obj')
        >>> _ = sc.Model().box(3, 2, 1).export(path)
        >>> s = sc.Model().read_obj(path)
        >>> len(s.faces), round(s.volume, 6)
        (6, 6.0)
        >>> d.cleanup()
        """
        return self._mesh_file(path, (".obj",), {}, recognize, tol, join, angle, rest, rest_tol)

    def read_gltf(self, path, units="mm", up="y", recognize=True, tol=None, join=None, angle=0.7, rest="triangles", rest_tol=None):
        """Read a glTF 2.0 file (.glb or .gltf) and turn its triangles into exact faces.

        See :doc:`/mesh_import`.

        Parameters
        ----------
        path : str or path-like
            File. Data in other files are read if these are in the same folder or below it.
        units : {"mm", "cm", "m", "in", "ft", "um"}, optional
            Unit of the model, "mm" by default; glTF has metres.
        up : {"y", "z"}, optional
            "y", the default: the y axis of the file, which points upwards in glTF, becomes z. "z": no rotation.
        recognize : bool, optional
            If True, the default, planes, cylinders, cones, spheres and tori are recognised. If False, every triangle becomes a plane face.
        tol, join : float, optional
            As for `from_triangles`.
        angle : float, optional
            As for `from_triangles`.
        rest : {"triangles", "spline"}, optional
            As for `from_triangles`.
        rest_tol : float, optional
            As for `from_triangles`.

        Returns
        -------
        Shape
            Solids, and sheets where the surface is open. ``info`` has "recognition" and "messages", see `from_triangles`.

        Raises
        ------
        ValueError
            If the file is damaged or empty, refers to a file outside its folder or to an address, or needs an extension that is not supported.

        Warns
        -----
        UserWarning
            For defects of the mesh, for what was changed or ignored, and for faces whose kind is not certain.

        See Also
        --------
        from_triangles : The method, its options and its limits.
        read_stl, read_obj

        Notes
        -----
        All nodes of the scene are read with their placements. Names of nodes and materials and the base colours become tags; in files written by structCAD
        also the tags of the faces.

        Examples
        --------
        >>> import structcad as sc
        >>> import tempfile, os
        >>> d = tempfile.TemporaryDirectory()
        >>> path = os.path.join(d.name, 'a.glb')
        >>> _ = sc.Model().box(3, 2, 1).export(path)
        >>> s = sc.Model().read_gltf(path)
        >>> len(s.faces), round(s.volume, 6)
        (6, 6.0)
        >>> d.cleanup()
        """
        return self._mesh_file(path, (".glb", ".gltf"), dict(units=units, up=up), recognize, tol, join, angle, rest, rest_tol)

    def _mesh_file(self, path, kinds, kw, recognize, tol, join, *rest):
        from .mesh_in import read_triangles
        if not str(path).lower().endswith(kinds):
            raise ValueError(f"the name of the file must end with {' or '.join(kinds)}")
        return self._new("_triangles", read_triangles(path, join, **kw), recognize, tol, *rest)

    def from_triangles(self, nodes, triangles, tags=None, recognize=True, tol=None, join=None, angle=0.7, rest="triangles", rest_tol=None):
        r"""Turn a triangle mesh into a shape with exact surfaces.

        Regions of triangles on a plane, cylinder, cone, sphere or torus become one face each. Edges are the intersections of the surfaces, or their lines of
        contact where they are tangent, so the result is a normal shape for Booleans, fillets, meshes and export.

        See :doc:`/mesh_import`.

        Parameters
        ----------
        nodes : (n, 3) array
            Points, for example of a topology optimisation or of a finite element mesh.
        triangles : (m, 3) array of int
            Points of each triangle, counter-clockwise seen from outside.
        tags : sequence of str, optional
            One tag per triangle, "" for none. A face gets the tag that covers most of its area.
        recognize : bool, optional
            If True, the default, surfaces are recognised. If False, every triangle becomes a plane face.
        tol : float, optional
            Largest distance of a point from its surface: 4.5 times the standard deviation of normal noise, 3.2 times that of uniform noise. By default the smallest of :math:`10^{-6}` to
            :math:`10^{-3}` of the size at which surfaces are found.
        join : float, optional
            Points closer than this are joined first. Default: twice the rounding error of the coordinates.
        angle : float, optional
            Largest angle between neighbouring facets of a curved surface; 0.7 radians by default. Edges with larger angles are sharp.
        rest : {"triangles", "spline"}, optional
            What becomes of the triangles that lie on none of these surfaces: plane faces, or, for smooth regions with four sides, spline surfaces.
        rest_tol : float, optional
            Largest distance of the points from such a spline surface; default :math:`10^{-3}` of the size. Regions that miss it stay triangles.

        Returns
        -------
        Shape
            Solids, and sheets where the surface is open. ``info["recognition"]`` is a :class:`structcad.mesh_in.Recognition`: every face with its
            dimensions, their standard deviations and the doubts about it. ``info["messages"]`` lists all that was changed or uncertain.

        Raises
        ------
        ValueError
            If the arrays are not valid, or an option is unknown.

        Warns
        -----
        UserWarning
            For each entry of ``info["messages"]``.

        See Also
        --------
        read_stl, read_obj, read_gltf
        Shape.dimension : Give recognised dimensions the names of parameters.
        Shape.heal

        Notes
        -----
        *Regions.* Facets are plane groups of triangles. From a facet and its neighbours over the longest common sides, a plane, cylinder, cone, sphere and torus are
        estimated from the points and the normals; for the torus the normals are lines that meet the axis, which is a linear problem [1]_. The surface is then fitted
        by least squares of the true distances of the *points*, as in [2]_, and grows over all neighbours whose points lie within ``tol``. The surface that covers the largest area
        is kept, the simpler one if they are equal. The centres of the triangles are not used, because they lie beside the surface by the deflection of the mesh.

        *Noise.* If ``tol`` is much larger than the rounding of the points, the order of this search would decide the result. Its regions are then only proposals. Those that give the shortest
        description [4]_ stay: the smallest sum of

        .. math:: \frac{1}{2\sigma^2} \sum_{k=1}^{n} d_k^2 + p\,(6 + \ln n)

        over the surfaces, each with :math:`p` parameters and :math:`n` points at the distances :math:`d_k`, where :math:`\sigma` is estimated from the points. Regions are joined, exchanged for simpler
        ones or given up while the sum falls. A cone instead of a cylinder needs evidence of about 4.6 standard deviations.
        The two rings of points of a single band of facets on a cylinder or cone lie on a sphere as well: such a region is a cylinder or a cone.

        *Conditions.* Separate fits are not exactly tangent. The surfaces are changed as little as possible, measured with the inverse covariances :math:`C_i^{-1}` of the fits,

        .. math:: \min_q \tfrac12 \sum_i (q_i - \hat q_i)^T C_i^{-1} (q_i - \hat q_i) \quad\text{with}\quad \sum_i \lambda_i d_i(x, q_i) = 0,

        where :math:`d_i` are the distances of a point :math:`x` from the surfaces that meet there and :math:`\sum \lambda_i \nabla d_i = 0`. For two tangent surfaces this is the gap
        between them, for four planes at a corner the amount by which they miss a common point. Fitting under such conditions is described in [3]_.

        *Accuracy.* The covariances come from the residuals, and count the rounding of the coordinates as the smallest noise. They do not contain an error of the kind of the
        surface, which ``doubts`` is for: few facets, angles between facets that fit a prism as well, or neighbours that leave the surface slowly. They are those of the separate
        fits; the conditions make the dimensions more accurate than that.

        *Free surfaces.* With ``rest="spline"`` a smooth region with four sides gets a cubic spline surface. Its parameters come from the lengths of its four sides; the
        control points minimise the distances to the points plus a small bending energy, and the knots are refined until ``rest_tol`` is met. The distance that is
        left is in the entry of the face and in ``info["messages"]``.

        *Limits.* Exact points, as in a file of a CAD program: parts with deflections from 1/200 to 1/10000 of the size came back with volume and area right to about :math:`10^{-8}`,
        which is the rounding of an STL file. A curved surface needs several facets with angles below ``angle`` between them. Points with noise: it
        works while the standard deviation is below about 1/200 of the smallest radius, or 1/80 without corners where several blends meet. Above that small faces cannot be told from their
        neighbours, and a message says which faces are concerned. If the surfaces found do not close to a sound
        shape, the plane triangles are returned, with a message: read ``info["messages"]``.

        References
        ----------
        .. [1] H. Pottmann and T. Randrup, "Rotational and helical surface approximation for reverse engineering", *Computing* 60, 307-322, 1998. doi:10.1007/BF02684378
        .. [2] G. Lukacs, R. Martin and D. Marshall, "Faithful least-squares fitting of spheres, cylinders, cones and tori for reliable segmentation", *Computer
           Vision - ECCV'98*, LNCS 1406, 671-686, Springer, 1998. doi:10.1007/BFb0055697
        .. [3] P. Benko, G. Kos, T. Varady, L. Andor and R. Martin, "Constrained fitting in reverse engineering", *Computer Aided Geometric Design* 19(3), 173-205,
           2002. doi:10.1016/S0167-8396(01)00085-1
        .. [4] J. Rissanen, "Modeling by shortest data description", *Automatica* 14(5), 465-471, 1978. doi:10.1016/0005-1098(78)90005-5

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> F = (m.box(40, 30, 5) - m.cylinder(6, 5, origin=(15, 15, 0))).tessellate(0.1)
        >>> s = m.from_triangles(F.nodes, F.triangles)
        >>> s.info["recognition"].counts()
        {'plane': 6, 'cylinder': 1}
        >>> import math
        >>> abs(s.volume - (6000 - 180 * math.pi)) < 1e-6
        True
        """
        from .mesh_in import Triangles
        group = groups = None
        if tags is not None:
            names, group = _np.unique(_np.asarray(tags, str), return_inverse=True)
            groups = [[str(n)] if n else [] for n in names]
        s = self._new("_triangles", Triangles(nodes, triangles, group, groups, join), recognize, tol, angle, rest, rest_tol)
        if groups and (lost := {t for g in groups for t in g} - {t for f in s.faces for t in f.tags}):
            _warn(f"from_triangles(): no face has the tag{'s' if len(lost) > 1 else ''} {', '.join(map(repr, sorted(lost)))}: a face gets the tag that covers most of its area"
                  + ("; recognize=False keeps the triangles with their tags" if recognize else ""))
        return s

    def _triangles_(self, mesh, recognize, tol, angle, rest, rest_tol):
        from .mesh_in import build
        b, info = build(self._m, mesh, recognize, tol, angle, rest, rest_tol)
        for t in info["messages"]:
            _warn(t)
        return b, info

    def _import_(self, b):
        r, notes = _core.import_brep(self._m, b.packed(), b.tol)
        for n in b.notes + notes:
            _warn(n)
        return r

    # -- primitives
    def box(self, a, b, c, origin=None, *, center=None):
        """Make a box parallel to the axes.

        Its faces are tagged ``"xmin"``, ``"xmax"``, ``"ymin"``, ``"ymax"``, ``"zmin"`` and ``"zmax"``, each at that side of this box.

        See :doc:`/guide/03_geometry`.

        Parameters
        ----------
        a, b, c : float or Expr
            Lengths along x, y and z, positive. A parameter that becomes negative in :meth:`Shape.rebuild` extends the box to the other side of ``origin``.
        origin : tuple, optional
            First corner, the origin by default.
        center : tuple, optional
            Centre of the box, instead of `origin`.

        Returns
        -------
        Shape
            Solid.

        Raises
        ------
        ValueError
            If a length is not positive.

        Notes
        -----
        The faces also have the tags of an extrusion along z: ``"start"``, ``"end"`` and ``"side"``. With a negative length after a rebuild ``"end"`` lies below ``"start"``, but
        ``"zmin"`` is always the lowest face.

        The names belong to the box and not to the part that it becomes. They stay with its faces when it is moved, turned or joined with others, so in a union of
        a tall and a flat box two faces have the tag ``"zmax"``. A box that is cut away leaves its other tags on the walls, but not these names. The
        lowest faces of a part of any shape are given by a rule, for example ``lambda f: abs(f.centroid[2] - part.bbox[0][2]) < 1e-6``.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(L=4.0)
        >>> b = m.box(m['L'], 2, 1)
        >>> round(b.volume, 9), b.measure()['d_measure'].round(9)
        (8.0, array([2.]))
        """
        return _sized(self._new("_box", a, b, c, _corner("box", origin, center, ((a / 2, 0.0, 0.0), (0.0, b / 2, 0.0), (0.0, 0.0, c / 2)))), ("box(): a", a), ("box(): b", b), ("box(): c", c))

    def polyhedron(self, points, faces):
        """Solid with plane faces.

        See :doc:`/guide/03_geometry`.

        Parameters
        ----------
        points : (n, 3) sequence of float or Expr
            Corners.
        faces : sequence of sequences of int
            Corners of every face in order, counted from 0. The direction round a face does not matter.

        Returns
        -------
        Shape
            Solid.

        Raises
        ------
        ValueError
            If a face is not plane or two corners of an edge coincide.
        RuntimeError
            If the faces do not close.

        Notes
        -----
        A face must stay plane for all values of the parameters. This follows by itself for triangles.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(h=0.5)
        >>> p = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, m["h"])]
        >>> round(m.polyhedron(p, [[0, 1, 2], [0, 1, 3], [1, 2, 3], [2, 0, 3]]).volume, 6)
        0.083333
        """
        return self._new("_polyhedron", [tuple(p) for p in points], [list(f) for f in faces])

    def wedge(self, a, b, c, top=None, origin=(0, 0, 0)):
        r"""Box whose top face is smaller, larger or moved.

        See :doc:`/guide/03_geometry`.

        Parameters
        ----------
        a, b, c : float or Expr
            Lengths of the base along x and y, and the height along z.
        top : float, Expr or (xmin, xmax, ymin, ymax), optional
            Length of the top along x, with the full width `b`, or the limits of the top relative to `origin`. Equal limits
            give an edge or a point. Default: the edge x = 0.
        origin : (3,) sequence of float or Expr, default (0, 0, 0)
            Corner of the base.

        Returns
        -------
        Shape
            Solid with up to six plane faces.

        Raises
        ------
        ValueError
            If a length is not positive, limits are in the wrong order, or the top is an edge only for the current parameter
            values.

        Notes
        -----
        The sides of the section change linearly with the height, so the volume is that of a prismatoid,
        :math:`V = c\,(A_0 + 4 A_m + A_1)/6`, with the areas of the base, of the section at half the height and of the top. Whether the top
        is a face, an edge or a point is decided once, from the current values.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(a=1.0)
        >>> round(m.wedge(m["a"], 2, 3, top=0.2).volume, 6)
        3.6
        """
        return self._new("_wedge", a, b, c, tuple(top) if _many(top) else top, tuple(origin))

    def cylinder(self, radius=None, height=None, origin=None, axis=(0, 0, 1), xdir=None, *, diameter=None, center=None):
        """Make a cylinder.

        Its faces are tagged ``"start"``, ``"end"`` and ``"side"``.

        See :doc:`/guide/03_geometry`.

        Parameters
        ----------
        radius : float or Expr
            Radius, positive.
        height : float or Expr
            Height along ``axis``.
        origin : tuple, optional
            Centre of the first end, the origin by default.
        axis : tuple, optional
            Direction of the axis, of any length; z by default.
        xdir : tuple, optional
            Direction of the seam between the two halves of the side, as in :meth:`circle`.
        diameter : float or Expr, optional
            Instead of the radius.
        center : tuple, optional
            Point at half height on the axis, instead of `origin`.

        Returns
        -------
        Shape
            Solid.

        Raises
        ------
        TypeError
            If the radius or the height is missing, or an argument is given twice (radius and diameter, origin and center).
        ValueError
            If the radius is not positive or the height is zero.

        See Also
        --------
        cone, disk

        Notes
        -----
        The side consists of two faces that meet at the direction ``xdir`` and opposite to it, so that each has a regular chart. The solid is an extruded
        :meth:`disk` and is exact.

        Examples
        --------
        >>> import structcad as sc
        >>> import math
        >>> m = sc.Model(r=2.0)
        >>> c = m.cylinder(m['r'], 5)
        >>> round(c.volume / math.pi, 9), len(c.faces)
        (20.0, 4)
        """
        if height is None:
            raise TypeError("cylinder(): a height is needed")
        radius = _radius("cylinder", radius, diameter)
        origin = _corner("cylinder", origin, center, () if center is None else ([height / 2 * q for q in _unit(axis)],))
        return self._new("_frustum", origin, tuple(axis), xdir if xdir is None else tuple(xdir), radius, radius, height, False)

    def cone(self, r1=None, r2=None, height=None, origin=(0, 0, 0), axis=(0, 0, 1), xdir=None, *, diameters=None):
        """Make a cone or a frustum.

        All faces are tagged ``"side"``.

        See :doc:`/guide/03_geometry`.

        Parameters
        ----------
        r1, r2 : float or Expr
            Radii at the start and at the end. A radius equal to the number 0 gives the apex.
        height : float or Expr
            Height along ``axis``.
        origin, axis, xdir : tuple, optional
            Centre of the first end, direction of the axis, and direction of the seam, as in :meth:`cylinder`.
        diameters : (float or Expr, float or Expr), optional
            Instead of `r1` and `r2`.

        Returns
        -------
        Shape
            Solid.

        Raises
        ------
        TypeError
            If the radii or the height are missing, or radii and diameters are given.
        ValueError
            If both radii are zero.

        See Also
        --------
        cylinder, revolve

        Notes
        -----
        The solid is the revolved half section. Whether an end is an apex is decided once, from the current value of the radius.

        Examples
        --------
        >>> import structcad as sc
        >>> print(round(sc.Model().cone(1, 0, 3).volume, 6))
        3.141593
        """
        if (diameters is None) == (r1 is None and r2 is None) or height is None or diameters is None and (r1 is None or r2 is None):
            raise TypeError("cone(): the radii r1 and r2 or the two diameters are needed, and a height")
        if diameters is not None:
            r1, r2 = (d / 2 for d in diameters)
        z1, z2 = _val(r1) == 0, _val(r2) == 0
        if z1 and z2:
            raise ValueError("both radii are zero")
        for z, r in ((z1, r1), (z2, r2)):
            if z and isinstance(r, Expr) and _np.any(_core.expr_gradient(self._m, [r])[1]):
                _warn("a radius of the cone is a parameter that is zero now: the tip becomes a face as soon as it grows, so derivatives with respect to it are not valid; "
                               "use the number 0 for a cone with a tip", DegenerateTopologyWarning)
        return self._new("_frustum", tuple(origin), tuple(axis), xdir if xdir is None else tuple(xdir), r1, r2, height, True)

    def sphere(self, radius=None, center=(0, 0, 0), *, diameter=None):
        r"""Make a sphere.

        Its faces are tagged ``"sphere"``.

        See :doc:`/guide/03_geometry`.

        Parameters
        ----------
        radius : float or Expr
            Radius, positive.
        center : tuple, optional
            Centre, the origin by default.
        diameter : float or Expr, optional
            Instead of the radius.

        Returns
        -------
        Shape
            Solid.

        Raises
        ------
        ValueError
            If the radius is not positive.

        Notes
        -----
        The surface is two hemispheres, one for each side of the plane z = const through the centre. Each has the stereographic chart

        .. math::

            S(u, v) = c + \frac{r}{1 + q}\,(2u,\; 2v,\; \pm(1 - q)), \qquad q = u^2 + v^2 \le 1,

        which is regular everywhere, also at the poles, where longitude and latitude are not.

        Examples
        --------
        >>> import structcad as sc
        >>> import math
        >>> round(sc.Model().sphere(3.0).volume / math.pi, 9)
        36.0
        """
        return self._new("_sphere", tuple(center), _radius("sphere", radius, diameter))

    def torus(self, R, r, center=(0, 0, 0), axis=(0, 0, 1), xdir=None):
        r"""Make a torus.

        All faces are tagged ``"side"``.

        See :doc:`/guide/03_geometry`.

        Parameters
        ----------
        R : float or Expr
            Radius of the centre line; larger than ``r``.
        r : float or Expr
            Radius of the section, positive.
        center : tuple, optional
            Centre, the origin by default.
        axis : tuple, optional
            Direction of the axis, z by default.
        xdir : tuple, optional
            Direction of the seam section, as in :meth:`circle`.

        Returns
        -------
        Shape
            Solid.

        Raises
        ------
        ValueError
            If ``r`` is not positive.

        Notes
        -----
        The solid is a revolved disk. Its surface is four faces: two halves around the axis, each divided along the section as the circle is.

        Examples
        --------
        The volume is :math:`2 \pi^2 R r^2`:

        >>> import structcad as sc
        >>> print(round(sc.Model().torus(2, 0.5).volume, 6))
        9.869604
        """
        if not 0 < _val(r) < _val(R):
            raise ValueError(f"the radius of the tube of a torus must be positive and smaller than the one of its centre line, here r = {_val(r):.6g} and R = {_val(R):.6g}")
        return _sized(self._new("_torus", tuple(center), tuple(axis), xdir if xdir is None else tuple(xdir), R, r), ("torus(): r", r), ("torus(): R less r", R - r))

    # -- features
    def extrude(self, shape, vector):
        """Extrude a sheet to a solid, or a wire to a sheet.

        New faces are tagged ``"start"`` (the section), ``"end"`` and ``"side"``.

        See :doc:`/sweeps_lofts_features`.

        Parameters
        ----------
        shape : Shape
            Sheet or wire.
        vector : float, Expr or tuple
            Vector, or a length along the global z axis.

        Returns
        -------
        Shape
            Extruded shape.

        Raises
        ------
        ValueError
            If the vector is zero or lies in the plane of a face, or if the shape is a solid.

        See Also
        --------
        revolve, sweep, loft

        Notes
        -----
        Lines give planes, circles that are extruded along their axis give cylinders, and all other curves give exact ruled spline
        surfaces.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> print(round(m.rect(2, 1).extrude(3).volume, 9))
        6.0
        """
        if not _many(vector):
            vector = (0.0, 0.0, vector)
        return self._new("_extrude", *_shapes("extrude()", shape), tuple(vector))

    def revolve(self, shape, angle=None, axis=(0, 0, 1), origin=(0, 0, 0)):
        r"""Revolve a sheet to a solid, or a wire to a sheet.

        The new faces are tagged ``"side"``; for a part of a turn the ends are tagged ``"start"`` and ``"end"``.

        See :doc:`/sweeps_lofts_features`.

        Parameters
        ----------
        shape : Shape
            Sheet or wire. It may touch the axis but not cross it.
        angle : float or Expr, optional
            Angle in radians, below a full turn. A full turn by default.
        axis : tuple, optional
            Direction of the axis, z by default.
        origin : tuple, optional
            Point on the axis, the origin by default.

        Returns
        -------
        Shape
            Revolved shape.

        Raises
        ------
        ValueError
            If the angle is a full turn or more, if the shape is a solid, or if a face lies on both sides of the axis.

        See Also
        --------
        extrude, sweep

        Notes
        -----
        Lines give planes, cylinders and cones, and circles in a plane through the axis give spheres and tori. Other curves give
        rational spline surfaces, which are exact as well, and so do circles that touch the axis; they get a vertex there.

        The direction in which a line is drawn does not change the side of the normals. Sheets that are revolved one by one and joined can disagree: turn them with :meth:`Shape.orient`.

        Examples
        --------
        Pappus's theorem gives :math:`2 \pi \cdot 1.5` for a unit square whose centroid has this distance from the axis:

        >>> import structcad as sc
        >>> m = sc.Model()
        >>> s = m.rect(1, 1, origin=(1, 0, 0), normal=(0, -1, 0)).revolve()
        >>> print(round(s.volume, 6))
        9.424778
        """
        return self._new("_revolve", *_shapes("revolve()", shape), tuple(origin), tuple(axis), 0.0 if angle is None else angle, angle is None)

    def loft(self, sections, ruled=False, solid=True, closed=False, tangents=None, spine=None):
        """Surface or solid through a sequence of sections.

        See :doc:`/sweeps_lofts_features`.

        Parameters
        ----------
        sections : sequence of Shape
            Wires or faces, at least two. Faces may have holes, the same number in every section. The first and the last
            section may be a point, or a single edge if the others are closed.
        ruled : bool, default False
            True joins neighbouring sections by straight lines, False by one smooth surface.
        solid : bool, default True
            Close the ends of closed sections with planar faces.
        closed : bool, default False
            Continue from the last section to the first one.
        tangents : (start, end), optional
            Slopes at the two ends of a smooth, open loft. Each is

            - None: free;
            - a vector: derivative of the surface with respect to v, which runs from 0 to 1 from the first to the last section;
            - "normal" or ("normal", k): perpendicular to the section, with k times the mean length of the loft;
            - a Shape or (Shape, k): tangent to the faces of that shape that meet the section.
        spine : Shape, optional
            Wire along which the sections are carried, as by `sweep` with several sections.

        Returns
        -------
        Shape
            Solid, or sheet if `solid` is False or the sections are open.

        Raises
        ------
        ValueError
            If the sections do not correspond (numbers of holes, open and closed, a point between others), coincide, or have no
            common slope at a corner.

        Warns
        -----
        UserWarning
            If the faces of the loft run through each other, with the place.

        See Also
        --------
        Model.sweep, Shape.until

        Notes
        -----
        Sections with equal numbers of edges are joined edge by edge, from the first point of each. If the numbers
        differ, every section is divided at the fractions of its length where the others have corners, starting at the
        corner nearest in direction to the first corner of the section before. A section that runs the other way round is reversed.
        A full circle has no first point of its own and starts opposite to its neighbour.

        Closed splines consist of two edges, so the loft through them has two joints. There its faces have common tangent planes: the second
        edge of every section starts at the same share of the length of its chords as in the first section, which can lie between two points. The
        same holds for lofts between closed splines and circles or ellipses.

        Across the sections the surface is a cubic spline [1]_, C2 at the sections. Its parameters follow the mean distance of
        corresponding points and are part of the derivatives. The end slopes are free, given, or periodic for a closed loft.
        Tangency to a face means that the slope lies in its tangent plane, perpendicular to the edge; at a corner of two faces it
        lies in both. In between it is interpolated to 1e-10 of its length along curved edges, exactly for straight edges
        of planes.

        References
        ----------
        .. [1] L. Piegl, W. Tiller, The NURBS Book, 2nd ed., Springer, 1997, Sections 9.2 and 10.3.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(a=0.7)
        >>> cone = m.loft([m.disk(m["a"]), m.point((0.5, 0, 3))])
        >>> round(cone.volume, 6)
        1.53938
        """
        if spine is not None:
            if ruled or closed or tangents:
                raise ValueError("a loft along a spine cannot be combined with ruled, closed or tangents")
            return self.sweep(list(sections), spine)

        def end(t):
            if t is None:
                return ("free",)
            if isinstance(t, str) or (_many(t) and len(t) == 2 and isinstance(t[0], str)):
                t = (t, 1.0) if isinstance(t, str) else t
                if t[0] != "normal":
                    raise ValueError("an end of a loft can be None, a vector, 'normal' or a shape")
                return ("normal", t[1])
            if isinstance(t, Shape) or (_many(t) and len(t) == 2):
                t = (t, 1.0) if isinstance(t, Shape) else t
                return ("faces", *_shapes("the end of a loft", t[0]), t[1])
            return ("vector", tuple(t))
        if tangents is not None and len(tangents) not in (0, 2):
            raise ValueError(f"tangents must be a pair (first section, last section), not {len(tangents)} items; None leaves an end free")
        kw = {} if not closed and tangents is None else dict(closed=closed, ends=[end(t) for t in tangents or ()])
        return self._new("_loft", list(_shapes("loft()", *sections)), ruled, solid, **kw)

    def sweep(self, section, path, frame="minimal", guide=None, contact=False, match="plane", twist=None, scale=None, corners="miter", bend=None, at=None):
        """Move a section along a path.

        See :doc:`/sweeps_lofts_features`.

        Parameters
        ----------
        section : Shape, sequence of Shape, float or Expr, or (float, float)
            Face, for a solid, or wire, for a sheet. Several sections are blended along the path; each stands where its plane
            meets the path. A number is the radius of a round bar and a pair ``(outer, inner)`` the radii of a tube, centred on the
            start of the path and perpendicular to it.
        path : Shape
            Wire of lines, arcs and splines, open or closed. It starts at the section. A section that is not perpendicular to it is
            moved as it stands: the bar is then thinner than the section.
        frame : {"minimal", "frenet", "fixed"} or (3,) sequence, default "minimal"
            How the section turns with the path: without rotation about the tangent; with the curvature vector; not at all;
            or with the given direction staying upright, which keeps it in the plane of the section.
        guide : Shape, optional
            Wire towards which the section keeps its direction. It defines the frame.
        contact : bool, default False
            Scale the section so that the point next to the guide stays on it.
        match : {"plane", "length"}, default "plane"
            Point of the guide that belongs to a place on the path: in the plane of the section, or at the same fraction of the
            length.
        twist : float, Expr, sequence of (place, angle) or "close", optional
            Angle in radians by which the section turns about the tangent (right-handed) over the whole path, or a law. "close"
            distributes the angle that is missing when a closed path in space returns to its start.
        scale : float, Expr or sequence of (place, factor), optional
            Factor of the section at the end, or a law.
        corners : {"miter", "round"}, default "miter"
            Kinks of the path: both parts extended until they meet, or the outer side revolved about the kink.
        bend : float or Expr, optional
            Replace the kinks of the path between straight parts by arcs of this radius.
        at : sequence of float or Expr, optional
            Places of several sections, needed when their planes do not define them.

        Returns
        -------
        Shape
            Solid or sheet, with the tags "start" and "end" on the end faces of an open path.

        Raises
        ------
        ValueError
            If the path bends more tightly than the section allows, a part is shorter than a mitre needs, the body crosses itself, the
            frame does not exist (Frenet at an inflection, upright direction along the path), a closed path does not return to the
            start without `twist`, or the walls of a kink do not meet.

        See Also
        --------
        Model.loft, Shape.extrude, Shape.revolve

        Notes
        -----
        Places are fractions of the length of the path, from 0 to 1. A law is the polynomial spline (up to cubic) through its points, so
        three points give a parabola.

        Straight parts and circular arcs with a constant section are extrusions and revolutions. All others are interpolated by
        Bezier pieces of degree 9 through ten sections; a piece is halved until the error between the sections is below 1e-11
        of the length. The minimal frame is integrated by double reflections [1]_; its rotation
        was within 1e-8 rad of the solution of the differential equation in the cases checked.

        At a kink each point of the section follows both parts. In a plane these paths meet and the mitre is their locus: the
        bisecting plane between lines, a curved cut next to an arc or a spline. In space they pass each other;
        then the walls are intersected, which needs a section without corners. Laws of twist and scale stand still close to a kink so that
        the parts meet. Rounded corners are exact revolutions.

        The volume of a sweep perpendicular to the path is the area times the length of the path of the centroid of the section
        (Pappus) if the centroid is on the path, whatever the twist.

        References
        ----------
        .. [1] W. Wang, B. Juettler, D. Zheng, Y. Liu, Computation of rotation minimizing frames, ACM Transactions on Graphics
           27(1), 1-18, 2008. doi:10.1145/1330511.1330513

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=0.1)
        >>> path = m.polyline([(0, 0, 0), (1, 0, 0), (1, 1, 0)])
        >>> s = m.sweep(m.disk(m["r"], normal=(1, 0, 0)), path)
        >>> round(s.volume, 6)
        0.062832

        The same with the radius only, and a tube:

        >>> print(round(m.sweep(m["r"], path).volume, 6), round(m.sweep((m["r"], 0.08), path).volume, 6))
        0.062832 0.022619
        """
        o = {}
        radii = tuple(section) if _many(section) else (section,)
        if len(radii) < 3 and not any(isinstance(r, Shape) for r in radii):
            section = None
        elif _many(section):
            section, more = section[0], list(section[1:])
            if more:
                o["more"] = more
        if guide is not None:
            if frame != "minimal":
                raise ValueError("a guide defines the frame: leave frame out")
            if match not in ("plane", "length"):
                raise ValueError("match must be 'plane' or 'length'")
            o.update(frame="guide", guide=guide, contact=bool(contact), bylength=match == "length")
        elif contact:
            raise ValueError("contact needs a guide")
        elif _many(frame):
            o.update(frame="upright", up=tuple(frame))
        elif frame not in ("minimal", "frenet", "fixed"):
            raise ValueError("frame must be 'minimal', 'frenet', 'fixed' or the upright direction (x, y, z)")
        elif frame != "minimal":
            o["frame"] = frame
        if isinstance(twist, str):
            if twist != "close":
                raise ValueError("twist must be an angle, a list of (place, angle) or 'close'")
            o["close"] = True
        elif twist is not None:
            o["twist"] = _pairs(twist, "twist") if _many(twist) else [(0.0, 0.0), (1.0, twist)]
        if scale is not None:
            o["scale"] = _pairs(scale, "scale") if _many(scale) else [(0.0, 1.0), (1.0, scale)]
        if corners not in ("miter", "round"):
            raise ValueError("corners must be 'miter' or 'round'")
        if corners == "round":
            o["round"] = True
        if bend is not None:
            o["bend"] = bend
        if at is not None:
            if "more" not in o or len(at) != len(o["more"]) + 1:
                raise ValueError("at needs one place on the path (0 to 1) for each of several sections")
            o["at"] = list(at)
        if section is None:
            return self._new("_bar", radii, *_shapes("sweep()", path), **o)
        return self._new("_sweep", *_shapes("sweep()", section, path), **o)

    def fuse(self, *shapes):
        """Union of many shapes.

        See :doc:`/guide/05_booleans`.

        Parameters
        ----------
        *shapes : Shape
            Shapes of this model, at least one, or one list of them. Shapes whose bounding boxes are apart are joined together.

        Returns
        -------
        Shape
            Union.

        Raises
        ------
        ValueError
            If there are no shapes.

        See Also
        --------
        Shape.fuse : The algorithm.

        Notes
        -----
        The first shape is joined with groups of the others. Every shape goes to the first group in which no bounding box meets its own, so shapes that are apart cost
        one operation together. The number of operations is the number of groups, which is one for separate bodies.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> s = m.fuse([m.box(1, 1, 1, origin=(k, 0, 0)) for k in range(4)])
        >>> len(s.solids), round(s.volume, 9)
        (1, 4.0)
        """
        if not len(shapes):
            raise ValueError("no shapes given")
        return shapes[0].fuse(*shapes[1:]) if len(shapes) > 1 else shapes[0]

    def collect(self, *shapes):
        """One shape from several, side by side and not joined.

        See :doc:`/guide/05_booleans`.

        Parameters
        ----------
        *shapes : Shape
            Shapes of this model, at least one, or one list of them.

        Returns
        -------
        Shape
            All bodies of the shapes. The weld seams of the shapes, ``info["welds"]``, are listed together. :meth:`fragment` joins shapes with each other, and not the parts of one collected
            shape: give it the parts themselves.

        Raises
        ------
        ValueError
            If there are no shapes.

        See Also
        --------
        Shape.heal : Sew the parts.
        fuse, fragment

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> len(m.collect([m.box(1, 1, 1), m.box(1, 1, 1, origin=(3, 0, 0))]).solids)
        2
        """
        if not len(shapes):
            raise ValueError("no shapes given")
        return self._new("_collect", list(_shapes("collect()", *shapes)))

    def clearance(self, parts, minimum=0.0):
        """Pairs of parts of an assembly that are closer than a given distance.

        See :doc:`/distance`.

        Parameters
        ----------
        parts : sequence of Shape
            The parts, all of this model.
        minimum : float, default 0
            Pairs closer than this are listed. With 0 these are the pairs that touch or overlap.

        Returns
        -------
        list of Clearance
            Named tuples (`i`, `j`, `state`, `distance`) with i < j; state is "overlap", "touch" or "near", `distance` a Distance.

        Raises
        ------
        ValueError
            If the minimum is negative or the parts belong to different models.

        See Also
        --------
        Shape.distance, Shape.interferes

        Notes
        -----
        The boxes of the parts sort out most pairs; for the others the search of `Shape.distance` stops as soon as the minimum is proven.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> [(c.i, c.j, c.state) for c in m.clearance([m.box(1, 1, 1, origin=(x, 0, 0)) for x in (0, 1, 2.1, 5)], 0.2)]
        [(0, 1, 'touch'), (1, 2, 'near')]
        """
        from .near import clearance
        return clearance(list(parts), minimum)

    def fragment(self, *shapes):
        """Non-manifold union of many shapes.

        See :doc:`/guide/05_booleans`.

        Parameters
        ----------
        *shapes : Shape
            Shapes of this model, at least one, or one list of them. Shapes whose bounding boxes are apart are joined together. Every shape is taken as it is: parts that
            :meth:`collect` has put into one shape get nothing in common with each other.

        Returns
        -------
        Shape
            All pieces, with shared faces, edges and vertices.

        Raises
        ------
        ValueError
            If there are no shapes.

        See Also
        --------
        Shape.fragment : What is kept.

        Notes
        -----
        The shapes are put into groups as in :meth:`fuse`, and the result is divided by one group after the other. Free points are
        kept: one that lies on a face or an edge becomes a vertex there.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> s = m.fragment([m.box(1, 1, 1), m.box(1, 1, 1, origin=(1, 0, 0))])
        >>> len(s.solids), len(s.faces)
        (2, 11)
        """
        if not len(shapes):
            raise ValueError("no shapes given")
        return shapes[0].fragment(*shapes[1:]) if len(shapes) > 1 else shapes[0]

    def cells(self, shapes, materials=None):
        """Parts of the space that overlapping or touching shapes make, and a choice of them by material.

        See :doc:`/guide/05_booleans`.

        Parameters
        ----------
        shapes : list of Shape
            Shapes with solids, at least one. A shape is meant as a whole; to tell its solids apart, pass its `solids`.
        materials : dict, optional
            ``{name: rule}``. A rule is a pair (inside, outside), or a list of such pairs: the material fills all parts that lie in every shape of `inside` and in no
            shape of `outside`. Both are numbers of shapes in `shapes`, one or a sequence. A part goes to the first material with a rule for it, and parts without
            one are left out. Default: all parts are kept, each as a solid.

        Returns
        -------
        Shape
            Solids that share the faces between them. Parts of the same material that share a face are one solid. In its dictionary `info`, ``"inside"`` has for each
            solid the numbers of the shapes that contain it or a part of it, and ``"materials"`` the name of its material (only with `materials`).

        Raises
        ------
        ValueError
            If a shape has no solids, if a rule names a shape that is not there, or if a rule has no shape inside.
        RuntimeError
            If the result could not be put together.

        See Also
        --------
        fragment, Shape.fuse

        Notes
        -----
        The shapes are divided as by :meth:`fragment`. The division itself says which shapes contain a part, no point is tested for it. The solids follow the order of
        the materials. Sheets, wires and points of the shapes are not used.

        Examples
        --------
        A steel plate and a rubber boss that reaches into it, with one hole through both:

        >>> import structcad as sc
        >>> m = sc.Model()
        >>> plate, boss = m.box(4, 4, 1), m.box(2, 2, 2, origin=(1, 1, 0.5))
        >>> drill = m.box(1, 1, 5, origin=(1.5, 1.5, -1))
        >>> part = m.cells([plate, boss, drill], {"steel": (0, 2), "rubber": (1, (0, 2))})
        >>> [(name, round(s.volume, 9)) for name, s in zip(part.info["materials"], part.solids)]
        [('steel', 15.0), ('rubber', 4.5)]
        """
        shapes = list(_shapes("cells()", *shapes))
        if not shapes:
            raise ValueError("no shapes given")
        for i, s in enumerate(shapes):
            if not s._b.n_solids:
                raise ValueError(f"cells(): shape {i} has no solids")
        return self._new("_cells", shapes, None if materials is None else _materials(materials, len(shapes)))

    # -- implementation of the recorded operations
    def _point_(self, p): return self._m.point(p)
    def _polyline_(self, p, c): return self._m.polyline(p, c)
    def _circle_(self, c, x, y, r): return self._m.circle(c, x, y, r)
    def _ellipse_(self, c, x, y, a, b): return self._m.ellipse(c, x, y, a, b)
    def _arc_(self, c, x, y, r, a, b): return self._m.circ_arc(c, x, y, r, a, b)
    def _ellipse_arc_(self, c, x, y, a, b, t0, t1, polar):
        if polar:                                                       # written as the angle plus a small correction, which has no jump at +-pi
            t0, t1 = (t + atan2((a - b) * sin(t) * cos(t), b * cos(t) ** 2 + a * sin(t) ** 2) for t in (t0, t1))
        return self._m.arc(c, x, y, a, b, t0, t1)

    def _sheet_(self, s, faces):
        side, f = {q.index: q._side for q in s.faces}, [q.index for q in s.faces] if faces is None else self._faces(s, faces)
        if not f:
            raise ValueError("sheet: the shape has no faces")
        return _core.Body.of([_core.turned_face(self._m, i) if side[i] < 0 else i for i in f], [], [])

    def _arc3_(self, a, b, c):
        u, v = _vsub(b, a), _vsub(c, a)
        s = max(abs(_val(q)) for q in (*u, *v))
        if not 0 < s < _math.inf:
            raise ValueError("the three points coincide" if s == 0 else "a coordinate is not finite")
        u, v = (tuple(q / s for q in w) for w in (u, v))                # free of the unit, so that no power under- or overflows
        n = _cross(u, v)
        nn, uu, vv = _dot(n, n), _dot(u, u), _dot(v, v)
        if not _val(nn) > 1e-18 * _val(uu) * _val(vv):                  # sine of the angle between the chords
            raise ValueError("the three points are collinear, or two of them coincide")
        w = tuple((vv * p + uu * q) / (2 * nn) for p, q in zip(_cross(n, u), _cross(v, n)))
        x = _unit(tuple(-q for q in w))
        y = _cross(_unit(n), x)
        d = _vsub(v, w)
        C, S = _dot(d, x), _dot(d, y)
        t = _math.atan2(_val(S), _val(C)) % (2 * _math.pi)              # the branch is fixed here; the rest is an angle near zero
        ct, st = _math.cos(t), _math.sin(t)
        return self._m.circ_arc(tuple(p + s * q for p, q in zip(a, w)), x, y, s * sqrt(_dot(w, w)), 0.0, t + atan2(S * ct - C * st, C * ct + S * st))

    def _spline_(self, p, c, d0=None, d1=None): return self._m.spline(p, c, d0, d1)
    def _bspline_(self, p, d, k, w): return self._m.bspline(p, d, k, w)
    def _parabola_(self, o, x, y, f, a, b): return _core.parabola(self._m, o, x, y, f, a, b)
    def _hyperbola_(self, *a): return _core.hyperbola(self._m, *a)

    def _helix_(self, *a):
        b, e = _core.helix(self._m, *a)
        return b, dict(error=e)

    def _approx_(self, *a):
        b, e, n = _core.approx(self._m, *a)
        return b, dict(error=e, n_control=n)

    def _approx_surf_(self, *a):
        b, e, nu, nv = _core.approx_surf(self._m, *a)
        return b, dict(error=e, n_control=(nu, nv))

    def _wire_(self, parts):
        if any(p.dim != 1 for p in parts):
            raise ValueError("wire() joins curves: one of the shapes has " + next(("no edges" if not p.dim else "faces") for p in parts if p.dim != 1))
        b = self._m.wire([p._b for p in parts], 1e-7 * max(_np.linalg.norm(p.bbox[1] - p.bbox[0]) for p in parts))
        first, *rest = ([v.point for i in q for v in Edge(self, i).vertices] for q in Shape(self, b)._parts())
        if rest:
            d, p = min((_math.dist(p, q), p) for p in first for r in rest for q in r)
            raise ValueError("the curves do not meet: there is a gap of %.6g at (%.6g, %.6g, %.6g)" % (d, *p))
        return b
    def _face_(self, w):
        try:
            return self._m.face([q._b for q in w])
        except ValueError as e:
            if str(e) != "wire is not closed":
                raise
        return self._m.face([self._closed(q) for q in w])

    def _closed(self, s):
        """The body of a wire, with both ends joined if they coincide; else the message tells how far they are apart."""
        ends = {}
        for e in s.edges:
            for v in e.vertices:
                ends.setdefault(v.index, []).append(v.point)
        loose = [p[0] for p in ends.values() if len(p) == 1]
        if len(loose) == 2:
            d = _math.dist(*loose)
            if d > 1e-7 * _np.linalg.norm(s.bbox[1] - s.bbox[0]):
                raise ValueError("wire is not closed: its ends (%.6g, %.6g, %.6g) and (%.6g, %.6g, %.6g) are %.6g apart" % (*loose[0], *loose[1], d))
            return self._m.wire([s._b], 1.000001 * d + 1e-300)
        return s._b

    def _loop_(self, s, k):
        return _core.Body.of([], s._parts()[k], [])

    def _offset_wire_(self, s, d, joint, n, whole=False):
        b, k, error = _core.offset_wire(self._m, s._b, d, joint, n, whole)
        return b, dict(loops=k, error=error)

    def _corners_(self, s, rule, a, b, chamfer):
        if rule is None or callable(rule):
            sel = [v for v in s.vertices if rule is None or rule(v)]
        else:
            sel = _listed(s, rule, Vertex)
        return _core.corners(self._m, s._b, [v.index for v in sel], a, b, chamfer)

    def _ends_(self, s, a, b, natural):
        if a is None and b is None:
            raise ValueError("give a length or a wire for at least one end")
        a, b = (q._b if isinstance(q, Shape) else q for q in (a, b))
        return _core.trim(self._m, self._m.opened(s._b), a, b) if natural is None else _core.extend(self._m, s._b, a, b, natural)

    def _between_(self, s, a, b):
        from .stations import _Root, _Wire
        def place(q):                                                   # a station of this wire is known by its length, another one by its point
            if not isinstance(q, Station):
                return q
            own = q._root.source
            return q.distance if isinstance(own, _Wire) and own.shape is s and own.rule is None else tuple(q.point)
        a, b = place(a), place(b)
        try:
            r = _Root(_Wire(s, None), ((0.0, 1.0), a, b, None, None, None, None, None, "after"))
            if r.track.closed and (a is None or b is None or not _val(r.at[1]) - _val(r.at[0]) < r.L * (1 - 1e-9)):
                raise ValueError("stations: on a closed wire the start and the end are needed, at two different places")
            return _core.part_of_wire(self._m, s._b, *r.at)
        except ValueError as e:
            raise ValueError("between(): " + str(e).removeprefix("stations: ").replace(". A slice turns the order round: stations[::-1]", "")) from None

    def _flip_(self, s, faces):
        chosen = {f.index for f in s.faces} if faces is None else set(self._faces(s, faces))
        return _core.Body.of([_core.turned_face(self._m, f) if f in chosen else f for f in s._b.free_faces], s._b.free_edges, s._b.free_verts)

    def _coons_(self, c):
        b, e, _ = _core.coons(self._m, [q._b.free_edges[0] for q in c])
        return b, dict(position=e)

    def _gordon_(self, us, vs):
        b, e, g = _core.gordon(self._m, *([q._b.free_edges[0] for q in c] for c in (us, vs)))
        return b, dict(position=e, gap=g)

    def _outline_(self, s, rule):
        if s._b.n_solids:
            raise ValueError("a solid has no free edges")
        n = {}
        for f in s.faces:
            for e in f.edges:
                n[e] = n.get(e, 0) + 1
        if not (rule is None or isinstance(rule, str) or callable(rule)):
            raise TypeError(f"edges: a tag or a rule, lambda e: ..., is needed, not {type(rule).__name__}")
        named = set(s.edges_with(rule)) if isinstance(rule, str) else ()
        sel = [e.index for e, k in n.items() if k == 1 and (rule is None or (e in named if isinstance(rule, str) else rule(e)))]
        if not sel:
            raise ValueError("no free edge selected" + (f": none has the tag {rule!r}" if isinstance(rule, str) else ""))
        return _core.Body.of([], sel, [])

    def _fill_(self, w, support, continuity, points):
        return _core.fill(self._m, w._b.free_edges, [] if support is None else [f.index for f in support.faces], continuity, points)

    def _fill_hole_(self, s, rule, continuity, points):
        w = self._outline_(s, rule)
        b, info = _core.fill(self._m, w.free_edges, s._b.free_faces, continuity, points)
        faces, n = s._b.free_faces + b.free_faces, {}
        for f in faces:
            for e in Face(self, f).edges:
                n[e] = n.get(e, 0) + 1
        return (self._m.solid(faces) if all(k == 2 for k in n.values()) else _core.Body.of(faces, [], [])), info

    def _nurbs_(self, *a): return self._m.nurbs_face(*a)
    def _frustum_(self, *a): return self._m.frustum(*a)
    def _torus_(self, *a): return self._m.torus(*a)
    def _sphere_(self, c, r): return self._m.sphere(c, (1, 0, 0), (0, 1, 0), r)
    def _extrude_(self, s, d): return self._m.extrude(s._b, d)
    def _revolve_(self, s, o, a, ang, full): return self._m.revolve(s._b, o, a, ang, full)
    def _loft_(self, s, ruled, solid, closed=False, ends=()):
        b = self._m.loft([q._b for q in s], ruled, solid, closed, [tuple(x._b if isinstance(x, Shape) else x for x in e) for e in ends])
        if getattr(self, "_src", None) is None and not self._m.loft_is_simple(b):      # not again in every rebuild; a proof from the control points spares the search
            from .deformed import crossing_place
            try:
                x = crossing_place(self._m, b)
            except RuntimeError:                                        # a section that crosses itself has no triangles
                x = None
            if x is not None:
                _warn(f"loft: the lofted body crosses itself at {_place(x)}: neighbouring sections are turned too far against each other, or differ too much. "
                      "Start them at corresponding points, or put more sections between them")
        return b

    def _bar_(self, radii, p, **o):
        x, t = self._m.wire_ends(p._b)[0][0]
        if len(radii) == 2 and not _val(radii[1]) < _val(radii[0]):
            raise ValueError(f"sweep(): the inner radius {_val(radii[1]):g} of the tube must be smaller than the outer one {_val(radii[0]):g}")
        return self._sweep_(self.face(*(self.circle(r, x, t) for r in radii)), p, **o)

    def _sweep_(self, s, p, **o):
        o = {k: v._b if isinstance(v, Shape) else [q._b for q in v] if k == "more" else v for k, v in o.items()}
        b = self._m.sweep(s._b, p._b, o)
        # turns that lie beside each other share corners, so the search in the sweep leaves them out: where the path comes back within the reach of the section, the faces are compared
        x = _np.array([_val(c) for c in self._m.wire_ends(p._b)[0][0][0]])
        far = max(_np.linalg.norm(_np.asarray(self._m.edge_poly(e.index)) - x, axis=1).max() for e in s.edges) * max([1.0] + [abs(_val(k)) for _, k in o.get("scale", ())])
        if self._m.path_returns(p._b, 1.001 * far):
            hit = next((d for d in _core.defects(self._m, b, 1e-7) if d[0] == "faces cross"), None)
            if hit:
                raise ValueError(f"sweep: the swept body crosses itself at {_place(hit[-1])}: take a larger pitch or a thinner section")
        return b

    def _seamless(self, r, op, shapes, seams):
        """What unions and cuts do after the operation itself: names of sides that are none any more, and edges that divide nothing."""
        if op == 1:                                                     # the floor of a pocket is not the lowest face of the box that made it
            r = self._m.cut_names(r, shapes[0]._b, [s._b for s in shapes[1:]])
        r = r if seams or op > 1 else self._m.seamless(r, [s._b for s in shapes])
        if op == 0 and r.n_solids:
            self._warn_thin(r, shapes)
        if op == 3 and getattr(self, "_src", None) is None and sum(bool(s._b.free_faces) for s in shapes) > 1:      # not again in every rebuild
            self._warn_turned(r, shapes)
        return r

    def _warn_thin(self, r, shapes, advice="Let the parts overlap, or use fragment() or an Assembly if they are meant to stay apart"):
        """Say where a union hangs together by a line or a point only."""
        edges, verts = self._m.thin_contacts(r)
        if not edges and not verts:
            # a ball on a plate touches it inside of a face, where no vertex is: only looked for between small parts that stayed apart although their boxes meet
            if 1 < r.n_solids <= 12 and len(self._m.entities(r)[0]) < 200:
                size = 1e-7 * self._size(r)
                parts = Shape(self, r).solids
                boxes = [_np.array(self._m.bbox(s._b)) for s in parts]
                for i, a in enumerate(parts):
                    for b, q in zip(parts[i + 1:], boxes[i + 1:]):
                        if (boxes[i][0] <= q[1] + size).all() and (q[0] <= boxes[i][1] + size).all() and (d := a.distance(b)).value <= size:
                            x = d.points[0]
                            if any(sum(p.distance(self.point(x)).value <= size for p in s.solids) > 1 for s in shapes if s._b.n_solids > 1):
                                continue                                # they touched before
                            _warn(f"the union touches only in a point or along a line at {_place(x)}: nothing is carried over there, and the parts stay separate solids. Let them overlap, or use fragment() or an Assembly if they are meant to stay apart")
                            return
            return
        size = 1e-7 * self._size(r)
        old = [self._m.thin_contacts(s._b) for s in shapes if s._b.n_solids]
        place = lambda e: self._m.edge_info(e)["mid"]
        before = [[_np.array(p) for q in old for p in map(place, q[0])], [_np.array([_val(c) for c in self._m.vexpr(v)]) for q in old for v in q[1]]]
        new = [[p for p in q if all(_np.linalg.norm(_np.subtract(p, z)) > size for z in b)] for q, b in zip((list(map(place, edges)), [[_val(c) for c in self._m.vexpr(v)] for v in verts]), before)]
        if new[0] or new[1]:
            what = "along a line" if new[0] else "in a point"
            pinched = r.n_solids < 2 or any(any(self._m.thin_contacts(s._b)) for s in Shape(self, r).solids)
            _warn(f"the union touches only {what} at {_place((new[0] or new[1])[0])}" + (f" and at {len(new[0]) + len(new[1]) - 1} other places" if len(new[0]) + len(new[1]) > 1 else "")
                  + ": nothing is carried over there, and " + ("the solid is not sound (not manifold)" if pinched else "the parts stay separate solids") + ". " + advice)

    def _warn_turned(self, r, shapes):
        """Say where sheets that were joined have their normals on different sides."""
        q = _core.turned_sheets(self._m, r, [s._b for s in shapes])
        if q:
            _warn(f"fragment: sheets with their normals on different sides now share an edge at {_place(q[0][2])}" + (f" and at {len(q) - 1} other place{'s' * (len(q) > 2)}" if len(q) > 1 else "")
                  + ": every face keeps its normal, so a pressure, an offset or a thickness changes its side there. heal(orient=True) turns the faces to one side")

    def _boolean_(self, a, b, op, seams=False): return self._seamless(self._m.boolean(a._b, b._b, op), op, (a, b), seams)

    def _fuse_into_(self, a, t, into, seams=False): return self._seamless(self._m.fuse_into(a._b, [q._b for q in t], into), 0, (a, *t), seams)

    def _cells_(self, shapes, materials):
        b, inside = self._m.cells([s._b for s in shapes])
        if materials is None:
            return b, dict(inside=[tuple(q) for q in inside])
        which = [next((i for i, (_, rule) in enumerate(materials) if any(set(p) <= set(q) and not set(n) & set(q) for p, n in rule)), -1) for q in inside]
        b, made = self._m.materials(b, which)
        return b, dict(inside=[tuple(sorted({k for c in q for k in inside[c]})) for q in made], materials=[materials[which[q[0]]][0] for q in made])

    def _boolean_many_(self, a, t, op, seams=False):
        self._groups = list(self._groups or ())                         # of the original in a rebuild; filled with the ones used
        return self._seamless(self._m.boolean_many(a._b, [q._b for q in t], op, self._groups), op, (a, *t), seams)

    def _translate_(self, s, t): return self._m.translate(s._b, t)
    def _rotate_(self, s, a, ax, o): return self._m.rotate(s._b, o, ax, a)
    def _mirror_(self, s, n, o): return self._m.mirror(s._b, o, n)
    def _scale_(self, s, f, o): return self._m.scale(s._b, o, *f)

    def _unify_(self, s): return self._m.unify(s._b)

    def _repeat_(self, s, n, step, at, name):
        if at is None:
            to = [tuple(k * c for c in step) for k in range(n)]
            to = [(q,) for q in to]
        else:
            from .stations import frames
            to = [(q.point, q.tangent, q.normal) for q in frames(at)]
            if not to:
                raise ValueError("repeat: there are no stations: at is empty")
        if name is not None and not s.dim:
            raise ValueError(f"repeat: the shape has no face and no edge that could have the name {name!r}")
        if isinstance(name, list) and len(name) != len(to):
            raise ValueError(f"repeat: {len(name)} names are given for {len(to)} copies")
        return _core.copies(self._m, s._b, to, [] if name is None else [f"{name}{k}" for k in range(len(to))] if isinstance(name, str) else name, at is None and name is None)

    def _orient_(self, s, how, to, faces, whole):
        from .reshape import orient
        return orient(self, s, how, to, None if faces is None else self._faces(s, faces), whole)

    def _collect_(self, shapes):
        b = shapes[0]._b
        for s in shapes[1:]:
            b = b.merged(s._b)
        welds = [w for s in shapes for w in s.info.get("welds", ())]
        return (b, {"welds": welds}) if welds else b

    def _heal_(self, s, tol, holes, orient, small, trim):
        from . import near, reshape
        if tol is not None and not tol > 0:
            raise ValueError("the tolerance must be positive")
        if holes is not None and holes not in ("plane", "smooth") and not (isinstance(holes, (bool, int, float)) and holes >= 0):
            raise ValueError("holes must be a length, True, 'plane' or 'smooth'")
        b, changes, tol = near.heal(self._m, s._b, tol)
        if trim:
            b, more = reshape.trim(self, b)
            changes += more
        if holes:
            b, more = reshape.fill_holes(self, b, holes, tol)
            changes += more
        if orient:
            b, more = reshape.same_side(self._m, b)
            changes += more
        if small:
            b, info = reshape.defeature(self, Shape(self, b), None, small)
            changes += [f"removed: {t}" for t in info["removed"]] + [f"not removed: {t}" for t in info["kept"]]
        return b, dict(changes=changes)

    def _crossings_(self, s):
        from .reshape import crossings
        return crossings(self, s)

    def _defeature_(self, s, faces, size):
        from .reshape import defeature
        return defeature(self, s, faces, size)

    def _dimension_(self, s, value, faces, to, move):
        from .reshape import dimension
        return dimension(self, s, value, faces, to, move)

    def _strip_(self, w, t, side, n):
        ends, closed = self._m.wire_ends(w._b)
        if side != "mid" and (side in ("inside", "outside")) != closed:
            raise ValueError(f"thicken: the wire is {'closed' if closed else 'open'}: side must be 'mid', " + ("'inside' or 'outside'" if closed else "'left' or 'right'"))
        sides = [w if d is None else w.offset_wire(d, "sharp", n) for d in {"mid": (t / 2, -t / 2)}.get(side, (t, None) if side in ("right", "outside") else (None, -t))]
        if any(len(q.loops) > 1 or self._m.wire_ends(q._b)[1] != closed for q in sides):
            raise ValueError(f"thicken: the wire bends more tightly than the thickness {_val(t):g} allows, or comes closer to itself")
        # the length of a parallel changes in proportion to its distance (Steiner), as long as none of its pieces is lost
        plain = lambda k: [w if d is None else w.offset_wire(d * k, "sharp", n) for d in ((t / 2, -t / 2) if side == "mid" else (t, None) if side in ("right", "outside") else (None, -t))]
        for q, half in zip(sides, plain(.5)):
            if q is not w:
                if abs(q.length - 2 * half.length + w.length) > 1e-6 * (w.length + _val(t)):
                    raise ValueError(f"thicken: the wire bends more tightly than the thickness {_val(t):g} allows, or a piece of it is shorter than the corners beside it need")
        if closed:
            return self.face(*sides)._b
        a, b = ([x for x, _ in self._m.wire_ends(q._b)[0]] for q in sides)
        at = lambda p: _np.array([_val(x) for x in p])
        if _np.linalg.norm(at(a[0]) - at(b[0])) > _np.linalg.norm(at(a[0]) - at(b[1])):     # the parallels may run in opposite directions
            b = b[::-1]
        if any(abs(_np.linalg.norm(at(p) - at(q)) / _val(t) - 1) > 1e-6 for p, q in zip(a, b)):
            raise ValueError(f"thicken: the wire bends more tightly than the thickness {_val(t):g} allows next to one of its ends")
        return self.face(self.wire(sides[0], self.line(a[1], b[1]), sides[1], self.line(b[0], a[0])))._b

    def _thicken_(self, s, t, side):
        lo, hi = {"mid": (-t / 2, t / 2), "above": (0.0, t), "below": (-t, 0.0)}[side]
        try:
            return self._m.thicken(s._b, lo, hi)
        except (ValueError, RuntimeError):
            if side != "mid" or s.solids or len(s.faces) < 2 or not _val(t) > 0:
                raise
            try:
                b = thicken_parts(self, s, t)
            except (ValueError, RuntimeError):
                b = None
            if b is None:
                raise
            return b

    def _deformed_(self, s, field, scale, tol):
        from .deformed import deform_body
        return deform_body(self, s, field, scale, tol)

    def _free_form_(self, s, spec, moves):
        from .deformed import deform_body
        from .freeform import ControlPoints
        c = ControlPoints(s, *spec)
        X = [_np.array([v.point for v in s.vertices])] + [_np.array([e.point_at(k / 12) for k in range(13)]) for e in s.edges] + [_np.array([self._m.face_info(f)["point"]]) for f in s._ent()[0]]
        c._inside(_np.concatenate(X))
        return deform_body(self, s, c.field(moves), 1.0, None)

    def _distances(self, s, d, name):
        """Distance of every face from a number or ``{rule: distance}``; the first rule that selects a face counts."""
        if not isinstance(d, dict):
            return {f.index: d for f in s.faces}
        r = {}
        for rule, x in d.items():
            on = s.faces if rule is None else [f for f in s.faces if rule(f)] if callable(rule) else s.faces_with(rule)
            if not on and rule is not None:
                raise ValueError(f"{name}: no faces selected: " + self._nothing(s, rule, "face"))
            for f in on:
                r.setdefault(f.index, x)
        left = [f.index for f in s.faces if f.index not in r]
        if left:
            raise ValueError(f"{name}: no rule selects face {left[0]}; the key None stands for all other faces")
        return r

    def _offset_(self, s, d, joints):
        d = self._distances(s, d, "offset")
        if joints == "round":
            return self._m.offset(s._b, d, True)
        return self._moved(s, d, lambda: self._m.offset(s._b, d, False))

    def _moved(self, s, d, run, open=()):
        """Offset with sharp joints by `run()`; if it fails, without the features that the distance sweeps completely."""
        try:
            return run()
        except (ValueError, RuntimeError):
            try:
                b = offset_without(self, s, d, open)
            except (ValueError, RuntimeError):
                b = None
            if b is None:
                raise
            return b

    def _shell_(self, s, t, open, outward):
        if not all(_val(x) > 0 for x in (t.values() if isinstance(t, dict) else [t])):
            raise ValueError("the thickness must be positive")
        sel = [] if open is None else self._faces(s, open)
        d = self._distances(s, t, "shell")
        cut = self._m.ends_at_blend(s._b, sel) if sel else []           # openings that join a face of the wall smoothly
        sel = [f for f in sel if f not in cut]

        def moved(k=1.0):                                               # the walls with k times their thickness
            h = {f: k * x if outward else -k * x for f, x in d.items()}
            h.update((f, 0.0) for f in sel)
            return h
        try:
            w = None if cut else self._m.shell(s._b, moved(), sel)
            o = None if w is not None else self._moved(s, moved(), lambda: self._m.offset(s._b, moved(), False), sel)
        except (ValueError, RuntimeError) as e:
            fills = "nothing is left" in str(e)                         # known at once: no search for more reasons
            why, low, high = e, 0.0, 1.0                                # the moved faces are in order at low, and why not at high
            for _ in range(12):
                if high - low < 5e-3 * high:
                    break
                mid = (low + high) / 2
                try:
                    self._m.offset(s._b, moved(mid), False, False)     # with the faces it has: quick, and always possible
                    low = mid
                except (ValueError, RuntimeError) as q:
                    why, high = q, mid
            if not low:                                                 # the thickness is not the reason
                raise
            last = "the walls fill the whole part and no cavity is left (the result would be the part itself)" if fills else str(why).replace("offset: ", "").replace("the distance is too large: ", "") + "; less thickness or a part without its small faces there may work"
            if isinstance(t, dict):
                raise ValueError(f"shell: the thicknesses are too large, at most about {low:.3g} times these are possible while all offset faces stay: {last}") from None
            low *= _val(t)
            raise ValueError(f"shell: the thickness {_val(t):.6g} is too large, at most about {_math.floor(low / 10**(k := _math.floor(_math.log10(low)) - 2)) * 10**k:.3g} is possible while all offset faces stay: {last}") from None
        if w is not None:
            return w
        if cut:
            inner = self._m.openings(s._b, s._b if outward else o, cut, d, o if outward else None)
            return self._m.boolean(o if outward else s._b, inner, 1)
        w = self._m.boolean(o, s._b, 1) if outward else self._m.boolean(s._b, o, 1)
        use = {}
        for f in _all_faces(w):
            for l in self._m.face_info(f)["loops"]:
                for e, _ in l:
                    use[e] = use.get(e, 0) + 1
        for e, n in use.items():
            if n > 2:
                raise ValueError("shell: the wall touches itself along the edge near (%.6g, %.6g, %.6g); another thickness may work" % tuple(_core.edge_points(self._m, e, _np.array([.5]))[0]))
        return w

    def _radii(self, s, r, min_angle=None):
        """Edges and radii of ``{rule: radius}``: every edge belongs to the first rule that selects it, the rule None comes last."""
        have, sets, size = set(), [], []
        for rule, x in sorted(r.items(), key=lambda q: q[0] is None):
            e = [i for i in self._edges(s, rule, min_angle) if i not in have]
            have.update(e)
            if e:
                sets.append(e)
                size.append(x)
        return sets, size

    def _uncovered(self, s, edges, b, what="fillet: the radius"):
        """The result b of the general method, refused if a blend ran past the far edge of a face beside it: the ball touches this face nowhere."""
        gone = self._m.covered(s._b, edges, b[0] if isinstance(b, tuple) else b)
        for f in s.faces if gone else ():
            if f.index in gone and one_edge([e for e in f.edges if e.index in set(edges)]):
                raise ValueError(what + " is too large: the blend covers the whole face at (%.6g, %.6g, %.6g) and does not touch it" % tuple(f.centroid))
        return b

    def _fillet_one(self, s, edges, r, method, every):
        """Fillets of one radius: exact ones, else the general method."""
        if method != "general":
            try:
                return self._m.blend(s._b, edges, r, False)
            except (ValueError, RuntimeError) as e:
                if not _val(r) > 0:
                    raise
                if method == "exact":
                    return self._blended(s, [(edges, r)], lambda: self._m.blend(s._b, edges, r))
                cut = isinstance(e, RuntimeError)               # only the Boolean failed
        try:
            b = self._blended(s, [(edges, r)], lambda: self._m.fillet(s._b, edges, r, (0.0, 0.0, 0.0), True, every, [], [], method is None))
        except (ValueError, RuntimeError):
            if method == "general" or not cut:
                raise
            try:
                return self._m.blend(s._b, edges, r)            # the last resort: parts that nearly touch are taken as touching, with a warning
            except (ValueError, RuntimeError):
                pass
            raise
        return self._uncovered(s, edges, b)

    def _fillet_near(self, s, edges, r):
        """The same as :meth:`_fillet_`, on what is near the edges of a large part; None if that cannot be proven to be the same, or if there is no fillet (the whole part gives the reason)."""
        near = self._m.part_near(s._b, edges, _val(r))
        if near is None:
            return None
        q, rolls = type(s)(s.model, near.small), False
        try:
            b = self._fillet_one(q, edges, r, None, False)
        except (ValueError, RuntimeError):
            try:
                b, rolls = wide(q, edges, r), True
            except (ValueError, RuntimeError):
                return None
        return None if b is None else near.back(b, rolls)

    def _fillet_(self, s, edges, r, between, method, min_angle=None, chain_angle=None):
        joints = chain_angle or 0.0
        if isinstance(r, dict):
            sets, size = self._radii(s, r, min_angle)
            return self._uncovered(s, [i for q in sets for i in q], self._blended(s, [(e, x) for e, x in zip(sets, size)], lambda: self._m.fillets(s._b, sets, size, None in r, joints)))
        every, edges = edges is None and min_angle is None, self._edges(s, edges, min_angle)
        if chain_angle is not None and between is None:
            return self._uncovered(s, edges, self._blended(s, [(edges, r)], lambda: self._m.fillet(s._b, edges, r, (0.0, 0.0, 0.0), True, every, [], [], False, chain_angle)))
        if between is None:
            if not every and method is None and _val(r) > 0 and (b := self._fillet_near(s, edges, r)) is not None:
                return b
            try:
                return self._fillet_one(s, edges, r, method, every)
            except (ValueError, RuntimeError) as e:
                if not _val(r) > 0:
                    raise
                try:
                    b = wide(s, edges, r)                       # wider than a face beside the edge: the ball rolls on the far edge of this face
                except (ValueError, RuntimeError) as q:
                    raise ValueError(f"{e}; with the ball on the far edge of the narrow face: {q}") from None
                if b is None:
                    raise
                return b
        if len(r) > 2:
            return self._m.fillet(s._b, edges, 0.0, (0.0, 0.0, 0.0), False, every, between, r, False, joints)
        (r1, r2), (p, q) = r, between
        d = [b - a for a, b in zip(p, q)]
        k = (r2 - r1) / (d[0] * d[0] + d[1] * d[1] + d[2] * d[2])
        g = [k * x for x in d]
        return self._m.fillet(s._b, edges, r1 - (g[0] * p[0] + g[1] * p[1] + g[2] * p[2]), g, False, every, [], [], False, joints)

    @_touching_again
    def _chamfer_(self, s, edges, d, d2, angle, on, min_angle=None, chain_angle=None):
        joints = chain_angle or 0.0
        if isinstance(d, dict):
            sets, size = self._radii(s, d, min_angle)
            return self._uncovered(s, [i for q in sets for i in q], self._blended(s, list(zip(sets, size)), lambda: self._m.chamfers(s._b, sets, size, None in d, joints), True), "chamfer: the distance")
        other = angle if angle is not None else d if d2 is None else d2
        every, edges = edges is None and min_angle is None, self._edges(s, edges, min_angle)

        def run():
            return self._m.chamfer(s._b, edges, d, other, angle is not None, [] if on is None else self._faces(s, on), every, joints)
        return self._uncovered(s, edges, self._blended(s, [(edges, d)], run, True) if d2 is None and angle is None else run(), "chamfer: the distance")

    def _blended(self, s, sets, run, chamfer=False):
        """Result of `run()`. If it fails because two edges are too close for their blends, the message says which: `sets` holds edges with their size."""
        try:
            return run()
        except (ValueError, RuntimeError) as e:
            why = self._m.blend_room(s._b, [q for q, _ in sets], [_val(x) for _, x in sets], chamfer)
            if not why:
                raise
            what, large = ("chamfer", "the distance is too large: ") if chamfer else ("fillet", "the radius is too large: ")
            raise ValueError(f"{what}: {large}{why} ({str(e).removeprefix(what + ': ').removeprefix(large)})") from None

    # -- sections
    def _plane(self, s, p, n, tag):
        """Rectangle in a plane that reaches past a shape on all sides; its size does not influence the section."""
        x, y, n = _frame(n)
        lo, hi = self._m.bbox(s._b)
        d, L = _vsub([(a + b) / 2 for a, b in zip(lo, hi)], [_val(c) for c in p]), 2 * self._size(s._b)
        u, v = (sum(a * _val(b) for a, b in zip(d, q)) for q in (x, y))
        t = self.polygon([tuple(o + (u + i * L) * a + (v + j * L) * b for o, a, b in zip(p, x, y)) for i, j in ((-1, -1), (1, -1), (1, 1), (-1, 1))])
        t.faces[0].tag(tag)
        return t, tuple(L * c for c in n)

    def _cut_by_plane(self, s, p, n, cut):
        """Section `cut()` of solids, a Shape; repeated with smaller tolerances where the plane lies so close to an end that the Boolean operation takes both as coincident.

        A section reaches nowhere out of the box of the solids. The rectangle of the plane does, so a wrong result, which holds the whole rectangle, is seen. Edges beside the plane are those of the end, taken for the section because they lie within the tolerance: the next tolerance separates them, and only a plane in the end itself keeps them."""
        o, w = _np.array([_val(c) for c in p]), _np.array(_unit(tuple(_val(c) for c in n)))
        lo, hi = (_np.array(b) for b in self._m.bbox(s._b))
        size, tol, first, near = self._size(s._b), self._m.tol, None, None
        grow = 1e-3 * size
        try:
            for k in (1, 1e-2, 1e-4):
                self._m.tol = k * tol
                try:
                    r = cut()
                except RuntimeError as e:
                    first = first or e
                    continue
                if r.faces:
                    a, b = (_np.array(b) for b in self._m.bbox(r._b))
                    if (a > lo - grow).all() and (b < hi + grow).all():
                        if max(abs(_np.dot(self._m.edge_info(e.index)["mid"] - o, w)) for e in r.edges) < 1e-10 * size:
                            return r
                        near = near or r
                        continue
                    first = first or RuntimeError("the plane lies within the tolerance of a face of the solid and is not separated from it")
        finally:
            self._m.tol = tol
        if near:
            return near
        if first:
            raise ValueError(f"section: the plane touches the solid or nearly lies in one of its faces; move it a little ({first})") from None
        return None

    def _behind_(self, s, k, n, size):
        """Body on the outer side of the whole plane of the face k of n faces, or in the whole cylinder; it follows the face (mesh.swept_parts)."""
        if len(s.faces) != n:
            raise ValueError(f"swept_parts: the shape has {len(s.faces)} faces for these parameters instead of {n}: divide it again")
        face = s.faces[k]
        at = [(e, f) for e in face.edges for f in (0.0, 0.37, 0.8)]
        if face.type == "cylinder":                                    # centre of the circle through three points of an arc
            at = [(e, f) for e in face.edges for f in (0.0, 0.37, 0.8) if e.length > 1.0001 * _math.dist(e.point_at(0.0), e.point_at(1.0))][:3]
            if len(at) < 3:
                raise ValueError(f"swept_parts: the cylinder of face {face.index} has no arc to measure")
        V = [e.point_at(f) for e, f in at]
        j = max(range(len(V)), key=lambda i: _dot(_vsub(V[i], V[0]), _vsub(V[i], V[0])))
        far = [_cross(_vsub(V[j], V[0]), _vsub(v, V[0])) for v in V]
        k = max(range(len(V)), key=lambda i: _dot(far[i], far[i]))
        o, a, b = (at[i][0].expr_at(at[i][1]) for i in (0, j, k))
        u, v = _vsub(a, o), _vsub(b, o)
        n = _cross(u, v)
        if face.type == "cylinder":
            q, uu, vv = _dot(n, n), _dot(u, u), _dot(v, v)
            w = _cross(tuple(uu * y - vv * x for x, y in zip(u, v)), n)
            w = tuple(x / (2 * q) for x in w)
            d = size / (2 * sqrt(q))
            return self.cylinder(sqrt(_dot(w, w)), size, origin=tuple(x + y - d * z for x, y, z in zip(o, w, n)), axis=n)._b
        return self.cylinder(size, size, origin=o, axis=n if _dot(far[k], face.normal) > 0 else tuple(-c for c in n))._b

    def _across_(self, s, ks, n, size):
        """Body on one side of the plane through the edges ks of n edges, where one piece of a sweep goes over into the next (mesh.swept_parts)."""
        if len(s.edges) != n:
            raise ValueError(f"swept_parts: the shape has {len(s.edges)} edges for these parameters instead of {n}: divide it again")
        at = [(s.edges[k], f) for k in ks for f in (0.0, 0.37, 1.0)]
        V = [e.point_at(f) for e, f in at]
        j = max(range(len(V)), key=lambda i: _dot(_vsub(V[i], V[0]), _vsub(V[i], V[0])))
        far = [_cross(_vsub(V[j], V[0]), _vsub(v, V[0])) for v in V]
        k = max(range(len(V)), key=lambda i: _dot(far[i], far[i]))
        o, a, b = (at[i][0].expr_at(at[i][1]) for i in (0, j, k))
        return self.cylinder(size, size, origin=o, axis=_cross(_vsub(a, o), _vsub(b, o)))._b

    def _along_(self, s, at, n):
        """The shape with lines on its faces: from the end q of the edge k in the way in which the edge j runs from its end w, straight or on an arc (mesh.swept_parts)."""
        if len(s.edges) != n:
            raise ValueError(f"swept_parts: the shape has {len(s.edges)} edges for these parameters instead of {n}: divide it again")
        E, tools = s.edges, []
        for k, q, j, w in at:
            p, (a, b, c) = E[k].expr_at(q), (E[j].expr_at(x) for x in (w, 0.5, 1.0 - w))
            if E[j].type == "line":
                tools.append(self.line(p, tuple(x + z - y for x, y, z in zip(p, a, c))))
                continue
            u, v = _vsub(b, a), _vsub(c, a)                               # the arc turns about the centre o of the circle through a, b and c
            z = _cross(u, v)
            uu, vv, zz = _dot(u, u), _dot(v, v), _dot(z, z)
            o = tuple(x + y / (2 * zz) for x, y in zip(a, _cross(tuple(uu * g - vv * h for g, h in zip(v, u)), z)))
            z = tuple(x / sqrt(zz) for x in z)
            r, x = _vsub(a, o), _vsub(p, o)
            up, side = tuple(_dot(x, z) * y for y in z), _cross(z, x)
            turned = []
            for g in (_vsub(b, o), _vsub(c, o)):
                cs, sn = _dot(r, g) / _dot(r, r), _dot(z, _cross(r, g)) / _dot(r, r)
                turned.append(tuple(i + h + (y - h) * cs + t * sn for i, h, y, t in zip(o, up, x, side)))
            tools.append(self.arc3(p, *turned))
        return s.fragment(*tools)._b

    def _walls_(self, s, at, n):
        """The solids divided by faces between the edges a and b, for each (a, b, do they run in the same direction), with straight sides (mesh.swept_parts)."""
        if len(s.edges) != n:
            raise ValueError(f"swept_parts: the shape has {len(s.edges)} edges for these parameters instead of {n}: divide it again")
        E = [e.index for e in s.edges]
        return _core.divide(self._m, s._b, [(E[a], E[b], int(same)) for a, b, same in at])

    def _halves_(self, s, a, b):
        """The two parts a and b of a divided shape s with their common faces (mesh.swept_parts).

        Where the surfaces beside the cut are tangent, `fragment` can take the common edge for a mere contact and say that nothing is joined there. The parts are joined completely
        if their common faces have the area of the cut, and this is not said then.
        """
        with _warnings.catch_warnings(record=True) as said:
            _warnings.simplefilter("always")
            r = self.fragment(a, b)
        if said:
            def areas(q):
                count, own = {}, 0.0
                for f in (f for v in q.solids for f in v.faces):
                    count[f.index] = count.get(f.index, 0) + 1
                    own += f.area
                return own, sum(f.area for f in {f.index: f for v in q.solids for f in v.faces}.values() if count[f.index] == 2)
            (As, Is), (Aa, _), (Ab, _), (Ar, Ir) = (areas(q) for q in (s, a, b, r))
            joined = abs(Ar - Aa - Ab) < 1e-9 * Ar and abs(Ir - Is - (Aa + Ab - As) / 2) < 1e-9 * Ar
            for w in said:
                if not (joined and "two faces only touch" in str(w.message)):
                    _warn(str(w.message))
        return r._b

    def _section_(self, s, p, n):
        t, k = self._plane(s, p, n, "section")
        r = self._cut_by_plane(s, p, n, lambda: s.common(t)) if s._b.n_solids else None
        body = r._b if r and r.faces else None
        sheet = s._b.free_faces
        if sheet:
            w, o = _unit(tuple(_val(c) for c in n)), [_val(c) for c in p]
            for f in (Face(self, i) for i in sheet):
                if f.type == "plane" and abs(abs(_dot(f.normal, w)) - 1) < 1e-12 and abs(_dot(_vsub(f.point, o), w)) < 1e-7 * self._size(s._b):
                    raise ValueError(f"section: face {f.index} of the sheet lies in the plane")
            r = Shape(self, _core.Body.of(list(sheet), [], [])).fragment(t)
            on = {e.index for f in r.faces if "section" in f.tags for e in f.edges}
            wire = sorted({e.index for f in r.faces if "section" not in f.tags for e in f.edges} & on)
            if wire:
                q = _core.Body.of([], wire, [])
                body = q if body is None else body.merged(q)
        if body is None:
            raise ValueError(f"section: the plane through {tuple(round(_val(c), 9) for c in p)} with the normal {tuple(round(_val(c), 9) for c in n)} does not meet the shape")
        return body

    def _half_(self, s, p, n):
        """The shape without what is on the side of the normal; the cut faces have the tag "#cut"."""
        t, k = self._plane(s, p, n, "section")
        t = t.extrude(k)
        for f in t.faces_with("start"):
            f.tag("#cut")
        return s.cut(t)._b

    @_touching_again
    def _draft_(self, s, angle, faces, o, n, d, other=None):
        if isinstance(o, str) or callable(o):
            sel = [Face(self, i) for i in self._faces(s, o)]
            x, n = sel[0].point, _np.array(sel[0].normal)
            if any(f.type != "plane" or _np.linalg.norm(_np.cross(n, f.normal)) > 1e-9 or abs(n @ _np.subtract(f.point, x)) > 1e-7 * _np.linalg.norm(_np.subtract(*s.bbox)) for f in sel):
                raise ValueError(f"draft: neutral_plane selects {len(sel)} faces that are not in one plane: name a plane face, or give (point, normal)")
            outward = next(f.normal for f in s.faces if f.index == sel[0].index)
            n = self._m.face_normal(sel[0].index)
            if sum(_val(c) * w for c, w in zip(n, outward)) > 0:                          # into the solid
                n = tuple(-c for c in n)
            o, d = sel[0].edges[0].vertices[0].expr, n if d is None else d
        if isinstance(o, Shape):
            return self._m.draft(s._b, self._faces(s, faces), angle, (0, 0, 0), d, d, o._b, other)
        return self._m.draft(s._b, self._faces(s, faces), angle, o, n, d, None, other)

    def _faces(self, s, faces):
        if callable(faces):
            sel = [f for f in s.faces if faces(f)]
        elif isinstance(faces, str):
            sel = s.faces_with(faces)
        else:
            sel = _listed(s, faces, Face)
        if not sel:
            raise ValueError("no faces selected: " + self._nothing(s, faces, "face"))
        return [f.index for f in sel]

    def _nothing(self, s, rule, kind):
        """Why a selection is empty."""
        have = dict(face=s.faces, edge=s.edges)
        if callable(rule):
            count = {}
            for q in have[kind]:
                count[q.type] = count.get(q.type, 0) + 1
            of = ", ".join(f"{n} {t}" for t, n in sorted(count.items(), key=lambda q: -q[1]))
            if kind == "edge" and s.dim == 3:
                of += f"; {sum(e.concave for e in s.edges)} concave"
            hint = ""
            asks = "tags" in getattr(getattr(rule, "__code__", None), "co_names", ())
            if asks and kind == "edge" and not any(e.tags for e in s.edges) and any(f.tags for f in s.faces):
                hint = '. No edge has a tag of its own, so e.tags is empty; the faces have tags: give one instead of a rule, as "zmax", or two for the edges between them, as "zmax & ymax"'
            return f"the rule is false for all {len(have[kind])} {kind}s" + (f" ({of})" if of else "") + hint
        if not isinstance(rule, str):
            return "the list is empty"
        if two := _both(rule):
            lone = [t for t in sorted(two) if not any(t in q.tags for q in s.faces + s.edges)]
            return f"no {kind} belongs to both of the tags {rule!r}" + (f"; nothing has the tag {', '.join(map(repr, lone))}" if lone else "")
        other = "edge" if kind == "face" else "face"
        if any(rule in q.tags for q in have[other]):
            more = f", only {other}s have it"
        else:
            tags = sorted({t for q in have[kind] for t in q.tags})
            more = f"; the {kind}s have " + ("the tags " + ", ".join(map(repr, tags[:12])) + (", ..." if len(tags) > 12 else "") if tags else "no tags")
        return f"no {kind} has the tag {rule!r}{more}"

    def _edges(self, s, edges, min_angle=None):
        if edges is None:
            sel = s.edges
        elif callable(edges):
            sel = [e for e in s.edges if edges(e)]
        elif isinstance(edges, str):                                    # edges with the tag, and those around the faces with it
            around = {e for f in s.faces if edges in f.tags for loop in f._i["loops"] for e, _ in loop}
            sel = [e for e in s.edges if e.index in around or edges in e.tags]
            if not sel and _both(edges):                                # "zmax & ymax": the edges that belong to both
                sel = s.edges_with(edges)
        else:
            sel = _listed(s, edges, Edge)
        if not sel:
            raise ValueError("no edges selected: " + self._nothing(s, edges, "edge"))
        if min_angle is not None or callable(edges) or isinstance(edges, str):      # a rule means corners: seams and smooth joints are left out
            least = 1e-6 if min_angle is None else min_angle
            angles = self._m.edge_angles(s._b, [e.index for e in sel]) if s._angles is None else s._angles
            some = [e for e in sel if min_angle is None and e.index not in angles or angles.get(e.index, -1) >= least]
            if not some:
                raise ValueError(f"none of the {len(sel)} selected edges has " + (f"an angle of at least min_angle = {min_angle:g} rad between its faces" if min_angle is not None else
                                 "a corner to blend: the faces at " + ("it" if len(sel) == 1 else "them") + " continue each other smoothly (seams, or borders of fillets)"))
            sel = some
        return [e.index for e in sel]

    def _tag_(self, s, name, faces=None):
        if faces is not None:
            return self._m.tagged(s._b, name, self._faces(s, faces))
        if not s.dim:
            raise ValueError("there is no face or edge to tag")
        return self._m.tagged(s._b, name)

    def _tag_edges_(self, s, name, edges=None):
        if edges is None or callable(edges):                            # a rule is taken at its word: seams too
            sel = [e.index for e in s.edges if edges is None or edges(e)]
            if not sel:
                raise ValueError("no edges selected: " + (self._nothing(s, edges, "edge") if edges else "the shape has none"))
        else:
            sel = self._edges(s, edges)
        return self._m.tagged_edges(s._b, name, sel)

    def _box_(self, a, b, c, o): return self._m.box(a, b, c, o)

    def _polyhedron_(self, p, f):
        if len(f) < 4 or min(len(q) for q in f) < 3:
            raise ValueError("a polyhedron needs at least four faces with three points each")
        return self._m.polyhedron(p, f)

    def _wedge_(self, a, b, c, top, o):
        if min(_val(x) for x in (a, b, c)) <= 0:
            raise ValueError("the sides of a wedge must be positive")
        x0, x1, y0, y1 = (0.0, 0.0, 0.0, b) if top is None else (0.0, top, 0.0, b) if not isinstance(top, tuple) else top
        flat = [abs(_val(q) - _val(p)) <= 1e-12 * _val(s) for p, q, s in ((x0, x1, a), (y0, y1, b))]
        if any(f and (isinstance(p, Expr) or isinstance(q, Expr)) and p is not q for f, p, q in ((flat[0], x0, x1), (flat[1], y0, y1))):
            raise ValueError("the top of the wedge is an edge or a point only for the current parameter values: give both limits as the same expression")
        if _val(x1) < _val(x0) or _val(y1) < _val(y0):
            raise ValueError("the top of a wedge needs xmin <= xmax and ymin <= ymax")
        P = [(o[0] + x, o[1] + y, o[2]) for x, y in ((0.0, 0.0), (a, 0.0), (a, b), (0.0, b))]
        T = {}
        ids = []
        for i, j in ((0, 0), (1, 0), (1, 1), (0, 1)):
            k = (0 if flat[0] else i, 0 if flat[1] else j)
            if k not in T:
                T[k] = len(P)
                P.append((o[0] + (x0, x1)[k[0]], o[1] + (y0, y1)[k[1]], o[2] + c))
            ids.append(T[k])
        F = [[0, 1, 2, 3]] + ([ids] if len(T) == 4 else [])
        for i in range(4):
            j = (i + 1) % 4
            F.append([i, j, ids[j], ids[i]] if ids[i] != ids[j] else [i, j, ids[i]])
        return self._m.polyhedron(P, F)

    def _size(self, *shapes):
        """Diagonal of the box around shapes: for tools that only have to reach past a part, so it does not influence the result."""
        b = [self._m.bbox(s) for s in shapes]
        return float(_np.linalg.norm(_np.max([x[1] for x in b], 0) - _np.min([x[0] for x in b], 0)))

    def _part(self, body, start, what):
        """The solids of a body that touch the start faces (given by points inside them)."""
        keep = None
        for i in range(body.n_solids):
            q = body.solid(i)
            if any(self._m.classify(q, tuple(p)) == 0 for p in start):
                keep = q if keep is None else keep.merged(q)
        if keep is None:
            raise ValueError(what)
        return keep

    def _starts(self, body):
        s = [self._m.face_info(f)["point"] for f in self._m.entities(body)[0] if "start" in self._m.face_info(f)["tags"]]
        if not s:
            raise ValueError("until() needs a solid with a start face: an extrusion, a revolution, a sweep or a loft")
        return s

    def _until_(self, s, other, through):
        if not other._b.n_solids:
            raise ValueError("until() ends at a solid; for a surface use extrude_to()")
        b, start = s._b, self._starts(s._b)
        left = self._m.boolean(b, other._b, 1)
        if not through:
            return self._part(left, start, "the solid starts inside the body it should end at")
        ends = [self._m.face_info(f)["point"] for f in self._m.entities(b)[0] if "end" in self._m.face_info(f)["tags"]]
        out = None                                                      # what is beyond the last contact, seen from the start
        for i in range(left.n_solids):
            q = left.solid(i)
            if any(self._m.classify(q, tuple(p)) == 0 for p in ends):
                if any(self._m.classify(q, tuple(p)) == 0 for p in start):
                    raise ValueError("the solid does not pass through the body it should end at")
                out = q if out is None else out.merged(q)
        return b if out is None else self._m.boolean(b, out, 1)

    def _face_of(self, face, of):
        if isinstance(face, Face):
            return face.index
        if of is None:
            raise ValueError("a face given by a tag or a rule needs the shape it belongs to (of=...)")
        if not (isinstance(face, str) or callable(face)):
            raise TypeError(f"the face at which the extrusion ends must be a Face, a tag or a rule, not {type(face).__name__}")
        sel = of.faces_with(face) if isinstance(face, str) else [f for f in of.faces if face(f)]
        if not sel:
            raise ValueError("no face selected")
        q = [self._m.face_info(f.index) for f in sel]
        if len({i["type"] for i in q}) > 1 or (len(sel) > 1 and q[0]["type"] in ("nurbs", "plane")):
            raise ValueError("the extrusion can only end at one face")
        return sel[0].index

    def _extrude_to_(self, s, face, d, of):
        k = self._face_of(face, of)
        if d is None:
            fs = s._b.free_faces
            if len(fs) != 1:
                raise ValueError("only a single face can be extruded up to a surface")
            i, t = self._m.face_info(fs[0]), self._m.face_info(k)
            n = self._m.face_normal(fs[0])
            d = n if sum((b - a) * _val(c) for a, b, c in zip(i["point"], t["point"], n)) > 0 else tuple(-c for c in n)
        return self._m.extrude_to(s._b, _unit(d), k)

    def _hole_(self, s, r, o, axis, depth, bore, sink, tip, tag=None):
        for x, what in ((r, "radius"), (depth, "depth"), *((x, w) for x, w in zip(bore or (), ("radius of the counterbore", "depth of the counterbore"))), *((x, w) for x, w in zip(sink or (), ("radius of the countersink", "angle of the countersink"))), (tip, "angle of the tip")):
            if x is not None and not (0 < _val(x) and ("angle" not in what or _val(x) < _math.pi)):
                raise ValueError(f"the {what} must be positive" + (" and below pi" if "angle" in what else "") + f", here {_val(x):.6g}")
        n = _unit(axis)
        x, y, _ = _frame(axis)
        L = 2 * self._size(s._b) + 2 * _math.dist([_val(c) for c in o], _np.mean(self._m.bbox(s._b), 0))
        at = lambda r, h: tuple(o[i] + r * x[i] + h * n[i] for i in range(3))
        # half section of the tool from the axis outwards; it starts above the origin, where nothing is left of the part, and ends below it or at the depth
        p = [at(0.0, -L), at(r, -L)] if bore is None and sink is None else [at(0.0, -L), at(bore[0] if bore else sink[0], -L)]
        if bore is not None:
            if not _val(bore[0]) > _val(r):
                raise ValueError("the counterbore must be wider than the hole")
            p += [at(bore[0], bore[1]), at(r, bore[1])]
        if sink is not None:
            if not _val(sink[0]) > _val(r):
                raise ValueError("the countersink must be wider than the hole")
            p += [at(sink[0], 0.0), at(r, (sink[0] - r) / tan(sink[1] / 2))]
        if depth is None:
            p += [at(r, L), at(0.0, L)]
        else:
            p += [at(r, depth)] + [at(0.0, depth if tip is None else depth + r / tan(tip / 2))]
        for a, b in zip(p[2:-1], p[3:-1]):
            if sum((_val(b[i]) - _val(a[i])) * _val(n[i]) for i in range(3)) < -1e-12 * L:
                raise ValueError("the hole is not as deep as its counterbore or countersink")
        tool = self._m.revolve(self._m.face([self._m.polyline(p, True)]), o, n, 0.0, True)
        if tag is not None:                                                       # a counterbore is a wider cylinder
            wide = {f.index: _math.hypot(*_np.cross(_np.subtract(f.point, [_val(c) for c in o]), [_val(c) for c in n])) for f in Shape(self, tool).faces if f.type == "cylinder"}
            tool = self._m.tagged(tool, tag, [i for i, w in wide.items() if w < 1.000001 * min(wide.values())])
        frame = [tuple(_val(c) for c in q) for q in (o, n, x, y)]
        said = bore is not None and self._warn_open_bore(s, *frame, _val(r), *map(_val, bore))
        out = self._removed(s._b, tool, "hole")
        radii, rim = [_val(r)] + ([_val(bore[0])] if bore else []), _val(sink[0]) if sink else 0.0
        at = () if said else _core.hole_borders(self._m, out, *frame, radii, rim)
        if at:
            self._warn_open_wall(s, at, *frame, radii, rim)
        return out

    def _warn_open_wall(self, s, at, o, n, x, y, radii, rim):
        """Say where a hole, however little, breaks out of the side of the part; `at` is what `hole_borders` found in the result.

        An opening of a quarter of the circle or more is a notch and meant so, and so is one with material behind it. Beside a side that is cut from inside the material ends in a
        thin edge; a slit or a groove that leads into the hole has a full wall on both sides.
        """
        o, n, x, y = map(_np.array, (o, n, x, y))
        turn, gaps = 2 * _math.pi, []
        for k, R in enumerate(radii):
            q = sorted((a % turn, z) for i, z, a in (b for b in at if b[0] == k))
            gaps += [(k, R, z, a, (b - a) % turn) for (a, z), (b, _) in zip(q, q[1:] + q[:1])]
        arcs = sorted(((a, (c - a) % turn) if (b - a) % turn < (c - a) % turn else (c, (a - c) % turn) for i, a, b, c in (b for b in at if b[0] < 0)), key=lambda q: q[0] % turn)
        for (a, w), (b, _) in zip(arcs, arcs[1:] + arcs[:1]):
            gaps.append((-1, rim, 0.0, a + w, (b - a - w + 1e-9) % turn))

        def solid(R, z, a):
            return self._m.classify(s._b, tuple(map(float, o + z * n + R * (_math.cos(a) * x + _math.sin(a) * y)))) >= (0 if z == 0.0 else 1)      # the circle of a countersink lies on the surface
        far, found = self._size(s._b), []
        for k, R, z, a, w in gaps:
            if not 1e-6 < w < .499 * _math.pi or any(solid(R * (1 + 1e-6) + far * (j / 40)**2, z, a + w / 2) for j in range(41)):
                continue
            b = min(w / 2, .2)
            thin = 3 * R * (_math.cos(w / 2) / _math.cos(w / 2 + b) - 1)          # three times as thick as beside a flat side
            if not all(solid(R + thin, z, c) for c in (a - b, a + w + b)):
                found.append((w, k, R, z, a + w / 2))
        if found:
            w, k, R, z, a = max(found)
            what = "countersink" if k < 0 else "counterbore" if k else "wall"
            _warn(f"hole: the {what} of radius {(rim if k < 0 else R):.6g} breaks out of the side of the part near {_place(o + z * n + R * (_math.cos(a) * x + _math.sin(a) * y))}, over {_math.degrees(w):.2g} of 360 degrees: "
                  "it leaves a thin edge there. If this is not meant, move the hole inwards or take a smaller one")

    def _warn_open_bore(self, s, o, n, x, y, r, R, h):
        """Say where the wall of a counterbore leaves the side of the part, and return if it was said; a wall that opens into another hole or pocket, with material behind it, is meant so."""
        o, n, x, y = map(_np.array, (o, n, x, y))
        k = 180
        ray = [_math.cos(a) * x + _math.sin(a) * y for a in (2 * _math.pi * (i + .5) / k for i in range(k))]
        solid = lambda p: self._m.classify(s._b, tuple(map(float, p))) > 0
        h *= 1 - 1e-6                                                   # just above the floor
        gap = [i for i in range(k) if not solid(o + h * n + R * (1 + 1e-6) * ray[i])]
        if not gap or not any(solid(o + h * n + (r + (R - r) * w) * ray[i]) for i in range(0, k, 5) for w in (.01, .5)):
            return False                                                # closed, or no floor at all: the part is thinner than the counterbore is deep
        far = R + self._size(s._b)
        out = {i for i in gap if not any(solid(o + h * n + (R + (far - R) * (j / 40)**2) * ray[i]) for j in range(1, 41))}
        # runs of directions without a wall; one that is open in a small part only leads into a slot, whose far end is open
        first = next((i for i in gap if (i - 1) % k not in gap), gap[0])
        runs = [[first]]
        for i in (q % k for q in range(first + 1, first + k)):
            if i in gap:
                runs[-1].append(i) if (i - 1) % k == runs[-1][-1] else runs.append([i])
        runs = [q for q in ([i for i in q if i in out] for q in runs if 2 * len(out.intersection(q)) > len(q)) if q]
        if runs:
            q = max(runs, key=len)
            n_out = sum(map(len, runs))
            p = o + h * n + R * ray[q[len(q) // 2]]
            _warn(f"hole: the counterbore of radius {R:.6g} breaks out of the side of the part near {_place(p)}" + (", all round" if n_out == k else f", over {360 * n_out / k:.0f} of 360 degrees")
                  + ": it has no wall there. If this is not meant, move the hole inwards or take a smaller counterbore")
        return bool(runs)

    def _flange_(self, s, *a):
        from .bending import flange
        return flange(self, s, *a)

    def _joggle_(self, s, *a):
        from .bending import joggle
        return joggle(self, s, a[0], a[1], a[3], a[4], a[2])

    def _unfold_(self, s, *a):
        from .bending import unfold
        return unfold(self, s, *a)

    def _keyway_(self, s, *a):
        from .details import keyway
        return keyway(self, s, *a)

    def _ring_groove_(self, s, *a):
        from .details import ring_groove
        return ring_groove(self, s, *a)

    def _oring_groove_(self, s, *a):
        from .details import oring_groove
        return oring_groove(self, s, *a)

    def _undercut_(self, s, *a):
        from .details import undercut
        return undercut(self, s, *a)

    def _center_hole_(self, s, *a):
        from .details import center_hole
        return center_hole(self, s, *a)

    def _involute_spline_(self, *a):
        from .toothed import involute_spline
        return involute_spline(self, *a)

    def _bolt_circle_(self, s, *a):
        from .details import bolt_circle
        return bolt_circle(self, s, *a)

    def _fillet_weld_(self, s, *a):
        from .welds import fillet_weld
        return fillet_weld(self, s, *a)

    def _butt_weld_(self, s, *a):
        from .welds import butt_weld
        return butt_weld(self, s, *a)

    def _weld_line_(self, s, *a):
        from .welds import weld_line
        return weld_line(self, s, *a)

    def _thread_(self, s, *a):
        from .threads import thread
        return thread(self, s, *a)

    def _removed(self, body, tool, what):
        out = self._m.boolean(body, tool, 1)
        if set(self._m.entities(out)[0]) == set(self._m.entities(body)[0]):      # a cut that removes something makes new faces
            raise ValueError(f"the {what} does not meet the body")
        return out

    def _plane_of(self, wire, d):
        """Normal of the plane that holds a wire and a direction, None if there is none."""
        P = _np.array([p for e in wire.free_edges for p in (self._m.edge_info(e)["mid"], *([_val(c) for c in self._m.vexpr(v)] for v in self._m.edge_info(e)["verts"]))])
        d = _np.array([_val(c) for c in d])
        A = _np.vstack([P - P[0], d / _np.linalg.norm(d) * _np.ptp(P, 0).max()])
        q, r = _np.linalg.svd(A)[1:]
        return r[2] if q[1] > 1e-9 * q[0] and q[2] <= 1e-9 * q[0] else None

    def _web(self, profile, t, d, what):
        """Prism of thickness t between a planar open wire and its copy moved by d."""
        w = profile._b
        if not w.free_edges or w.free_faces or w.n_solids:
            raise ValueError(f"the profile of a {what} must be a wire")
        if self._plane_of(w, d) is None:
            raise ValueError(f"the profile of a {what} and its direction must lie in one plane; along other wires use a sweep and a Boolean operation")
        far = self._m.translate(w, d)
        deg = {}
        for e in w.free_edges:
            for v in self._m.edge_info(e)["verts"]:
                deg[v] = deg.get(v, 0) + 1
        ends = [v for v, k in deg.items() if k == 1]
        if len(ends) != 2:
            raise ValueError(f"the profile of a {what} must be open")
        P = [self._m.vexpr(v) for v in ends]
        rest, u = list(w.free_edges), _np.array([_val(c) for c in _unit(d)])
        for v in ends:                                                   # a straight end along d, as the flat top of a gusset, bounds the web by itself: without it the outline would run back over itself
            while (e := next((e for e in rest if v in self._m.edge_info(e)["verts"]), None)) is not None:
                q = self._m.edge_info(e)
                if q["type"] != "line" or _np.linalg.norm(_np.cross(_np.subtract(*(self._m.vertex_x(k) for k in q["verts"])), u)) > 1e-12 * q["length"]:
                    break
                rest.remove(e)
                v = next(k for k in q["verts"] if k != v)
        if not rest:
            raise ValueError(f"the profile of a {what} runs along its direction only, so there is no web between them")
        if len(rest) < len(w.free_edges):
            w = _core.Body.of([], rest, [])
            deg = [v for e in rest for v in self._m.edge_info(e)["verts"]]
            ends = [v for v in deg if deg.count(v) == 1]
            far = self._m.translate(w, d)
        closing = [self._m.polyline([p, tuple(a + b for a, b in zip(p, d))], False) for p in map(self._m.vexpr, ends)]
        f = self._m.face([self._m.wire([w, far, *closing], 1e-9 * self._size(w, far))])
        n = self._m.face_normal(f.free_faces[0])
        f = self._m.translate(f, tuple(-t / 2 * c for c in n))
        return self._m.extrude(f, tuple(t * c for c in n)), P

    def _rib_(self, s, profile, t, d):
        if not _val(t) > 0:
            raise ValueError("the thickness of a rib must be positive")
        w = profile._b
        L = 2 * self._size(s._b, w)
        web, P = self._web(profile, t, tuple(L * c for c in _unit(d)), "rib")
        for p in P:
            if self._m.classify(s._b, tuple(_val(c) for c in p)) < 0:
                raise ValueError("the ends of the rib profile must lie on or in the body, here (%.6g, %.6g, %.6g) does not" % tuple(_val(c) for c in p))
        mid = [self._m.edge_info(e)["mid"] for e in w.free_edges]
        out = [p for p in mid if self._m.classify(s._b, p) < 0]
        if not out:
            raise ValueError("the rib profile lies inside the body")
        part = self._part(self._m.boolean(web, s._b, 1), out, "the rib does not reach the body")
        u = [L * _val(c) for c in _unit(d)]
        if any(self._m.classify(part, tuple(a + b for a, b in zip(p, u))) >= 0 for p in mid):
            raise ValueError("the rib does not end at the body in the given direction")
        r = self._m.boolean(s._b, part, 0)
        self._warn_thin(r, (s, Shape(self, part)), "Let the ends of the profile reach into the body")
        return r

    def _groove_(self, s, profile, width, depth):
        if not _val(width) > 0:
            raise ValueError("the width of a groove must be positive")
        tool = self._web(profile, width, depth, "groove")[0]
        return self._removed(s._b, tool, "groove")


from . import arguments as _arguments  # noqa: E402

_arguments.install(Model, Shape)                                        # every argument is checked in the call, see there
