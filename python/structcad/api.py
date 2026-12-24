"""Python interface: a Model owns parameters; every operation returns an immutable Shape and records its recipe,
so any shape can be rebuilt for other parameter values (new topology) and any mesh can be morphed (same topology)."""
import math as _math
import warnings as _warnings
import numpy as _np
from . import _core
from ._core import Expr, sqrt, sin, cos, tan, asin, acos, atan2, exp, log

__all__ = ["Model", "Shape", "Face", "Edge", "Vertex", "Expr", "sqrt", "sin", "cos", "tan", "asin", "acos", "atan2", "exp", "log", "rad",
           "DegenerateTopologyWarning"]


def rad(deg):
    """Degrees to radians, for numbers and expressions."""
    return deg * (_math.pi / 180.0)


class DegenerateTopologyWarning(UserWarning):
    """The shape is exactly at a change of topology, so derivatives with respect to some parameters do not exist."""


def _val(e):
    return e.value if isinstance(e, Expr) else float(e)


def _vsub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _unit(a):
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


class _Entity:
    def __init__(self, model, index):
        self.model, self.index = model, index

    def __eq__(self, o):
        return type(self) is type(o) and self.model is o.model and self.index == o.index

    def __hash__(self):
        return hash((type(self).__name__, self.index))

    def __repr__(self):
        return f"<{type(self).__name__} {self.index}>"


class Vertex(_Entity):
    @property
    def point(self):
        return self.model._m.vertex_x(self.index)

    @property
    def expr(self):
        """Coordinates as expressions: usable to define further geometry."""
        return self.model._m.vexpr(self.index)


class Edge(_Entity):
    @property
    def _i(self):
        return self.model._m.edge_info(self.index)
    type = property(lambda s: s._i["type"])
    midpoint = property(lambda s: s._i["mid"])
    tags = property(lambda s: s._i["tags"])
    vertices = property(lambda s: [Vertex(s.model, i) for i in s._i["verts"]])

    @property
    def length(self):
        return self.model._m.props(_core.Body.of([], [self.index], []), 1)[0][0]

    def at(self, f):
        return self.model._m.edge_point(self.index, f)

    def tangent(self, f=0.5):
        return self.model._m.edge_tangent(self.index, f)

    def expr(self, f):
        return self.model._m.eexpr(self.index, f)

    def tag(self, name):
        self.model._m.tag_edge(self.index, name)
        return self


class Face(_Entity):
    @property
    def _i(self):
        return self.model._m.face_info(self.index)
    type = property(lambda s: s._i["type"])
    tags = property(lambda s: s._i["tags"])
    point = property(lambda s: s._i["point"], doc="a point inside the face")
    normal = property(lambda s: s._i["normal"], doc="chart normal at .point")

    @property
    def edges(self):
        r = []
        for loop in self._i["loops"]:
            for e, _ in loop:
                if Edge(self.model, e) not in r:
                    r.append(Edge(self.model, e))
        return r

    @property
    def area(self):
        return self.model._m.props(_core.Body.of([self.index], [], []), 2)[0][0]

    @property
    def center(self):
        return tuple(self.model._m.props(_core.Body.of([self.index], [], []), 2)[0][1:4])

    def tag(self, name):
        self.model._m.tag_face(self.index, name)
        return self


class Shape:
    """Immutable set of solids, sheets, wires and points of one model.

    `info` is a dict with what the operation that made the shape reports, for example the achieved error of an approximation."""

    def __init__(self, model, body, recipe=None):
        self.info = {}
        if isinstance(body, tuple):
            body, self.info = body
        self.model, self._b, self._recipe = model, body, recipe

    # -- content
    @property
    def solids(self):
        return [Shape(self.model, self._b.solid(i)) for i in range(self._b.n_solids)]

    def _ent(self):
        return self.model._m.entities(self._b)

    @property
    def faces(self):
        return [Face(self.model, i) for i in self._ent()[0]]

    @property
    def edges(self):
        return [Edge(self.model, i) for i in self._ent()[1]]

    @property
    def vertices(self):
        return [Vertex(self.model, i) for i in self._ent()[2]]

    @property
    def dim(self):
        return 3 if self._b.n_solids else 2 if self._b.free_faces else 1 if self._b.free_edges else 0

    def faces_with(self, tag):
        return [f for f in self.faces if tag in f.tags]

    def __repr__(self):
        f, e, v = self._ent()
        return f"<Shape solids={self._b.n_solids} faces={len(f)} edges={len(e)} vertices={len(v)}>"

    # -- Boolean operations
    def _bool(self, o, op):
        return self.model._new("_boolean", self, o, op)

    def fuse(self, o):
        return self._bool(o, 0)

    def cut(self, o):
        return self._bool(o, 1)

    def common(self, o):
        return self._bool(o, 2)

    def fragment(self, o):
        """Non-manifold union: all pieces are kept and share faces, edges and vertices."""
        return self._bool(o, 3)
    __add__, __sub__, __and__, __or__ = fuse, cut, common, fragment

    def unify(self):
        """Merge neighbouring coplanar faces and collinear edges, if they stay so for all parameter values."""
        return self.model._new("_unify", self)

    # -- planar wires
    @property
    def loops(self):
        """Connected parts of a wire, each as a Shape (list)."""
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

    def offset_wire(self, distance, joint="round", normal=None):
        """Parallel wire at a distance from a planar wire, without the parts that would be too close to it.

        Parameters
        ----------
        distance : float or Expr
            Distance (length), not zero. Closed wire: positive outwards, negative inwards. Open wire: positive to the right of its
            direction, seen against `normal`.
        joint : {"round", "sharp", "natural"}, optional
            How the gaps at corners are closed: by arcs around the corner (default); by the tangents of both edges, up to their crossing; by
            the edges themselves, where lines go on as lines, arcs as circles and other curves as their tangents.
        normal : sequence of 3 float or Expr, optional
            Normal of the plane; needed for the side of an open wire and for a straight wire that is not in a plane z = const. Default: the
            normal with a positive largest component, as in `Model.face`.

        Returns
        -------
        Shape
            Wire. It can consist of several parts, ``info["loops"]`` tells how many and `loops` gives them.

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
        Lines and circles stay exact, other curves are interpolated to 1e-11 of the size. The moved edges and joints form a closed chain.
        The number of its turns around the points next to it changes by one at each crossing; the border between one and zero is
        the result. For round joints this is the set of points at the given distance from a closed wire, which has the perimeter
        P + 2 pi d outside a convex wire of perimeter P [1]_. Parts of edges with a smaller radius of curvature than the distance disappear.

        References
        ----------
        .. [1] J. Steiner, Ueber parallele Flaechen, Monatsbericht der Akademie der Wissenschaften zu Berlin, 1840, pp. 114-118.

        Examples
        --------
        >>> m = sc.Model(t=0.1)
        >>> w = m.polyline([(0, 0, 0), (4, 0, 0), (0, 3, 0)], closed=True)
        >>> frame = m.face(w, w.offset_wire(-m["t"]))
        """
        if joint not in ("round", "sharp", "natural"):
            raise ValueError("joint must be 'round', 'sharp' or 'natural'")
        return self.model._new("_offset_wire", self, distance, ("round", "sharp", "natural").index(joint), None if normal is None else tuple(normal))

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
        >>> w = m.polyline([(0, 0, 0), (4, 0, 0), (4, 3, 0), (0, 3, 0)], closed=True).fillet_corners(0.5)
        """
        return self.model._new("_corners", self, corners, radius, radius, False)

    def chamfer_corners(self, length, corners=None, length2=None):
        """Cut the corners of a planar wire with straight lines.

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

        Examples
        --------
        >>> w = m.polyline([(0, 0, 0), (4, 0, 0), (4, 3, 0)]).chamfer_corners(0.5)
        """
        return self.model._new("_corners", self, corners, length, length if length2 is None else length2, True)

    def trim(self, start=None, end=None):
        """Shorten an open planar wire at its ends.

        Parameters
        ----------
        start, end : float, Expr or Shape, optional
            Length to take off, measured along the wire, or a wire in the same plane where it has to stop. If that crosses the wire several times, the
            longest cut is made. Default: the end stays.

        Returns
        -------
        Shape
            Shorter wire.

        Raises
        ------
        ValueError
            If the wire is closed, nothing is left, or the cutting wire does not cross it.

        See Also
        --------
        extend

        Examples
        --------
        >>> w = m.line((0, 0, 0), (4, 0, 0)).trim(start=1, end=m.line((3, -1, 0), (3, 1, 0)))
        >>> round(w.length, 9)
        2.0
        """
        return self.model._new("_ends", self, start, end, None)

    def extend(self, start=None, end=None, natural=False):
        """Lengthen an open planar wire at its ends.

        Parameters
        ----------
        start, end : float, Expr or Shape, optional
            Length to add, or a wire in the same plane to reach. Default: the end stays.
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

        Examples
        --------
        >>> w = m.line((0, 0, 0), (1, 0, 0)).extend(end=m.line((3, -1, 0), (3, 1, 0)))
        >>> round(w.length, 9)
        3.0
        """
        return self.model._new("_ends", self, start, end, bool(natural))

    # -- open sheets
    def outline(self, edges=None):
        """Wire of the free edges of a sheet: those with a single face.

        Parameters
        ----------
        edges : callable, optional
            Rule edge -> bool that selects among the free edges, for sheets with several holes. Default: all free edges.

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
        >>> rim = m.cylinder(1, 2).outline()
        Traceback (most recent call last):
        ValueError: a solid has no free edges
        """
        return self.model._new("_outline", self, edges)

    def fill_hole(self, edges=None, continuity=1, points=()):
        """Close a hole of a sheet with a smooth patch.

        Parameters
        ----------
        edges : callable, optional
            Rule edge -> bool that selects the free edges around the hole. Default: all free edges, which must form one loop.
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

        Examples
        --------
        >>> ball = m.arc((0, 0, 0), 5, -1.5707963267948966, 1.0, normal=(0, -1, 0)).revolve()   # open at the top
        >>> closed = ball.fill_hole(continuity=2)
        """
        return self.model._new("_fill_hole", self, edges, continuity, [tuple(p) for p in points])

    # -- blends: edges are given as Edge objects, a tag, or a rule edge -> bool; the rule is evaluated again in rebuild()
    def fillet(self, radius, edges=None, between=None, method=None):
        """Rolling-ball fillet of the given edges (default: all) and of the edges that continue them smoothly.

        For a variable radius give radius=(r1, r2) and between=(p1, p2): the radius varies linearly from r1 to r2 along the
        direction from point p1 to point p2. method: "exact" uses exact cylinders, tori and spheres (straight edges between
        planes with their corners, circular edges between coaxial faces), "general" a rational surface accurate to 1e-9 of
        the size (any edge between planes, cylinders, cones, spheres and tori; two or three edges may meet at a corner if the
        radius is constant); by default the exact one where possible."""
        if method not in (None, "exact", "general"):
            raise ValueError("method must be 'exact' or 'general'")
        if isinstance(radius, (tuple, list)):
            if between is None or len(radius) != 2 or len(between) != 2:
                raise ValueError("a variable radius needs radius=(r1, r2) and between=(p1, p2)")
            return self.model._new("_fillet", self, edges, tuple(radius), (tuple(between[0]), tuple(between[1])), "general")
        return self.model._new("_fillet", self, edges, radius, None, method)

    def chamfer(self, length, edges=None, length2=None):
        return self.model._new("_blend", self, edges, length, length if length2 is None else length2, True)

    # -- offsets
    def offset(self, distance):
        """Solid with every face moved outwards by `distance` (inwards if negative), with sharp corners."""
        return self.model._new("_offset", self, distance)

    def shell(self, thickness, open=None, outward=False):
        """Hollow solid with walls of the given thickness. The faces in `open` (Face objects, a tag, or a rule face -> bool)
        are removed; without any, the cavity is closed. The wall lies inside the shape, or outside with `outward`."""
        return self.model._new("_shell", self, thickness, open, outward)

    def thicken(self, thickness, side="mid"):
        """Solid of constant thickness from a sheet, which is its mid-surface, or its lower ("above") or upper ("below") face.
        "above" is the side of the normal of the first face. Faces are tagged "above", "below" and "side"."""
        if side not in ("mid", "above", "below"):
            raise ValueError("side must be 'mid', 'above' or 'below'")
        return self.model._new("_thicken", self, thickness, side)

    # -- transformations
    def translate(self, x, y=0.0, z=0.0):
        return self.model._new("_translate", self, (x, y, z))

    def rotate(self, angle, axis=(0, 0, 1), origin=(0, 0, 0)):
        """Rotation by `angle` in radians."""
        return self.model._new("_rotate", self, angle, tuple(axis), tuple(origin))

    def mirror(self, normal, origin=(0, 0, 0)):
        return self.model._new("_mirror", self, tuple(normal), tuple(origin))

    def scale(self, s, origin=(0, 0, 0)):
        s = tuple(s) if isinstance(s, (tuple, list)) else (s, s, s)
        return self.model._new("_scale", self, s, tuple(origin))

    def extrude(self, d):
        return self.model.extrude(self, d)

    def revolve(self, *a, **k):
        return self.model.revolve(self, *a, **k)

    def tag(self, name):
        """Tag all faces (or edges, for wires)."""
        return self.model._new("_tag", self, name)

    # -- measures; each has a companion returning derivatives with respect to all parameters
    def _props(self, dim=None):
        dim = dim or self.dim
        v, d = self.model._m.props(self._b, dim)
        return _np.array(v), _np.array(d).reshape(10, -1)

    volume = property(lambda s: float(s._props(3)[0][0]))
    area = property(lambda s: float(s._props(2)[0][0]))
    length = property(lambda s: float(s._props(1)[0][0]))
    centroid = property(lambda s: s._props()[0][1:4])

    def degenerate_parameters(self):
        """{parameter: (mismatch, point)} for which the topology is accidental: any variation changes it, for example two
        faces that are coplanar only at the current values. Derivatives with respect to them are not valid."""
        if not hasattr(self, "_deg"):
            n = self.model._m.param_names
            self._deg = {n[k]: (d, x) for k, d, x in self.model._m.degenerate(self._b)}
        return self._deg

    def _warn_degenerate(self):
        d = self.degenerate_parameters()
        if d:
            k, (_, x) = next(iter(d.items()))
            _warnings.warn(f"the topology is accidental for {sorted(d)} (e.g. {k} at ({x[0]:.6g}, {x[1]:.6g}, {x[2]:.6g})): derivatives "
                           "with respect to these parameters are not valid; tie them together or change a value", DegenerateTopologyWarning, 3)

    def measure(self, dim=None):
        """dict with measure (length/area/volume), centroid, second moments about the origin, and their derivatives
        with respect to the parameters (last axis, order of model.names)."""
        self._warn_degenerate()
        v, d = self._props(dim)
        ix = [[4, 7, 8], [7, 5, 9], [8, 9, 6]]
        return dict(measure=v[0], centroid=v[1:4], moments=v[ix], d_measure=d[0], d_centroid=d[1:4], d_moments=d[ix])

    @property
    def inertia(self):
        """Inertia tensor about the centroid (unit density)."""
        m = self.measure()
        c, S = m["centroid"], m["moments"]
        S = S - m["measure"] * _np.outer(c, c)
        return _np.trace(S) * _np.eye(3) - S

    @property
    def bbox(self):
        """Axis-aligned box (min, max); for curved shapes it can exceed the exact box by the facet deviation."""
        return tuple(_np.array(x) for x in self.model._m.bbox(self._b))

    def contains(self, p):
        """1 inside, 0 on the boundary, -1 outside."""
        return self.model._m.classify(self._b, tuple(float(x) for x in p))

    # -- meshing, rebuilding
    def mesh(self, size, **kw):
        from .mesh import mesh_shape
        return mesh_shape(self, size, **kw)

    def rebuild(self, **params):
        """Same recipe in a new model with other parameter values; the topology is computed again."""
        return self.model.at(**params)._replay(self)

    def export(self, path, **kw):
        from .io import export
        return export(self, path, **kw)


class Model:
    def __init__(self, **params):
        self._m = _core.Model()
        self._p = {}
        self._over = {}
        self._cache = {}
        for k, v in params.items():
            self.param(k, v)

    # -- parameters
    def param(self, name, value):
        """Declare a design parameter and return it as an expression."""
        if name in self._p:
            raise ValueError(f"parameter {name!r} already exists")
        self._p[name] = self._m.param(name, float(self._over.get(name, value)))
        return self._p[name]

    def __getitem__(self, name):
        return self._p[name]

    @property
    def names(self):
        return list(self._p)

    @property
    def values(self):
        return dict(zip(self._m.param_names, self._m.param_values))

    # -- recipes
    def _new(self, op, *args, **kw):
        return Shape(self, getattr(self, op + "_")(*args, **kw), (op, args, kw))

    def at(self, **params):
        """Empty model with the same parameters at other values, used to replay recipes."""
        bad = set(params) - set(self._p)
        if bad:
            raise KeyError(f"unknown parameters {sorted(bad)}")
        m = Model()
        for k, v in self.values.items():
            m.param(k, params.get(k, v))
        m._src = self
        # replay the expression graph: expressions keep their node numbers relative to the source model
        m._map = {}
        return m

    def _replay(self, shape):
        key = id(shape)
        if key in self._cache:
            return self._cache[key]
        if shape._recipe is None:
            raise ValueError("this shape was not created by a recorded operation (e.g. an item of .solids)")
        op, args, kw = shape._recipe
        r = self._new(op, *[self._tr(a) for a in args], **{k: self._tr(v) for k, v in kw.items()})
        self._cache[key] = r
        self._keep = getattr(self, "_keep", []) + [shape]
        return r

    def _tr(self, a):
        if isinstance(a, Shape):
            return self._replay(a)
        if isinstance(a, Expr):
            return self._m.import_expr(self._src._m, a)
        if isinstance(a, (list, tuple)):
            return type(a)(self._tr(x) for x in a)
        return a

    # -- curves
    def point(self, p):
        return self._new("_point", tuple(p))

    def line(self, a, b):
        return self._new("_polyline", [tuple(a), tuple(b)], False)

    def polyline(self, pts, closed=False):
        return self._new("_polyline", [tuple(p) for p in pts], closed)

    def circle(self, center, radius, normal=(0, 0, 1), xdir=None):
        x, y, _ = _frame(normal, xdir)
        return self._new("_circle", tuple(center), x, y, radius)

    def ellipse(self, center, a, b, normal=(0, 0, 1), xdir=None):
        x, y, _ = _frame(normal, xdir)
        return self._new("_ellipse", tuple(center), x, y, a, b)

    def arc(self, center, radius, start, end, normal=(0, 0, 1), xdir=None):
        """Circular arc between angles start and end (radians, from xdir)."""
        x, y, _ = _frame(normal, xdir)
        return self._new("_arc", tuple(center), x, y, radius, start, end)

    def arc3(self, a, b, c):
        """Circular arc from a to c through b."""
        u, v = _vsub(b, a), _vsub(c, a)
        n = _cross(u, v)
        nn = _dot(n, n)
        if _val(nn) < 1e-24:
            raise ValueError("the three points are collinear")
        w = tuple((_dot(v, v) * p + _dot(u, u) * q) / (2 * nn) for p, q in zip(_cross(n, u), _cross(v, n)))
        ctr = tuple(p + q for p, q in zip(a, w))
        x = _unit(_vsub(a, ctr))
        y = _cross(_unit(n), x)
        d = _vsub(c, ctr)
        ang = atan2(_dot(d, y), _dot(d, x))
        if _val(ang) < 0:
            ang = ang + 2 * _math.pi
        r = sqrt(_dot(_vsub(a, ctr), _vsub(a, ctr)))
        return self._new("_arc", ctr, x, y, r, 0.0, ang)

    def spline(self, pts, closed=False, tangents=None):
        """Cubic interpolation; `tangents` = (start, end) derivative with respect to a parameter running from 0 to 1."""
        t = tangents or (None, None)
        return self._new("_spline", [tuple(p) for p in pts], closed, *t)

    def bspline(self, ctrl, degree=3, knots=(), weights=()):
        return self._new("_bspline", [tuple(p) for p in ctrl], degree, list(knots), list(weights))

    def parabola(self, vertex, focal, start, end, axis=(1, 0, 0), normal=(0, 0, 1)):
        """Arc of a parabola, exact.

        Parameters
        ----------
        vertex : sequence of 3 float or Expr
            Vertex of the parabola (length).
        focal : float or Expr
            Distance from the vertex to the focus (length), positive.
        start, end : float or Expr
            Distances of the end points from the axis (length), signed.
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
        With e1 the axis and e2 = normal x axis, the points are ``vertex + t**2 / (4 focal) e1 + t e2`` for t from `start` to
        `end`. A parabola is a polynomial of degree 2 in t, so three control points represent it exactly [1]_.

        References
        ----------
        .. [1] L. Piegl, W. Tiller, The NURBS Book, 2nd ed., Springer, 1997, chapter 7.

        Examples
        --------
        >>> m = sc.Model(f=1.0)
        >>> c = m.parabola((0, 0, 0), m["f"], -2, 2)
        """
        x, y, _ = _frame(normal, axis)
        return self._new("_parabola", tuple(vertex), x, y, focal, start, end)

    def hyperbola(self, center, a, b, start, end, axis=(1, 0, 0), normal=(0, 0, 1)):
        """Arc of one branch of a hyperbola, exact.

        Parameters
        ----------
        center : sequence of 3 float or Expr
            Centre of the hyperbola (length).
        a, b : float or Expr
            Semi-axes (length), positive: the vertex is at the distance `a` from the centre, the asymptotes have the slopes b / a.
        start, end : float or Expr
            Distances of the end points from the axis (length), signed.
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
        The points are ``center + a cosh(t) e1 + b sinh(t) e2`` with ``b sinh(t)`` from `start` to `end`. An arc from t0 to t1 is a
        rational curve of degree 2 with the weights 1, cosh((t1 - t0) / 2), 1, because of the addition theorem of cosh. It is
        the same construction as for circles with cos [1]_.

        References
        ----------
        .. [1] L. Piegl, W. Tiller, The NURBS Book, 2nd ed., Springer, 1997, chapter 7.

        Examples
        --------
        >>> m = sc.Model(a=1.0)
        >>> c = m.hyperbola((0, 0, 0), m["a"], 0.5, 0, 2)
        """
        x, y, _ = _frame(normal, axis)
        if not (_val(a) > 0 and _val(b) > 0):
            raise ValueError("the semi-axes of a hyperbola must be positive")

        def asinh(q):
            return log(q + sqrt(q * q + 1.0)) if _val(q) >= 0 else -log(sqrt(q * q + 1.0) - q)
        return self._new("_hyperbola", tuple(center), x, y, a, b, asinh(start / b), asinh(end / b))

    def helix(self, radius, pitch=None, turns=None, height=None, end_radius=None, origin=(0, 0, 0), axis=(0, 0, 1), xdir=None, left=False):
        """Helix, or a conical spiral with two different radii.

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
        abscissae of the angle. For a segment that turns by h = pi / 3 the remainder of the interpolation is
        ``r h**10 / (10! 2**19)`` = 8e-13 r [1]_, a little more with the end points included; it does not depend on the pitch.

        References
        ----------
        .. [1] P. J. Davis, Interpolation and Approximation, Dover, 1975, chapter III.

        Examples
        --------
        >>> m = sc.Model(p=2.0)
        >>> spring = m.sweep(m.disk((10, 0, 0), 0.5, normal=(0, 1, 0)), m.helix(10, pitch=m["p"], turns=3))
        """
        if sum(q is not None for q in (pitch, turns, height)) != 2:
            raise ValueError("give two of pitch, turns and height")
        if turns is None:
            if _val(pitch) == 0:
                raise ValueError("the pitch is zero: give the number of turns")
            turns = height / pitch
        elif height is None:
            height = pitch * turns
        x, y, n = _frame(axis, xdir)
        return self._new("_helix", tuple(origin), x, y, n, radius, radius if end_radius is None else end_radius, height, -turns if left else turns)

    def approximate(self, pts, tol=None, degree=3, n_ctrl=None, params=None):
        """B-spline curve near given points (least squares), from the first point to the last.

        Parameters
        ----------
        pts : sequence of points
            At least 2 points; every coordinate is a float or Expr (length).
        tol : float, optional
            Largest distance allowed between a point and the curve at its parameter (length). The number of control points grows
            until it is met.
        degree : int, optional
            Degree, 1 to 12. Default 3.
        n_ctrl : int, optional
            Fixed number of control points instead of `tol`, from degree + 1 to the number of points.
        params : sequence of float or Expr, optional
            Parameters of the points, increasing from 0 to 1. Default: chord length.

        Returns
        -------
        Shape
            Wire of one edge. ``info`` has "error", the largest distance at the points (length), and "n_ctrl".

        Raises
        ------
        ValueError
            If not exactly one of `tol` and `n_ctrl` is given, points coincide, or the parameters do not increase.

        See Also
        --------
        spline : curve through the points
        approximate_surface : the same for a grid of points

        Notes
        -----
        The control points minimise the sum of the squared distances at the parameters of the points, with the end points kept
        [1]_, section 9.4.1. Parameters and knots are expressions of the points, so the derivatives contain their motion too. The
        number of control points is a discrete choice: `rebuild` with `tol` can choose another one, which changes the curve
        by about `tol`. Give `n_ctrl` where the shape must depend smoothly on the parameters.

        References
        ----------
        .. [1] L. Piegl, W. Tiller, The NURBS Book, 2nd ed., Springer, 1997, chapter 9.

        Examples
        --------
        >>> c = m.approximate([(x, x * x, 0) for x in range(20)], tol=1e-3, params=[x / 19 for x in range(20)])
        >>> c.info["n_ctrl"]
        4
        """
        if (tol is None) == (n_ctrl is None):
            raise ValueError("give either tol or n_ctrl")
        return self._new("_approx", [tuple(p) for p in pts], degree, 0.0 if tol is None else tol, n_ctrl or 0, list(() if params is None else params))

    def surface_through(self, pts, degree=3, params=(None, None)):
        """Surface through a grid of points.

        Parameters
        ----------
        pts : sequence of rows of points
            ``pts[i][j]``, at least 2 x 2, every coordinate a float or Expr (length). A side of the grid may be a single point.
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
            If the points do not form a grid or neighbouring rows coincide.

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
        >>> s = m.surface_through([[(x, y, x * y) for y in range(4)] for x in range(5)])
        """
        return self._grid(pts, degree, 0.0, (0, 0), params)

    def approximate_surface(self, pts, tol=None, degree=3, n_ctrl=None, params=(None, None)):
        """B-spline surface near a grid of points (least squares); the points on the border of the grid are approximated by its
        border curves and the four corners are kept.

        Parameters
        ----------
        pts : sequence of rows of points
            ``pts[i][j]``, at least 2 x 2, every coordinate a float or Expr (length).
        tol : float, optional
            Largest distance allowed at the points (length).
        degree : int or (int, int), optional
            Degrees along i and j. Default 3.
        n_ctrl : (int, int), optional
            Fixed numbers of control points instead of `tol`.
        params : (sequence, sequence), optional
            Parameters of the rows and of the columns, increasing from 0 to 1. Default: averaged chord lengths.

        Returns
        -------
        Shape
            Sheet of one face. ``info`` has "error", the largest distance at the points (length), and "n_ctrl".

        Raises
        ------
        ValueError
            If not exactly one of `tol` and `n_ctrl` is given or the points do not form a grid.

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
        >>> s = m.approximate_surface(grid, tol=0.01)
        >>> s.info["error"] <= 0.01
        True
        """
        if (tol is None) == (n_ctrl is None):
            raise ValueError("give either tol or n_ctrl")
        if tol is not None and not tol > 0:
            raise ValueError("the tolerance must be positive")
        return self._grid(pts, degree, tol or 0.0, n_ctrl or (0, 0), params)

    def _grid(self, pts, degree, tol, n, params):
        nu, nv = len(pts), len(pts[0]) if len(pts) else 0
        if nu < 2 or nv < 2 or any(len(r) != nv for r in pts):
            raise ValueError("the points must form a grid of at least 2 x 2: rows of equal length")
        pu, pv = degree if isinstance(degree, (tuple, list)) else (degree, degree)
        return self._new("_approx_surf", [tuple(p) for r in pts for p in r], nu, nv, pu, pv, tol, *n, *(list(q or ()) for q in params))

    def wire(self, *parts):
        """Join curves whose ends coincide."""
        return self._new("_wire", list(parts))

    # -- faces and sheets
    def face(self, outer, *holes):
        return self._new("_face", [outer, *holes])

    def polygon(self, pts):
        return self.face(self.polyline(pts, closed=True))

    def rect(self, a, b, origin=(0, 0, 0), normal=(0, 0, 1), xdir=None):
        x, y, _ = _frame(normal, xdir)
        o = tuple(origin)
        P = [tuple(o[i] + s * a * x[i] + t * b * y[i] for i in range(3)) for s, t in ((0, 0), (1, 0), (1, 1), (0, 1))]
        return self.polygon(P)

    def disk(self, center, radius, normal=(0, 0, 1), xdir=None):
        return self.face(self.circle(center, radius, normal, xdir))

    def nurbs_face(self, ctrl, pu=3, pv=3, ku=None, kv=None, weights=None):
        nu, nv = len(ctrl), len(ctrl[0])
        pu, pv = min(pu, nu - 1), min(pv, nv - 1)

        def kn(p, n):
            return [0.0] * p + [i / (n - p) for i in range(n - p + 1)] + [1.0] * p
        w = [x for r in weights for x in r] if weights else []
        return self._new("_nurbs", pu, pv, nu, nv, ku or kn(pu, nu), kv or kn(pv, nv), [tuple(p) for r in ctrl for p in r], w)

    def coons(self, *curves):
        """One face through 3 or 4 boundary curves (bilinearly blended Coons patch).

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
        >>> s = m.coons(m.line((0, 0, 0), (1, 0, 0)), m.line((1, 0, 0), (1, 1, 1)), m.line((1, 1, 1), (0, 1, 0)), m.line((0, 1, 0), (0, 0, 0)))
        """
        return self._new("_coons", [self._one_edge(c, "a Coons patch") for c in curves])

    def gordon(self, us, vs):
        """One face through a net of curves that cross each other (Gordon surface).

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
        >>> us = [m.spline([(x, y, 0.1 * x * y) for x in range(4)]) for y in range(3)]
        >>> vs = [m.spline([(x, y, 0.1 * x * y) for y in range(3)]) for x in range(4)]
        >>> s = m.gordon(us, vs)
        """
        return self._new("_gordon", [self._one_edge(c, "a net of curves") for c in us], [self._one_edge(c, "a net of curves") for c in vs])

    @staticmethod
    def _one_edge(c, what):
        n = len(c._b.free_edges)
        if n != 1:
            raise ValueError(f"{what} needs wires of one edge each; one of them has {n} edges")
        return c

    def fill(self, boundary, support=None, continuity=None, points=()):
        """Smooth surface through a closed boundary.

        Parameters
        ----------
        boundary : Shape
            Closed wire, planar or not. It may have corners, but none that turns inwards, and at most 16 of them with `continuity` 0,
            10 with 1 and 8 with 2.
        support : Shape, optional
            Sheet or solid whose faces the patch continues. Its edges must be those of the wire: take the wire from `Shape.outline`.
        continuity : int, optional
            0: the edges only; 1: tangent to the faces of `support`; 2: with their curvature too. Default: 1 with `support`, else 0.
        points : sequence of points, optional
            Up to 20 points inside the boundary that the surface has to pass through (length).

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
        The patch is ``S = F + H0 (C - F) + H1 (D - F_r) + H2 (E - F_rr)`` in polar coordinates r, t around its centre. F is a polynomial
        of degree 8 to 11 of two variables that minimises the bending energy ``int |grad^2 F|^2`` (third derivatives for `continuity` 2)
        while it follows the boundary data closely, in the manner of thin plate splines [1]_. C is the boundary, D the derivative of F across it
        turned into the tangent plane of the neighbour, E the second derivative with the neighbour's normal curvature. The
        Hermite functions H0, H1 and H2 pass on these boundary values [2]_ and vanish with r**3 at the centre, so the faces join there and along
        their common edges as smoothly as F.

        The curves along the edges are interpolated with degree 9 to about 1e-11 of the size. The conditions are met along the
        whole boundary, up to that error, if the data at the corners agree. They cannot at a corner where the neighbours have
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
        >>> w = m.polyline([(0, 0, 0), (2, 0, 0.3), (2, 2, 0), (0, 2, 0.3)], closed=True)
        >>> s = m.fill(w, points=[(1, 1, 0.5)])
        """
        if continuity is None:
            continuity = 0 if support is None else 1
        if continuity and support is None:
            raise ValueError("continuity 1 or 2 needs the faces to continue (support)")
        return self._new("_fill", boundary, support, continuity, [tuple(p) for p in points])

    # -- files
    def read_step(self, path, units="mm"):
        """Solids and sheets of a STEP file, assemblies with their placements. Lengths are converted to the given unit
        (mm, cm, m, um, in, ft). Faces are tagged with the names in the file. The geometry has no parameters of its own."""
        from .step_in import read_step
        return self._new("_import", read_step(path, units))

    def read_iges(self, path, units="mm", tol=None):
        """Solids and sheets of an IGES file. Trimmed surfaces (the usual content) are sewn where their edges meet within tol
        (default: the smallest of 1e-7 to 1e-4 of the size that leaves the fewest open edges); closed shells become solids."""
        from .iges_in import read_iges
        b = read_iges(path, units, tol)
        try:
            return self._new("_import", b)
        except (ValueError, RuntimeError) as e:
            raise ValueError("; ".join([str(e)] + b.notes)) from None if b.notes else e

    def _import_(self, b):
        r, notes = _core.import_brep(self._m, b.curves, b.surfs, b.verts, b.edges, b.faces, b.groups, b.tol)
        for n in b.notes + notes:
            _warnings.warn(n, stacklevel=4)
        return r

    # -- primitives
    def box(self, a, b, c, origin=(0, 0, 0)):
        return self._new("_box", a, b, c, tuple(origin))

    def cylinder(self, radius, height, origin=(0, 0, 0), axis=(0, 0, 1), xdir=None):
        n = _unit(axis)
        return self.disk(origin, radius, axis, xdir).extrude(tuple(height * q for q in n))

    def cone(self, r1, r2, height, origin=(0, 0, 0), axis=(0, 0, 1), xdir=None):
        """Cone or frustum; a radius equal to the number 0 gives the apex."""
        x, _, n = _frame(axis, xdir)
        o = tuple(origin)

        def P(r, h):
            return tuple(o[i] + r * x[i] + h * n[i] for i in range(3))
        z1, z2 = _val(r1) == 0, _val(r2) == 0
        if z1 and z2:
            raise ValueError("both radii are zero")
        pts = [P(0.0, 0.0)] + ([] if z1 else [P(r1, 0.0)]) + ([] if z2 else [P(r2, height)]) + [P(0.0, height)]
        return self.polygon(pts).revolve(axis=n, origin=o)

    def sphere(self, radius, center=(0, 0, 0)):
        return self._new("_sphere", tuple(center), radius)

    def torus(self, R, r, center=(0, 0, 0), axis=(0, 0, 1), xdir=None):
        x, y, n = _frame(axis, xdir)
        c = tuple(center[i] + R * x[i] for i in range(3))
        return self.face(self.circle(c, r, normal=tuple(-q for q in y), xdir=x)).revolve(axis=n, origin=center)

    # -- features
    def extrude(self, shape, d):
        if not isinstance(d, (tuple, list)):
            d = (0.0, 0.0, d)
        return self._new("_extrude", shape, tuple(d))

    def revolve(self, shape, angle=None, axis=(0, 0, 1), origin=(0, 0, 0)):
        """Revolve by `angle` radians, or a full turn when angle is None."""
        return self._new("_revolve", shape, tuple(origin), tuple(axis), 0.0 if angle is None else angle, angle is None)

    def loft(self, sections, ruled=False, solid=True):
        return self._new("_loft", list(sections), ruled, solid)

    def sweep(self, section, path):
        """Sweep a face (solid) or a wire (sheet) along a wire, starting where the path starts. The section keeps its angle to the
        path and does not twist. Lines and circular arcs give exact surfaces, splines are followed to 1e-9 of the path length.
        Kinks are mitred. A closed path is possible if the section returns to its start, as it does for every planar path."""
        return self._new("_sweep", section, path)

    def fuse(self, shapes):
        r = shapes[0]
        for s in shapes[1:]:
            r = r.fuse(s)
        return r

    def fragment(self, shapes):
        r = shapes[0]
        for s in shapes[1:]:
            r = r.fragment(s)
        return r

    # -- implementation of the recorded operations
    def _point_(self, p): return self._m.point(p)
    def _polyline_(self, p, c): return self._m.polyline(p, c)
    def _circle_(self, c, x, y, r): return self._m.circle(c, x, y, r)
    def _ellipse_(self, c, x, y, a, b): return self._m.ellipse(c, x, y, a, b)
    def _arc_(self, c, x, y, r, a, b): return self._m.circ_arc(c, x, y, r, a, b)
    def _spline_(self, p, c, d0=None, d1=None): return self._m.spline(p, c, d0, d1)
    def _bspline_(self, p, d, k, w): return self._m.bspline(p, d, k, w)
    def _parabola_(self, o, x, y, f, a, b): return _core.parabola(self._m, o, x, y, f, a, b)
    def _hyperbola_(self, *a): return _core.hyperbola(self._m, *a)

    def _helix_(self, *a):
        b, e = _core.helix(self._m, *a)
        return b, dict(error=e)

    def _approx_(self, *a):
        b, e, n = _core.approx(self._m, *a)
        return b, dict(error=e, n_ctrl=n)

    def _approx_surf_(self, *a):
        b, e, nu, nv = _core.approx_surf(self._m, *a)
        return b, dict(error=e, n_ctrl=(nu, nv))

    def _wire_(self, parts): return self._m.wire([p._b for p in parts], 1e-7 * max(1e-300, max(_np.linalg.norm(p.bbox[1] - p.bbox[0]) for p in parts)))
    def _face_(self, w): return self._m.face([q._b for q in w])
    def _loop_(self, s, k):
        return _core.Body.of([], s._parts()[k], [])

    def _offset_wire_(self, s, d, joint, n):
        b, k = _core.offset_wire(self._m, s._b, d, joint, n)
        return b, dict(loops=k)

    def _corners_(self, s, rule, a, b, chamfer):
        if rule is None or callable(rule):
            sel = [v for v in s.vertices if rule is None or rule(v)]
        else:
            sel = list(rule)
            if any(v.model is not self for v in sel):
                raise ValueError("rebuild: select the corners with a rule (corners=lambda v: ...), not as a list")
        return _core.corners(self._m, s._b, [v.index for v in sel], a, b, chamfer)

    def _ends_(self, s, a, b, natural):
        if a is None and b is None:
            raise ValueError("give a length or a wire for at least one end")
        a, b = (q._b if isinstance(q, Shape) else q for q in (a, b))
        return _core.trim(self._m, s._b, a, b) if natural is None else _core.extend(self._m, s._b, a, b, natural)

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
        sel = [e.index for e, k in n.items() if k == 1 and (rule is None or rule(e))]
        if not sel:
            raise ValueError("no free edge selected")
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
    def _sphere_(self, c, r): return self._m.sphere(c, (1, 0, 0), (0, 1, 0), r)
    def _extrude_(self, s, d): return self._m.extrude(s._b, d)
    def _revolve_(self, s, o, a, ang, full): return self._m.revolve(s._b, o, a, ang, full)
    def _loft_(self, s, r, c): return self._m.loft([q._b for q in s], r, c)
    def _sweep_(self, s, p): return self._m.sweep(s._b, p._b)
    def _boolean_(self, a, b, op): return self._m.boolean(a._b, b._b, op)
    def _translate_(self, s, t): return self._m.translate(s._b, t)
    def _rotate_(self, s, a, ax, o): return self._m.rotate(s._b, o, ax, a)
    def _mirror_(self, s, n, o): return self._m.mirror(s._b, o, n)
    def _scale_(self, s, f, o): return self._m.scale(s._b, o, *f)

    def _unify_(self, s): return self._m.unify(s._b)

    def _thicken_(self, s, t, side):
        lo, hi = {"mid": (-t / 2, t / 2), "above": (0.0, t), "below": (-t, 0.0)}[side]
        return self._m.thicken(s._b, lo, hi)

    def _offset_(self, s, d): return self._m.offset(s._b, d, [])

    def _shell_(self, s, t, open, outward):
        if not _val(t) > 0:
            raise ValueError("the thickness must be positive")
        if open is None:
            sel = []
        elif callable(open):
            sel = [f for f in s.faces if open(f)]
        elif isinstance(open, str):
            sel = [f for f in s.faces if open in f.tags]
        else:
            sel = list(open)
            if any(f.model is not self for f in sel):
                raise ValueError("rebuild: select the faces with a tag or a rule (open=lambda f: ...), not as a list")
        if open is not None and not sel:
            raise ValueError("no faces selected")
        h, sel = t if outward else -t, [f.index for f in sel]
        w = self._m.shell(s._b, h, sel)
        if w is not None:
            return w
        o = self._m.offset(s._b, h, sel)
        return self._m.boolean(o, s._b, 1) if outward else self._m.boolean(s._b, o, 1)

    def _fillet_(self, s, edges, r, between, method):
        if between is None:
            if method != "general":
                try:
                    return self._blend_(s, edges, r, r, False)
                except (ValueError, RuntimeError):
                    if method == "exact" or not _val(r) > 0:
                        raise
            return self._m.fillet(s._b, self._edges(s, edges), r, (0.0, 0.0, 0.0), True, edges is None)
        (r1, r2), (p, q) = r, between
        d = [b - a for a, b in zip(p, q)]
        k = (r2 - r1) / (d[0] * d[0] + d[1] * d[1] + d[2] * d[2])
        g = [k * x for x in d]
        return self._m.fillet(s._b, self._edges(s, edges), r1 - (g[0] * p[0] + g[1] * p[1] + g[2] * p[2]), g, False, edges is None)

    def _edges(self, s, edges):
        if edges is None:
            sel = s.edges
        elif callable(edges):
            sel = [e for e in s.edges if edges(e)]
        elif isinstance(edges, str):
            sel = [e for e in s.edges if edges in e.tags]
        else:
            sel = list(edges)
            if any(e.model is not self for e in sel):
                raise ValueError("rebuild: select the edges with a tag or a rule (edges=lambda e: ...), not as a list")
        if not sel:
            raise ValueError("no edges selected")
        return [e.index for e in sel]

    def _blend_(self, s, edges, r, c, ch):
        return self._m.blend(s._b, self._edges(s, edges), r, c, ch)

    def _tag_(self, s, name):
        f, e, _ = self._m.entities(s._b)
        for i in f:
            self._m.tag_face(i, name)
        if not f:
            for i in e:
                self._m.tag_edge(i, name)
        return s._b

    def _box_(self, a, b, c, o):
        P = [(o[0] + s * a, o[1] + t * b, o[2]) for s, t in ((0, 0), (1, 0), (1, 1), (0, 1))]
        r = self._m.extrude(self._m.face([self._m.polyline(P, True)]), (0.0, 0.0, c))
        for f in self._m.entities(r)[0]:
            i = self._m.face_info(f)
            q = [(_val(i["point"][k]) - _val(o[k])) / _val(d) for k, d in enumerate((a, b, c))]
            k = min(range(6), key=lambda j: abs(q[j // 2] - j % 2))
            self._m.tag_face(f, ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")[k])
        return r
