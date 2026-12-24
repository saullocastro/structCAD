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
    """Immutable set of solids, sheets, wires and points of one model."""

    def __init__(self, model, body, recipe=None):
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

    # -- distances
    def distance(self, other):
        """Smallest distance to another shape, with the two nearest points.

        Works between any two shapes of one model: points, wires, sheets and solids. Shapes that touch or intersect have the distance 0 and a
        common point; a shape inside a solid intersects it.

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
        *Bounds.* The faces are covered by the triangles of their facets, the edges by segments. For a triangle with the ranges du and dv in the chart, a
        point of the surface S is within

            e = (max|S_uu| du^2 + 2 max|S_uv| du dv + max|S_vv| dv^2) / 8

        of the plane triangle. The maxima are closed formulas for planes, cones, spheres and tori, and come from the differences of the control
        points for NURBS faces. Where a triangle ends at a curved edge, 1.5 times the distance of the edge from the middle of its chord is added. The
        distance of two triangles less both deviations is a lower bound for the pieces of the faces. The best pair of boxes or triangles is
        divided first (branch and bound), until no lower bound is below the best solution. Two bounds are sharp for smooth minima: |x - y| >= n . (x - y)
        with the direction n of the best solution, and the distance between the centres, axes and planes of analytic surfaces.
        For edges and for offset NURBS faces (sampled second derivatives) the bound relies on samples and is not a strict proof.

        *Solutions.* From the best triangles Newton's method minimises |x - y| on the exact surfaces and curves; a point that leaves the outline of its face
        continues on the edge, and the other way round. Next to contact, where this minimum is flat, the direction n and the distance t are unknowns as
        well: all tangents perpendicular to n, x - y = t n, |n| = 1. This system stays regular at t = 0. Distances below 1e-13 of the size count as 0.

        *Derivatives.* The distance is a minimum over the places of both points, so these places may be held (envelope theorem):
        dD/dp = n . (dx/dp - dy/dp), n = (x - y) / D, with x and y at fixed chart coordinates or edge fractions. With several solutions, D is
        differentiable only if all of them give the same value (Danskin's theorem [1]_); otherwise, and at contact, the derivative is NaN and
        `not_differentiable` says why. Shapes with common material have the derivative 0. Sets of solutions, as between parallel faces, are
        checked at the corners of their overlap.

        References
        ----------
        .. [1] J. M. Danskin, "The Theory of Max-Min and its Application to Weapons Allocation Problems", Springer, 1967, chapter "The directional
           derivative".

        Examples
        --------
        >>> m = Model(r=1.0, x=3.0)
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
        >>> Model().sphere(1.0).distances([(3, 0, 0), (0, 0, 0.5)]).value
        array([ 2. , -0.5])
        """
        from .near import distances
        return distances(self, points, signed, gradient)

    def interferes(self, other, touching=False):
        """True if the shapes have material in common.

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
        if two faces coincide with their material on the same side. Faces that cross at the angle t with the sum k of their curvatures are
        t^2 / (2 k) deep in each other; less than 1e-9 of the size counts as touching.

        Examples
        --------
        >>> m = Model()
        >>> a, b = m.box(1, 1, 1), m.box(1, 1, 1, origin=(1, 0, 0))
        >>> a.interferes(b), a.interferes(b, touching=True)
        (False, True)
        """
        from .near import interferes
        return interferes(self, self._other(other), touching)

    def thickness(self, points, measure="ray"):
        """Wall thickness of a solid at points of its boundary.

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
        The ball at the point x with the inward normal n reaches the boundary point y if its radius is |y - x|^2 / (2 n . (y - x)). Starting with half the
        ray length or the smallest radius of curvature at x, the boundary point nearest to the centre gives the next, smaller radius, until none is
        inside the ball [1]_. The ball is never thicker than the ray. Next to a sharp convex edge it shrinks to zero, although no wall is thin there; `facing` tells
        these places from thin walls. At an edge the normal of one of its faces is used.

        References
        ----------
        .. [1] J. Ma, S. W. Bae, S. Choi, "3D medial axis point approximation using nearest neighbors and the normal field", The Visual Computer 28
           (2012) 7-19.

        Examples
        --------
        >>> Model().box(4, 4, 0.3).thickness([(2, 2, 0.3)]).value
        array([0.3])
        """
        from .near import thickness
        return thickness(self, points, measure)

    def min_thickness(self, mesh, measure="ray", facing=-0.5):
        """Smallest wall thickness of a solid at the centres of the surface triangles of a mesh.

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
        >>> m = Model()
        >>> round(float((m.box(4, 4, 1) - m.box(2, 2, 1, origin=(1, 1, 0.2))).min_thickness(0.5).value), 12)
        0.2
        """
        from .near import min_thickness
        return min_thickness(self, mesh, measure, facing)

    # -- defects
    def check(self, tol=None):
        """Lists the defects of the shape.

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
            - "unsewn edge": free edges of sheets that lie on each other without being joined (their distance);
            - "tiny edge" (length), "tiny face" (extent), "sliver face" (mean width);
            - "vertex off its edge", "edge off its face", "open outline" (the largest gap);
            - "outline crosses itself", "faces cross" (the remaining distance at the point); "no triangulation": the outline cannot be filled.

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
        >>> Model().box(1, 1, 1).check()
        []
        """
        from .near import check
        return check(self, tol)

    def heal(self, tol=None):
        """Sews faces that meet within a tolerance into sheets and solids and removes tiny edges and slivers.

        Parameters
        ----------
        tol : float, optional
            Vertices closer than this are merged, edges closer than three times this are joined. By default the smallest of 1e-7, 1e-6, 1e-5 and
            1e-4 of the size that leaves the fewest open edges.

        Returns
        -------
        Shape
            Closed parts become solids, with their cavities; open ones stay sheets. Faces, tags and expressions are kept.

        Raises
        ------
        ValueError
            If the outline of a face has a gap larger than the tolerance.

        Warns
        -----
        DegenerateTopologyWarning
            From `measure` and meshes of the result, if faces that continue each other smoothly do so only at the present parameter values.

        See Also
        --------
        check, Model.collect

        Notes
        -----
        It is the sewing of `Model.read_iges`: vertices within the tolerance form groups (chains included), edges are divided at the vertices of others, and
        parts of edges between the same groups are joined if they are close to each other. Each group keeps one of its vertices and each joined edge one of its curves, with their
        expressions. If this curve misses one of its two faces, or would for other parameter values, and the faces cross at an angle, the edge becomes their exact
        intersection, and its ends the common points of the surfaces around them. Faces that continue each other smoothly can miss their
        common edge by up to the tolerance. Edges shorter than four times the tolerance disappear, and so do faces whose outline collapses. Shells with faces
        turned round or that enclose the outside are put right. Faces of open sheets keep their normals, so `check` can report "orientation" for the
        result. Self-intersections and wrong surfaces are reported by `check`, not repaired.

        Examples
        --------
        >>> m = Model(a=2.0)
        >>> s = m.collect([m.rect(m["a"], 1, normal=(0, 0, -1), xdir=(1, 0, 0), origin=(0, 1, 0)), m.rect(m["a"], 1, xdir=(1, 0, 0), origin=(0, 0, 1)),
        ...                m.polyline([(0, 0, 0), (m["a"], 0, 0), (m["a"], 1, 0), (0, 1, 0)], closed=True).extrude(1)]).heal()
        >>> len(s.solids), round(s.volume, 12)
        (1, 2.0)
        """
        return self.model._new("_heal", self, tol)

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

    def collect(self, shapes):
        """One shape from several, side by side and not joined (see `Shape.heal` to sew them, `fuse` and `fragment` for Booleans).

        Parameters
        ----------
        shapes : sequence of Shape

        Returns
        -------
        Shape

        Examples
        --------
        >>> m = Model()
        >>> len(m.collect([m.box(1, 1, 1), m.box(1, 1, 1, origin=(3, 0, 0))]).solids)
        2
        """
        if not len(shapes):
            raise ValueError("no shapes given")
        return self._new("_collect", list(shapes))

    def clearance(self, parts, minimum=0.0):
        """Pairs of parts of an assembly that are closer than a given distance.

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
        >>> m = Model()
        >>> [(c.i, c.j, c.state) for c in m.clearance([m.box(1, 1, 1, origin=(x, 0, 0)) for x in (0, 1, 2.1, 5)], 0.2)]
        [(0, 1, 'touch'), (1, 2, 'near')]
        """
        from .near import clearance
        return clearance(list(parts), minimum)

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
    def _wire_(self, parts): return self._m.wire([p._b for p in parts], 1e-7 * max(1e-300, max(_np.linalg.norm(p.bbox[1] - p.bbox[0]) for p in parts)))
    def _face_(self, w): return self._m.face([q._b for q in w])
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

    def _collect_(self, shapes):
        b = shapes[0]._b
        for s in shapes[1:]:
            b = b.merged(s._b)
        return b

    def _heal_(self, s, tol):
        from .near import heal
        if tol is not None and not tol > 0:
            raise ValueError("the tolerance must be positive")
        return heal(self._m, s._b, tol)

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
