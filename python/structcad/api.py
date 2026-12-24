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

    # -- features
    def until(self, other, through=False):
        """Part of this solid from its start face up to another body.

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
        >>> m = Model(r=0.5)
        >>> leg = m.disk((0, 0, 0), m["r"]).extrude(9).until(m.sphere(1, (0, 0, 3)))
        >>> round(leg.volume, 6)
        1.622149
        """
        return self.model._new("_until", self, other, bool(through))

    def extrude_to(self, face, d=None, of=None):
        """Extrude this planar face up to the surface of another face.

        Parameters
        ----------
        face : str, callable or Face
            Where the extrusion ends: a tag, a rule ``f(face) -> bool``, or a face. A rule or a tag is evaluated again by
            `rebuild`, a face object cannot be.
        d : (3,) sequence of float or Expr, optional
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
            If a point of the outline does not reach the surface, the surface turns back along `d`, the end would contain the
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
        >>> m = Model(r=0.7)
        >>> wall = m.cylinder(2, 4, origin=(-2, 0, 3), axis=(1, 0, 0))
        >>> s = m.rect(m["r"], 0.5).extrude_to(lambda f: f.type == "cylinder", (0, 0, 1), of=wall)
        """
        return self.model._new("_extrude_to", self, face, None if d is None else tuple(d), of)

    def hole(self, radius, origin, axis=(0, 0, -1), depth=None, counterbore=None, countersink=None, tip=None):
        """Drill a round hole.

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

        Returns
        -------
        Shape
            The body without the hole.

        Raises
        ------
        ValueError
            If a size is not positive, the widening is not wider than the hole or deeper than it, or the hole does not meet
            the body.

        Notes
        -----
        The tool is one half section revolved about the axis, so all faces are planes, cylinders and cones.

        Examples
        --------
        >>> m = Model(r=0.2)
        >>> s = m.box(2, 2, 1).hole(m["r"], (1, 1, 1), counterbore=(0.4, 0.3))
        >>> round(s.volume, 6)
        3.761239
        """
        if counterbore is not None and countersink is not None:
            raise ValueError("a hole has either a counterbore or a countersink")
        if tip is not None and depth is None:
            raise ValueError("only a hole of given depth has a tip")
        return self.model._new("_hole", self, radius, tuple(origin), tuple(axis), depth, None if counterbore is None else tuple(counterbore), None if countersink is None else tuple(countersink), tip)

    def rib(self, profile, thickness, direction):
        """Add a rib between a profile and the body.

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

        See Also
        --------
        Shape.groove : the same with material removed.

        Notes
        -----
        The web between the profile and a copy moved along `direction` is thickened, cut by the body, and the piece
        next to the profile is fused with it.

        Examples
        --------
        >>> m = Model(t=0.1)
        >>> corner = m.box(3, 1, 0.2) + m.box(0.2, 1, 2)
        >>> s = corner.rib(m.line((0.2, 0.5, 1.2), (1.7, 0.5, 0.2)), m["t"], (-1, 0, -1))
        >>> round(s.volume, 6)
        1.035
        """
        return self.model._new("_rib", self, profile, thickness, tuple(direction))

    def groove(self, profile, width, depth):
        """Cut a groove along a planar profile.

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

        Examples
        --------
        >>> m = Model(w=0.2)
        >>> s = m.box(3, 1, 1).groove(m.line((-1, 0.5, 1), (4, 0.5, 1)), m["w"], (0, 0, -0.2))
        >>> round(s.volume, 6)
        2.88
        """
        return self.model._new("_groove", self, profile, width, tuple(depth))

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

    def polyhedron(self, points, faces):
        """Solid with plane faces.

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
        >>> m = Model(h=0.5)
        >>> p = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, m["h"])]
        >>> round(m.polyhedron(p, [[0, 1, 2], [0, 1, 3], [1, 2, 3], [2, 0, 3]]).volume, 6)
        0.083333
        """
        return self._new("_polyhedron", [tuple(p) for p in points], [list(f) for f in faces])

    def wedge(self, a, b, c, top=None, origin=(0, 0, 0)):
        """Box whose top face is smaller, larger or moved.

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

        Examples
        --------
        >>> m = Model(a=1.0)
        >>> round(m.wedge(m["a"], 2, 3, top=0.2).volume, 6)
        3.6
        """
        return self._new("_wedge", a, b, c, tuple(top) if isinstance(top, (tuple, list)) else top, tuple(origin))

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

    def loft(self, sections, ruled=False, solid=True, closed=False, tangents=None, spine=None):
        """Surface or solid through a sequence of sections.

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

        See Also
        --------
        Model.sweep, Shape.until

        Notes
        -----
        Sections with equal numbers of edges are joined edge by edge, from the first point of each. If the numbers
        differ, every section is divided at the fractions of its length where the others have corners, starting at the
        corner nearest in direction to the first corner of the section before. A section that runs the other way round is reversed.
        A full circle has no first point of its own and starts opposite to its neighbour.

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
        >>> m = Model(a=0.7)
        >>> cone = m.loft([m.disk((0, 0, 0), m["a"]), m.point((0.5, 0, 3))])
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
            if isinstance(t, str) or (isinstance(t, (tuple, list)) and len(t) == 2 and isinstance(t[0], str)):
                t = (t, 1.0) if isinstance(t, str) else t
                if t[0] != "normal":
                    raise ValueError("an end of a loft can be None, a vector, 'normal' or a shape")
                return ("normal", t[1])
            if isinstance(t, Shape) or (isinstance(t, (tuple, list)) and len(t) == 2):
                t = (t, 1.0) if isinstance(t, Shape) else t
                return ("faces", t[0], t[1])
            return ("vector", tuple(t))
        kw = {} if not closed and tangents is None else dict(closed=closed, ends=[end(t) for t in tangents or ()])
        return self._new("_loft", list(sections), ruled, solid, **kw)

    def sweep(self, section, path, frame="minimal", guide=None, contact=False, match="plane", twist=None, scale=None, corners="mitre", bend=None, at=None):
        """Move a section along a path.

        Parameters
        ----------
        section : Shape or sequence of Shape
            Face, for a solid, or wire, for a sheet. Several sections are blended along the path; each stands where its plane
            meets the path.
        path : Shape
            Wire of lines, arcs and splines, open or closed. It starts at the section.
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
        corners : {"mitre", "round"}, default "mitre"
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
        >>> m = Model(r=0.1)
        >>> path = m.polyline([(0, 0, 0), (1, 0, 0), (1, 1, 0)])
        >>> s = m.sweep(m.disk((0, 0, 0), m["r"], normal=(1, 0, 0)), path)
        >>> round(s.volume, 6)
        0.062832
        """
        o = {}
        if isinstance(section, (list, tuple)):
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
        elif isinstance(frame, (tuple, list)):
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
            o["twist"] = [tuple(q) for q in twist] if isinstance(twist, (tuple, list)) else [(0.0, 0.0), (1.0, twist)]
        if scale is not None:
            o["scale"] = [tuple(q) for q in scale] if isinstance(scale, (tuple, list)) else [(0.0, 1.0), (1.0, scale)]
        if corners not in ("mitre", "round"):
            raise ValueError("corners must be 'mitre' or 'round'")
        if corners == "round":
            o["round"] = True
        if bend is not None:
            o["bend"] = bend
        if at is not None:
            if "more" not in o or len(at) != len(o["more"]) + 1:
                raise ValueError("at needs one place on the path (0 to 1) for each of several sections")
            o["at"] = list(at)
        return self._new("_sweep", section, path, **o)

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
    def _wire_(self, parts): return self._m.wire([p._b for p in parts], 1e-7 * max(1e-300, max(_np.linalg.norm(p.bbox[1] - p.bbox[0]) for p in parts)))
    def _face_(self, w): return self._m.face([q._b for q in w])
    def _nurbs_(self, *a): return self._m.nurbs_face(*a)
    def _sphere_(self, c, r): return self._m.sphere(c, (1, 0, 0), (0, 1, 0), r)
    def _extrude_(self, s, d): return self._m.extrude(s._b, d)
    def _revolve_(self, s, o, a, ang, full): return self._m.revolve(s._b, o, a, ang, full)
    def _loft_(self, s, ruled, solid, closed=False, ends=()):
        return self._m.loft([q._b for q in s], ruled, solid, closed, [tuple(x._b if isinstance(x, Shape) else x for x in e) for e in ends])

    def _sweep_(self, s, p, **o):
        o = {k: v._b if isinstance(v, Shape) else [q._b for q in v] if k == "more" else v for k, v in o.items()}
        return self._m.sweep(s._b, p._b, o)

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
            if face.model is not self:
                raise ValueError("rebuild: select the face with a tag or a rule (face=lambda f: ...) and give the shape it belongs to (of=...)")
            return face.index
        if of is None:
            raise ValueError("a face given by a tag or a rule needs the shape it belongs to (of=...)")
        sel = [f for f in of.faces if (face in f.tags if isinstance(face, str) else face(f))]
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

    def _hole_(self, s, r, o, axis, depth, bore, sink, tip):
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
        return self._removed(s._b, tool, "hole")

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
        closing = [self._m.polyline([p, tuple(a + b for a, b in zip(p, d))], False) for p in P]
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
        return self._m.boolean(s._b, part, 0)

    def _groove_(self, s, profile, width, depth):
        if not _val(width) > 0:
            raise ValueError("the width of a groove must be positive")
        tool = self._web(profile, width, depth, "groove")[0]
        return self._removed(s._b, tool, "groove")
