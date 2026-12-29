"""STEP import (AP203, AP214 and AP242): solids and sheets with exact geometry, assemblies and units.

Use :meth:`structcad.api.Model.read_step`. This module turns the file into plain curves, surfaces, vertices, edges and
loops (:class:`Brep`), from which the kernel makes the topology of structCAD.

Notes
-----
*Data.* A curve is a dict with the key ``type``:

- ``"line"``: point ``o`` and unit direction ``ex``;
- ``"ellipse"``, also for circles: centre ``o``, unit axes ``ex`` and ``ey``, semi-axes ``a`` and ``b``;
- ``"nurbs"``: degree ``p``, clamped knots ``k`` on 0 to 1, points ``cp`` and weights ``w``, empty if all are equal.

A surface is a dict of :func:`simple_surface` or, with ``type`` equal to ``"nurbs"``, degrees ``pu`` and ``pv``, numbers of
points ``nu`` and ``nv``, knots ``ku`` and ``kv``, points ``cp`` with the index of v running fastest, and weights ``w``. The
optional key ``off`` is the distance of an offset surface.

*Topology.* The kernel needs edges with two different ends and faces laid out in one regular chart. Faces that go around
a cylinder, a cone, a torus or a closed spline surface, or that contain a pole, are therefore cut along lines of the
chart. Outlines that run the wrong way compared with their neighbours are reversed. Where two faces cross
at an angle and the curve of their edge in the file misses them by more than rounding, it is replaced by the exact
intersection of their surfaces, and the vertices are moved to the common points of the faces around them.
"""
import re
import numpy as np
from math import atan, cos, pi, sin, sqrt, tan
from . import _core

class Ref(int):
    """Reference to an entity, ``#number`` in the file."""


class Enum(str):
    """Enumeration value, ``.NAME.`` in the file, without the dots and in capitals."""


_DATA, _ENDSEC = re.compile(r"\bDATA\s*(?:\([^;]*\))?\s*;"), re.compile(r"ENDSEC(?<!\wENDSEC)\s*;")


def _decoded(s):
    """Text of a string with the codes of the standard for other characters."""
    s = re.sub(r"\\X2\\([0-9A-F]+)\\X0\\", lambda q: bytes.fromhex(q[1]).decode("utf-16-be", "replace"), s)
    s = re.sub(r"\\X\\([0-9A-F]{2})", lambda q: chr(int(q[1], 16)), s)
    return re.sub(r"\\S\\(.)", lambda q: chr(ord(q[1]) + 128), s).replace("\\\\", "\\")


def parse(text):
    """Read the entities of the DATA sections of a STEP file.

    Parameters
    ----------
    text : str
        Content of the file.

    Returns
    -------
    dict
        ``{number: {entity name: arguments}}``; complex entities have several names. Arguments are numbers, strings,
        :class:`Ref`, :class:`Enum`, lists, pairs ``(type, list)`` for typed values, and None for ``$`` and ``*``.

    Raises
    ------
    ValueError
        If the text is not a STEP file or has a syntax error.

    Examples
    --------
    >>> from structcad.step_in import parse
    >>> parse("ISO-10303-21; DATA; #1=POINT('a',(1.,2),.T.,$,#2); ENDSEC;")
    {1: {'POINT': ['a', [1.0, 2], 'T', None, 2]}}
    """
    return dict(_table(text).items())


def _table(text):
    """The same as a StepTable of the kernel, which makes the dicts when they are asked for."""
    if "/*" in text:
        text = re.sub(r"'(?:[^']|'')*'|/\*.*?\*/", lambda q: q[0] if q[0][0] == "'" else " ", text, flags=re.S)
    if "ISO-10303-21" not in text[:2000]:
        raise ValueError("not a STEP file")
    sections, i = [], text.find("DATA")
    while i >= 0:                                           # a pattern for the whole section would take longer than reading it
        a = _DATA.match(text, i)
        b = a and _ENDSEC.search(text, a.end())
        if b:
            sections.append(text[a.end():b.start()].encode("latin-1", "replace"))
        i = text.find("DATA", b.end() if b else i + 1)
    return _core.StepTable(sections, Ref, Enum, _decoded)


# ---------------------------------------------------------------- splines in homogeneous coordinates
def _insert(p, K, H, x):
    K = np.asarray(K, float)
    m = int(np.sum(K == x))
    for m in range(m, p):
        s = int(np.searchsorted(K, x, "right")) - 1
        n = len(H)
        Q = np.empty((n + 1,) + H.shape[1:])
        for i in range(n + 1):
            if i <= s - p:
                Q[i] = H[i]
            elif i > s - m:
                Q[i] = H[i - 1]
            else:
                a = (x - K[i]) / (K[i + p] - K[i])
                Q[i] = a * H[i] + (1 - a) * H[i - 1]
        K, H = np.insert(K, s + 1, x), Q
    return K, H


def _clamped(p, K, H):
    """Knots on [0, 1] with full multiplicity at the ends."""
    K, n = np.asarray(K, float), len(H)
    if len(K) != n + p + 1:
        raise ValueError(f"STEP: a spline has {len(K)} knots, {n + p + 1} expected")
    a, b = K[p], K[n]
    if K[0] != a or K[n + p] != b:
        K, H = _insert(p, K, H, a)
        K, H = _insert(p, K, H, b)
        i = int(np.searchsorted(K, a, "right")) - 1 - p
        j = int(np.searchsorted(K, b, "left")) - 1
        H = H[i:j + 1]
        K = np.r_[[a] * (p + 1), K[(K > a) & (K < b)], [b] * (p + 1)]
    return (K - a) / (b - a), H


def _arc_nurbs(o, x, y, a, b, t0=0.0, t1=2 * pi):
    """Ellipse arc as a rational quadratic spline: degree, knots, homogeneous points."""
    n = max(1, int(np.ceil((t1 - t0) / (pi / 2) - 1e-9)))
    h = (t1 - t0) / n
    H, K = [], [0.0] * 3
    for i in range(2 * n + 1):
        t, w = t0 + i * h / 2, cos(h / 2) if i % 2 else 1.0
        q = o + x * (a * cos(t) / w) + y * (b * sin(t) / w)
        H.append(np.r_[q * w, w])
    for i in range(1, n):
        K += [i / n] * 2
    return 2, np.array(K + [1.0] * 3), np.array(H)


def _nurbs_curve(p, K, H):
    w = H[:, 3]
    return dict(type="nurbs", p=int(p), k=list(map(float, K)), cp=(H[:, :3] / w[:, None]).tolist(), w=[] if np.ptp(w) < 1e-14 * abs(w[0]) else w.tolist())


def _nurbs_surface(pu, ku, pv, kv, H):
    w = H[..., 3]
    return dict(type="nurbs", pu=int(pu), pv=int(pv), nu=H.shape[0], nv=H.shape[1], ku=list(map(float, ku)), kv=list(map(float, kv)),
                cp=(H[..., :3] / w[..., None]).reshape(-1, 3).tolist(), w=[] if np.ptp(w) < 1e-14 * abs(w.flat[0]) else w.ravel().tolist())


def _unit(v):
    return v / np.linalg.norm(v)


class Brep:
    """Boundary representation that is handed to the kernel.

    Parameters
    ----------
    data : structcad._core.BRep, optional
        The same data in the kernel; the lists are made from it when they are asked for. Empty lists by default.

    Attributes
    ----------
    curves, surfs : list of dict
        Curves and surfaces, see the notes of the module.
    verts : list
        Coordinates of the vertices.
    edges : list of tuple
        ``(curve, v0, v1, same)``: numbers of the curve and of both ends; ``same`` is True if the edge runs from ``v0`` to ``v1``
        along the curve.
    faces : list of tuple
        ``(surf, sense, loops, tags)``. A loop is a list of ``(edge, forward)``. It keeps the face on its left, seen against the
        chart normal if ``sense`` is True, else seen along it.
    groups : list of tuple
        ``(is_solid, faces)``: solids, with all their shells, and sheets.
    notes : list of str
        Messages about content that was skipped or repaired; they become warnings.

    See Also
    --------
    Step, structcad.iges_in.Iges
    """

    def __init__(self, data=None):
        self.data, self.notes = data, []                    # data: the same in the kernel; the lists are made from it when somebody asks for them, and then they count
        if data is None:
            self.curves, self.surfs, self.verts, self.edges, self.faces, self.groups = [], [], [], [], [], []

    def __getattr__(self, name):
        if name in ("curves", "surfs", "verts", "edges", "faces", "groups") and self.__dict__.get("data") is not None:
            self.__dict__.update(self.data.lists())
            self.data = None
            return self.__dict__[name]
        raise AttributeError(name)

    def packed(self):
        """The data for the kernel.

        Returns
        -------
        structcad._core.BRep
            Curves, surfaces, vertices, edges, faces and groups.
        """
        return self.data or _core.BRep(self.curves, self.surfs, self.verts, self.edges, self.faces, self.groups)

    def curve(self, c):
        """Add a curve.

        Parameters
        ----------
        c : dict
            Curve.

        Returns
        -------
        int
            Its number.
        """
        self.curves.append(c)
        return len(self.curves) - 1

    def surf(self, s):
        """Add a surface.

        Parameters
        ----------
        s : dict
            Surface.

        Returns
        -------
        int
            Its number.
        """
        self.surfs.append(s)
        return len(self.surfs) - 1

    def note(self, s):
        """Add a message, once.

        Parameters
        ----------
        s : str
            Message.
        """
        if s not in self.notes:
            self.notes.append(s)


def simple_surface(kind, o, x, y, z, a=0.0, b=0.0):
    """Make the data of a plane, a cylinder, a cone, a sphere or a torus.

    Parameters
    ----------
    kind : {"plane", "cone", "sphere", "torus"}
        Kind of surface; a cylinder is a cone with ``b = 0``.
    o : array_like
        Origin: a point of the plane, the point of the axis where the radius is ``a``, or the centre.
    x, y, z : array_like
        Right-handed unit frame. ``z`` is the normal of a plane, or the axis.
    a : float, optional
        Radius; for a torus that of the centre line. 0 by default.
    b : float, optional
        Slope of the radius along the axis for a cone, or radius of the section for a torus. 0 by default.

    Returns
    -------
    dict
        Surface data with the keys ``type``, ``o``, ``ex``, ``ey``, ``ez``, ``a`` and ``b``.
    """
    return dict(type=kind, o=list(map(float, o)), ex=list(map(float, x)), ey=list(map(float, y)), ez=list(map(float, z)), a=float(a), b=float(b))


def _curve_h(c, lo=None, hi=None):
    """Any curve as a spline; lines between two points."""
    if c["type"] == "nurbs":
        w = np.array(c["w"]) if c["w"] else np.ones(len(c["cp"]))
        return c["p"], np.array(c["k"]), np.c_[np.array(c["cp"]) * w[:, None], w]
    if c["type"] == "line":
        o, d = np.array(c["o"]), np.array(c["ex"])
        return 1, np.array([0., 0, 1, 1]), np.array([np.r_[o + d * lo, 1], np.r_[o + d * hi, 1]])
    return _arc_nurbs(np.array(c["o"]), np.array(c["ex"]), np.array(c["ey"]), c["a"], c["b"])


def extrusion(c, V, X, eps=1e-12):
    r"""Surface that a curve sweeps along a direction.

    Parameters
    ----------
    c : dict
        Curve.
    V : array_like
        Direction, of any length.
    X : numpy.ndarray
        Points on the outline of the face, shape (n, 3). A spline surface is made long enough to contain them.
    eps : float, optional
        Rounding of the directions in the file, :math:`10^{-12}` by default.

    Returns
    -------
    s : dict
        Surface: a plane for a line, a cylinder for a circle that moves along its axis, otherwise a spline surface.
    up : bool
        True if the chart normal has the direction of :math:`c' \times V`.

    See Also
    --------
    revolution
    """
    V = np.asarray(V, float)
    if c["type"] == "line":
        d = np.array(c["ex"])
        z = _unit(np.cross(d, V))
        return simple_surface("plane", c["o"], _unit(d), np.cross(z, _unit(d)), z), True
    if c["type"] == "ellipse":
        x, y = np.array(c["ex"]), np.array(c["ey"])
        z = np.cross(x, y)
        if c["a"] == c["b"] and np.linalg.norm(np.cross(z, _unit(V))) < eps:
            return simple_surface("cone", c["o"], x, y, z, c["a"], 0.0), z @ V > 0
    p, K, H = _curve_h(c)
    # range along V: the points X relative to the nearest points of the curve
    from numpy.polynomial import polynomial as _  # noqa: F401  (keeps numpy's lazy import out of the loop)
    v = _unit(V)
    C = H[:, :3] / H[:, 3:]
    s, r = X @ v, C @ v
    lo, hi = s.min() - r.max(), s.max() - r.min()
    pad = 0.02 * (hi - lo) + 1e-9 * np.ptp(X, axis=0).max()
    lo, hi = lo - pad, hi + pad
    G = np.empty((len(H), 2, 4))
    for j, q in enumerate((lo, hi)):
        G[:, j, :3], G[:, j, 3] = H[:, :3] + H[:, 3:] * v * q, H[:, 3]
    return _nurbs_surface(p, K, 1, [0., 0, 1, 1], G), True


def revolution(c, o, z, X, eps=1e-12):
    r"""Surface of revolution of a curve.

    Parameters
    ----------
    c : dict
        Curve, the meridian.
    o, z : array_like
        Point and direction of the axis.
    X : numpy.ndarray
        Points on the outline of the face, shape (n, 3), which give the range along a line.
    eps : float, optional
        Rounding of the directions in the file, :math:`10^{-12}` by default.

    Returns
    -------
    s : dict
        Surface: a plane, a cylinder, a cone, a sphere or a torus where the curve is a line or a circle in the right position,
        otherwise a rational spline surface.
    up : bool or None
        True if the chart normal has the direction of :math:`S_\varphi \times S_t`, with the angle :math:`\varphi` and the curve
        parameter :math:`t`. None for a sphere, where it depends on the half of the circle that is used.

    Raises
    ------
    ValueError
        If the curve is a line on the axis.

    See Also
    --------
    extrusion
    """
    o, z = np.asarray(o, float), _unit(np.asarray(z, float))

    def frame(q):                                           # height, radius and radial direction of a point
        d = q - o
        h = d @ z
        r = d - h * z
        return h, np.linalg.norm(r), r
    size = np.ptp(X, axis=0).max() + 1e-300
    if c["type"] == "line":
        p, d = np.array(c["o"]), _unit(np.array(c["ex"]))
        n = np.cross(d, z)
        flat = abs((p - o) @ _unit(n)) < 100 * eps * size if np.linalg.norm(n) > eps else True
        if flat:
            rs = [frame(p + d * t) for t in (0.0, size)]
            h, r, e = max(rs, key=lambda q: q[1])
            if r < 1e-12 * size:
                raise ValueError("STEP: line on the axis of a surface of revolution")
            x = e / r
            y = np.cross(z, x)
            dz, dr = d @ z, d @ x
            if abs(dz) < eps:                               # S_angle = r y, S_curve = dr x: normal -dr z
                return simple_surface("plane", o + h * z, x, y, z), dr < 0
            return simple_surface("cone", o + h * z, x, y, z, r, 0.0 if abs(dr) < eps else dr / dz), dz > 0
    if c["type"] == "ellipse" and c["a"] == c["b"]:
        q, n = np.array(c["o"]), np.cross(c["ex"], c["ey"])
        h, r, e = frame(q)
        if abs(n @ z) < eps and abs((q - o) @ n) < 100 * eps * size:
            if r < 100 * eps * size:                            # both halves of the circle give the sphere; the half used decides the sense
                x = _unit(np.cross(n, z))
                return simple_surface("sphere", o + h * z, x, np.cross(z, x), z, c["a"]), None
            x = e / r
            if r > c["a"]:
                return simple_surface("torus", o + h * z, x, np.cross(z, x), z, r, c["a"]), np.cross(x, z) @ n > 0
    span = (None, None)
    if c["type"] == "line":
        d = _unit(np.array(c["ex"]))
        s = (X - np.array(c["o"])) @ z / (d @ z) if abs(d @ z) > 1e-9 else np.array([-size, size])
        c = dict(c, ex=list(d))
        span = s.min() - 0.02 * size, s.max() + 0.02 * size
    p, K, H = _curve_h(c, *span)
    x0 = _unit(np.cross(z, [1., 0, 0] if abs(z[0]) < 0.6 else [0., 1, 0]))
    y0 = np.cross(z, x0)
    pu, ku, A = _arc_nurbs(np.zeros(3), x0, y0, 1, 1)
    G = np.empty((len(A), len(H), 4))
    for j, q in enumerate(H):
        h, r, e = frame(q[:3] / q[3])
        x = e / r if r > 1e-12 * size else x0
        y = np.cross(z, x)
        for i, (ca, sa, w) in enumerate((a[:3] @ x0, a[:3] @ y0, a[3]) for a in A):
            G[i, j, :3] = ((o + h * z) * w + (x * ca + y * sa) * r) * q[3]
            G[i, j, 3] = w * q[3]
    return _nurbs_surface(pu, ku, p, K, G), True


def offset_surface(s, d):
    r"""Surface at a constant distance from another one.

    Parameters
    ----------
    s : dict
        Surface; it is not changed.
    d : float
        Distance along the chart normal.

    Returns
    -------
    dict
        Surface data. A spline surface keeps its data and gets the key ``off``.

    Notes
    -----
    Planes move by :math:`d`; the radius of cylinders, spheres and sections of tori grows by :math:`d`. The radius of a cone
    with the slope :math:`b` grows by :math:`d \sqrt{1 + b^2}`. The offset of a spline surface is not a spline; the kernel
    evaluates it from the surface and its normal.

    Examples
    --------
    >>> from structcad.step_in import offset_surface, simple_surface
    >>> s = simple_surface("sphere", (0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), 2)
    >>> offset_surface(s, 0.5)["a"]
    2.5
    """
    s = dict(s)
    if s["type"] == "plane":
        s["o"] = (np.array(s["o"]) + np.array(s["ez"]) * d).tolist()
    elif s["type"] == "cone":
        s["a"] += d * sqrt(1 + s["b"]**2)
    elif s["type"] == "sphere":
        s["a"] += d
    elif s["type"] == "torus":
        s["b"] += d
    else:
        s["off"] = s.get("off", 0.0) + d
    return s


# ---------------------------------------------------------------- the file
_LENGTH = {"mm": 1.0, "cm": 10.0, "m": 1000.0, "in": 25.4, "ft": 304.8, "um": 1e-3}
_PREFIX = {"EXA": 1e18, "PETA": 1e15, "TERA": 1e12, "GIGA": 1e9, "MEGA": 1e6, "KILO": 1e3, "HECTO": 1e2, "DECA": 10, "DECI": .1, "CENTI": 1e-2,
           "MILLI": 1e-3, "MICRO": 1e-6, "NANO": 1e-9, "PICO": 1e-12, "FEMTO": 1e-15, "ATTO": 1e-18, None: 1.0}
_NOSHAPE = {"DRAUGHTING_MODEL", "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION", "DEFINITIONAL_REPRESENTATION",
            "MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP", "PRESENTATION_VIEW", "PRESENTATION_AREA", "TESSELLATED_SHAPE_REPRESENTATION"}


class Step:
    """Reader of one STEP file.

    The methods follow the entities of the file. Arguments called ``r`` are entity numbers.

    Parameters
    ----------
    text : str
        Content of the file.
    units : {"mm", "cm", "m", "um", "in", "ft"}, optional
        Unit of the result, ``"mm"`` by default.

    Attributes
    ----------
    D : structcad._core.StepTable
        Entities as from :func:`parse`: ``D[number]``, ``D.get(number)`` and ``D.items()``.
    B : Brep
        Result.
    unit : float
        Factor from mm to the unit of the result.
    tol : float
        Largest uncertainty stated in the file, in the unit of the result.

    Raises
    ------
    ValueError
        If the text is not a STEP file.
    KeyError
        If the unit is unknown.

    See Also
    --------
    read_step
    """

    def __init__(self, text, units="mm"):
        self.D, self.B = _table(text), Brep()
        self.shapes = None                                  # reader of the kernel for the common entities
        self.unit = 1 / _LENGTH[units]
        self.tol = 0.0

    # -- access
    def e(self, r):
        """Names and arguments of an entity.

        Parameters
        ----------
        r : int
            Entity number.

        Returns
        -------
        dict
            ``{entity name: arguments}``.

        Raises
        ------
        ValueError
            If the entity is missing.
        """
        self.at = r
        try:
            return self.D[r]
        except KeyError:
            raise ValueError(f"STEP: entity #{r} is missing") from None

    def one(self, r):
        """Name and arguments of a simple entity.

        Parameters
        ----------
        r : int
            Entity number.

        Returns
        -------
        name : str
            Name of the entity.
        args : list
            Its arguments.
        """
        d = self.e(r)
        return next(iter(d.items()))

    def find(self, *names):
        """All entities with one of the given names.

        Parameters
        ----------
        *names : str
            Entity names.

        Returns
        -------
        list of tuple
            ``(number, {entity name: arguments})``.
        """
        return self.D.find(names)

    # -- units
    def measure(self, u):
        """Kind and factor of a unit.

        Parameters
        ----------
        u : int
            Entity number of the unit.

        Returns
        -------
        kind : {"length", "angle"} or None
            Kind of unit.
        factor : float
            Factor to mm or to radians.
        """
        d = self.e(u)
        kind = "length" if "LENGTH_UNIT" in d else "angle" if "PLANE_ANGLE_UNIT" in d else None
        if "SI_UNIT" in d:
            a = d["SI_UNIT"]
            return ("length" if a[-1] == "METRE" else "angle" if a[-1] == "RADIAN" else kind), _PREFIX[a[-2]] * (1000.0 if a[-1] == "METRE" else 1.0)
        if "CONVERSION_BASED_UNIT" in d:
            q = self.e(d["CONVERSION_BASED_UNIT"][1])
            a = next((v for v in q.values() if len(v) >= 2), None)
            v = a[0][1][0] if isinstance(a[0], tuple) else a[0]
            k, f = self.measure(a[1])
            return kind or k, float(v) * f
        return kind, 1.0

    def context(self, rep):
        """Units of a representation. The uncertainty that it states is taken into account in ``tol``.

        Parameters
        ----------
        rep : int
            Entity number of the representation.

        Returns
        -------
        L : float
            Factor from the length unit of the file to that of the result.
        A : float
            Factor from the angle unit of the file to radians.
        """
        L, A = self.unit, 1.0
        a = self.rep_args(rep)
        c = self.D.get(a[2], {}) if len(a) > 2 and a[2] is not None else {}
        for u in (c.get("GLOBAL_UNIT_ASSIGNED_CONTEXT") or [[]])[0]:
            k, f = self.measure(u)
            if k == "length":
                L = f * self.unit
            elif k == "angle":
                A = f
        for t in (c.get("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT") or [[]])[0]:
            d = self.e(t)
            v = next(iter(d.values()))
            if v and isinstance(v[0], tuple) and "LENGTH" in v[0][0]:
                self.tol = max(self.tol, float(v[0][1][0]) * L)
        return L, A

    def rep_args(self, r):
        """Arguments of a representation: name, items and context.

        Parameters
        ----------
        r : int
            Entity number.

        Returns
        -------
        list
            Arguments.
        """
        d = self.e(r)
        return d.get("REPRESENTATION") or max(d.values(), key=len)

    # -- placements
    def pt(self, r):
        """Coordinates of a point as they are in the file.

        Parameters
        ----------
        r : int
            Entity number.

        Returns
        -------
        numpy.ndarray
            Coordinates.

        See Also
        --------
        point : The same point in the result.
        """
        return np.array(self.one(r)[1][1], float)

    def vec(self, r):
        """Unit vector of a direction as it is in the file.

        Parameters
        ----------
        r : int
            Entity number.

        Returns
        -------
        numpy.ndarray
            Unit vector.

        See Also
        --------
        direction : The same direction in the result.
        """
        return _unit(np.array(self.one(r)[1][1], float))

    def axis2(self, r):
        """Frame of a placement in the coordinates of the file.

        Parameters
        ----------
        r : int
            Entity number of an AXIS2_PLACEMENT_3D.

        Returns
        -------
        o, x, y, z : numpy.ndarray
            Origin and right-handed unit frame. A missing direction is replaced by the default of the standard.

        Raises
        ------
        ValueError
            If the placement is planar.
        """
        n, a = self.one(r)
        o = self.pt(a[1])
        o = np.r_[o, [0.0] * (3 - len(o))]
        if n == "AXIS2_PLACEMENT_2D":
            raise ValueError("STEP: a planar placement was used in space")
        z = self.vec(a[2]) if a[2] is not None else np.array([0., 0, 1])
        x = self.vec(a[3]) if len(a) > 3 and a[3] is not None else np.array([1., 0, 0])
        x = x - z * (x @ z)
        if np.linalg.norm(x) < 1e-9:
            x = np.cross([0., 1, 0] if abs(z[1]) < 0.9 else [1., 0, 0], z)
        x = _unit(x)
        return o, x, np.cross(z, x), z

    def matrix(self, r, L):
        """Matrix of a placement or of a transformation operator.

        Parameters
        ----------
        r : int
            Entity number.
        L : float
            Factor of the lengths.

        Returns
        -------
        numpy.ndarray
            Homogeneous matrix, shape (4, 4).
        """
        n, a = self.one(r)
        M = np.eye(4)
        if n.startswith("CARTESIAN_TRANSFORMATION_OPERATOR") or "CARTESIAN_TRANSFORMATION_OPERATOR_3D" in self.e(r):
            d = self.e(r)
            if "CARTESIAN_TRANSFORMATION_OPERATOR_3D" in d and "CARTESIAN_TRANSFORMATION_OPERATOR" in d:
                x, y, o, s = d["CARTESIAN_TRANSFORMATION_OPERATOR"][-4:]
                z = d["CARTESIAN_TRANSFORMATION_OPERATOR_3D"][-1]
            else:
                x, y, o, s, z = a[-5:]
            z = self.vec(z) if z is not None else np.array([0., 0, 1])
            x = self.vec(x) if x is not None else np.array([1., 0, 0])
            x = _unit(x - z * (x @ z))
            q = self.vec(y) if y is not None else np.cross(z, x)
            y = _unit(q - z * (q @ z) - x * (q @ x))
            M[:3, :3] = np.c_[x, y, z] * (1.0 if s is None else s)
            M[:3, 3] = self.pt(o) * L
            return M
        o, x, y, z = self.axis2(r)
        M[:3, :3], M[:3, 3] = np.c_[x, y, z], o * L
        return M

    # -- geometry in the frame T with length factor L and angle factor A
    def begin(self, T, L, A):
        """Start to read geometry in a new frame.

        Parameters
        ----------
        T : numpy.ndarray
            Homogeneous matrix of the frame, shape (4, 4). It may scale and mirror.
        L, A : float
            Factors of the lengths and the angles, see :meth:`context`.
        """
        self.L, self.A, self.s = L, A, abs(np.linalg.det(T[:3, :3])) ** (1 / 3)
        self.R, self.t, self.flip = T[:3, :3], T[:3, 3], np.linalg.det(T[:3, :3]) < 0
        self.mv, self.me, self.mc, self.mp = {}, {}, {}, {}
        if self.shapes:
            self.shapes.begin(self.R, self.t, self.s, L, A, bool(self.flip))

    def P(self, x):
        """Transform a point of the file to the result.

        Parameters
        ----------
        x : array_like
            Coordinates in the file.

        Returns
        -------
        numpy.ndarray
            Coordinates in the result.
        """
        return self.R @ (np.asarray(x, float) * self.L) + self.t

    def point(self, r):
        """Coordinates of a point in the result.

        Parameters
        ----------
        r : int
            Entity number.

        Returns
        -------
        numpy.ndarray
            Coordinates.
        """
        if r not in self.mp:
            self.mp[r] = self.P(self.pt(r))
        return self.mp[r]

    def frame(self, r):
        """Frame of a placement in the result.

        Parameters
        ----------
        r : int
            Entity number.

        Returns
        -------
        o, x, y, z : numpy.ndarray
            Origin and unit vectors.
        """
        o, x, y, z = self.axis2(r)
        return self.P(o), self.R @ x / self.s, self.R @ y / self.s, self.R @ z / self.s

    def direction(self, r):
        """Unit vector of a direction in the result.

        Parameters
        ----------
        r : int
            Entity number.

        Returns
        -------
        numpy.ndarray
            Unit vector.
        """
        return self.R @ self.vec(r) / self.s

    def spline_data(self, d, surface):
        """Data of a B-spline entity in either notation, simple or complex.

        Parameters
        ----------
        d : dict
            Entity ``{name: arguments}``.
        surface : bool
            True for a surface, False for a curve.

        Returns
        -------
        p : list of int
            Degree in each direction.
        K : list of numpy.ndarray
            Knots in each direction, repeated by their multiplicity. Uniform, quasi-uniform and Bezier splines get theirs here.
        H : numpy.ndarray
            Homogeneous control points :math:`(w x, w)`.

        Raises
        ------
        ValueError
            If the number of knots does not fit the degree and the number of points.
        """
        base = "B_SPLINE_SURFACE" if surface else "B_SPLINE_CURVE"
        if base in d:
            head = list(d[base])
            if len(head) == (8 if surface else 6):
                head = head[1:]
            kn = d.get(base + "_WITH_KNOTS")
            w = d.get("RATIONAL_" + base)
            w = w[-1] if w else None
            kind = next((k for k in d if k.startswith(("UNIFORM", "QUASI", "BEZIER"))), None)
        else:
            kind, a = next(iter(d.items()))
            head, kn, w = a[1:8 if surface else 6], a[8 if surface else 6:] or None, None
            kind = None if kn else kind
        nd = 2 if surface else 1
        p, cps = [int(q) for q in head[:nd]], head[nd]
        G = np.array([[self.point(q) for q in r] for r in cps] if surface else [self.point(q) for q in cps])
        W = np.array(w, float) if w is not None else np.ones(G.shape[:-1])
        H = np.concatenate([G * W[..., None], W[..., None]], -1)
        K = []
        for i in range(nd):
            n = H.shape[i]
            if kn:
                if min(kn[i], default=0) < 0 or sum(kn[i]) != n + p[i] + 1:                    # before anything of this length is made
                    raise ValueError(f"STEP: a spline has {sum(kn[i])} knots, {n + p[i] + 1} expected")
                K.append(np.repeat(np.array(kn[nd + i], float), kn[i]))
            elif kind and kind.startswith("UNIFORM"):
                K.append(np.arange(-p[i], n + 1, dtype=float))
            elif kind and kind.startswith("BEZIER"):
                m = (n - 1) // p[i]
                K.append(np.r_[0., np.repeat(np.arange(m + 1.), p[i]), m])
            else:
                K.append(np.r_[[0.] * p[i], np.arange(n - p[i] + 1.), [n - p[i]] * p[i]])
        return p, K, H

    def curve(self, r, ends=None):
        """Data of a curve.

        Parameters
        ----------
        r : int
            Entity number.
        ends : list, optional
            Vertices of the edge, needed for parabolas and hyperbolas, which become rational splines between them.

        Returns
        -------
        dict
            Curve, see the notes of the module.

        Raises
        ------
        ValueError
            If the type of curve is not supported.
        """
        d = self.e(r)
        n, a = next(iter(d.items()))
        if n in ("SURFACE_CURVE", "SEAM_CURVE", "INTERSECTION_CURVE") or "SURFACE_CURVE" in d:
            a = d.get("SURFACE_CURVE", a)
            return self.curve(next(q for q in a if isinstance(q, Ref)), ends)
        if n == "TRIMMED_CURVE":
            return self.curve(a[1], ends)
        if n == "LINE":
            v = self.one(a[2])[1]
            return dict(type="line", o=self.point(a[1]).tolist(), ex=self.direction(v[1]).tolist())
        if n in ("CIRCLE", "ELLIPSE"):
            o, x, y, z = self.frame(a[1])
            q = self.L * self.s
            return dict(type="ellipse", o=o.tolist(), ex=x.tolist(), ey=y.tolist(), a=a[2] * q, b=a[2 if n == "CIRCLE" else 3] * q)
        if n == "POLYLINE":
            G = np.array([self.point(q) for q in a[1]])
            t = np.r_[0, np.cumsum(np.linalg.norm(np.diff(G, axis=0), axis=1))]
            return _nurbs_curve(1, np.r_[0, t / t[-1], 1], np.c_[G, np.ones(len(G))])
        if any("B_SPLINE_CURVE" in q or q in ("BEZIER_CURVE", "UNIFORM_CURVE", "QUASI_UNIFORM_CURVE") for q in d):
            p, K, H = self.spline_data(d, False)
            return _nurbs_curve(p[0], *_clamped(p[0], K[0], H))
        if n in ("PARABOLA", "HYPERBOLA") and ends is not None:
            o, x, y, z = self.frame(a[1])
            q = self.L * self.s
            if n == "PARABOLA":
                f = a[2] * q
                t0, t1 = ((e - o) @ y / (2 * f) for e in ends)
                X = lambda t: o + x * (f * t * t) + y * (2 * f * t)
                mid = o + x * (f * t0 * t1) + y * (f * (t0 + t1))
            else:
                A, B = a[2] * q, a[3] * q
                t0, t1 = (np.arcsinh((e - o) @ y / B) for e in ends)
                X = lambda t: o + x * (A * np.cosh(t)) + y * (B * np.sinh(t))
            t0, t1 = min(t0, t1), max(t0, t1)
            if n == "PARABOLA":
                return _nurbs_curve(2, [0., 0, 0, 1, 1, 1], np.array([np.r_[X(t0), 1], np.r_[mid, 1], np.r_[X(t1), 1]]))
            k = max(1, int(np.ceil((t1 - t0) / 0.8)))       # several pieces: one arc over a long hyperbola is parametrised very unevenly
            h, H, K = (t1 - t0) / k, [], [0.] * 3
            for i in range(2 * k + 1):
                t = t0 + i * h / 2
                w = float(np.cosh(h / 2)) if i % 2 else 1.0
                H.append(np.r_[o * w + x * (A * np.cosh(t)) + y * (B * np.sinh(t)), w])
            for i in range(1, k):
                K += [i / k] * 2
            return _nurbs_curve(2, K + [1.] * 3, np.array(H))
        raise ValueError(f"STEP: curves of type {n} are not supported yet")

    def surface(self, r, X):
        """Data of a surface.

        Parameters
        ----------
        r : int
            Entity number.
        X : numpy.ndarray
            Points on the outline of the face, shape (n, 3).

        Returns
        -------
        s : dict
            Surface, see the notes of the module.
        up : bool
            True if its chart normal is the normal of the surface in the file.

        Raises
        ------
        ValueError
            If the type of surface is not supported, or if a torus cuts itself.
        """
        d = self.e(r)
        n, a = next(iter(d.items()))
        q = self.L * self.s
        if n == "PLANE":
            return simple_surface("plane", *self.frame(a[1])), True
        if n == "CYLINDRICAL_SURFACE":
            return simple_surface("cone", *self.frame(a[1]), a[2] * q, 0.0), True
        if n == "CONICAL_SURFACE":
            return simple_surface("cone", *self.frame(a[1]), a[2] * q, tan(a[3] * self.A)), True
        if n == "SPHERICAL_SURFACE":
            return simple_surface("sphere", *self.frame(a[1]), a[2] * q), True
        if n == "TOROIDAL_SURFACE":
            if a[2] < a[3] * (1 - 1e-12):
                raise ValueError("STEP: tori that cut themselves are not supported")
            return simple_surface("torus", *self.frame(a[1]), a[2] * q, a[3] * q), True
        if any("B_SPLINE_SURFACE" in k or k in ("BEZIER_SURFACE", "UNIFORM_SURFACE", "QUASI_UNIFORM_SURFACE") for k in d):
            p, K, H = self.spline_data(d, True)
            ku, H = _clamped(p[0], K[0], H)
            kv, G = _clamped(p[1], K[1], H.transpose(1, 0, 2))
            return _nurbs_surface(p[0], ku, p[1], kv, G.transpose(1, 0, 2)), True
        if n == "SURFACE_OF_LINEAR_EXTRUSION":
            return extrusion(self.curve(a[1]), self.direction(self.one(a[2])[1][1]), X)
        if n == "SURFACE_OF_REVOLUTION":
            ax = self.one(a[2])[1]
            z = self.direction(ax[2]) if ax[2] is not None else self.R[:, 2] / self.s
            c = self.curve(a[1])
            s, up = revolution(c, self.point(ax[1]), z, X)
            if up is None:                                  # sphere: S_angle x S_curve on the half that carries the meridian
                m = np.array(c["o"])
                e = _unit(np.cross(np.cross(z, X.mean(0) - m), z)) if np.linalg.norm(np.cross(z, X.mean(0) - m)) > 1e-9 * np.linalg.norm(X - m, axis=1).max() else np.array(c["ex"])
                up = np.cross(np.cross(c["ex"], c["ey"]), e) @ z > 0
            return s, up
        if n == "OFFSET_SURFACE":
            s, up = self.surface(a[1], X)
            return offset_surface(s, a[2] * q * (1 if up else -1)), up
        if n == "RECTANGULAR_TRIMMED_SURFACE":
            s, up = self.surface(a[1], X)
            return s, up == ((a[6] == "T") == (a[7] == "T"))
        raise ValueError(f"STEP: surfaces of type {n} are not supported yet")

    # -- topology
    def vertex(self, r):
        """Add a vertex to the result, once.

        Parameters
        ----------
        r : int
            Entity number.

        Returns
        -------
        int
            Number of the vertex in the result.
        """
        if r not in self.mv:
            self.B.verts.append(self.point(self.one(r)[1][1]).tolist())
            self.mv[r] = len(self.B.verts) - 1
        return self.mv[r]

    def edge(self, r):
        """Add an edge to the result, once.

        Parameters
        ----------
        r : int
            Entity number of an EDGE_CURVE.

        Returns
        -------
        int
            Number of the edge in the result.

        Raises
        ------
        ValueError
            If the entity is of another type.
        """
        if r not in self.me:
            n, a = self.one(r)
            if n != "EDGE_CURVE":
                raise ValueError(f"STEP: edges of type {n} are not supported")
            v0, v1 = self.vertex(a[1]), self.vertex(a[2])
            conic = self.one(a[3])[0] in ("PARABOLA", "HYPERBOLA")
            k = (a[3], v0, v1) if conic else a[3]
            if k not in self.mc:
                self.mc[k] = self.B.curve(self.curve(a[3], [np.array(self.B.verts[v]) for v in (v0, v1)]))
            same = a[4] == "T"
            if conic:                                       # the piece runs with the parameter of its own ends
                c = self.B.curves[self.mc[k]]
                same = bool(np.linalg.norm(np.array(c["cp"][0]) - self.B.verts[v0]) <= np.linalg.norm(np.array(c["cp"][0]) - self.B.verts[v1]))
            self.B.edges.append((self.mc[k], v0, v1, same))
            self.me[r] = len(self.B.edges) - 1
        return self.me[r]

    def loop(self, r):
        """Read a loop and add its edges to the result.

        Parameters
        ----------
        r : int
            Entity number of an EDGE_LOOP, a POLY_LOOP or a VERTEX_LOOP.

        Returns
        -------
        list of tuple
            ``(edge, forward)``; empty for a VERTEX_LOOP.

        Raises
        ------
        ValueError
            If the entity is of another type.
        """
        n, a = self.one(r)
        if n == "VERTEX_LOOP":
            return []
        if n == "EDGE_LOOP":
            out = []
            for o in a[1]:
                n, b = self.one(o)
                out.append((self.edge(b[3]), b[4] == "T") if n == "ORIENTED_EDGE" else (self.edge(o), True))
            return out
        if n == "POLY_LOOP":
            out, pts = [], a[1]
            for p, q in zip(pts, pts[1:] + pts[:1]):
                k = ("poly", min(p, q), max(p, q))
                if k not in self.me:
                    for z in k[1:]:
                        if ("p", z) not in self.mv:
                            self.B.verts.append(self.point(z).tolist())
                            self.mv["p", z] = len(self.B.verts) - 1
                    u, v = self.mv["p", k[1]], self.mv["p", k[2]]
                    x = np.array(self.B.verts[u])
                    self.B.edges.append((self.B.curve(dict(type="line", o=x.tolist(), ex=_unit(np.array(self.B.verts[v]) - x).tolist())), u, v, True))
                    self.me[k] = len(self.B.edges) - 1
                out.append((self.me[k], p < q))
            return out
        raise ValueError(f"STEP: loops of type {n} are not supported")

    def face(self, r, tags):
        """Add a face to the result.

        Parameters
        ----------
        r : int
            Entity number.
        tags : list of str
            Tags of the part; the name of the face is added.

        Returns
        -------
        int
            Number of the face in the result.
        """
        n, a = self.one(r)
        turn = False
        if n == "ORIENTED_FACE":
            turn = a[3] == "F"
            n, a = self.one(a[2])
        loops, pts = [], []
        for b in a[1]:
            _, q = self.one(b)
            l = self.loop(q[1])
            if q[2] == "F":
                l = [(e, not f) for e, f in reversed(l)]
            if l:
                loops.append(l)
                for e, _f in l:
                    c, u, v, _s = self.B.edges[e]
                    pts += [self.B.verts[u], self.B.verts[v]]
                    c = self.B.curves[c]
                    if c["type"] == "nurbs":
                        pts += c["cp"]
                    elif c["type"] == "ellipse":
                        o, x, y = (np.array(c[k]) for k in ("o", "ex", "ey"))
                        pts += [(o + x * c["a"] * i + y * c["b"] * j).tolist() for i, j in ((1, 0), (0, 1), (-1, 0), (0, -1))]
        s, up = self.surface(a[2], np.array(pts) if pts else np.zeros((1, 3)))
        if turn:                                            # a turned face: its outline is listed for the original orientation
            pass
        sense = (a[3] == "T") == up
        if self.flip:                                       # a mirrored frame: the outlines turn around, chart normals are made anew
            sense = not sense
        own = [t for t in str(a[0] or "").split(",") if t and t != "NONE"]
        tags = self.dressed(r, tags)
        self.B.faces.append((self.B.surf(s), bool(sense), loops, own + [t for t in tags if t not in own]))
        return len(self.B.faces) - 1

    def shell(self, r, tags):
        """Add the faces of a shell to the result.

        Parameters
        ----------
        r : int
            Entity number.
        tags : list of str
            Tags of the part.

        Returns
        -------
        list of int
            Numbers of the faces in the result.
        """
        if self.shapes:
            return self.shapes.shell(r, tags)
        n, a = self.one(r)
        if n.startswith("ORIENTED"):
            return self.shell(a[2], self.dressed(r, tags))
        tags = self.dressed(r, tags)
        return [self.face(f, tags) for f in a[1]]

    def item(self, r, T, L, A, tags):
        """Add an item of a representation to the result: a solid, a surface model or a mapped representation.

        Items of other types are skipped with a note.

        Parameters
        ----------
        r : int
            Entity number.
        T : numpy.ndarray
            Frame, shape (4, 4).
        L, A : float
            Factors of the lengths and the angles.
        tags : list of str
            Tags of the part.
        """
        d = self.e(r)
        n, a = next(iter(d.items()))
        tags = self.dressed(r, tags)
        if n in ("MANIFOLD_SOLID_BREP", "FACETED_BREP", "BREP_WITH_VOIDS") or "MANIFOLD_SOLID_BREP" in d:
            self.begin(T, L, A)
            if "MANIFOLD_SOLID_BREP" in d and n != "MANIFOLD_SOLID_BREP":
                sh = [d["MANIFOLD_SOLID_BREP"][-1]] + list((d.get("BREP_WITH_VOIDS") or [[]])[-1])
            else:
                sh = [a[1]] + (list(a[2]) if n == "BREP_WITH_VOIDS" else [])
            tags = tags + [t for t in self.solid_name(d) if t not in tags]
            self.group(True, [f for s in sh for f in self.shell(s, tags)])
        elif n == "SHELL_BASED_SURFACE_MODEL":
            self.begin(T, L, A)
            for s in a[1]:
                self.group(False, self.shell(s, tags))
        elif n == "FACE_BASED_SURFACE_MODEL":
            self.begin(T, L, A)
            for s in a[1]:
                self.group(False, self.shell(s, tags))
        elif n == "MAPPED_ITEM":
            o, rep = self.one(a[1])[1][:2]
            l, _ = self.context(rep)
            self.representation(rep, T @ self.matrix(a[2], L) @ np.linalg.inv(self.matrix(o, l)), tags)
        elif n not in ("AXIS2_PLACEMENT_3D", "CARTESIAN_POINT", "PLANE", "CONSTRUCTIVE_GEOMETRY_REPRESENTATION"):
            self.B.note(f"items of type {n} were skipped")

    def group(self, solid, faces):
        """Add a solid or a sheet to the result.

        Parameters
        ----------
        solid : bool
            True for a solid.
        faces : list of int
            Numbers of its faces.
        """
        self.found += 1
        self.B.data.group(solid, faces) if self.shapes else self.B.groups.append((solid, faces))

    # -- colours, layers and names, as tags of the faces
    def solid_name(self, d):
        """Names that a program gave to a solid; the numbers written by structCAD itself are none.

        Parameters
        ----------
        d : dict
            Entity of the file, ``{type: arguments}``.

        Returns
        -------
        list of str
            Names, separated by commas in the file.
        """
        n = next((str(d[k][0]) for k in ("REPRESENTATION_ITEM", *d) if k in d and d[k] and isinstance(d[k][0], str)), "")
        return [] if re.fullmatch(r"\s*|NONE|solid\d+", n) else [t.strip() for t in n.split(",") if t.strip()]

    def dressed(self, r, tags):
        """Tags with the colour and layers of an entity; its own colour replaces that of the solid or part around it.

        Parameters
        ----------
        r : int
            Number of the entity.
        tags : list of str
            Tags from the solid or part.

        Returns
        -------
        list of str
            Tags of the entity.
        """
        c = self.color.get(r)
        if c is not None:
            tags = [t for t in tags if not t.startswith("color=")] + ["color=" + c]
        return tags + [t for t in self.layer.get(r, []) if t not in tags]

    def looks(self):
        """Colours {entity: "#rrggbb"} and layers {entity: tags} of the file."""
        self.color, self.layer = {}, {}
        names = dict(red=(1, 0, 0), green=(0, 1, 0), blue=(0, 0, 1), yellow=(1, 1, 0), magenta=(1, 0, 1), cyan=(0, 1, 1), black=(0, 0, 0), white=(1, 1, 1))

        def refs(a):
            for q in a:
                if isinstance(q, Ref):
                    yield q
                elif isinstance(q, (list, tuple)):
                    yield from refs(q)

        def find(r):                                        # only styles of surfaces: those of curves and points say nothing about faces
            for n, a in self.D.get(r, {}).items():
                if n == "COLOUR_RGB":
                    return tuple(float(x) for x in a[-3:])
                if n == "DRAUGHTING_PRE_DEFINED_COLOUR":
                    return names.get(str(a[0]).lower())
                if n.startswith(("PRESENTATION_STYLE", "SURFACE_ST", "SURFACE_SIDE", "FILL_AREA_STYLE")):
                    for q in refs(a):
                        c = find(q)
                        if c is not None:
                            return c
            return None
        for name in ("STYLED_ITEM", "OVER_RIDING_STYLED_ITEM"):         # the overriding ones last
            for _, d in self.find(name):
                if "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM" in d:
                    continue
                a = d.get("STYLED_ITEM", d[name])
                a = a[1:] if a and not isinstance(a[0], list) else a
                c = next((c for c in map(find, refs(a[0])) if c is not None), None)
                if c is not None and len(a) > 1 and isinstance(a[1], Ref):
                    self.color[a[1]] = "#" + "".join(f"{round(255 * min(1.0, max(0.0, x))):02x}" for x in c)
        if self.find("CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM"):
            self.B.note("colours given to single uses of a part in an assembly were skipped: the part has its own colour everywhere")
        for _, d in self.find("PRESENTATION_LAYER_ASSIGNMENT"):
            a = d["PRESENTATION_LAYER_ASSIGNMENT"]
            for q in refs(a[2:]):
                for e in (q, *(z for z in refs((self.D.get(q, {}).get("STYLED_ITEM") or [None] * 3)[2:3]))):
                    self.layer.setdefault(e, []).append(f"layer={str(a[0]).strip()}")

    # -- assemblies
    def representation(self, r, T, tags, seen=()):
        """Add a representation, and the parts placed in it, to the result.

        Parameters
        ----------
        r : int
            Entity number.
        T : numpy.ndarray
            Frame, shape (4, 4).
        tags : list of str
            Names of the assemblies above; the name of the product is added.
        seen : tuple, optional
            Representations above this one, which stop a cycle in the file. Empty by default.
        """
        if r in seen:
            return
        seen = seen + (r,)
        for q in self.same.get(r, [r]):
            L, A = self.context(q)
            nm = self.names.get(q)
            tg = self.dressed(q, tags if nm is None or nm in tags else tags + [nm])
            for i in self.rep_args(q)[1]:
                self.item(i, T, L, A, tg)
            for c, M, use in self.children.get(q, []):
                self.representation(c, T @ M, tg + [use] if use and use not in tg + [self.names.get(c)] else tg, seen)

    def read(self):
        """Read all shapes of the file.

        Returns
        -------
        Brep
            Solids and sheets of all products in the coordinates of the assembly.

        Raises
        ------
        ValueError
            If there are no solids or surfaces, or if the content is not supported.

        Notes
        -----
        The shape representations of the products are joined to a tree by the placements between them. Every representation that is
        not a part of another one is read, with all its parts. Its placement is the product of the matrices on the way. If the file
        has no product structure, all solids and surface models are read as they are.

        The kernel reads the entities of which nearly all files consist. If it meets another one, or a fault, the file is read once more by the methods of this class,
        which know more entities and say what is wrong.
        """
        self.looks()
        from .pmi import Found
        try:                                                # what the file says beside the shape never prevents its import
            self.pmi = Found(self)
            for r, t in self.pmi.marks.items():
                self.layer.setdefault(r, []).extend(t)
        except Exception as e:
            self.pmi, said = None, f"STEP: dimensions, tolerances and validation properties were not read ({type(e).__name__}: {e})"
        else:
            said = None
        b = self._shapes()
        if said:
            b.note(said)
        return b

    def _shapes(self):
        try:
            self.B = Brep(_core.BRep())
            self.shapes = _core.StepShapes(self.D, self.B.data, self, self.color, self.layer)
            return self._read()
        except Exception:                                   # whatever it was: the other way decides
            self.B, self.shapes, self.tol = Brep(), None, 0.0
            return self._read()

    def _read(self):
        self.found = 0                                      # solids and sheets so far
        reps = [k for k, d in self.find(*(n for n in self.D.names() if n.endswith("SHAPE_REPRESENTATION")))
                if not any(n in _NOSHAPE for n in d) and "SHAPE_DEFINITION_REPRESENTATION" not in d and "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" not in d]
        good = set(reps)
        # products of the representations
        self.names, prod = {}, {}
        for _, d in self.find("SHAPE_DEFINITION_REPRESENTATION"):
            pds, rep = d["SHAPE_DEFINITION_REPRESENTATION"][:2]
            q = next(iter(self.D.get(pds, {}).values()), [None] * 3)
            pd = q[2] if len(q) > 2 else None
            if pd is None or not any(k.startswith("PRODUCT_DEFINITION") for k in self.D.get(pd, {})):
                continue
            prod.setdefault(pd, []).append(rep)
            try:
                form = next(iter(self.e(pd).values()))[2]
                p = next(iter(self.e(self.e(form)[next(iter(self.e(form)))][2]).values()))
                self.names[rep] = (p[1] or p[0] or "").replace(",", " ").strip() or None
            except (ValueError, IndexError, TypeError):
                pass
        # equal representations and placed ones
        group = {r: {r} for r in good}
        placed = []
        rel_nauo = {}
        for _, d in self.find("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"):
            rel, pds = d["CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"][:2]
            q = next(iter(self.D.get(pds, {}).values()), [None] * 3)
            u = self.D.get(q[2], {}).get("NEXT_ASSEMBLY_USAGE_OCCURRENCE") if len(q) > 2 and q[2] is not None else None
            if u:
                rel_nauo[rel] = (u[3], u[4], str(u[1] or "").replace(",", " ").strip())
        for k, d in self.find("REPRESENTATION_RELATIONSHIP", "SHAPE_REPRESENTATION_RELATIONSHIP"):
            a = d.get("REPRESENTATION_RELATIONSHIP") or d.get("SHAPE_REPRESENTATION_RELATIONSHIP")
            if not a or len(a) < 4 or a[2] not in good or a[3] not in good:
                continue
            if "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION" in d:
                placed.append((k, a[2], a[3], d["REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"][-1]))
            elif a[2] != a[3]:
                g = group[a[2]] | group[a[3]]
                for r in g:
                    group[r] = g
        self.same = {r: sorted(g) for r, g in group.items()}
        self.children, below = {}, set()
        for k, r1, r2, t in placed:
            n, a = self.one(t)
            if n != "ITEM_DEFINED_TRANSFORMATION":
                self.B.note(f"placements of type {n} were skipped")
                continue
            i1, i2 = a[2], a[3]
            child, parent = r1, r2
            if k in rel_nauo:                               # the product structure tells which one is the part
                up, dn, _ = rel_nauo[k]
                if any(r in self.same[r1] for r in prod.get(up, [])) and any(r in self.same[r2] for r in prod.get(dn, [])):
                    child, parent = r2, r1
            if child == r2:
                i1, i2 = i2, i1
            own = lambda i, r: any(i in self.rep_args(q)[1] for q in self.same[r])
            if own(i1, parent) and own(i2, child) and not (own(i1, child) and own(i2, parent)):
                i1, i2 = i2, i1
            M = self.matrix(i2, self.context(parent)[0]) @ np.linalg.inv(self.matrix(i1, self.context(child)[0]))
            self.children.setdefault(parent, []).append((child, M, rel_nauo[k][2] if k in rel_nauo and not rel_nauo[k][2].startswith("=>") and rel_nauo[k][2] != "NONE" else ""))
            below.update(self.same[child])
        done, self.roots = set(), []
        real = {q for l in prod.values() for r in l if r in good for q in self.same[r]}      # shapes of products; others describe details of them
        for r in reps:
            if r in below or r in done or real and r not in real:
                continue
            done.update(self.same[r])
            self.roots.append(r)
            self.representation(r, np.eye(4), [])
        if not self.found:                                  # no product structure: every solid as it is
            for k, d in self.find("MANIFOLD_SOLID_BREP", "BREP_WITH_VOIDS", "FACETED_BREP", "SHELL_BASED_SURFACE_MODEL"):
                self.item(k, np.eye(4), self.unit * self._any_length(), 1.0, [])
        if not self.found:
            raise ValueError("STEP: no solids or surfaces found" + (" (" + "; ".join(self.B.notes) + ")" if self.B.notes else ""))
        return self.B

    def _any_length(self):
        for k, d in self.find("GLOBAL_UNIT_ASSIGNED_CONTEXT"):
            for u in d["GLOBAL_UNIT_ASSIGNED_CONTEXT"][0]:
                q, f = self.measure(u)
                if q == "length":
                    return f
        return 1.0


def finished(b, tol):
    r"""Last steps of an import: faces of sheets are turned so that neighbours have their normals on the same side, and the tolerance is set.

    The sense and the outlines of a face are turned together. Of every connected sheet the smaller part is turned.

    Parameters
    ----------
    b : Brep
        Data.
    tol : float
        Tolerance stated in the file.

    Returns
    -------
    Brep
        The same data in the kernel. Its attribute ``tol`` is the given one, but at least :math:`10^{-7}` and at most :math:`10^{-5}` of the size.
    """
    r = Brep(b.packed())
    r.notes = b.notes
    r.data.same_side()
    r.tol = r.data.tolerance(tol)
    return r


def read_step(path, units="mm"):
    """Read a STEP file into plain data.

    Parameters
    ----------
    path : str or path-like
        File.
    units : {"mm", "cm", "m", "um", "in", "ft"}, optional
        Unit of the result, ``"mm"`` by default.

    Returns
    -------
    Brep
        Data for the kernel, with the additional attributes ``tol`` and ``source``, the :class:`Step` that read it.

    Raises
    ------
    ValueError
        If the unit is unknown, or if the file cannot be read or contains unsupported entities.

    See Also
    --------
    structcad.api.Model.read_step : Read a file into a shape.
    """
    if units not in _LENGTH:
        raise ValueError(f"unknown unit {units!r} (use {', '.join(_LENGTH)})")
    with open(path, encoding="latin-1") as f:
        text = f.read()
    s = None
    try:
        s = Step(text, units)
        b = finished(s.read(), s.tol)
    except (IndexError, KeyError, TypeError, AttributeError, ArithmeticError, RecursionError, ValueError) as e:       # what goes wrong because of the content, in words that do not need the code of the reader
        if type(e) is ValueError and "STEP" in str(e):
            raise
        at = getattr(s, "at", None)
        raise ValueError(f"STEP: the file is damaged{'' if at is None else f' at or near entity #{at}'}: its values do not fit together, or some are missing") from e
    b.source = s
    return b
