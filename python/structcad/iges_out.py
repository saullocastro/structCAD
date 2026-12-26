"""IGES 5.3 export: B-rep solids (186) and trimmed (144) or bounded (143) surfaces, with units, names and assemblies."""
import datetime
import functools
import os
import unicodedata
from math import sqrt
import numpy as np
from . import _core
from .io import Assembly, _curve_report, _names, color_of, _hex_rgb, _layers_of, _rigid

_UNITS = {"mm": (2, "MM", 1.0), "cm": (10, "CM", 10.0), "m": (6, "M", 1000.0), "in": (1, "IN", 25.4), "ft": (4, "FT", 304.8), "um": (9, "UM", 1e-3)}


def _write(s, path, units, name, size, resolution):
    from . import __version__
    now = datetime.datetime.now().strftime("%Y%m%d.%H%M%S")
    flag, unit, _ = _UNITS[units]
    base = _ascii(os.path.basename(path))
    # author and organisation stay empty: a file says nothing about who wrote it
    G = [",", ";", name, base, "structCAD", __version__, 32, 38, 6, 308, 15, name, 1.0, flag, unit, 1, 0.0, now, float(resolution), float(size), "", "", 11, 0, now]
    text, g, d, p = s.sections(G)
    with open(path, "w", encoding="ascii", newline="\n") as f:
        f.write(f"{'structCAD':<72}S{1:7d}\n{text}S{1:7d}G{g:7d}D{d:7d}P{p:7d}{'':40}T{1:7d}\n")


def _unit(v):
    return np.array(v) / sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])


def _looks(tags, colors=None):
    """Names, fields of the colour definition (or None) and levels of a face; levels are numbers in IGES."""
    rgb = color_of(tags, colors)
    return [_ascii(n) for n in _names(tags) if n], None if rgb is None else (*(100.0 * c for c in rgb), _hex_rgb(rgb)), [int(l) for l in _layers_of(tags) if l.isdigit() and int(l) > 0]


class _Part:
    """Writes the faces of one shape as trimmed surfaces; the curves are those of the kernel, which also writes the solids."""

    def __init__(self, out, shape, colors, done):
        self.s, self.m = out, shape.model._m
        self.own = _core.IgesPart(out, self.m, done, functools.partial(_looks, colors=colors) if colors else None)

    def round_data(self, d, X):
        """Cone data at a point X of the surface: centre and radius of a circle on it, slope of the radius, radial direction."""
        o, z = np.array(d["o"]), np.array(d["ez"])
        r = X - o
        h = r @ z
        e = _unit(r - h * z)
        if d["type"] == "apex":
            t = np.tan(d["a"])
            return o + h * z, h * t, t, e
        return o, d["a"], d["b"], e

    # -- trimmed surfaces: bounded, with the normal on the wanted side
    def trimmed_surface(self, f, X, N, pts):
        """(pointer, function chart -> parameters of the entity or None), the function being affine. N: wanted normal at X; pts: points of the outlines."""
        d, s = _core.surface_data(self.m, f), self.s
        t = d["type"]
        if t == "plane":                                    # 108 has no parameters of its own
            n = np.cross(d["ex"], d["ey"])
            n = n if n @ N > 0 else -n
            return s.add(108, *n.tolist(), float(n @ np.array(d["o"])), 0, 0.0, 0.0, 0.0, 0.0, status="00010000"), None
        if t in ("nurbs", "sphere"):
            p, ku, q, kv, H, rat = _core.plain_net(self.m, f) if t == "nurbs" else self.sphere_patch(f, d, pts)
            same = np.array(self.m.face_info(f)["normal"]) @ N > 0
            if not same:                                    # exchanging the parameters turns the normal
                p, ku, q, kv, H = q, kv, p, ku, H.transpose(1, 0, 2)

            def uv(q):
                return q if same else q[:, ::-1]
            return s.nurbs_surface(p, ku, q, kv, H, rat), uv
        # surfaces of revolution (120) about the axis of the chart: S_t x S_theta points outwards if the generatrix runs against the axis
        o, x, y, z = (np.array(d[k]) for k in ("o", "ex", "ey", "ez"))
        hand = 1.0 if np.cross(x, y) @ z > 0 else -1.0      # charts of mirrored faces are left-handed; turns about the axis are not
        z = hand * z
        q = self.chart(f, d, pts)
        turn = (q[:, 0].min() + q[:, 0].max()) / 2 - np.pi  # angle of the generatrix: opposite to the face
        e = x * np.cos(turn) + y * np.sin(turn)
        if t == "torus":
            r = X - o
            back = (r - _unit(r - z * (r @ z)) * d["a"]) @ N < 0
            w = hand * (q[:, 1].min() + q[:, 1].max()) / 2 - np.pi
            a, b = e * np.cos(w) + z * np.sin(w), z * np.cos(w) - e * np.sin(w)
            g = s.circle(o + e * d["a"], a, b if back else -b, d["b"])
            axis = s.line(o, o + z * d["a"])

            def uv(q):
                q = q * [1, hand] - [turn, w]
                return np.c_[q[:, 1] if back else 2 * np.pi - q[:, 1], q[:, 0]]
        else:
            c, R, b, r = self.round_data(d, X)
            b = hand * b
            h = (pts - c) @ z
            lo, hi = h.min(), h.max()
            pad = 0.05 * (hi - lo)
            lo, hi = lo - pad, hi + pad
            if b:                                           # not beyond the tip
                lo, hi = (max(lo, -R / b), hi) if b > 0 else (lo, min(hi, -R / b))
            back = (r - z * b) @ N < 0
            A, B = (c + z * v + e * (R + b * v) for v in ((lo, hi) if back else (hi, lo)))
            g, axis = s.line(A, B), s.line(c, c + z * (hi - lo))
            near = 1e-7 * np.linalg.norm(np.ptp(pts, axis=0))
            if t == "apex" and np.linalg.norm(pts - o, axis=1).min() < near:
                uv = None                                   # an outline through the tip is not closed in the parameters
            else:
                k = np.cos(d["a"]) if t == "apex" else 1.0      # height above the origin of the chart, per unit of its second coordinate

                def uv(q):
                    v = (hand * k * q[:, 1] - (c - o) @ z - lo) / (hi - lo)
                    return np.c_[v if back else 1 - v, q[:, 0] - turn]
        return s.add(120, axis, g, 0.0, 2 * np.pi, status="00010000"), uv

    def sphere_patch(self, f, d, pts):
        """The chart of a sphere as a rational patch of degree 2 x 2 around the outline, with the same parameters.

        (2u, 2v, 1 - u^2 - v^2) a / (1 + u^2 + v^2) is a quotient of quadratic polynomials, so the patch is exact. Its control points are the values of the blossoms,
        (s + t) / 2 for u and s t for u^2, at neighbouring knots s, t. With a knot at 0 all products and so all weights are positive; some programs ignore
        the weights of a surface that has negative ones. The other knots are 60 degrees apart, which keeps the weights moderate. A surface of revolution would have
        poles, and every great circle around half a sphere either meets them or runs around one."""
        q = _core.surface_points(self.m, f, pts)[0]
        lo, hi = q.min(0), q.max(0)
        pad = 0.02 * (hi - lo)
        lo, hi = lo - pad, hi + pad
        o, x, y, z = (np.array(d[k]) for k in ("o", "ex", "ey", "ez"))
        T = np.tan(np.radians([-80, -60, -30, 0, 30, 60, 80]))
        K = [np.r_[[a] * 3, T[(T > a + 0.02 * (b - a)) & (T < b - 0.02 * (b - a)) | (T == 0) & (a < 0 < b)], [b] * 3] for a, b in zip(lo, hi)]
        (u, uu), (v, vv) = (((k[1:-2] + k[2:-1]) / 2, k[1:-2] * k[2:-1]) for k in K)
        w = 1 + uu[:, None] + vv[None]
        X = d["a"] * (2 * u[:, None, None] * x + 2 * v[None, :, None] * y + (2 - w)[..., None] * z) + w[..., None] * o
        return 2, K[0], 2, K[1], np.concatenate([X, w[..., None]], 2), True

    def chart(self, f, d, Y):
        """Angle about the axis and second parameter of points on a face of revolution."""
        q = _core.surface_points(self.m, f, Y)[0]
        return np.c_[np.arctan2(q[:, 1], q[:, 0]) / np.sin(d["a"]), np.hypot(q[:, 0], q[:, 1])] if d["type"] == "apex" else q

    # -- outlines
    def flat_curve(self, e, f, uv):
        """Edge in the parameters of the surface of a face: (pointer, first point, last point)."""
        d = _core.chart_curve_data(self.m, e, f)
        if d["type"] == "line":
            a, b = uv(np.array([d["o"], np.add(d["o"], d["ex"])])[:, :2])
            return self.s.line([*a, 0.0], [*b, 0.0], use="00010500"), a, b
        cp = uv(d["cp"][:, :2])
        return self.s.flat_spline(d["p"], d["k"], np.c_[cp, np.zeros(len(cp))]), cp[0], cp[-1]

    def outlines(self, f, sign, uv):
        """Per loop [(edge, forward)], counterclockwise about the wanted normal, and the pointers of the edges in the parameters (or None)."""
        loops = [[(e, not r) for e, r in l] if sign > 0 else [(e, r) for e, r in reversed(l)] for l in self.m.face_info(f)["loops"]]
        if uv is None:
            return loops, None
        flat = {e: self.flat_curve(e, f, uv) for l in loops for e, _ in l}
        size = max(np.linalg.norm(b - a) for _, a, b in flat.values()) or 1.0
        for l in loops:                                     # at a pole of a spline surface an outline is not closed in the parameters
            for (e, w), (g, v) in zip(l, l[1:] + l[:1]):
                if np.linalg.norm(flat[e][2 if w else 1] - flat[g][1 if v else 2]) > 1e-6 * size:
                    return loops, None
        return loops, {e: q[0] for e, q in flat.items()}

    def oriented(self, e, forward, flat=None):
        """Pointer of a curve that runs in the wanted direction."""
        c, back = (flat[e], False) if flat else self.own.curve(e)
        return c if back != forward else self.s.reversed(c)

    # -- faces
    def trimmed(self, f, sign, kind):
        i = self.m.face_info(f)
        X, N, s = np.array(i["point"]), np.array(i["normal"]) * sign, self.s
        F = np.linspace(0, 1, 33)
        pts = np.concatenate([_core.edge_points(self.m, e, F) for l in i["loops"] for e, _ in l] + [X[None]])
        g, uv = self.trimmed_surface(f, X, N, pts)
        loops, flat = self.outlines(f, sign, uv)
        B = []
        for l in loops:
            c = [self.oriented(e, w) for e, w in l]
            p = [self.oriented(e, w, flat) for e, w in l] if flat else None
            if kind == 143:
                B.append(s.add(141, int(bool(p)), 1 if p else 2, g, len(l), *[v for k, q in enumerate(c) for v in ((q, 1, 1, p[k]) if p else (q, 1, 0))], status="00010000"))
            else:
                join = lambda q, st: q[0] if len(q) == 1 else s.add(102, len(q), *q, status=st)
                B.append(s.add(142, 0, g, join(p, "00010500") if p else 0, join(c, "00010000"), 1 if p else 2, status="00010000"))
        if kind == 143:
            return s.add(143, int(bool(flat)), g, len(B), *B, **self.own.label(i["tags"]))
        return s.add(144, g, 1, len(B) - 1, *B, **self.own.label(i["tags"]))

    def group(self, uses, kind):
        """Trimmed surfaces that belong together."""
        q = [self.trimmed(f, g, kind) for f, g in uses]
        return q if len(q) == 1 else [self.s.add(402, len(q), *q, form=7)]


def _ascii(t):
    """IGES has no other characters: accents are dropped, the rest becomes "?"."""
    return "".join(c for c in unicodedata.normalize("NFKD", t) if not unicodedata.combining(c)).encode("ascii", "replace").decode()


def write_iges(shape, path, units="mm", name="structCAD part", solids=186, sheets=144, colors=None):
    """Write solids and sheets, or an assembly of them, as an IGES 5.3 file.

    See :doc:`/export`.

    Parameters
    ----------
    shape : Shape or Assembly
        What to write. Parts of an assembly become subfigures (308), every use of them an instance (408).
    path : str
        File name.
    units : {"mm", "cm", "m", "in", "ft", "um"}, default "mm"
        Unit of the numbers of the model; the numbers themselves are written unchanged.
    name : str, default "structCAD part"
        Product name in the header of the file.
    solids : {186, 144, 143}, default 186
        Entity type for solids: B-rep solid with its topology, or trimmed (144) or bounded (143) surfaces, which every reader knows
        but which have to be sewn after reading.
    sheets : {144, 143}, default 144
        Entity type for the faces of sheets.
    colors : dict, optional
        ``{tag: "#rrggbb" or (r, g, b)}``, see :func:`structcad.io.color_of`.

    Returns
    -------
    dict
        Curves of the edges and largest error, as from :func:`structcad.io.write_step`.

    Raises
    ------
    ValueError
        If there is nothing to write (wires and points only) or an option is unknown.

    See Also
    --------
    structcad.io.write_step : keeps topology, colours and layers of sheets as well.
    structcad.api.Model.read_iges

    Notes
    -----
    The numbers of the entities below are those of IGES 5.3 [1]_. Every tag of a face is written as a name property (406, form 15), and as the label of the entity if it has at most 8 characters.
    Colours are colour definitions (314), layers with a number are levels; other layer names cannot be stored in IGES.

    *Solids* use the analytic surfaces 190 (plane), 192 (cylinder), 194 (cone), 196 (sphere) and 198 (torus) and splines (128).

    *Trimmed surfaces* use 108 (plane), 120 (surface of revolution) and 128, also for spheres: an exact rational patch without poles. Their normals point out of the solid, or along the chart
    normal of a sheet. For a surface of revolution with the generatrix C(t) about the axis l the normal is C' x (l x r), so the direction
    of the generatrix sets the side. Outlines are given in space and in the parameters of the surface, which are preferred; only in space
    on planes, whose entity 108 has no parameters, and at tips of cones and poles of splines, where the parameters jump.

    Lines, conics and curves along spline surfaces are written exactly, other intersection curves as splines of degree 5, see :func:`structcad.io.write_step`.

    References
    ----------
    .. [1] Initial Graphics Exchange Specification IGES 5.3, U.S. Product Data Association, 1996.

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model()
    >>> m.box(3, 2, 1).export("box.igs")                    # doctest: +SKIP
    >>> m.box(3, 2, 1).export("faces.igs", solids=144)      # doctest: +SKIP
    """
    if units not in _UNITS:
        raise ValueError(f"unknown unit {units!r} (use {', '.join(_UNITS)})")
    if solids not in (186, 144, 143) or sheets not in (144, 143):
        raise ValueError("solids must be 186, 144 or 143, and sheets 144 or 143")
    s, edges = _core.IgesText(), _core.EdgeReport()

    def part(q):
        """Pointers of the entities of a shape."""
        p, b, out = _Part(s, q, colors, edges), q._b, []
        for i in range(b.n_solids):
            out += [p.own.solid(b, i)] if solids == 186 else p.group([u for x in b.shells(i) for u in x], solids)
        if b.free_faces:
            out += p.group([(f, 1) for f in b.free_faces], sheets)
        if not out:
            raise ValueError("nothing to export: IGES output supports solids and sheets")
        return out
    done = {}

    def figure(q, title):
        """Subfigure definition of a part or subassembly, written once."""
        if id(q) not in done:
            c = [instance(*x) for x in q.parts] if isinstance(q, Assembly) else part(q)
            depth = q.depth if isinstance(q, Assembly) else 0
            for i in c:
                s.used_by_others(i)
            done[id(q)] = s.add(308, depth, _ascii(title), len(c), *c, status="00000200")
        return done[id(q)]

    def instance(q, title, M):
        if not _rigid(M):
            raise ValueError(f"IGES: the placement of {title!r} is not a rotation and translation; transform the shape itself")
        return s.add(408, figure(q, title), 0.0, 0.0, 0.0, 1.0, m=s.frame(M[:3, 3], M[:3, 0], M[:3, 1]))
    if isinstance(shape, Assembly):
        if not shape.parts:
            raise ValueError("nothing to export: the assembly is empty")
        for x in shape.parts:
            instance(*x)
    else:
        part(shape)
    lo, hi = shape.bbox
    _write(s, path, units, _ascii(name), np.abs([lo, hi]).max(), 1e-7 * np.linalg.norm(hi - lo))
    return _curve_report(edges)
