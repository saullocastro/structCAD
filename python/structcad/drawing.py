"""Projections with hidden lines removed, and technical drawings.

:meth:`structcad.api.Shape.project` gives a :class:`Projection`: the visible and hidden parts of all edges and outlines as exact curves in the
drawing plane. A :class:`Drawing` puts views, sections and dimensions on a sheet and writes SVG, PDF or DXF files. Nothing but numpy is needed.
"""
import math
import os
import warnings
import zlib
import numpy as np
from . import _core
from ._core import Expr
from .api import Edge, Face, Shape, Vertex, _cross, _dot, _unit, _val, _vsub, acos, atan2, sqrt

__all__ = ["Projection", "Curve", "Drawing", "View", "Dimension"]

# direction of sight and upward direction of the named views
VIEWS = dict(front=((0, 1, 0), (0, 0, 1)), rear=((0, -1, 0), (0, 0, 1)), right=((-1, 0, 0), (0, 0, 1)), left=((1, 0, 0), (0, 0, 1)),
             top=((0, 0, -1), (0, 1, 0)), bottom=((0, 0, 1), (0, -1, 0)), iso=((-1, 1, -1), (0, 0, 1)))
KINDS = ("sharp", "smooth", "seam", "outline")


def _sight(direction, up):
    if isinstance(direction, str):
        if direction not in VIEWS:
            raise ValueError(f"unknown view {direction!r}: use {', '.join(VIEWS)} or a vector")
        direction, up = VIEWS[direction][0], VIEWS[direction][1] if up is None else up
    d = tuple(direction)
    if up is None:
        v = [_val(c) for c in d]
        up = (0, 1, 0) if math.hypot(v[0], v[1]) <= 1e-9 * abs(v[2]) else (0, 0, 1)
    a, b = ([_val(c) for c in q] for q in (d, up))
    if not math.hypot(*_cross(a, b)) > 1e-9 * math.hypot(*a) * math.hypot(*b):
        raise ValueError(f"project: the upward direction {tuple(b)} is parallel to the direction of sight {tuple(a)}, or one of them is zero")
    return d, tuple(up)


def _parts(what):
    """(shape, name, 4x4 placement) of a shape or an assembly."""
    r = [(what, "", np.eye(4))] if isinstance(what, Shape) else what.placed()
    r = [q for q in r if q[0]._ent()[0] or q[0]._ent()[1]]
    if not r:
        raise ValueError("nothing to draw: the shape has no edges")
    return r


class Curve:
    """Piece of an edge or outline in the drawing plane, with the same visibility from one end to the other.

    Curves are obtained from :attr:`Projection.curves`.

    Parameters
    ----------
    projection : Projection
        Projection that owns the curve.
    index : int
        Number of the curve.
    data : tuple
        Description from the kernel.

    Attributes
    ----------
    kind : str
        ``"sharp"``: edge where the faces meet at an angle; ``"smooth"``: edge where they are tangent; ``"outline"``: place on a curved face
        where the line of sight touches it; ``"seam"``: edge inside one surface.
    visible : bool
        False if something is in front of the curve.
    covered : bool
        True if a visible or hidden curve that is nearer to the eye gives the same line, so that this one need not be drawn. `visible` is then False.
    part : int
        Number of the part in an assembly, else 0.
    entity : Edge or Face
        Edge of which this is a part; the curved face for an outline.
    form : str
        ``"line"``, ``"ellipse"`` (circles too) or ``"curve"``.
    ellipse : tuple or None
        ``(c, a, b, s0, s1)`` for ellipses: the points c + a cos(s) + b sin(s) from s0 to s1; c, a and b have shape (2,).

    See Also
    --------
    Projection
    """

    def __init__(self, projection, index, data):
        part, what, i, kind, state, self.form, v, _, self._ends = data
        self._p, self._k = projection, index
        self.part, self.kind, self.visible, self.covered = part, KINDS[kind], state == 0, state == 2
        self.entity = (Face if what == 2 else Edge)(projection.parts[part][0].model, i)
        self.ellipse = (*np.reshape(v[:6], (3, 2)), v[6], v[7]) if v else None

    def __repr__(self):
        a, b = self.at([0, 1]).round(6).tolist()
        return f"<Curve {'visible' if self.visible else 'covered' if self.covered else 'hidden'} {self.kind} {self.form} {tuple(a)} to {tuple(b)}>"

    def _points(self, s):
        return self._p._d.points(self._k, np.atleast_1d(np.asarray(s, float)).tolist())

    def at(self, s):
        """Points of the curve.

        Parameters
        ----------
        s : float or (n,) array
            Places between 0, the start, and 1, the end.

        Returns
        -------
        (n, 2) numpy.ndarray
            Points in the drawing plane.
        """
        return self._points(s)[:, :2]

    def height(self, s):
        """Heights of the points above the drawing plane, measured towards the eye.

        Parameters
        ----------
        s : float or (n,) array
            Places between 0 and 1.

        Returns
        -------
        (n,) numpy.ndarray
            Heights in the unit of the model.
        """
        return self._points(s)[:, 2]

    def tangent(self, s):
        """Derivatives of the points with respect to the place `s`.

        Parameters
        ----------
        s : float or (n,) array
            Places between 0 and 1.

        Returns
        -------
        (n, 2) numpy.ndarray
            Tangent vectors, not of unit length; zero at a cusp. On an intersection of two curved faces the direction is exact, the length to about 1e-3.
        """
        return self._points(s)[:, 3:5]

    def gradient(self, s):
        """Derivatives of the points with respect to the parameters of the model.

        Parameters
        ----------
        s : float or (n,) array
            Places between 0 and 1.

        Returns
        -------
        (n, 2, n_parameters) numpy.ndarray
            Derivatives in the order of `model.names`; NaN where none exists.

        Raises
        ------
        ValueError
            If the parts of an assembly belong to different models.

        Notes
        -----
        The ends of a curve move with the vertices, the crossings with other curves and the cusps that limit it; their derivatives follow
        from the equations of these points. Between the ends only the part of the derivative normal to the curve has a geometric meaning; the
        part along the curve depends on its parametrization. No derivative exists where the end is a line that is touched but not crossed:
        a small change of a parameter moves it to another place or removes it.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=2.0)
        >>> c = m.sphere(m["r"]).project("front").curves[0]
        >>> print(abs((c.gradient(0.3)[0, :, 0] @ c.at(0.3)[0]) / 2).round(9))      # the outline moves outwards as the radius
        1.0
        """
        self._p._warn()
        return np.swapaxes(self._p._d.rates(self._k, np.atleast_1d(np.asarray(s, float)).tolist()), 1, 2)

    @property
    def length(self):
        """Length in the drawing plane.

        Returns
        -------
        float
            Length, to about 1e-9 of its value.
        """
        if self.form == "line":
            return float(np.linalg.norm(np.diff(self.at([0, 1]), axis=0)))
        if self.ellipse:
            _, a, b, s0, s1 = self.ellipse
            n = 1 + int(4 * abs(s1 - s0))
            x, w = np.polynomial.legendre.leggauss(16)
            t = s0 + (s1 - s0) * ((np.arange(n)[:, None] + (x + 1) / 2) / n).ravel()
            return float(abs(s1 - s0) * np.linalg.norm(np.outer(np.cos(t), b) - np.outer(np.sin(t), a), axis=1) @ np.tile(w / 2 / n, n))
        # from chords and the directions at their ends; this does not depend on the parametrization, which has small jumps on intersections and outlines
        last, before, n = math.inf, math.inf, 16
        ends = self.tangent([1e-5, 1 - 1e-5])                      # at the ends themselves the tangent can be zero
        while True:
            q = self._points(np.linspace(0, 1, n + 1))
            d, t = np.diff(q[:, :2], axis=0), q[:, 3:5]
            t[[0, -1]] = ends
            a, b = ((d[:, 0] * u[:, 1] - d[:, 1] * u[:, 0]) / np.maximum(np.einsum("ij,ij->i", d, u), 1e-300) for u in (t[:-1], t[1:]))
            s = float(np.linalg.norm(d, axis=1) @ (1 + (2 * a * a + 2 * b * b - a * b) / 30))
            r = s + (s - last) / 15 if last < math.inf else s
            if abs(r - before) <= 1e-9 * r or n >= 1024:
                return r
            last, before, n = s, r, 2 * n

    def bezier(self, tol):
        """Approximation by cubic Bezier curves.

        Parameters
        ----------
        tol : float
            Largest distance from the curve, checked at three places of each piece.

        Returns
        -------
        (n, 4, 2) numpy.ndarray
            Control points of the pieces; neighbours have a common end and a common tangent.
        """
        if self.form == "line":
            a, b = self.at([0, 1])
            return np.array([[a, a + (b - a) / 3, b - (b - a) / 3, b]])
        t = np.array([0.25, 0.5, 0.75])
        B = np.stack([(1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t ** 3])
        n = 2
        while True:
            q = self._points(np.linspace(0, 1, 4 * n + 1))
            P, T = q[::4, :2], q[::4, 3:5] / (3 * n)
            C = np.stack([P[:-1], P[:-1] + T[:-1], P[1:] - T[1:], P[1:]], 1)
            err = np.linalg.norm(np.einsum("ik,nij->nkj", B, C) - np.stack([q[1::4, :2], q[2::4, :2], q[3::4, :2]], 1), axis=2).max()
            if err <= tol or n >= 512:
                return C
            n *= 2


class Projection:
    """Edges and outlines of a shape in the drawing plane, divided into visible and hidden curves.

    Made by :meth:`structcad.api.Shape.project` and :meth:`structcad.io.Assembly.project`.

    Parameters
    ----------
    what : Shape or Assembly
        What is seen.
    direction : str or tuple
        Direction of sight, from the eye to the part, or the name of a view.
    up : tuple, optional
        Direction that points upwards in the drawing.
    perspective : float or Expr, optional
        Distance of the eye from the drawing plane; without it the lines of sight are parallel.
    origin : tuple
        Point of the drawing plane with the coordinates (0, 0).
    seams : bool
        Give the edges inside one surface too.

    Attributes
    ----------
    curves : list of Curve
        All pieces, each with its class and visibility.
    parts : list of tuple
        ``(shape, name, placement)`` of what is seen.
    overlaps : list of tuple
        Pairs of part numbers whose solids overlap.

    See Also
    --------
    Drawing : views on a sheet, with dimensions.
    """

    def __init__(self, what, direction, up=None, perspective=None, origin=(0, 0, 0), seams=False):
        self._args = what, direction, up, perspective, tuple(origin), seams
        self.parts = _parts(what)
        self._dir, self._up = _sight(direction, up)
        self._o, self._f = tuple(origin), perspective
        self._d = _core.Drawn([(s.model._m, s._b, np.asarray(M, float).tolist()) for s, _, M in self.parts], self._dir, self._up, self._o, perspective, 1e-4, seams)
        self.curves = [Curve(self, i, p) for i, p in enumerate(self._d.pieces())]
        self.overlaps = sorted({(min(p, q), max(p, q)) for p, q in self._d.overlap}) if len(self.parts) > 1 else []
        self._warned = False
        if self._d.overlap:
            warnings.warn("some solids overlap, and the curves in which their surfaces meet are not drawn: fuse the solids, or see `Model.clearance`", stacklevel=3)

    def __repr__(self):
        return f"<Projection: {len(self.curves)} curves, visible length {self.length():.6g}, hidden {self.length(visible=False):.6g}>"

    def _warn(self):
        if not self._warned:
            self._warned = True
            for s in {id(q[0]): q[0] for q in self.parts}.values():
                s._warn_degenerate()

    @property
    def frame(self):
        """Position of the drawing plane.

        Returns
        -------
        tuple of numpy.ndarray
            Origin, unit vectors to the right and upwards, and unit vector towards the eye.
        """
        return tuple(self._d.frame[0])

    def image(self, points):
        """Project points.

        Parameters
        ----------
        points : (n, 3) array
            Points in space.

        Returns
        -------
        (n, 2) numpy.ndarray
            Points in the drawing plane.
        """
        o, x, y, w = self.frame
        q = np.atleast_2d(np.asarray(points, float)) - o
        s = 1.0 if self._f is None else _val(self._f) / (_val(self._f) - q @ w)
        return np.stack([q @ x * s, q @ y * s], 1)

    def select(self, kind=None, visible=True):
        """Curves of a class.

        Parameters
        ----------
        kind : str or sequence of str, optional
            One or more of "sharp", "smooth", "outline" and "seam". Default: all.
        visible : bool, default True
            Visible or hidden curves. Covered curves belong to neither.

        Returns
        -------
        list of Curve
            The curves.

        Raises
        ------
        ValueError
            If a kind is unknown.

        Examples
        --------
        >>> import structcad as sc
        >>> p = sc.Model().cylinder(1, 2).project("front")
        >>> [c.form for c in p.select("outline")]
        ['line', 'line']
        """
        kinds = KINDS if kind is None else (kind,) if isinstance(kind, str) else tuple(kind)
        if set(kinds) - set(KINDS):
            raise ValueError(f"unknown kind of curve {sorted(set(kinds) - set(KINDS))}: use {', '.join(KINDS)}")
        return [c for c in self.curves if c.kind in kinds and not c.covered and c.visible == visible]

    def length(self, kind=None, visible=True):
        """Total length of the curves of a class.

        Parameters
        ----------
        kind : str or sequence of str, optional
            As in :meth:`select`.
        visible : bool, default True
            Visible or hidden curves.

        Returns
        -------
        float
            Length in the drawing plane.
        """
        return sum(c.length for c in self.select(kind, visible))

    @property
    def bbox(self):
        """Box around the curves.

        Returns
        -------
        tuple of numpy.ndarray
            Smallest and largest coordinates, shape (2,) each; to 1e-4 of the size.
        """
        if getattr(self, "_box", None) is None:
            q = np.concatenate([_flat(c.bezier(1e-4 * self._d.size)) for c in self.curves])
            self._box = q.min(0), q.max(0)
        return self._box

    def rebuild(self, **params):
        """The same projection for other parameter values.

        Parameters
        ----------
        **params
            New values by parameter name.

        Returns
        -------
        Projection
            Projection of the rebuilt shape. The curves can be others than before.

        Raises
        ------
        ValueError
            For an assembly: its parts have no common recipe.

        See Also
        --------
        structcad.api.Shape.rebuild
        """
        what, direction, up, f, o, seams = self._args
        if not isinstance(what, Shape):
            raise ValueError("an assembly cannot be rebuilt: rebuild its parts and place them again")
        m = what.model.at(**params)
        return Projection(m._replay(what), *(m._tr(a) for a in (direction, up, f, o)), seams)

    def export(self, path, scale=1.0, hidden=True, tol=None):
        """Write the curves to a file, without a sheet around them.

        Parameters
        ----------
        path : str
            File; the extension ``.svg``, ``.pdf`` or ``.dxf`` gives the format.
        scale : float, default 1
            Units of the file for a unit of the model. The unit of SVG and PDF is the millimetre. DXF files keep the coordinates of the
            drawing plane, the others have their origin at the corner of the page.
        hidden : bool, default True
            Write the hidden curves too, except smooth ones.
        tol : float, optional
            Largest deviation of the approximated curves in units of the file. Default: 1e-5 of the size.

        Returns
        -------
        str
            The path.

        Raises
        ------
        ValueError
            If the extension is unknown.
        """
        lo, hi = (scale * x for x in self.bbox)
        prims = _prims(self, scale, hidden, True, tol or 1e-5 * scale * self._d.size)
        if str(path).lower().endswith(".dxf"):
            return _write(path, prims, lo, hi)
        return _write(path, _moved(prims, 5 - lo), np.zeros(2), hi - lo + 10)

    def _repr_svg_(self):
        lo, hi = self.bbox
        s = 120 / max((hi - lo).max(), 1e-300)
        return _svg(_moved(_prims(self, s, True, True, 0.01), 5 - s * lo), np.zeros(2), s * (hi - lo) + 10)

    # -- images of expressions, for dimensions
    def _axes(self):
        w = tuple(-c for c in _unit(self._dir))
        x = _unit(_cross(self._up, w))
        return x, _cross(w, x), w


# -- what is put on paper: tuples (layer, kind, ..) in millimetres
#    line p q | arc centre radius a0 a1 (counterclockwise) | path (n, 4, 2) | fill points | text point height angle anchor string
# layer: (line width, dashes, AutoCAD colour)
LAYERS = dict(VISIBLE=(0.5, (), 7), OUTLINE=(0.5, (), 7), SMOOTH=(0.18, (), 8), HIDDEN=(0.25, (3, 1.5), 8), HATCH=(0.18, (), 8), DIMENSION=(0.18, (), 5),
              CUTTING=(0.35, (8, 1.5, 1, 1.5), 1), SHEET=(0.35, (), 7))
TEXT = 3.5                                                         # height of capitals
CAP = 0.718                                                        # the same as a fraction of the size of the font Helvetica
# advance widths of Helvetica, characters 32 to 126, in thousandths
WIDTHS = [int(x) for x in ("278 278 355 556 556 889 667 191 333 333 389 584 278 333 278 278 556 556 556 556 556 556 556 556 556 556 278 278 584 584 584 556 1015 "
          "667 667 722 722 667 611 778 722 278 500 667 556 833 722 778 667 778 722 667 611 722 667 944 667 667 611 278 278 278 469 556 333 556 556 500 556 556 278 "
          "556 556 222 222 500 222 833 556 556 556 556 333 500 278 556 500 722 500 500 500 334 260 334 584").split()]


def _width(text, h=TEXT):
    return h / CAP * sum(WIDTHS[ord(c) - 32] if 32 <= ord(c) < 127 else {"\xb0": 400, "\xd8": 778}.get(c, 600) for c in text) / 1000


def _flat(B, n=8):
    """Points along Bezier pieces."""
    t = np.linspace(0, 1, n + 1)[1:]
    return np.concatenate([B[:1, 0], np.einsum("ik,nij->nkj", np.stack([(1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t ** 3]), B).reshape(-1, 2)])


def _prims(proj, s, hidden, smooth, tol):
    out = []
    for c in proj.curves:
        if c.covered or c.kind in ("smooth", "seam") and not (smooth and c.visible) or not (c.visible or hidden):
            continue
        layer = "HIDDEN" if not c.visible else dict(sharp="VISIBLE", outline="OUTLINE").get(c.kind, "SMOOTH")
        if c.form == "line":
            p, q = s * c.at([0, 1])
            if np.linalg.norm(q - p) > 1e-9 * s * proj._d.size:                          # an edge seen end-on is a point
                out.append((layer, "line", p, q))
            continue
        if c.ellipse:
            o, a, b, s0, s1 = c.ellipse
            r = math.hypot(*a)
            if abs(a @ b) <= 1e-9 * r * r and abs(math.hypot(*b) - r) <= 1e-9 * r:
                turn = 1 if a[0] * b[1] - a[1] * b[0] > 0 else -1
                t = math.atan2(a[1], a[0])
                out.append((layer, "arc", s * o, s * r, *sorted((t + turn * s0, t + turn * s1))))
                continue
        out.append((layer, "path", s * c.bezier(tol / s)))
    return out


def _moved(prims, d):
    r = []
    for layer, kind, *a in prims:
        a = [a[0] + d, a[1] + d] if kind == "line" else [a[0] + d, *a[1:]]
        r.append((layer, kind, *a))
    return r


def _extent(prims):
    """Box around primitives; that of an arc is the box of its circle."""
    q = [np.zeros((0, 2))]
    for _, kind, *a in prims:
        if kind == "arc":
            q.append(np.array([a[0] - a[1], a[0] + a[1]]))
        elif kind == "text":
            p, h, t, anchor, text = a
            w, u, v = _width(text, h), np.array([math.cos(t), math.sin(t)]), np.array([-math.sin(t), math.cos(t)])
            x0 = p - u * w * dict(start=0, middle=0.5, end=1)[anchor]
            q.append(np.array([x0, x0 + u * w, x0 + v * h, x0 + u * w + v * h]))
        else:
            q.append(np.reshape(a, (-1, 2)))
    q = np.concatenate(q)
    return q.min(0), q.max(0)


def _write(path, prims, lo, hi):
    ext = os.path.splitext(str(path))[1].lower()
    if ext not in (".svg", ".pdf", ".dxf"):
        raise ValueError(f"{path}: drawings are written as .svg, .pdf or .dxf")
    data = {".svg": _svg, ".pdf": _pdf, ".dxf": _dxf}[ext](prims, lo, hi)
    with open(path, "wb") as f:
        f.write(data if isinstance(data, bytes) else data.encode("utf-8" if ext == ".svg" else "cp1252"))
    return str(path)


def _arc_path(c, r, a0, a1):
    n = max(1, math.ceil((a1 - a0) / (math.pi / 4) - 1e-9))        # cubic pieces of 45 degrees: 4e-6 of the radius
    a = np.linspace(a0, a1, n + 1)
    P, T = c + r * np.stack([np.cos(a), np.sin(a)], 1), r * 4 / 3 * math.tan((a1 - a0) / n / 4) * np.stack([-np.sin(a), np.cos(a)], 1)
    return np.stack([P[:-1], P[:-1] + T[:-1], P[1:] - T[1:], P[1:]], 1)


def _svg(prims, lo, hi):
    f = "{:.4f}".format
    w, h = hi - lo
    esc = lambda t: t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    pt = lambda p: f"{f(p[0] - lo[0])} {f(hi[1] - p[1])}"
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{f(w)}mm" height="{f(h)}mm" viewBox="0 0 {f(w)} {f(h)}">', f'<rect width="{f(w)}" height="{f(h)}" fill="white"/>']
    for name, (width, dash, _) in LAYERS.items():
        mine = [p[1:] for p in prims if p[0] == name]
        if not mine:
            continue
        out.append(f'<g id="{name}" fill="none" stroke="black" stroke-width="{width}" stroke-linecap="round" stroke-linejoin="round"' + (f' stroke-dasharray="{" ".join(map(str, dash))}"' if dash else "") + ">")
        for kind, *a in mine:
            if kind == "text":
                (x, y), size, t, anchor, text = a
                x, y = f(x - lo[0]), f(hi[1] - y)
                out.append(f'<text x="{x}" y="{y}" font-family="Helvetica, Arial, sans-serif" font-size="{f(size / CAP)}" text-anchor="{anchor}" fill="black" stroke="none"'
                           + (f' transform="rotate({f(-math.degrees(t))} {x} {y})"' if t else "") + f">{esc(text)}</text>")
            elif kind == "line":
                out.append(f'<path d="M{pt(a[0])}L{pt(a[1])}"/>')
            elif kind == "fill":
                out.append(f'<path d="M{"L".join(pt(p) for p in a[0])}Z" fill="black" stroke="none"/>')
            elif kind == "arc" and a[3] - a[2] < 6.28:
                c, r, a0, a1 = a
                p, q = (c + r * np.array([math.cos(t), math.sin(t)]) for t in (a0, a1))
                out.append(f'<path d="M{pt(p)}A{f(r)} {f(r)} 0 {int(a1 - a0 > math.pi)} 0 {pt(q)}"/>')
            else:
                B = a[0] if kind == "path" else _arc_path(*a)
                out.append(f'<path d="M{pt(B[0, 0])}' + "".join("C" + " ".join(pt(p) for p in b[1:]) for b in B) + '"/>')
        out.append("</g>")
    return "\n".join(out + ["</svg>", ""])


def _pdf(prims, lo, hi):
    f = "{:.4f}".format
    pt = lambda p: f"{f(p[0] - lo[0])} {f(p[1] - lo[1])}"
    k = 72 / 25.4
    c = [f"{k:.6f} 0 0 {k:.6f} 0 0 cm 1 J 1 j"]
    for name, (width, dash, _) in LAYERS.items():
        c.append(f"{width} w [{' '.join(map(str, dash))}] 0 d")
        for kind, *a in (p[1:] for p in prims if p[0] == name):
            if kind == "text":
                p, size, t, anchor, text = a
                u = np.array([math.cos(t), math.sin(t)])
                p = p - u * _width(text, size) * dict(start=0, middle=0.5, end=1)[anchor]
                raw = text.encode("cp1252").decode("latin-1").replace("\\", r"\\").replace("(", r"\(").replace(")", r"\)")
                c.append(f"BT /F {f(size / CAP)} Tf {u[0]:.6f} {u[1]:.6f} {-u[1]:.6f} {u[0]:.6f} {pt(p)} Tm ({raw}) Tj ET")
            elif kind == "line":
                c.append(f"{pt(a[0])} m {pt(a[1])} l S")
            elif kind == "fill":
                c.append(f"{pt(a[0][0])} m " + " ".join(f"{pt(p)} l" for p in a[0][1:]) + " f")
            else:
                B = a[0] if kind == "path" else _arc_path(*a)
                c.append(f"{pt(B[0, 0])} m " + " ".join(" ".join(pt(p) for p in b[1:]) + " c" for b in B) + " S")
    body = zlib.compress("\n".join(c).encode("latin-1"), 9)
    w, h = (hi - lo) * k
    objs = [b"<< /Type /Catalog /Pages 2 0 R >>", b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
            f"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {w:.4f} {h:.4f}] /Contents 4 0 R /Resources << /Font << /F 5 0 R >> >> >>".encode(),
            f"<< /Length {len(body)} /Filter /FlateDecode >>\nstream\n".encode() + body + b"\nendstream",
            b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>"]
    out, at = b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n", []
    for i, o in enumerate(objs, 1):
        at.append(len(out))
        out += f"{i} 0 obj\n".encode() + o + b"\nendobj\n"
    table = "".join(f"{x:010d} 00000 n \n" for x in at)
    return out + f"xref\n0 {len(objs) + 1}\n0000000000 65535 f \n{table}trailer\n<< /Size {len(objs) + 1} /Root 1 0 R >>\nstartxref\n{len(out)}\n%%EOF\n".encode()


def _dxf(prims, lo, hi):
    """AutoCAD R12, which every program reads: ellipses and splines are polylines."""
    r = []
    add = lambda *v: r.extend(f"{c:3d}\n{x:.10g}" if isinstance(x, float) else f"{c:3d}\n{x}" for c, x in zip(v[::2], v[1::2]))
    xy = lambda p, c=10: (c, float(p[0]), c + 10, float(p[1]), c + 20, 0.0)
    add(0, "SECTION", 2, "HEADER", 9, "$ACADVER", 1, "AC1009", 9, "$DWGCODEPAGE", 3, "ANSI_1252", 9, "$EXTMIN", *xy(lo), 9, "$EXTMAX", *xy(hi), 9, "$LTSCALE", 40, 1.0, 0, "ENDSEC")
    add(0, "SECTION", 2, "TABLES", 0, "TABLE", 2, "LTYPE", 70, 3)
    dashes = {"CONTINUOUS": (), **{n: d for n, (_, d, _) in LAYERS.items() if d}}
    for n, d in dashes.items():
        add(0, "LTYPE", 2, n, 70, 0, 3, "", 72, 65, 73, len(d), 40, float(sum(d)))
        for i, x in enumerate(d):
            add(49, float(-x if i % 2 else x))
    add(0, "ENDTAB", 0, "TABLE", 2, "LAYER", 70, len(LAYERS))
    for n, (_, d, colour) in LAYERS.items():
        add(0, "LAYER", 2, n, 70, 0, 62, colour, 6, n if d else "CONTINUOUS")
    add(0, "ENDTAB", 0, "TABLE", 2, "STYLE", 70, 1, 0, "STYLE", 2, "STANDARD", 70, 0, 40, 0.0, 41, 1.0, 50, 0.0, 71, 0, 42, TEXT, 3, "arial.ttf", 4, "", 0, "ENDTAB", 0, "ENDSEC")
    add(0, "SECTION", 2, "ENTITIES")
    for layer, kind, *a in prims:
        if kind == "line":
            add(0, "LINE", 8, layer, *xy(a[0]), *xy(a[1], 11))
        elif kind == "arc":
            c, q, a0, a1 = a
            if a1 - a0 > 2 * math.pi - 1e-9:
                add(0, "CIRCLE", 8, layer, *xy(c), 40, float(q))
            else:
                add(0, "ARC", 8, layer, *xy(c), 40, float(q), 50, math.degrees(a0) % 360, 51, math.degrees(a1) % 360)
        elif kind == "path":
            add(0, "POLYLINE", 8, layer, 66, 1, *xy((0, 0)), 70, 0)
            for p in _flat(a[0]):
                add(0, "VERTEX", 8, layer, *xy(p))
            add(0, "SEQEND", 8, layer)
        elif kind == "fill":
            p = a[0]
            add(0, "SOLID", 8, layer, *xy(p[0]), *xy(p[1], 11), *xy(p[2], 12), *xy(p[-1], 13))
        else:
            p, h, t, anchor, text = a
            add(0, "TEXT", 8, layer, *xy(p), 40, float(h), 1, text.replace("\xd8", "%%c").replace("\xb0", "%%d"), 50, math.degrees(t), 72, dict(start=0, middle=1, end=2)[anchor], *xy(p, 11))
    add(0, "ENDSEC", 0, "EOF")
    return "\n".join(r) + "\n"


# -- drawings
SHEETS = dict(A4=(297, 210), A3=(420, 297), A2=(594, 420), A1=(841, 594), A0=(1189, 841))
SCALES = [m * 10.0 ** k for k in range(6, -7, -1) for m in (5, 2, 1)]
BLOCK = np.array([180.0, 32.0])                                    # title block
CELLS = dict(front=(0, 0), right=(-1, 0), left=(1, 0), rear=(2, 0), top=(0, -1), bottom=(0, 1), iso=(-1, -1))           # column, row for the first angle


def _arrow(tip, d):
    """Arrow head 3 mm long that points in the direction d."""
    d = np.asarray(d, float) / math.hypot(*d)
    n = np.array([-d[1], d[0]])
    return "DIMENSION", "fill", np.array([tip, tip - 3 * d + 0.5 * n, tip - 3 * d - 0.5 * n])


class Dimension:
    """Dimension in a view of a drawing, made by the methods of :class:`View`.

    Parameters
    ----------
    view : View
        View in which it is drawn.
    quantity : float or Expr
        Measured quantity.
    draw : callable
        Function that draws it at a scale.
    text : str
        Pattern of the text, with ``{}`` for the number.
    digits : int
        Decimals of the text.
    model : Model
        Model of the measured part.
    angle : bool
        The quantity is an angle.

    Attributes
    ----------
    value : float
        Measured on the model, not rounded: a length in the unit of the model, or an angle in radians.
    text : str
        What is written in the drawing.

    See Also
    --------
    View.linear, View.radius, View.diameter, View.angle
    """

    def __init__(self, view, quantity, draw, text, digits, model, angle=False):
        self.value, self._e, self._model, self._draw = _val(quantity), quantity, model, draw
        if "{}" not in text:
            raise ValueError(f"text {text!r}: write {{}} where the measured number goes, so that the drawing agrees with the model")
        n = f"{math.degrees(self.value) if angle else self.value:.{digits}f}"
        n = n.rstrip("0").rstrip(".") if "." in n else n
        if float(n) == 0 and self.value:
            raise ValueError(f"the dimension {self.value:.6g} would be written as 0: give more `digits`")
        self.text = text.replace("{}", n + ("\xb0" if angle else ""))
        _check_text(self.text)
        view.dimensions.append(self)

    def __repr__(self):
        return f"<Dimension {self.text!r}, value {self.value:.9g}>"

    @property
    def gradient(self):
        """Derivatives of the value with respect to the parameters.

        Returns
        -------
        (n_parameters,) numpy.ndarray
            Derivatives in the order of `model.names`.
        """
        return _core.expr_rates(self._model._m, [self._e if isinstance(self._e, Expr) else Expr(self._e)])[1][0]


def _check_text(t):
    try:
        t.encode("cp1252")
    except UnicodeEncodeError as e:
        raise ValueError(f"text {t!r}: the character {t[e.start]!r} is not in the character set of the files (cp1252)") from None


class View:
    """One view on a sheet, made by :class:`Drawing`.

    Parameters
    ----------
    drawing : Drawing
        Drawing that owns the view.
    name : str
        "front", "top" .. or the letter of a section.
    projection : Projection
        What is seen.
    cell : tuple of int
        Column and row on the sheet.
    title : str
        Text above the view.

    Attributes
    ----------
    projection : Projection
        What is seen.
    dimensions : list of Dimension
        Dimensions of the view.

    See Also
    --------
    Drawing.view, Drawing.section
    """

    def __init__(self, drawing, name, projection, cell, title=""):
        self.drawing, self.name, self.projection, self.cell, self.title = drawing, name, projection, cell, title
        self.dimensions, self._cut, self._marks, self._stack = [], [], [], {}

    def __repr__(self):
        return f"<View {self.name}: {len(self.projection.curves)} curves, {len(self.dimensions)} dimensions>"

    # -- what is measured: points of the parts, as expressions, in the frame of the view
    def _place(self, a):
        """Entity and the part to which it belongs."""
        parts = self.projection.parts
        if isinstance(a, tuple) and len(a) == 2:
            k = [i for i, p in enumerate(parts) if a[0] in (i, p[1])]
            if len(k) != 1:
                raise ValueError(f"part {a[0]!r}: {'no' if not k else 'more than one'} part of the drawing has this name; the numbers go from 0 to {len(parts) - 1}")
            return a[1], parts[k[0]]
        if isinstance(a, (Vertex, Edge, Face)):
            k = [p for p in parts if p[0].model is a.model]
            if not k:
                raise ValueError(f"{a!r} belongs to another model than the drawn parts")
            if len(k) > 1:
                raise ValueError("this model has several parts in the drawing: give (part name or number, entity)")
            return a, k[0]
        return a, (parts[0][0], "", np.eye(4))

    def _moved(self, x, part):
        M = part[2]
        if np.array_equal(M, np.eye(4)):
            return tuple(x)
        return tuple(sum((x[j] * float(M[i, j]) for j in range(3)), float(M[i, 3])) for i in range(3))

    def _point(self, a):
        a, part = self._place(a)
        if isinstance(a, Edge) or isinstance(a, Face):
            raise ValueError(f"{type(a).__name__}: a dimension goes from point to point; give vertices or coordinates")
        return self._moved(a.expr if isinstance(a, Vertex) else a, part), part[0].model

    def _flat_point(self, x):
        X, Y, W = self.projection._axes()
        d = _vsub(x, self.projection._o)
        return _dot(d, X), _dot(d, Y), _dot(d, W)

    def _parallel(self):
        if self.projection._f is not None:
            raise ValueError(f"view {self.name}: lengths cannot be measured in a perspective view")

    def linear(self, a, b=None, along=None, offset=None, text="{}", digits=None):
        """Distance between two points.

        Parameters
        ----------
        a : Vertex, Edge, tuple of 3 numbers or Expr
            First point; a straight edge stands for its two ends. In an assembly ``(part, entity)`` with the name or number of the part.
        b : Vertex or tuple, optional
            Second point; not used with an edge.
        along : {None, "x", "y"}
            Measure the horizontal or vertical distance in the view. Default: the distance of the points in the view.
        offset : float, optional
            Distance in mm of the dimension line from the box around the view, or from the points if `along` is None; negative on the other side
            (above, right). Default: 10, and 8 more for each further one on the same side.
        text : str, default "{}"
            Pattern, for example ``"4x {}"`` or ``"{} h7"``.
        digits : int, optional
            Decimals. Default: those of the drawing.

        Returns
        -------
        Dimension
            With the unrounded value and its derivatives.

        Raises
        ------
        ValueError
            If the distance is zero in this view, if it is not seen in its true length, or in a perspective view.

        See Also
        --------
        radius, diameter, angle

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(L=40.0)
        >>> d = sc.Drawing(m.box(m["L"], 20, 10))
        >>> w = d.view("front").linear((0, 0, 0), (m["L"], 0, 0))
        >>> w.text, w.gradient.tolist()
        ('40', [1.0])
        """
        self._parallel()
        e, part = self._place(a)
        if isinstance(e, Edge):
            if e.type != "line":
                raise ValueError(f"edge {e.index} is not straight: use radius() or diameter(), or give two points")
            p, q = (self._moved(v.expr, part) for v in e.vertices)
            model = part[0].model
        elif b is None:
            raise ValueError("a dimension needs two points or a straight edge")
        else:
            (p, model), (q, _) = self._point(a), self._point(b)
        p, q = self._flat_point(p), self._flat_point(q)
        d = _vsub(q, p)
        v = [_val(c) for c in d]
        size = self.projection._d.size
        if along is None:
            standard = sum(abs(c) > 1e-9 for c in self.projection.frame[3]) == 1 or self._cut
            if abs(v[2]) > 1e-9 * size and (isinstance(e, Edge) or not standard):
                raise ValueError(f"view {self.name}: the distance is not seen in its true length; choose a view at right angles to it")
            value = sqrt(d[0] * d[0] + d[1] * d[1])
        elif along in ("x", "y"):
            value = d["xy".index(along)]
            value = -value if _val(value) < 0 else value
        else:
            raise ValueError(f"along={along!r}: use None, 'x' or 'y'")
        if _val(value) <= 1e-9 * size:
            raise ValueError(f"view {self.name}: the points have no distance {'in this view' if along is None else 'along ' + along}")
        P, Q = (np.array([_val(c) for c in x[:2]]) for x in (p, q))
        return self._line(P, Q, along, offset, value, text, digits, model)

    def _line(self, P, Q, along, offset, value, text, digits, model):
        lo, hi = self.projection.bbox
        if along is None:
            u = (Q - P) / np.linalg.norm(Q - P)
            n = np.array([-u[1], u[0]])
            if n @ ((P + Q) / 2 - (lo + hi) / 2) < 0:                                    # away from the part
                n = -n
        else:
            u = np.array([1.0, 0]) if along == "x" else np.array([0, 1.0])
            n = np.array([0, -1.0]) if along == "x" else np.array([-1.0, 0])
        if offset is None:
            key = along or tuple(np.round(np.append(n, P @ n / self.projection._d.size), 6))
            offset = 10 + 8 * self._stack.get(key, 0)
            self._stack[key] = self._stack.get(key, 0) + 1
        if offset < 0 and along:
            n = -n
        far = P @ n if along is None else max(lo @ n, hi @ n)

        def draw(s, t):
            y = s * far + (abs(offset) if along else offset)
            a, b = sorted((s * P @ u, s * Q @ u))
            out = [("DIMENSION", "line", u * c + n * (y0 + (1 if y > y0 else -1)), u * c + n * (y + (2 if y > y0 else -2)))
                   for c, y0 in ((s * P @ u, s * P @ n), (s * Q @ u, s * Q @ n)) if abs(y - y0) > 1]
            w = _width(t)
            A, B = u * a + n * y, u * b + n * y
            up = np.array([-u[1], u[0]]) if (u[0], u[1]) > (1e-9, 0) or abs(u[0]) <= 1e-9 and u[1] > 0 else np.array([u[1], -u[0]])
            turn = math.atan2(-up[0], up[1])
            if b - a >= w + 1 or b - a >= 8:
                out += [("DIMENSION", "line", A, B), _arrow(A, -u), _arrow(B, u)]
            else:                                                                        # too short: arrows from outside
                out += [("DIMENSION", "line", A - 6 * u, B + 6 * u), _arrow(A, u), _arrow(B, -u)]
            mid = (A + B) / 2 if b - a >= w + 1 else B + (7 + w / 2) * u
            return out + [("DIMENSION", "text", mid + 0.8 * up, TEXT, turn, "middle", t)]
        return Dimension(self, value, draw, text, self.drawing.digits if digits is None else digits, model)

    def _circle(self, a):
        """Centre, radius and normal of a circular edge as expressions, from three of its points."""
        self._parallel()
        e, part = self._place(a)
        if isinstance(e, Face):
            raise ValueError(f"face {e.index}: give one of its circular edges")
        if not isinstance(e, Edge):
            raise ValueError("radius and diameter need a circular edge")
        x = [e.expr(f) for f in (0, 0.5, 1)]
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
            y = np.array(e.at(f)) - C
            if abs(np.linalg.norm(y) - R) > 1e-6 * R or abs(y @ N) > 1e-6 * R:
                raise ValueError(f"edge {e.index} is not a circle")
        c, t = self._moved(c, part), part[2][:3, :3]
        mid = part[2][:3, :3] @ np.array(e.at(0.5)) + part[2][:3, 3]
        return e, c, r, t @ N, mid, part[0].model

    def radius(self, edge, angle=None, text="R{}", digits=None):
        """Radius of a circular edge.

        Parameters
        ----------
        edge : Edge or tuple
            Edge that is a circle, seen at right angles to its plane. In an assembly ``(part, edge)``.
        angle : float, optional
            Direction in the view, in radians from the horizontal, in which the arrow touches the circle. Default: the middle of the edge.
        text : str, default "R{}"
            Pattern.
        digits : int, optional
            Decimals. Default: those of the drawing.

        Returns
        -------
        Dimension
            With the radius as value.

        Raises
        ------
        ValueError
            If the edge is not a circle or not seen as one.

        See Also
        --------
        diameter

        Notes
        -----
        The circle goes through three points of the edge; further points are checked. The kind of the curve in the model does not matter: the rim
        of a drilled hole is an intersection of two surfaces and is measured like any other circle.
        """
        return self._round(edge, angle, text, digits, 1)

    def diameter(self, edge, angle=None, offset=None, text="\xd8{}", digits=None):
        """Diameter of a circular edge.

        Parameters
        ----------
        edge : Edge or tuple
            Edge that is a circle. Seen as a circle it gets an arrow; seen as a line it gets a linear dimension.
        angle : float, optional
            As in :meth:`radius`.
        offset : float, optional
            As in :meth:`linear`, for a circle seen as a line.
        text : str
            Pattern. Default: the sign for the diameter and the number.
        digits : int, optional
            Decimals. Default: those of the drawing.

        Returns
        -------
        Dimension
            With the diameter as value.

        Raises
        ------
        ValueError
            If the edge is not a circle, or is seen at another angle.

        See Also
        --------
        radius

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=3.0)
        >>> d = sc.Drawing(m.box(40, 20, 10) - m.cylinder(m["r"], 10, origin=(20, 10, 0)))
        >>> rim = [e for e in d.shape.edges if e.type != "line"][0]
        >>> x = d.view("top").diameter(rim)
        >>> print(round(x.value, 9), x.gradient.round(9).tolist())
        6.0 [2.0]
        """
        return self._round(edge, angle, text, digits, 2, offset)

    def _round(self, edge, angle, text, digits, k, offset=None):
        e, c, r, N, mid, model = self._circle(edge)
        proj = self.projection
        C, M = proj.image([[_val(z) for z in c], mid])
        R, w = _val(r), abs(N @ proj.frame[3])
        digits = self.drawing.digits if digits is None else digits
        if w <= 1e-9 and k == 2:
            u = np.array([N @ proj.frame[2], -(N @ proj.frame[1])])
            u /= np.linalg.norm(u)
            along = "x" if abs(u[0]) > 1 - 1e-12 else "y" if abs(u[1]) > 1 - 1e-12 else None
            return self._line(C - R * u, C + R * u, along, offset, 2 * r, text, digits, model)
        if w < 1 - 1e-9:
            raise ValueError(f"view {self.name}: edge {e.index} is not seen as a circle")
        t = math.atan2(*(M - C)[::-1]) if angle is None else angle
        u = np.array([math.cos(t), math.sin(t)])

        def draw(s, t):
            tip, side = s * (C + R * u), 1 if u[0] > -1e-9 else -1
            knee = tip + 9 * u
            end = knee + np.array([side * (_width(t) + 2), 0])
            return [("DIMENSION", "line", s * C if k == 1 else tip, knee), ("DIMENSION", "line", knee, end), _arrow(tip, -u),
                    ("DIMENSION", "text", (knee + end) / 2 + np.array([0, 0.8]), TEXT, 0.0, "middle", t)]
        return Dimension(self, k * r, draw, text, digits, model)

    def angle(self, a, b, radius=15.0, text="{}", digits=None):
        """Angle between two straight edges.

        Parameters
        ----------
        a, b : Edge or tuple
            Edges, both parallel to the drawing plane. In an assembly ``(part, edge)``.
        radius : float, default 15
            Radius in mm of the arc with the arrows.
        text : str, default "{}"
            Pattern; the number is in degrees and has the sign for them.
        digits : int, optional
            Decimals. Default: those of the drawing.

        Returns
        -------
        Dimension
            With the angle in radians, between 0 and pi, as value.

        Raises
        ------
        ValueError
            If an edge is not straight or not seen in its true length, or if the edges are parallel.

        Notes
        -----
        Of the angles at the point where the lines meet, that between the directions to the far ends of the edges is taken.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(h=10.0)
        >>> t = m.polygon([(0, 0, 0), (10, 0, 0), (0, m["h"], 0)]).extrude(2)
        >>> v = sc.Drawing(t).view("top")
        >>> e = [e for e in t.edges if e.type == "line" and all(p.point[2] > 1 for p in e.vertices)]
        >>> x = v.angle(e[0], e[1])
        >>> x.text, round(x.value, 9)
        ('45\xb0', 0.785398163)
        """
        self._parallel()
        L = []
        for e in (a, b):
            e, part = self._place(e)
            if not isinstance(e, Edge) or e.type != "line":
                raise ValueError("angle() needs two straight edges")
            p, q = (self._flat_point(self._moved(v.expr, part)) for v in e.vertices)
            if abs(_val(q[2]) - _val(p[2])) > 1e-9 * self.projection._d.size:
                raise ValueError(f"view {self.name}: edge {e.index} is not parallel to the drawing plane")
            L.append((p, q, part[0].model))
        num = lambda p: np.array([_val(c) for c in p[:2]])
        (p0, p1), (q0, q1) = ((num(p), num(q)) for p, q, _ in L)
        u, v = p1 - p0, q1 - q0
        det = u[0] * v[1] - u[1] * v[0]
        if abs(det) <= 1e-9 * np.linalg.norm(u) * np.linalg.norm(v):
            raise ValueError("the edges are parallel: there is no angle to draw")
        d = q0 - p0
        X = p0 + u * (d[0] * v[1] - d[1] * v[0]) / det
        su, sv = (1 if np.linalg.norm(b - X) >= np.linalg.norm(a - X) else -1 for a, b in ((p0, p1), (q0, q1)))
        U, V = (tuple(k * c for c in _vsub(q, p)) for (p, q, _), k in zip(L, (su, sv)))
        cr = U[0] * V[1] - U[1] * V[0]
        value = atan2(cr if _val(cr) > 0 else -cr, U[0] * V[0] + U[1] * V[1])
        a0, a1 = math.atan2(su * u[1], su * u[0]), math.atan2(sv * v[1], sv * v[0])
        if (a1 - a0) % (2 * math.pi) > math.pi:
            a0, a1, near = a1, a0, ((q0, q1), (p0, p1))
        else:
            near = (p0, p1), (q0, q1)
        a1 = a0 + (a1 - a0) % (2 * math.pi)

        def draw(s, t):
            at = lambda f, r=radius: s * X + r * np.array([math.cos(f), math.sin(f)])
            out = [("DIMENSION", "arc", s * X, radius, a0, a1)]
            for f, ends, turn in ((a0, near[0], 1), (a1, near[1], -1)):
                h = turn * min(3 / radius, (a1 - a0) / 2)                                # the arrow follows the chord of its length
                out.append(_arrow(at(f), at(f) - at(f + h)))
                far = max(s * np.linalg.norm(e - X) for e in ends)
                if far < radius + 2:                                                     # the edge ends before the arc
                    out.append(("DIMENSION", "line", at(f, far + 1), at(f, radius + 2)))
            f = (a0 + a1) / 2
            p = at(f, radius + 1.5 + abs(math.cos(f)) * _width(t) / 2 + abs(math.sin(f)) * TEXT / 2)
            return out + [("DIMENSION", "text", p - np.array([0, TEXT / 2]), TEXT, 0.0, "middle", t)]
        return Dimension(self, value, draw, text, self.drawing.digits if digits is None else digits, L[0][2], True)

    def _prims(self, s):
        """All lines of the view for s mm of paper per unit of the model; (0, 0) is the origin of the projection."""
        d = self.drawing
        out = _prims(self.projection, s, d.hidden and not self._cut and self.name != "iso", d.smooth, 0.01)
        for face, turn, gap in self._cut:
            out += _hatch([s * _flat(c.bezier(0.01 / s)) for c in face.curves], turn, gap)
        lo, hi = (s * x for x in self.projection.bbox)
        for name, p, n in self._marks:                                                   # cutting planes seen from their edge
            t = np.array([-n[1], n[0]])
            c = [s * p @ t + q for q in (min(0, *(np.array([x, y]) @ t - s * p @ t for x in (lo[0], hi[0]) for y in (lo[1], hi[1]))) - 6,
                                         max(0, *(np.array([x, y]) @ t - s * p @ t for x in (lo[0], hi[0]) for y in (lo[1], hi[1]))) + 6)]
            ends = [s * (p @ n) * n + x * t for x in c]
            out.append(("CUTTING", "line", *ends))
            for e, k in zip(ends, (-1, 1)):
                out += [("DIMENSION", "line", e, e + 7 * n), _arrow(e, -n), ("SHEET", "text", e + 10 * n - k * 2.8 * t - np.array([0, 2.5]), 5.0, 0.0, "middle", name)]
        for x in self.dimensions:
            out += x._draw(s, x.text)
        if self.title:
            a, b = _extent(out)
            out.append(("SHEET", "text", np.array([(lo[0] + hi[0]) / 2, b[1] + 3]), 5.0, 0.0, "middle", self.title))
        return out


def _hatch(loops, turn, gap):
    """Parallel lines inside closed outlines given as polylines (even-odd rule)."""
    u, n = np.array([math.cos(turn), math.sin(turn)]), np.array([-math.sin(turn), math.cos(turn)])
    a, b = np.concatenate([q[:-1] for q in loops]), np.concatenate([q[1:] for q in loops])
    ha, hb = a @ n / gap, b @ n / gap
    out = []
    for k in range(math.ceil(min(ha.min(), hb.min())), math.floor(max(ha.max(), hb.max())) + 1):
        on = (ha > k) != (hb > k)                                                        # half open: a corner on the line counts once
        f = (k - ha[on]) / (hb[on] - ha[on])
        x = np.sort((a[on] + f[:, None] * (b[on] - a[on])) @ u)
        out += [("HATCH", "line", p * u + k * gap * n, q * u + k * gap * n) for p, q in zip(x[::2], x[1::2]) if q - p > 1e-3]
    return out


def _halves(parts, plane):
    """What is left of the parts behind a plane, and the cut faces of each."""
    p, n = plane
    left, cuts = [], []
    for s, name, M in parts:
        R = M[:3, :3]
        if np.array_equal(M, np.eye(4)):
            q, k = tuple(p), tuple(n)
        else:                                                                            # the plane in the coordinates of the part
            q = tuple(sum((p[j] - float(M[j, 3])) * float(R[j, i]) for j in range(3)) for i in range(3))
            k = tuple(sum(n[j] * float(R[j, i]) for j in range(3)) for i in range(3))
        h = s.model._new("_half", s, q, k)
        if h._ent()[0] or h._ent()[1]:
            left.append((h, name, M))
            cuts.append([f for f in h.faces if "#cut" in f.tags])
    return left, cuts


class _Placed:
    """Parts with placements, in place of an assembly."""

    def __init__(self, parts):
        self.placed = lambda: parts


class Drawing:
    """Sheet with views, sections, dimensions and a title block.

    Parameters
    ----------
    shape : Shape or Assembly
        What is drawn.
    sheet : str, default "A3"
        "A4" to "A0", landscape.
    projection : {"first", "third"}
        First angle (ISO, Europe): the view from above is below the front view. Third angle (USA): it is above.
    scale : float, optional
        Size on paper divided by the real size, for example 0.5. Default: the largest of 1, 2, 5, 10 .. and their inverses with which everything fits.
    unit : float, default 1
        Length unit of the model in millimetres, 1000 for metres. It gives the scale; dimensions are written in the unit of the model.
    digits : int, default 2
        Decimals of the dimensions; zeros at the end are left out.
    hidden : bool, default True
        Draw hidden edges and outlines, dashed. Sections and the view "iso" are always without them.
    smooth : bool, default True
        Draw the visible edges between tangent faces, as thin lines.
    title, number, author, date : str
        Texts for the title block.

    Attributes
    ----------
    shape : Shape or Assembly
        What is drawn.
    views : dict
        The views by name.

    See Also
    --------
    structcad.api.Shape.project : one view as curves.
    structcad.api.Shape.section : the cut face as a shape.

    Notes
    -----
    Every dimension is measured on the exact model when it is made, and its value has derivatives; there is no way to write another number. A
    drawing is not part of the recipe of a shape: put its commands in a function and call it again with the rebuilt shape.

    The arrangement of the views follows [2]_, the scales [1]_. Files hold lines, arcs and texts; dimensions are not associative in DXF. DXF files have the
    format of AutoCAD release 12, with ellipses and other curves as polylines within 0.01 mm on paper.

    References
    ----------
    .. [1] ISO 5455:1979, Technical drawings - Scales.
    .. [2] ISO 5456-2:1996, Technical drawings - Projection methods - Part 2: Orthographic representations.

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model(L=80.0, r=6.0)
    >>> part = m.box(m["L"], 40, 20) - m.cylinder(m["r"], 20, origin=(m["L"] / 2, 20, 0))
    >>> d = sc.Drawing(part, title="Plate").standard()
    >>> x = d.views["front"].linear((0, 0, 0), (m["L"], 0, 0), along="x")
    >>> a = d.section(((0, 20, 0), (0, -1, 0)), "A")
    >>> d.scale_text
    '1:1'
    >>> d.save("plate.pdf")                                 # doctest: +SKIP
    """

    def __init__(self, shape, sheet="A3", projection="first", scale=None, unit=1.0, digits=2, hidden=True, smooth=True, title="", number="", author="", date=""):
        if sheet not in SHEETS:
            raise ValueError(f"unknown sheet {sheet!r}: use {', '.join(SHEETS)}")
        if projection not in ("first", "third"):
            raise ValueError(f"projection={projection!r}: use 'first' or 'third'")
        if scale is not None and not scale > 0 or not unit > 0:
            raise ValueError("scale and unit must be positive")
        self.shape, self.sheet, self.projection, self.unit, self.digits, self.hidden, self.smooth = shape, sheet, projection, unit, digits, hidden, smooth
        self.fields = dict(title=title, number=number, author=author, date=date)
        for t in self.fields.values():
            _check_text(t)
        self._scale, self.views = scale, {}

    def __repr__(self):
        return f"<Drawing {self.sheet}, {self.projection} angle: {', '.join(self.views) or 'no views'}>"

    def view(self, name, direction=None, up=None, perspective=None):
        """Add a view, or get it if it exists.

        Parameters
        ----------
        name : str
            "front" (seen in the direction +y), "rear", "right", "left", "top", "bottom", "iso", or any name for another direction.
        direction : tuple, optional
            Direction of sight, needed for other names.
        up : tuple, optional
            Upward direction in the drawing.
        perspective : float, optional
            See :meth:`structcad.api.Shape.project`.

        Returns
        -------
        View
            The view; dimensions are added to it.

        Raises
        ------
        ValueError
            If the name is unknown and no direction is given, or if a direction is given for a standard view or a view that exists.
        """
        if name in self.views or name in VIEWS:
            if direction is not None or up is not None or name in self.views and perspective is not None:
                raise ValueError(f"view {name!r} {'exists already' if name in self.views else 'has a fixed direction'}: choose another name")
            if name in self.views:
                return self.views[name]
        elif direction is None:
            raise ValueError(f"unknown view {name!r}: use {', '.join(VIEWS)}, or give a direction")
        proj = Projection(self.shape, name if direction is None else direction, up, perspective)
        if name in VIEWS:
            c, r = CELLS[name]
            cell = (c, r) if self.projection == "first" else (-c if name in ("right", "left", "iso") else c, -r)
        else:
            cell = self._free()
        self.views[name] = v = View(self, name, proj, cell, "" if name in VIEWS else name)
        return v

    def _free(self):
        return 1 + max((v.cell[0] for v in self.views.values()), default=-1), 0

    def standard(self, iso=True):
        """Add the front view, the view from above and the view from the right.

        Parameters
        ----------
        iso : bool, default True
            Add an isometric view too.

        Returns
        -------
        Drawing
            This drawing, so that calls can be chained.
        """
        for n in ("front", "top", "right", "iso")[:3 + bool(iso)]:
            self.view(n)
        return self

    def section(self, plane, name="A", up=None):
        """Add a view of the part cut by a plane, with the cut faces hatched.

        Parameters
        ----------
        plane : tuple
            ``(point, normal)``. What is on the side of the normal is taken away, and the rest is seen from there.
        name : str, default "A"
            Letter; the view gets the title "A-A".
        up : tuple, optional
            Upward direction in the drawing. Default: z, or y for a horizontal plane.

        Returns
        -------
        View
            The section view. The plane is marked in all other views that see it from its edge.

        Raises
        ------
        ValueError
            If the name is in use or the plane does not cut any solid.

        See Also
        --------
        structcad.api.Shape.section : the cut face alone.

        Notes
        -----
        The parts of an assembly are cut one by one and hatched in different directions. Sheets are cut too; their edges are drawn without hatching.
        """
        if name in self.views:
            raise ValueError(f"view {name!r} exists already: choose another name")
        _check_text(name)
        p, n = (tuple(x) for x in plane)
        left, cuts = _halves(_parts(self.shape), (p, n))
        if not any(cuts):
            raise ValueError(f"section {name}: the plane through {tuple(round(_val(c), 9) for c in p)} does not cut a solid")
        proj = Projection(_Placed(left), tuple(-c for c in n), up)
        v = View(self, name, proj, self._free(), f"{name}-{name}")
        for i, ((s, _, M), faces) in enumerate(zip(left, cuts)):
            for f in faces:
                sheet = Shape(s.model, _core.Body.of([f.index], [], []))
                v._cut.append((Projection(_Placed([(sheet, "", M)]), tuple(-c for c in n), up, seams=True), math.pi / 4 if i % 2 == 0 else 3 * math.pi / 4, 3.0 if i % 4 < 2 else 2.0))
        v._plane = p, n
        self.views[name] = v
        return v

    # -- the sheet
    def _layout(self):
        """Scale, primitives in place."""
        if not self.views:
            self.standard()
        views = list(self.views.values())
        for v in views:                                                                  # cutting planes seen from their edge
            v._marks = []
            o, x, y, w = v.projection.frame
            for q in views:
                if q._cut and q is not v and v.projection._f is None and v.name != "iso":
                    n = np.array([_val(c) for c in q._plane[1]])
                    n = n / np.linalg.norm(n)
                    if abs(n @ w) < 1e-9 and not v._cut:
                        v._marks.append((q.name, v.projection.image([[_val(c) for c in q._plane[0]]])[0], np.array([n @ x, n @ y])))
        W, H = SHEETS[self.sheet]
        lo, hi = np.array([20.0, 10.0]) + 5, np.array([W, H]) - 15.0
        if self._scale:
            tries = [self._scale]
        else:
            big = max(v.projection.bbox[1].max() - v.projection.bbox[0].min() for v in views) * self.unit
            tries = [s for s in SCALES if 0.001 * W < s * big < 2 * W + H]
        for s in tries:
            r = self._fit(views, s * self.unit, lo, hi)
            if r:
                return s, r
        if self._scale:
            raise ValueError(f"the views do not fit on {self.sheet} at the scale {_ratio(self._scale)}: use a smaller scale or a larger sheet")
        raise ValueError(f"the views and dimensions do not fit on {self.sheet} at any scale: use a larger sheet or fewer views")

    def _fit(self, views, s, lo, hi):
        """Views in columns and rows; those in line with the front view share its coordinate."""
        P = [v._prims(s) for v in views]
        B = [_extent(p) for p in P]
        shift = []
        for v, (a, b) in zip(views, B):
            _, x, y, w = v.projection.frame
            flat = v.projection._f is None
            keep = np.array([flat and v.cell[0] == 0 and np.allclose(x, (1, 0, 0)), flat and v.cell[1] == 0 and np.allclose(y, (0, 0, 1))])
            shift.append(np.where(keep, 0.0, 1.0) * -(a + b) / 2)
        # centre the views that are not in line on those that are
        lines = [{}, {}]
        for k in (0, 1):
            for v, (a, b), d in zip(views, B, shift):
                if d[k] == 0:
                    q = lines[k].get(v.cell[k], (math.inf, -math.inf))
                    lines[k][v.cell[k]] = min(q[0], a[k]), max(q[1], b[k])
            for v, d in zip(views, shift):
                if d[k] and v.cell[k] in lines[k]:
                    d[k] += sum(lines[k][v.cell[k]]) / 2
        at, total = [], []
        for k in (0, 1):
            span = {}
            for v, (a, b), d in zip(views, B, shift):
                q = span.get(v.cell[k], (math.inf, -math.inf))
                span[v.cell[k]] = min(q[0], a[k] + d[k]), max(q[1], b[k] + d[k])
            x, pos = 0.0, {}
            for c in sorted(span):
                pos[c] = x - span[c][0]
                x += span[c][1] - span[c][0] + 12
            at.append(pos)
            total.append(x - 12)
        total, room = np.array(total), hi - lo
        W = SHEETS[self.sheet][0]
        for up in (0.0, BLOCK[1]):                                                       # beside the title block, or above it
            left = room - total - np.array([0, up])
            if (left < 0).any():
                continue
            base = lo + np.array([0, up]) + left / 2
            out, free = [], True
            for v, p, (a, b), d in zip(views, P, B, shift):
                q = base + d + np.array([at[0][v.cell[0]], at[1][v.cell[1]]])
                free &= bool((a + q)[1] > 10 + BLOCK[1] + 3 or (b + q)[0] < W - 10 - BLOCK[0] - 3)
                out += _moved(p, q)
            if free:
                return out
        return None

    @property
    def scale_text(self):
        """Scale as written in the title block.

        Returns
        -------
        str
            For example "1:2".
        """
        return _ratio(self._layout()[0])

    def _paper(self):
        s, out = self._layout()
        W, H = SHEETS[self.sheet]
        line = lambda *q: out.append(("SHEET", "line", np.array(q[:2], float), np.array(q[2:], float)))
        text = lambda x, y, t, h=TEXT: out.append(("SHEET", "text", np.array([x, y], float), h, 0.0, "start", t))
        for a, b, c, d in ((20, 10, W - 10, 10), (W - 10, 10, W - 10, H - 10), (W - 10, H - 10, 20, H - 10), (20, H - 10, 20, 10)):
            line(a, b, c, d)
        x, y = W - 10 - BLOCK[0], 10
        line(x, y, x, y + 32), line(x, y + 32, W - 10, y + 32), line(x, y + 16, W - 10, y + 16), line(x + 120, y, x + 120, y + 32)
        line(x + 60, y, x + 60, y + 16), line(x + 150, y, x + 150, y + 32)
        for u, v, label, t, h, room in ((0, 16, "Title", self.fields["title"], 5.0, 116), (0, 0, "Author", self.fields["author"], TEXT, 56), (60, 0, "Date", self.fields["date"], TEXT, 56),
                                        (120, 16, "Scale", _ratio(s), TEXT, 26), (120, 0, "Sheet", self.sheet, TEXT, 26), (150, 0, "Number", self.fields["number"], TEXT, 26)):
            text(x + u + 2, y + v + 12, label, 1.8)
            text(x + u + 2, y + v + 4, t, min(h, h * room / max(_width(t, h), 1e-9)))    # long texts get smaller letters
        # the sign of the projection: a truncated cone and its view from the small end
        k = 1 if self.projection == "first" else -1
        c, a = np.array([x + 165 + 6 * k, y + 24.0]), x + 165 - 6 * k
        out.extend(("SHEET", "arc", c, r, 0.0, 2 * math.pi) for r in (2.0, 4.0))
        q = [np.array([a + u, y + 24.0 + v]) for u, v in ((-4, -2), (4, -4), (4, 4), (-4, 2))]
        out.extend(("SHEET", "line", q[i], q[(i + 1) % 4]) for i in range(4))
        return out, np.zeros(2), np.array([W, H], float)

    def save(self, path):
        """Write the drawing.

        Parameters
        ----------
        path : str
            File; the extension ``.svg``, ``.pdf`` or ``.dxf`` gives the format. All have the real size of the sheet in millimetres.

        Returns
        -------
        str
            The path.

        Raises
        ------
        ValueError
            If the extension is unknown, or if the views do not fit on the sheet.

        Notes
        -----
        A drawing without views gets the standard ones.
        """
        return _write(path, *self._paper())

    def _repr_svg_(self):
        return _svg(*self._paper())


def _ratio(s):
    return f"{s:.6g}:1" if s >= 1 else f"1:{1 / s:.6g}"
