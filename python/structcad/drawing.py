"""Projections with hidden lines removed, and technical drawings.

:meth:`structcad.api.Shape.project` gives a :class:`Projection`: the visible and hidden parts of all edges and outlines as exact curves in the
drawing plane. A :class:`Drawing` puts views, sections and dimensions on a sheet and writes SVG, PDF or DXF files. Nothing but numpy is needed.
"""
import math
import os
import re
import numpy as np
from . import _core
from .arguments import warn as _warn
from ._core import Expr
from .api import Edge, Face, Shape, Vertex, _cross, _dot, _unit, _val, _vsub, atan2, sqrt
from .features import Hole, Round, chamfers, circle, holes, rounds
from .threads import FORMS, parse
from .near import near
from .paper import (TEXT, _Field, _Region, _extent, _flat, _freehand, _long, _moved, _plain, _poly, _rich, _ring, _said, _svg, _tokens, _width, _write, write_files)
from .tolerance import fit, general

__all__ = ["Projection", "Curve", "Drawing", "View", "Dimension", "Annotation"]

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

    Curves are obtained from ``Projection.curves``.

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
        The bend lines of a plane blank from :meth:`structcad.api.Shape.unfold` count as smooth edges.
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
        self.part, self.kind, self.visible, self.covered = projection._numbers[part], KINDS[kind], state == 0, state == 2
        self.entity = (Face if what == 2 else Edge)(projection.parts[part][0].model, i)
        self.ellipse = (*np.reshape(v[:6], (3, 2)), v[6], v[7]) if v else None

    def __repr__(self):
        a, b = self.point_at([0, 1]).round(6).tolist()
        return f"<Curve {'visible' if self.visible else 'covered' if self.covered else 'hidden'} {self.kind} {self.form} {tuple(a)} to {tuple(b)}>"

    def _points(self, s):
        return self._p._d.points(self._k, np.atleast_1d(np.asarray(s, float)).tolist())

    def point_at(self, s):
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

    def height_at(self, s):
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

    def tangent_at(self, s):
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

    def gradient_at(self, s):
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
        >>> print(abs((c.gradient_at(0.3)[0, :, 0] @ c.point_at(0.3)[0]) / 2).round(9))      # the outline moves outwards as the radius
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
            return float(np.linalg.norm(np.diff(self.point_at([0, 1]), axis=0)))
        if self.ellipse:
            _, a, b, s0, s1 = self.ellipse
            n = 1 + int(4 * abs(s1 - s0))
            x, w = np.polynomial.legendre.leggauss(16)
            t = s0 + (s1 - s0) * ((np.arange(n)[:, None] + (x + 1) / 2) / n).ravel()
            return float(abs(s1 - s0) * np.linalg.norm(np.outer(np.cos(t), b) - np.outer(np.sin(t), a), axis=1) @ np.tile(w / 2 / n, n))
        # from chords and the directions at their ends; this does not depend on the parametrization, which has small jumps on intersections and outlines
        last, before, n = math.inf, math.inf, 16
        ends = self.tangent_at([1e-5, 1 - 1e-5])                      # at the ends themselves the tangent can be zero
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
            a, b = self.point_at([0, 1])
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
        self._numbers = getattr(what, "numbers", None) or range(len(self.parts))         # in the assembly, if parts of it were cut away
        self._dir, self._up = _sight(direction, up)
        self._o, self._f = tuple(origin), perspective
        self._d = _core.Drawn([(s.model._m, s._b, np.asarray(M, float).tolist()) for s, _, M in self.parts], self._dir, self._up, self._o, perspective, 1e-4, seams)
        self.curves = [Curve(self, i, p) for i, p in enumerate(self._d.pieces())]
        self.overlaps = sorted({(min(p, q), max(p, q)) for p, q in self._d.overlap}) if len(self.parts) > 1 else []
        self._warned = False
        if self._d.overlap:
            _warn("some solids overlap, and the curves in which their surfaces meet are not drawn: fuse the solids, or see `Model.clearance`")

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


def _prims(proj, s, hidden, smooth, tol):
    out = []
    for c in proj.curves:
        bend = c.kind == "smooth" and c.visible and "bend" in c.entity.tags                  # drawn whether or not smooth edges are
        if c.covered or c.kind in ("smooth", "seam") and not (smooth and c.visible or bend) or not (c.visible or hidden):
            continue
        layer = "BEND" if bend else "HIDDEN" if not c.visible else dict(sharp="VISIBLE", outline="OUTLINE").get(c.kind, "SMOOTH")
        if c.form == "line":
            p, q = s * c.point_at([0, 1])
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


# -- drawings
SHEETS = dict(A4=(297, 210), A3=(420, 297), A2=(594, 420), A1=(841, 594), A0=(1189, 841))
SCALES = [m * 10.0 ** k for k in range(6, -7, -1) for m in (5, 2, 1)]
BLOCK = np.array([180.0, 32.0])                                    # title block
CELLS = dict(front=(0, 0), right=(-1, 0), left=(1, 0), rear=(2, 0), top=(0, -1), bottom=(0, 1), iso=(-1, -1))           # column, row for the first angle
ROW = 8.0                                                          # from one dimension line to the next
LINE = 5.5                                                         # from one line of text to the next


def _arrow(tip, d, layer="DIMENSION"):
    """Arrow head 3 mm long that points in the direction d."""
    d = np.asarray(d, float) / math.hypot(*d)
    n = np.array([-d[1], d[0]])
    return layer, "fill", np.array([tip, tip - 3 * d + 0.5 * n, tip - 3 * d - 0.5 * n])


def _dot_at(p, r=0.6):
    f = np.linspace(0, 2 * math.pi, 9)[:-1]
    return "DIMENSION", "fill", p + r * np.stack([np.cos(f), np.sin(f)], 1)


def _written(x, digits):
    n = f"{x:.{digits}f}"
    n = n.rstrip("0").rstrip(".") if "." in n else n
    return "0" if n == "-0" else n


class _Block:
    """Something with a frame around it that is placed as a whole: texts, a tolerance frame, a symbol. make(p): primitives with the lower left corner at p.

    shelf: the line that leads to it goes on along it. tail: length of the end without this line, for a block that depends on the side; make(p, side)."""

    def __init__(self, w, h, make, shelf=False, base=None, tail=None):
        self.w, self.h, self.make, self.shelf, self.base, self.tail = w, h, make, shelf, -h / 2 if base is None else base, tail


def _text_block(lines, below=()):
    """Lines of text, the first above the line that leads to it, and frames below them."""
    w = max(_long(t) for t in lines)
    n = len(lines) - 1
    h = LINE * n + TEXT + 1 + sum(b.h + 1.5 for b in below)
    top = h - TEXT                                                                       # base line of the first line

    def make(p):
        out = []
        for i, t in enumerate(lines):
            out += _rich(t, p + np.array([1, top - LINE * i]))
        y = top - LINE * n - 1
        for b in below:
            y -= b.h + 1.5
            out += b.make(p + np.array([0, y + 0.8]))
        return out
    return _Block(max([w + 2] + [b.w for b in below]), h, make, True, 0.8 - top)


def _frame(rows):
    """Tolerance frame: rows of cells, each a text with symbols."""
    H = 2 * TEXT
    width = lambda t: max(H, _long(t) + 3)

    def make(p):
        out = []
        for k, cells in enumerate(rows):
            x, y = p[0], p[1] + H * (len(rows) - 1 - k)
            for t in cells:
                w = width(t)
                q = [np.array(z) for z in ((x, y), (x + w, y), (x + w, y + H), (x, y + H))]
                out += [("DIMENSION", "line", q[i], q[(i + 1) % 4]) for i in range(4)]
                out += _rich(t, np.array([x + w / 2, y + TEXT / 2]), anchor="middle")
                x += w
        return out
    return _Block(max(sum(map(width, r)) for r in rows), H * len(rows), make)


def _leader(field, target, block, angles, box, arrow="arrow", at=None, lengths=(9, 14, 20, 28, 38, 50, 65, 85), join=None):
    """Line from a place on the part to a block at the best free place: primitives, and what they cover.

    target(angle): the place and the direction of the arrow there; angles: the wanted ones first; box: of the view, where texts should not be; at: a
    fixed place of the end of the line, relative to the target.
    """
    best = None

    def make(tip, d, knee, side):
        out = []
        if arrow == "arrow":
            out.append(_arrow(tip, tip - knee))
        elif arrow == "dot":
            out.append(_dot_at(tip))
        elif arrow == "datum":                                                           # filled triangle that stands on the line
            z = (knee - tip) / np.linalg.norm(knee - tip)
            n = np.array([-z[1], z[0]])
            out.append(("DIMENSION", "fill", np.array([tip + 3 * z, tip + 1.7 * n, tip - 1.7 * n])))
        out.append(("DIMENSION", "line", tip, knee))
        if join == "center":                                                             # a balloon or a datum letter: the line ends at the block
            c = knee + d * (block.h / 2 if block.h == block.w else 0)
            low = c - np.array([block.w, block.h]) / 2 if block.h == block.w else None
            return out + block.make(low), low
        e = knee + np.array([side * (2.0 if not block.shelf else block.w - (block.tail or 0)), 0])
        out.append(("DIMENSION", "line", knee, e))
        low = np.array([(knee[0] if side > 0 else knee[0] - block.w) if block.shelf else e[0] if side > 0 else e[0] - block.w, knee[1] + block.base])
        return out + (block.make(low) if block.tail is None else block.make(low, side)), low
    if at is not None:
        tip, d = target(math.atan2(at[1], at[0]))
        knee = tip + np.asarray(at, float)
        z = (knee - tip) / np.linalg.norm(knee - tip)
        prims, low = make(tip, z, knee, 1 if at[0] > -1e-9 else -1)
        return prims, low, field.covers(np.array([low, low + (block.w, 0), low + (block.w, block.h), low + (0, block.h)]), 0.3)
    for L in lengths:
        if best and best[0] <= 0.25 * L:
            break
        for i, a in enumerate(angles):
            c = 0.25 * L + 0.35 * i
            if best and best[0] <= c:
                break
            tip, d = target(a)
            z = np.array([math.cos(a), math.sin(a)])
            knee = tip + L * z
            for side in ((1, -1) if abs(z[0]) < 0.3 else (1 if z[0] > 0 else -1,)):
                if join == "center" and side != 1:
                    continue
                prims, low = make(tip, z, knee, side)
                q = np.array([low, low + (block.w, 0), low + (block.w, block.h), low + (0, block.h)])
                e = c + field.covers(q) + sum(field.crosses(*p[2:]) for p in prims[1:3] if p[1] == "line")
                if (low < box[1]).all() and (low + (block.w, block.h) > box[0]).all():
                    e += 6
                if best is None or e < best[0]:
                    best = e, prims, low, e - c
    return best[1], best[2], best[3]


def _around(a, step=15):
    """Angles in steps, those next to a first."""
    k = [0] + [s * i for i in range(1, 180 // step + 1) for s in (1, -1)]
    return [a + math.radians(step * i) for i in k[:360 // step]]


class Dimension:
    """Dimension in a view of a drawing, made by the methods of :class:`View`.

    Parameters
    ----------
    view : View
        View in which it is drawn.
    quantity : float or Expr
        Measured quantity.
    text : str
        Pattern of the text, with ``{}`` for the number and names of symbols in angle brackets, such as ``<depth>``.
    digits : int
        Decimals of the text.
    model : Model
        Model of the measured part.
    angle : bool
        The quantity is an angle.
    tol : float, tuple or str, optional
        Tolerance, see :meth:`View.linear`.
    boxed : bool
        Theoretically exact dimension, in a frame.
    reference : bool
        For information only, in brackets.
    kind : str
        ``"length"`` or ``"edge"``, for the general tolerance.

    Attributes
    ----------
    value : float
        Measured on the model, not rounded: a length in the unit of the model, or an angle in radians.
    text : str
        What is written in the drawing.
    values : dict
        For callouts with several numbers, all of them by name as expressions.

    See Also
    --------
    View.linear, View.radius, View.diameter, View.angle, View.hole
    """

    def __init__(self, view, quantity, text, digits, model, angle=False, tol=None, boxed=False, reference=False, kind="length"):
        self.view, self.value, self._e, self._model, self._angle, self._kind = view, _val(quantity), quantity, model, angle, kind
        if "{}" not in text:
            raise ValueError(f"text {text!r}: write {{}} where the measured number goes, so that the drawing agrees with the model")
        if boxed + reference + (tol is not None) > 1:
            raise ValueError("a dimension with a tolerance is neither theoretically exact nor for reference")
        digits = view.drawing.digits if digits is None else digits
        n = _number(self.value, digits, angle)
        self._digits, self._tol, self._boxed, self._reference, self.values, self._below = digits, tol, boxed, reference, {}, []
        self._deviations = self._tolerance(tol)
        a, b = text.split("{}", 1)
        if reference:
            a, b = "(" + a, b.replace("{}", n) + ")"
        self._pattern = a, b.replace("{}", n)
        self._tokens = self._with(n)
        self.text = _said(self._tokens)
        _check_text(self.text)
        view.dimensions.append(self)

    def __repr__(self):
        return f"<Dimension {self.text!r}, value {self.value:.9g}>"

    def _tolerance(self, tol):
        """(upper, lower) in the unit of the model, or radians."""
        if tol is None:
            return None
        if isinstance(tol, str):
            if self._angle:
                raise ValueError(f"tolerance {tol!r}: an angle has no fit")
            zone = "CD|EF|FG|JS|Z[ABC]|[A-HJKMNPR-VX-Z]"                                 # I, L, O, Q and W are not used
            if not re.fullmatch(f"({zone}|{zone.lower()})\\d{{1,2}}", tol):
                raise ValueError(f"tolerance {tol!r}: give a number, a pair (upper, lower) or a fit such as 'H7'")
            try:
                return tuple(x / self.view.drawing.unit for x in fit(self.value * self.view.drawing.unit, tol))
            except ValueError:
                return None                                                              # written, but without limits
        up, lo = (_val(tol[0]), _val(tol[1])) if isinstance(tol, (tuple, list)) else (_val(tol), -_val(tol))
        if not up >= lo or up == lo:
            raise ValueError(f"tolerance {tol!r}: the upper deviation must be larger than the lower one")
        return (math.radians(up), math.radians(lo)) if self._angle else (up, lo)

    def _with(self, n):
        """Text around a number."""
        a, b = self._pattern
        tol = self._tol
        if tol is None:
            mid = []
        elif isinstance(tol, str):
            mid = [" " + tol]
        else:
            sign = lambda x: "0" if x == 0 else f"{x:+.6g}"
            up, lo = (_val(tol[0]), _val(tol[1])) if isinstance(tol, (tuple, list)) else (_val(tol), -_val(tol))
            unit = "\xb0" if self._angle else ""
            mid = [f" \xb1{up:.6g}{unit}"] if up == -lo else [("stack", sign(up) + unit, sign(lo) + unit)]
        r = []
        for q in _tokens(a) + [n] + mid + _tokens(b):                                    # neighbouring strings as one text
            if isinstance(q, str) and r and isinstance(r[-1], str):
                r[-1] += q
            else:
                r.append(q)
        return r

    @property
    def gradient(self):
        """Derivatives of the value with respect to the parameters.

        Returns
        -------
        (n_parameters,) numpy.ndarray
            Derivatives in the order of `model.names`.
        """
        return _core.expr_rates(self._model._m, [self._e if isinstance(self._e, Expr) else Expr(self._e)])[1][0]

    @property
    def limits(self):
        """Smallest and largest value that the drawing allows.

        Returns
        -------
        tuple of float or None
            In the unit of `value`. From the own tolerance, or from the general tolerance of the drawing. None if there is neither, for exact and
            reference dimensions, for fits that are not in the table of :func:`structcad.tolerance.fit`, and for angles without an own tolerance.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(L=40.0)
        >>> v = sc.Drawing(m.box(m["L"], 20, 10), general="m").view("front")
        >>> x = v.linear((0, 0, 0), (m["L"], 0, 0), tol=(0.1, -0.2))
        >>> x.limits, v.linear((0, 0, 0), (0, 0, 10)).limits
        ((39.8, 40.1), (9.8, 10.2))
        """
        d, general_ = self._deviations, self.view.drawing.general
        if d is None and general_ and self._tol is None and not (self._boxed or self._reference or self._angle):
            t = general(self.value * self.view.drawing.unit, general_, self._kind)
            d = None if t is None else (t / self.view.drawing.unit, -t / self.view.drawing.unit)
        return None if d is None else (self.value + d[1], self.value + d[0])

    # -- drawing
    def _label(self, p, turn, anchor):
        """Text on the base line p."""
        out = _rich(self._tokens, p, TEXT, turn, anchor)
        if self._boxed:
            u, v = np.array([math.cos(turn), math.sin(turn)]), np.array([-math.sin(turn), math.cos(turn)])
            w = _long(self._tokens)
            a = p - u * w * dict(start=0, middle=0.5, end=1)[anchor]
            q = [a - 1 * u - 0.6 * v, a + (w + 1) * u - 0.6 * v, a + (w + 1) * u + (TEXT + 0.8) * v, a - 1 * u + (TEXT + 0.8) * v]
            out += [("DIMENSION", "line", q[i], q[(i + 1) % 4]) for i in range(4)]
        return out

    def _group(self, S, prims, kind, at, measured, **more):
        """The primitives with what a program needs to measure the dimension itself."""
        same = abs(measured - self.value * (1 if self._angle else S)) <= 1e-6 * max(abs(measured), 1e-9)
        a, b = self._pattern
        if kind in ("diameter", "radius") and same:                                      # the sign is part of what is measured
            sign = "\xd8" if kind == "diameter" else "R"
            if not a.endswith(sign):
                same = False
            else:
                a = a[:-1]
        text = _said(_tokens(a)) + "<>" + _said(self._with("\0"))[len(_said(_tokens(self._pattern[0]))) + 1:] if same else self.text
        return [("DIMENSION", "group", prims, dict(kind=kind, at=[np.asarray(p, float) for p in at], factor=float(f"{1 / S:.12g}"), text=text, **more))]


def _number(x, digits, angle=False):
    n = _written(math.degrees(x) if angle else x, digits)
    if float(n) == 0 and x:
        raise ValueError(f"the dimension {x:.6g} would be written as 0: give more `digits`")
    if abs(float(n) - (math.degrees(x) if angle else x)) > 0.01 * abs(math.degrees(x) if angle else x):
        _warn(f"the dimension {math.degrees(x) if angle else x:.6g} is written as {n}, more than 1 % away: give more `digits`")
    return n + ("\xb0" if angle else "")


class _Linear(Dimension):
    """P, Q: ends in the drawing plane; u: along the dimension line; n: from the part to it."""

    def __init__(self, view, P, Q, along, offset, *a, row=None, **kw):
        super().__init__(view, *a, **kw)
        lo, hi = view._box()
        self.P, self.Q, self.along, self.offset, self.row = P, Q, along, offset, row
        if along is None:
            u = (Q - P) / np.linalg.norm(Q - P)
            n = np.array([-u[1], u[0]])
            if n @ ((P + Q) / 2 - (lo + hi) / 2) < 0:                                    # away from the part
                n = -n
        else:
            u = np.array([1.0, 0]) if along == "x" else np.array([0, 1.0])
            n = np.array([0, -1.0]) if along == "x" else np.array([-1.0, 0])
            if offset is not None and offset < 0:
                n = -n
        self.u, self.n = u, n

    def _set(self, S):
        """Places on paper: along the line, and the heights where the extension lines begin."""
        p, q = self.view._at(S, self.P, True), self.view._at(S, self.Q, True)
        if (q - p) @ self.u < 0:
            p, q = q, p
        self.p, self.q, self.a, self.b, self.w = p, q, p @ self.u, q @ self.u, _long(self._tokens) + 2 * self._boxed
        lo, hi = self.view._box()
        lo, hi = self.view._at(S, lo), self.view._at(S, hi)
        level = max(abs(self.u)) > 1 - 1e-9
        self.edge = max(lo @ self.n, hi @ self.n) if self.along or level and self.offset is None else max(p @ self.n, q @ self.n)
        self.fits = self.b - self.a >= self.w + 1
        self.y = None if self.offset is None else self.edge + (abs(self.offset) if self.along else self.offset)
        self.span = (self.a, self.b) if self.fits else (self.a, self.b + 7 + self.w)

    def _lines(self, dots):
        u, n, y = self.u, self.n, self.y
        out = [("DIMENSION", "line", u * c + n * (y0 + (1 if y > y0 else -1)), u * c + n * (y + (2 if y > y0 else -2))) for c, y0 in ((self.a, self.p @ n), (self.b, self.q @ n)) if abs(y - y0) > 1]
        A, B = u * self.a + n * y, u * self.b + n * y
        self.A, self.B = A, B
        if self.b - self.a >= 8 or self.fits:
            return out + [("DIMENSION", "line", A, B), _arrow(A, -u), _arrow(B, u)]
        if dots:                                                                         # no room for arrows between the neighbours
            return out + [("DIMENSION", "line", A, B), _dot_at(A), _dot_at(B)]
        return out + [("DIMENSION", "line", A - 6 * u, B + 6 * u), _arrow(A, u), _arrow(B, -u)]

    def _write(self, field, inner):
        """The text at the best place. inner: other dimensions stand next to this one on the same line."""
        u = self.u
        up = np.array([-u[1], u[0]]) if (u[0], u[1]) > (1e-9, 0) or abs(u[0]) <= 1e-9 and u[1] > 0 else np.array([u[1], -u[0]])
        turn = math.atan2(-up[0], up[1])
        A, B, w = self.A, self.B, self.w
        mid, room = (A + B) / 2, (self.b - self.a - w) / 2 - 1
        tries = []
        if self.fits:
            tries += [(mid + s * u, 0) for s in [0.0] + [k * f * room for f in (0.35, 0.7, 1.0) for k in (1, -1)]]
        else:
            tries += [(B + (7 + w / 2) * u, 0), (A - (7 + w / 2) * u, 0)][: 0 if inner else 2]
            tries += [(mid + s * u, k) for k in (1, 2, 3) for s in (0.0, w / 2 - 1, 1 - w / 2)]
        best = None
        for i, (m, k) in enumerate(tries):
            p = m + (0.8 + 4.7 * k) * up
            out = self._label(p, turn, "middle")
            if k:                                                                        # a short line from the dimension to a text above it
                out.append(("DIMENSION", "line", mid, p - 0.5 * up if abs((m - mid) @ u) < 1e-9 else mid + (0.8 + 4.7 * k) * up))
            c = field.cost(out) + 0.5 * i
            if best is None or c < best[0]:
                best = c, out, p, c - 0.5 * i
            if best[0] <= 0.5 * i:
                break
        return best[1], best[2] + TEXT / 2 * up, best[3]


class _Radial(Dimension):
    """Radius (k = 1) or diameter (k = 2) of a circle seen as such."""

    def __init__(self, view, C, R, k, angles, *a, at=None, **kw):
        super().__init__(view, *a, **kw)
        self.C, self.R, self.k, self.angles, self.at = C, R, k, angles, at

    def _draw(self, S, field, box):
        C, R = self.view._at(S, self.C), S * self.R
        block = _text_block([self._tokens], [b for b in self._below])
        if self._boxed:
            block = _boxed(self._tokens, block)
        prims, low, cost = _leader(field, lambda a: (C + R * np.array([math.cos(a), math.sin(a)]), None), block, self.angles, box, at=self.at)
        tip = prims[1][2]
        u = (tip - C) / R
        if self.k == 1:
            prims.append(("DIMENSION", "line", C, tip))
        self.foot = low
        at = [C, tip] if self.k == 1 else [tip, C - R * u]
        return self._group(S, prims, "radius" if self.k == 1 else "diameter", at + [low + [block.w / 2, block.h - TEXT / 2]], self.k * R), cost


def _boxed(tokens, block):
    make = block.make

    def framed(p):
        w, y = _long(tokens) + 2, p[1] + block.h - TEXT
        q = [np.array(z) for z in ((p[0], y - 0.6), (p[0] + w, y - 0.6), (p[0] + w, y + TEXT + 0.8), (p[0], y + TEXT + 0.8))]
        return make(p) + [("DIMENSION", "line", q[i], q[(i + 1) % 4]) for i in range(4)]
    return _Block(block.w, block.h, framed, True, block.base)


class _Callout(Dimension):
    """Several lines of text at the end of a leader. target: function of S and an angle that gives a place on paper."""

    def __init__(self, view, target, angles, lines, *a, at=None, arrow="arrow", **kw):
        super().__init__(view, *a, **kw)
        self.target, self.angles, self.lines, self.at, self.arrow = target, angles, [_tokens(t) for t in lines], at, arrow
        self.text = "; ".join([self.text] + [_said(t) for t in self.lines])
        _check_text(self.text)

    def _draw(self, S, field, box):
        block = _text_block([self._tokens] + self.lines, self._below)
        prims, low, cost = _leader(field, lambda a: (self.target(S, a), None), block, self.angles, box, at=self.at, arrow=self.arrow)
        return prims, cost


class _Angular(Dimension):
    """X: vertex, a0 and a1: directions, near: the ends of the edges, radius of the arc in mm or None."""

    def __init__(self, view, X, a0, a1, near, radius, *a, **kw):
        super().__init__(view, *a, angle=True, **kw)
        self.X, self.a0, self.a1, self.near, self.radius = X, a0, a1, near, radius

    def _draw(self, S, field, box):
        best = None
        for i, r in enumerate([self.radius] if self.radius else [15.0, 22.0, 30.0, 38.0, 50.0, 11.0]):
            prims, at = self._arc(S, r)
            c = field.cost(prims) + i
            if best is None or c < best[0]:
                best = c, prims, at, c - i
            if best[0] <= i:
                break
        return self._group(S, best[1], "angle", best[2], self.a1 - self.a0), best[3]

    def _arc(self, S, radius):
        X, a0, a1 = self.view._at(S, self.X), self.a0, self.a1
        at = lambda f, r=radius: X + r * np.array([math.cos(f), math.sin(f)])
        out, w = [("DIMENSION", "arc", X, radius, a0, a1)], _long(self._tokens)
        for f, ends, turn in ((a0, self.near[0], 1), (a1, self.near[1], -1)):
            h = turn * min(3 / radius, (a1 - a0) / 2)                                    # the arrow follows the chord of its length
            out.append(_arrow(at(f), at(f) - at(f + h)))
            low, far = sorted((self.view._at(S, e) - X) @ (math.cos(f), math.sin(f)) for e in ends)
            if far < radius + 2:                                                         # the edge ends before the arc
                out.append(("DIMENSION", "line", at(f, max(far, 0) + 1), at(f, radius + 2)))
            elif low > radius:                                                           # or begins behind it
                out.append(("DIMENSION", "line", at(f, low - 1), at(f, radius - 2)))
        f = (a0 + a1) / 2
        p = at(f, radius + 1.5 + abs(math.cos(f)) * w / 2 + abs(math.sin(f)) * TEXT / 2)
        return out + self._label(p - np.array([0, TEXT / 2]), 0.0, "middle"), [at(a0), at(a1), X, at(f), p]


class _Ordinate(Dimension):
    """Coordinate of a point from an origin; the text stands at the end of a line that leaves the part along n."""

    def __init__(self, view, O, P, along, side, *a, **kw):
        super().__init__(view, *a, **kw)
        self.O, self.P, self.along = O, P, along
        self.u = np.array([1.0, 0]) if along == "x" else np.array([0, 1.0])
        self.n = side * (np.array([0, 1.0]) if along == "x" else np.array([1.0, 0]))

    def _draw_at(self, S, c, edge):
        """c: place along u, moved away from the neighbours; edge: of the view, along n."""
        p, u, n = self.view._at(S, self.P), self.u, self.n
        a = p @ u
        q = [p + n * 1.0 if edge - p @ n > 1 else p, u * a + n * (edge + 3), u * c + n * (edge + 7), u * c + n * (edge + 10)]
        out = [("DIMENSION", "line", x, y) for x, y in zip(q, q[1:])]
        turn = math.pi / 2 if self.along == "x" else 0.0
        up = np.array([-math.sin(turn), math.cos(turn)])
        ahead = n @ [math.cos(turn), math.sin(turn)] > 0
        out += self._label(q[-1] + n * 1.0 - up * TEXT / 2, turn, "start" if ahead else "end")
        end = q[-1] + n * (1 + _long(self._tokens) / 2)
        return self._group(S, out, "ordinate", [self.view._at(S, self.O), p, q[-1], end], abs((p - self.view._at(S, self.O)) @ u), x=self.along == "x")


class Annotation:
    """Tolerance frame, datum, symbol or note in a view, made by the methods of :class:`View`.

    Parameters
    ----------
    view : View
        View in which it is drawn.
    text : str
        What it says, as plain text.
    target : callable
        Function of the scale and an angle that gives the place on paper to which it points.
    angles : list of float
        Directions of the leader, the wanted one first.
    block : object
        What is drawn at the end of the leader.
    at : tuple of float, optional
        Place of the end of the leader in mm from the point to which it points. Default: a free place near by.
    arrow : {"arrow", "dot", "datum"}
        End of the leader at the part.
    join : {"center"}, optional
        The leader ends at the middle of the block, as for a letter in a frame.

    Attributes
    ----------
    text : str
        What it says, as plain text.

    See Also
    --------
    View.geometric, View.datum, View.finish, View.weld, View.note, View.balloon
    """

    def __init__(self, view, text, target, angles, block, at=None, arrow="arrow", join=None):
        self.view, self.text, self._target, self._angles, self._block, self.at, self._arrow, self._join = view, text, target, angles, block, at, arrow, join
        _check_text(text)
        view.annotations.append(self)

    def __repr__(self):
        return f"<Annotation {self.text!r}>"

    def _draw(self, S, field, box):
        prims, _, cost = _leader(field, lambda a: (self._target(S, a), None), self._block, self._angles, box, at=self.at, arrow=self._arrow, join=self._join)
        return prims, cost


def _check_text(t):
    try:
        t.encode("cp1252")
    except UnicodeEncodeError as e:
        raise ValueError(f"text {t!r}: the character {t[e.start]!r} is not in the character set of the files (cp1252)") from None


_NEED = dict(straightness=0, flatness=0, roundness=0, cylindricity=0, line_profile=1, surface_profile=1, parallelism=2, perpendicularity=2, angularity=2, position=1, concentricity=2, symmetry=2,
             circular_runout=2, total_runout=2)                    # datums: 0 none, 1 possible, 2 necessary
_WITH_DIAMETER = {"straightness", "parallelism", "perpendicularity", "angularity", "position", "concentricity"}
# strokes of weld symbols on a horizontal line, 4 mm high: width, lines or arcs
WELDS = dict(fillet=(4.0, _poly((0, 0), (0, 1), (1, 0))), square=(2.0, _poly((0.25, 0), (0.25, 1)), _poly((0.75, 0), (0.75, 1))), v=(4.0, _poly((0, 1), (0.5, 0), (1, 1))),
             bevel=(3.0, _poly((0.1, 0), (0.1, 1)), _poly((0.1, 0), (1, 1))), y=(4.0, _poly((0, 1), (0.5, 0.45), (1, 1)), _poly((0.5, 0), (0.5, 0.45))),
             half_y=(3.0, _poly((0.1, 0), (0.1, 1)), _poly((0.1, 0.45), (1, 1))), u=(4.0, _ring(0.5, 0.75, 0.35, math.pi, 2 * math.pi), _poly((0.5, 0), (0.5, 0.4)), _poly((0.15, 0.75), (0.15, 1)), _poly((0.85, 0.75), (0.85, 1))),
             j=(3.0, _poly((0.1, 0), (0.1, 1)), _ring(0.1, 1.0, 0.6, -math.pi / 2, 0)), plug=(4.0, _poly((0, 0), (0, 0.6), (1, 0.6), (1, 0))), spot=(4.0, _ring(0.5, 0.5, 0.5)))


def _punched(s):
    """Round holes of a sheet: ``(edges, axis, diameter)``, the diameter rounded to compare it."""
    size, count, found = float(np.linalg.norm(np.subtract(*s.bbox))), {}, []
    for f in s.faces:
        for e in f.edges:
            count.setdefault(e.index, []).append(e)
    for e in (q[0] for q in count.values() if len(q) == 1 and q[0].type == "circle"):
        c, r, n = circle(e)
        c, r, n = np.array([_val(x) for x in c]), _val(r), np.array([_val(x) for x in n])
        n = n / np.linalg.norm(n)
        for g in found:
            if np.linalg.norm(g[1] - c) < 1e-7 * size and abs(g[2] - r) < 1e-7 * size and abs(abs(g[3] @ n) - 1) < 1e-9:
                g[0].append(e)
                break
        else:
            found.append(([e], c, r, n))
    # a tube, or a collar around a hole, has the same circle at both ends: one hole
    wall, kept, seen = {}, [], set()
    for f in s.faces if found else ():
        if f.type == "cylinder":
            for e in f.edges:
                wall.setdefault(e.index, set()).add(f.index)
    for g in found:
        own = set().union(*(wall.get(e.index, ()) for e in g[0]))
        if not own & seen:
            kept.append(g)
        seen |= own
    found = kept
    # a full circle, and the material begins at it: the rim of a round disk has material in the middle
    return [(E, n, float(f"{2 * r:.9g}")) for E, c, r, n in found
            if abs(sum(e.length for e in E) - 2 * math.pi * r) < 1e-6 * r and s.distance(s.model.point(tuple(c))).value > r * (1 - 1e-6)]


class View:
    """One view on a sheet, made by :class:`Drawing`.

    Parameters
    ----------
    drawing : Drawing
        Drawing that owns the view.
    name : str
        "front", "top" .. or the letter of a section, detail or auxiliary view.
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
    annotations : list of Annotation
        Tolerance frames, datums, symbols and notes of the view.

    See Also
    --------
    Drawing.view, Drawing.section, Drawing.detail, Drawing.auxiliary

    Notes
    -----
    *Places of texts.* Dimensions along x or y stand in rows beside the view: the shortest next to the part, and each in the first row where it does not lie over a shorter one. Two dimensions share a
    row if they do not overlap. Texts move along their line if another line would cross them. Leaders try directions and lengths and take the one that costs least: covering a text or a visible line is expensive, length is cheap.
    If no free place exists a warning names the text; an `offset` or `at` then places it by hand.
    """

    def __init__(self, drawing, name, projection, cell, title=""):
        self.drawing, self.name, self.projection, self.cell, self.title = drawing, name, projection, cell, title
        self.dimensions, self.annotations, self._cut, self._marks, self._lines, self._inner, self._sheet, self._touched = [], [], [], [], [], [], drawing._sheets, {}
        self._parent, self._region, self._enlarged, self._whole, self._letters = None, None, None, projection.parts, []

    def __repr__(self):
        return f"<View {self.name}: {len(self.projection.curves)} curves, {len(self.dimensions)} dimensions>"

    # -- what is measured: points of the parts, as expressions, in the frame of the view
    def _place(self, a):
        """Entity and the part to which it belongs."""
        parts = self._whole
        if isinstance(a, tuple) and len(a) == 2:
            k = [i for i, p in enumerate(parts) if a[0] in (i, p[1])]
            if len(k) != 1:
                raise ValueError(f"part {a[0]!r}: {'no' if not k else 'more than one'} part of the drawing has this name; the numbers go from 0 to {len(parts) - 1}")
            return a[1], parts[k[0]]
        m = a.shape.model if isinstance(a, Hole) else a.model if isinstance(a, (Vertex, Edge, Face)) else None
        if m is not None:
            k = [p for p in parts if p[0].model is m]
            if not k:
                raise ValueError(f"{a!r} belongs to another model than the drawn parts")
            if len(k) > 1:
                raise ValueError("this model has several parts in the drawing: give (part name or number, entity)")
            return a, k[0]
        if isinstance(a, str):
            raise TypeError(f"a vertex, a circular edge, a hole or three coordinates are needed, not the tag {a!r}: a dimension goes from point to point")
        return a, (parts[0][0], "", np.eye(4))

    def _moved(self, x, part):
        M = part[2]
        if np.array_equal(M, np.eye(4)):
            return tuple(x)
        return tuple(sum((x[j] * float(M[i, j]) for j in range(3)), float(M[i, 3])) for i in range(3))

    def _point(self, a):
        e, part = self._place(a)
        if isinstance(e, Edge) and e.type != "line":                                     # the centre of a circle
            return self._circle(a)[1], part[0].model
        if isinstance(e, (Edge, Face)):
            raise ValueError(f"{type(e).__name__}: a dimension goes from point to point; give vertices, circular edges, holes or coordinates")
        if isinstance(e, Hole):
            e = e._entry
        return self._moved(e.expr if isinstance(e, Vertex) else e, part), part[0].model

    def _flat_point(self, x):
        X, Y, W = self.projection._axes()
        d = _vsub(x, self.projection._o)
        return _dot(d, X), _dot(d, Y), _dot(d, W)

    def _parallel(self):
        if self.projection._f is not None:
            raise ValueError(f"view {self.name}: lengths cannot be measured in a perspective view")

    def _inside(self, *points):
        """Refuse what a detail view does not show."""
        if self._region is not None:
            for p in points:
                if self._region.side(p) < 0:
                    raise ValueError(f"view {self.name}: the point ({p[0]:.6g}, {p[1]:.6g}) of the view lies outside the detail")

    # -- places on paper
    def _scale(self, s):
        """Millimetres on paper for a unit of the model, if it is s for the sheet."""
        if self._enlarged is None:
            return s
        if self._enlarged > 0:
            return self._enlarged * self.drawing.unit
        real = s / self.drawing.unit                                                     # the next scale of at least twice the size
        return min(x for x in SCALES if x >= 2 * real * (1 - 1e-9)) * self.drawing.unit

    def _box(self):
        if self._region is not None:
            return self._region.c - self._region.r, self._region.c + self._region.r
        return self.projection.bbox

    def _gaps(self):
        """For both directions of the view what :meth:`Drawing.shorten` leaves out: (from, to, gap in mm)."""
        out = [[], []]
        if self.projection._f is None and self._region is None:
            o, x, y, _ = self.projection.frame
            for axis, a, b, gap in self.drawing._short:
                for k, d in enumerate((x, y)):
                    if abs(d[axis]) > 1 - 1e-9:
                        out[k].append((*sorted(d[axis] * (_val(c) - o[axis]) for c in (a, b)), gap))
                out = [sorted(q) for q in out]
        return out

    def _at(self, S, p, strict=False):
        """Place on paper of a point of the drawing plane."""
        r = S * np.asarray(p, float)
        for k, gaps in enumerate(self._gaps() if self.drawing._short else ()):
            for a, b, gap in gaps:
                if p[k] >= b - 1e-12:
                    r[k] -= S * (b - a) - gap
                elif p[k] > a + 1e-12:
                    if strict:
                        raise ValueError(f"view {self.name}: a dimension begins in the part of the drawing that shorten() leaves out")
                    r[k] -= (p[k] - a) * (S - gap / (b - a))
        return r

    # -- dimensions
    def linear(self, a, b=None, along=None, offset=None, text="{}", digits=None, tol=None, boxed=False, reference=False):
        """Distance between two points.

        Parameters
        ----------
        a : Vertex, Edge, Hole or tuple of 3 numbers or Expr
            First point; a straight edge stands for its two ends, a circular one or a hole for its centre. In an assembly ``(part, entity)`` with the name or number of the part.
        b : Vertex, Edge, Hole or tuple, optional
            Second point; not used with a straight edge.
        along : {None, "x", "y"}
            Measure the horizontal or vertical distance in the view. Default: the distance of the points in the view.
        offset : float, optional
            Distance in mm of the dimension line from the box around the view, or from the points if `along` is None; negative on the other side
            (above, right). Default: the first free row beside the view, or beside the points for an inclined dimension.
        text : str, default "{}"
            Pattern, for example ``"4x {}"``.
        digits : int, optional
            Decimals. Default: those of the drawing.
        tol : float, tuple or str, optional
            Tolerance: ``0.1`` for equal deviations, ``(upper, lower)`` with their signs, or a fit such as ``"H7"``; in the unit of the model.
        boxed : bool, default False
            Theoretically exact dimension, in a frame, for example the place of a hole with a position tolerance.
        reference : bool, default False
            For information only, in brackets.

        Returns
        -------
        Dimension
            With the unrounded value and its derivatives.

        Raises
        ------
        ValueError
            If the distance is zero in this view, if it is not seen in its true length, or in a perspective view; if the tolerance is not one.

        See Also
        --------
        chain, baseline, ordinate, radius, diameter, angle

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(L=40.0)
        >>> d = sc.Drawing(m.box(m["L"], 20, 10))
        >>> w = d.view("front").linear((0, 0, 0), (m["L"], 0, 0), tol=0.1)
        >>> w.text, w.gradient.tolist()
        ('40 \xb10.1', [1.0])
        """
        return self._distance(a, b, along, offset, text, digits, tol, boxed, reference)

    def _distance(self, a, b, along, offset, text, digits, tol=None, boxed=False, reference=False, row=None):
        self._parallel()
        e, part = self._place(a)
        if isinstance(e, Edge) and (b is None or e.type == "line"):
            if e.type != "line":
                raise ValueError(f"edge {e.index} is not straight: use radius() or diameter(), or give two points")
            p, q = (self._moved(v.expr, part) for v in e.vertices)
            model, whole = part[0].model, True
        elif b is None:
            raise ValueError("a dimension needs two points or a straight edge")
        else:
            (p, model), (q, _), whole = self._point(a), self._point(b), False
        p, q = self._flat_point(p), self._flat_point(q)
        d = _vsub(q, p)
        v = [_val(c) for c in d]
        size = self.projection._d.size
        if along is None:
            standard = sum(abs(c) > 1e-9 for c in self.projection.frame[3]) == 1 or self._cut
            if abs(v[2]) > 1e-9 * size and (whole or not standard):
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
        self._inside(P, Q)
        return _Linear(self, P, Q, along, offset, value, text, digits, model, tol=tol, boxed=boxed, reference=reference, row=row)

    def chain(self, points, along="x", offset=None, tol=None, digits=None, boxed=False):
        """Dimensions from each point to the next, in one row.

        Parameters
        ----------
        points : list
            Three or more points as for :meth:`linear`, in any order.
        along : {"x", "y"}
            Direction in the view.
        offset : float, optional
            Distance in mm of the row from the box around the view, see :meth:`linear`.
        tol : float, tuple or str, optional
            Tolerance of each dimension.
        digits : int, optional
            Decimals.
        boxed : bool, default False
            Theoretically exact dimensions.

        Returns
        -------
        list of Dimension
            From left to right or upwards. Points at the same place count once.

        Raises
        ------
        ValueError
            If the points lie at less than two places, or for the reasons of :meth:`linear`.

        See Also
        --------
        baseline, ordinate

        Notes
        -----
        The tolerances of a chain add up from one end to the other. Where only distances from one face matter, :meth:`baseline` or :meth:`ordinate` is the right way.
        """
        points, row = self._sorted(points, along), []
        return [self._distance(a, b, along, offset, "{}", digits, tol, boxed, row=row) for a, b in zip(points, points[1:])]

    def baseline(self, points, along="x", offset=None, tol=None, digits=None, boxed=False):
        """Dimensions from one point to all others, each in its own row.

        Parameters
        ----------
        points : list
            Points as for :meth:`linear`; the first one is the base.
        along : {"x", "y"}
            Direction in the view.
        offset : float, optional
            Distance in mm of the first row from the box around the view; the others follow further out.
        tol : float, tuple or str, optional
            Tolerance of each dimension.
        digits : int, optional
            Decimals.
        boxed : bool, default False
            Theoretically exact dimensions.

        Returns
        -------
        list of Dimension
            The shortest first.

        Raises
        ------
        ValueError
            If there are less than two points, or for the reasons of :meth:`linear`.

        See Also
        --------
        chain, ordinate
        """
        points = list(points)
        if len(points) < 2:
            raise ValueError("baseline() needs a base and at least one more point")
        k = "xy".index(along) if along in ("x", "y") else 0
        x = [_val(self._flat_point(self._point(p)[0])[k]) for p in points]
        order = sorted(range(1, len(points)), key=lambda i: abs(x[i] - x[0]))
        step = 0 if offset is None else math.copysign(ROW, offset)
        return [self._distance(points[0], points[i], along, None if offset is None else offset + j * step, "{}", digits, tol, boxed) for j, i in enumerate(order)]

    def _sorted(self, points, along):
        if along not in ("x", "y"):
            raise ValueError(f"along={along!r}: use 'x' or 'y'")
        x = [(_val(self._flat_point(self._point(p)[0])["xy".index(along)]), i) for i, p in enumerate(points)]
        out, last = [], -math.inf
        for v, i in sorted(x):
            if v - last > 1e-9 * self.projection._d.size:
                out.append(points[i])
                last = v
        if len(out) < 2:
            raise ValueError(f"view {self.name}: the points have no distance along {along}")
        return out

    def ordinate(self, origin, points, along="x", side=None, tol=None, digits=None):
        """Coordinates of points from an origin, each at the end of a line.

        Parameters
        ----------
        origin : Vertex, Edge, Hole or tuple
            Point with the coordinate 0, see :meth:`linear`; it gets a line too.
        points : list
            Points as for :meth:`linear`.
        along : {"x", "y"}
            Which coordinate.
        side : {"above", "below", "left", "right"}, optional
            Side of the view. Default: above for x, right for y.
        tol : float, tuple or str, optional
            Tolerance of each dimension.
        digits : int, optional
            Decimals.

        Returns
        -------
        list of Dimension
            One for each different coordinate, in increasing order. The values are distances, without a sign.

        Raises
        ------
        ValueError
            If the side does not fit the direction, or for the reasons of :meth:`linear`.

        See Also
        --------
        chain, baseline

        Notes
        -----
        Texts that would touch are moved apart, and their lines get a bend. This is the densest way for many holes: every hole takes one text height.
        """
        self._parallel()
        sides = dict(x=dict(above=1, below=-1), y=dict(right=1, left=-1))
        if along not in sides or side is not None and side not in sides[along]:
            raise ValueError(f"along={along!r}, side={side!r}: use 'x' with 'above' or 'below', or 'y' with 'right' or 'left'")
        k, s = "xy".index(along), sides[along][side] if side else 1
        o, model = self._point(origin)
        o = self._flat_point(o)
        O = np.array([_val(c) for c in o[:2]])
        out, base = [], False
        for p in self._sorted([origin, *points], along):
            x, _ = self._point(p)
            q = self._flat_point(x)
            P = np.array([_val(c) for c in q[:2]])
            self._inside(P)
            v = q[k] - o[k]
            if abs(_val(v)) <= 1e-9 * self.projection._d.size:
                if not base:
                    base = True
                    self._lines.append(("zero", P, k, s))
                continue
            out.append(_Ordinate(self, O, P, along, s, -v if _val(v) < 0 else v, "{}", digits, model, tol=tol))
        return out

    def _circle(self, a):
        """Centre, radius and normal of a circular edge as expressions, from three of its points."""
        self._parallel()
        e, part = self._place(a)
        if isinstance(e, Face):
            raise ValueError(f"face {e.index}: give one of its circular edges")
        if not isinstance(e, Edge):
            raise ValueError("radius and diameter need a circular edge")
        c, r, n = circle(e)
        N = np.array([_val(z) for z in n]) / math.sqrt(_val(_dot(n, n)))
        c, t = self._moved(c, part), part[2][:3, :3]
        return e, c, r, t @ N, [t @ np.array(e.point_at(f)) + part[2][:3, 3] for f in (0.5, 0.3, 0.7, 0.15, 0.85)], part[0].model

    def radius(self, edge, angle=None, text="R{}", digits=None, tol=None, at=None):
        """Radius of a circular edge.

        Parameters
        ----------
        edge : Edge or tuple
            Edge that is a circle, seen at right angles to its plane. In an assembly ``(part, edge)``.
        angle : float, optional
            Direction in the view, in radians from the horizontal, in which the arrow touches the circle. Default: the best place on the edge, beginning with its middle.
        text : str, default "R{}"
            Pattern.
        digits : int, optional
            Decimals. Default: those of the drawing.
        tol : float, tuple or str, optional
            Tolerance, see :meth:`linear`.
        at : tuple of float, optional
            Place of the end of the leader in mm from the point that it touches.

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
        return self._round(edge, angle, text, digits, 1, tol=tol, at=at)

    def diameter(self, edge, angle=None, offset=None, text="\xd8{}", digits=None, tol=None, at=None):
        """Diameter of a circular edge.

        Parameters
        ----------
        edge : Edge or tuple
            Edge that is a circle. Seen as a circle it gets an arrow; seen as a line it gets a linear dimension.
        angle : float, optional
            Direction of the arrow as in :meth:`radius`.
        offset : float, optional
            As in :meth:`linear`, for a circle seen as a line.
        text : str
            Pattern. Default: the sign for the diameter and the number.
        digits : int, optional
            Decimals. Default: those of the drawing.
        tol : float, tuple or str, optional
            Tolerance, see :meth:`linear`.
        at : tuple of float, optional
            Place of the end of the leader in mm from the point that it touches.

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
        radius, hole

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=3.0)
        >>> d = sc.Drawing(m.box(40, 20, 10) - m.cylinder(m["r"], 10, origin=(20, 10, 0)))
        >>> rim = [e for e in d.shape.edges if e.type != "line"][0]
        >>> x = d.view("top").diameter(rim, tol="H7")
        >>> print(x.text, round(x.value, 9), x.gradient.round(9).tolist(), x.limits)
        \xd86 H7 6.0 [2.0] (6.0, 6.012)
        """
        return self._round(edge, angle, text, digits, 2, offset, tol, at)

    def _round(self, edge, angle, text, digits, k, offset=None, tol=None, at=None):
        e, c, r, N, X, model = self._circle(edge)
        proj = self.projection
        C, *M = proj.image([[_val(z) for z in c], *X])
        R, w = _val(r), abs(N @ proj.frame[3])
        self._inside(C if k == 2 else M[0])
        if w <= 1e-9 and k == 2:
            u = np.array([N @ proj.frame[2], -(N @ proj.frame[1])])
            u /= np.linalg.norm(u)
            along = "x" if abs(u[0]) > 1 - 1e-12 else "y" if abs(u[1]) > 1 - 1e-12 else None
            return _Linear(self, C - R * u, C + R * u, along, offset, 2 * r, text, digits, model, tol=tol)
        if w < 1 - 1e-9:
            raise ValueError(f"view {self.name}: edge {e.index} is not seen as a circle")
        on = [math.atan2(*(q - C)[::-1]) for q in M]
        angles = [angle] if angle is not None else _around(math.radians(45) if k == 2 else on[0]) if k == 2 else on
        return _Radial(self, C, R, k, angles, k * r, text, digits, model, tol=tol, at=at, kind="edge" if k == 1 else "length")

    def angle(self, a, b, radius=None, text="{}", digits=None, tol=None):
        """Angle between two straight edges.

        Parameters
        ----------
        a, b : Edge or tuple
            Edges, both parallel to the drawing plane. In an assembly ``(part, edge)``.
        radius : float, optional
            Radius in mm of the arc with the arrows. Default: 15, or another one if the text would cover something.
        text : str, default "{}"
            Pattern; the number is in degrees and has the sign for them.
        digits : int, optional
            Decimals. Default: those of the drawing.
        tol : float or tuple, optional
            Tolerance in degrees, see :meth:`linear`.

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
        near = (p0, p1), (q0, q1)
        if (a1 - a0) % (2 * math.pi) > math.pi:
            a0, a1, near = a1, a0, near[::-1]
        return _Angular(self, X, a0, a0 + (a1 - a0) % (2 * math.pi), near, radius, value, text, digits, L[0][2], tol=tol)

    def hole(self, hole, count=None, thread=None, tol=None, text="{}", digits=None, at=None):
        """Callout of a round hole: number, diameter, depth, counterbore and countersink.

        Parameters
        ----------
        hole : Hole, Edge or tuple
            From :func:`structcad.features.holes`, or a circular edge of the hole. In an assembly ``(part, hole)``.
        count : int, optional
            Number of equal holes. Default: those with the same sizes and direction are counted on the model.
        thread : str, optional
            Metric thread, for example ``"M10"`` or ``"M10x1.25"``. It is written in place of the diameter. The modelled hole must have the nominal diameter or that of the drill.
            Default: the name that :meth:`structcad.api.Shape.thread` gave.
        tol : float, tuple or str, optional
            Tolerance of the diameter, see :meth:`linear`.
        text : str, default "{}"
            Pattern of the first line, around the number and the diameter.
        digits : int, optional
            Decimals.
        at : tuple of float, optional
            Place of the end of the leader in mm from the point to which it points.

        Returns
        -------
        Dimension
            With the diameter as value and all numbers in `values`.

        Raises
        ------
        ValueError
            If the edge belongs to no hole, if the hole has more steps than the callout can say, or if the thread does not fit the hole.

        See Also
        --------
        holes, structcad.features.holes

        Notes
        -----
        A hole without a depth goes through. Depth, counterbore and countersink have their usual signs, drawn as lines so that they need no special font. The depth of a blind
        hole does not contain the tip of the drill. A drill for a metric thread is about as wide as the nominal diameter less the pitch; modelled diameters from the nominal one less
        1.1 pitches to 0.85 pitches, and the nominal one itself, are accepted.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(d=9.0)
        >>> s = m.box(60, 40, 12)
        >>> for x in (12, 48):
        ...     s = s.hole(m["d"] / 2, (x, 20, 12), counterbore=(7.5, 5))
        >>> c = sc.Drawing(s).view("top").holes()[0]
        >>> c.text
        '2\xd7 \xd89; counterbore \xd815 depth 5'
        """
        self._parallel()
        h, part = self._place(hole)
        shape = part[0]
        if isinstance(h, Edge):
            i = h.index
            h = next((q for q in holes(shape) if any(e.index == i for z in q.steps for f in z.faces for e in f.edges)), None)
            if h is None:
                raise ValueError(f"edge {i} does not belong to a round hole")
        if not isinstance(h, Hole):
            raise ValueError(f"hole(): a Hole or a circular edge is needed, not {type(h).__name__}")
        if not h.plain:
            raise ValueError(f"{h!r}: a callout cannot describe it completely; dimension it in a section")
        digits = self.drawing.digits if digits is None else digits
        n = sum(q.same_as(h) for q in holes(shape)) if count is None else count
        pre, post = text.split("{}", 1) if "{}" in text else (None, None)
        if pre is None:
            raise ValueError(f"text {text!r}: write {{}} where the measured number goes, so that the drawing agrees with the model")
        num = lambda x, a=False: _number(_val(x), digits, a)
        values = dict(diameter=h.diameter)
        first = (f"{n}\xd7 " if n > 1 else "") + pre
        depth = ""
        if h.depth is not None:
            values["depth"] = h.depth
            depth = f" <depth>{num(h.depth)}"
        lines = []
        if h.counterbore:
            values["counterbore"], values["counterbore_depth"] = h.counterbore
            lines.append(f"<cbore>\xd8{num(h.counterbore[0])} <depth>{num(h.counterbore[1])}")
        if h.countersink:
            values["countersink"], values["countersink_angle"] = h.countersink
            lines.append(f"<csink>\xd8{num(h.countersink[0])} \xd7 {num(h.countersink[1], True)}")
        if thread is None:                                              # the mark of Shape.thread()
            thread = next((t[7:] for f in h.main.faces for t in f.tags if t.startswith("thread=")), None)
        else:
            _check_thread(thread, _val(h.diameter) * self.drawing.unit)
        if thread is not None:
            first, lines = first + thread + " (\xd8", [depth.strip()] * bool(depth) + lines
            depth = ")"
        else:
            first += "\xd8"
        M, proj = part[2], self.projection
        c = M[:3, :3] @ h.point + M[:3, 3]
        d = M[:3, :3] @ h.axis
        C, w = proj.image([c])[0], d @ proj.frame[3]
        self._inside(C)
        steps = [q for q in h.steps if q.widest >= max(z.widest for z in h.steps) * (1 - 1e-9)] if w < 0 else [h.main]
        R = max(q.widest for q in steps)
        if abs(w) > 1 - 1e-9:
            target, angles = (lambda S, a: self._at(S, C) + S * R * np.array([math.cos(a), math.sin(a)])), _around(math.radians(45))
        elif abs(w) < 1e-9:
            z = np.array([d @ proj.frame[1], d @ proj.frame[2]])
            target, angles = (lambda S, a: self._at(S, C)), _around(math.atan2(-z[1], -z[0]) + math.radians(30))
        else:
            raise ValueError(f"view {self.name}: the hole is seen neither along nor across its axis")
        r = _Callout(self, target, angles, lines, h.diameter, first + "{}" + post + depth, digits, shape.model, tol=tol, at=at)
        r.values, r.hole = values, h
        return r

    def holes(self, tol=None, skip=None):
        """Callouts for all round holes that are seen along their axis, one for each kind.

        Holes of a sheet without thickness, such as a blank of :meth:`structcad.api.Shape.unfold`, get their number and diameter.

        Parameters
        ----------
        tol : float, tuple or str, optional
            Tolerance of the diameters, see :meth:`linear`.
        skip : callable, str or list, optional
            Holes that get no callout, are not counted and give no warning: a rule for a :class:`structcad.features.Hole`, the tag of
            one of their faces, or a list of holes, circular edges and faces. In a sheet the rule is asked for a circular :class:`structcad.api.Edge`, and tags are those of edges.

        Returns
        -------
        list of Dimension
            One for each group of equal holes that open towards the eye. Holes that a callout cannot describe are left out with a warning.

        Raises
        ------
        ValueError
            If `skip` fits no hole.

        Warns
        -----
        UserWarning
            For holes with steps at both ends or more than one step.

        See Also
        --------
        hole

        Examples
        --------
        >>> import structcad as sc
        >>> s = sc.Model().box(60, 40, 12).hole(10, (20, 20, 12), tag="bore").hole(3, (50, 20, 12))
        >>> v = sc.Drawing(s).view("top")
        >>> [c.text for c in v.holes(skip="bore")], len(v.holes(skip=lambda h: h.diameter.value > 15))
        (['\xd86'], 1)
        """
        out, none = [], skip is not None

        def left_out(h):
            if skip is None or callable(skip):
                return skip is not None and bool(skip(h))
            faces = [f for q in h.steps for f in q.faces]
            if isinstance(skip, str):
                return any(skip in f.tags for f in faces)
            own = {(isinstance(x, Face), x.index) for f in faces for x in (f, *f.edges)}
            return any(x is h or isinstance(x, Hole) and {f.index for q in x.steps for f in q.faces} == {f.index for f in faces} or isinstance(x, (Edge, Face)) and (isinstance(x, Face), x.index) in own for x in skip)
        for i, (s, _, M) in enumerate(self._whole):
            seen, sees = [], M[:3, :3].T @ self.projection.frame[3]
            if not s._b.n_solids:
                every = [h for h in _punched(s) if abs(abs(h[1] @ sees) - 1) < 1e-9]
                keep = [h for h in every if not (skip is not None and (skip(h[0][0]) if callable(skip) else any(skip in e.tags if isinstance(skip, str) else any(isinstance(x, Edge) and x.index == e.index for x in skip) for e in h[0])))]
                none = none and len(keep) == len(every)
                for d in dict.fromkeys(h[2] for h in keep):
                    same = [h for h in keep if h[2] == d]
                    out.append(self.diameter((i, same[0][0][0]), text=("" if len(same) == 1 else f"{len(same)}\xd7 ") + "\xd8{}", tol=tol))
                continue
            every = holes(s)
            keep = [h for h in every if not left_out(h)]
            none = none and len(keep) == len(every)
            for h in keep:
                a = h.axis @ sees                                                        # -1: the hole goes away from the eye
                if abs(a) < 1 - 1e-9 or a > 0 and (not h.through or h.counterbore or h.countersink) or any(h.same_as(q) for q in seen):
                    continue
                if not h.plain:
                    _warn(f"view {self.name}: {h!r} has no callout: dimension it in a section")
                    continue
                seen.append(h)
                out.append(self.hole((i, h), tol=tol, count=None if len(keep) == len(every) else sum(q.same_as(h) for q in keep)))
        if none:
            raise ValueError(f"view {self.name}: holes(skip={skip!r}): there is no such hole")
        return out

    def thread(self, face, text="{}", tol=None, digits=None, at=None):
        """Callout of the thread on a shaft: its name and its length.

        Parameters
        ----------
        face : Face, str or tuple
            Cylinder with the mark of :meth:`structcad.api.Shape.thread`, or a tag of it. In an assembly ``(part, face)``.
        text : str, default "{}"
            Pattern around the name and the length.
        tol : float, tuple or str, optional
            Tolerance of the length, see :meth:`linear`.
        digits : int, optional
            Decimals of the length.
        at : tuple of float, optional
            Place of the end of the leader in mm from the point to which it points.

        Returns
        -------
        Dimension
            With the length of the thread as value; `values` has the diameter too.

        Raises
        ------
        ValueError
            If the face has no mark of a thread, or belongs to a hole.

        See Also
        --------
        hole : Callout of a tapped hole.

        Notes
        -----
        A view along the axis shows a marked thread, outside or inside, as three quarters of a thin circle, if it begins at the end towards
        the eye [1]_: at the bottom of the grooves, which is the minor diameter of a shaft and the major one of a hole. The thin lines along the shaft
        in a view from the side are not drawn.

        References
        ----------
        .. [1] ISO 6410-1:1993, Technical drawings - Screw threads and threaded parts - Part 1: General conventions.

        Examples
        --------
        >>> import structcad as sc
        >>> s = sc.Model().cylinder(8, 60).thread("side", "M16", 30, start=(0, 0, 60))
        >>> sc.Drawing(s).view("front").thread("thread").text
        'M16 \xd7 30'
        """
        self._parallel()
        i, f = face if isinstance(face, tuple) else (None, face)
        if isinstance(f, str):
            if i is None and len(self._whole) > 1:
                raise ValueError(f"view {self.name}: the drawing has several parts: give (part name or number, tag)")
            i = 0 if i is None else i
            f = next((q for q in self._place((i, None))[1][0].faces_with(f) if q.type == "cylinder"), None)
            if f is None:
                raise ValueError(f"view {self.name}: no cylinder has the tag {face!r}")
        face = f if i is None else (i, f)
        f, part = self._place(face)
        name = next((t[7:] for t in f.tags if t.startswith("thread=")), None) if isinstance(f, Face) else None
        if name is None:
            raise ValueError(f"view {self.name}: {f!r} has no mark of a thread; Shape.thread() makes it")
        r = next(q for q in rounds(part[0]) if f in q.faces)
        if r.hollow:
            raise ValueError(f"view {self.name}: the thread {name} is in a hole: use hole()")
        if "{}" not in text:
            raise ValueError(f"text {text!r}: write {{}} where the measured number goes, so that the drawing agrees with the model")
        r = Round(r.shape, r.kind, r._data, [q for q in r.faces if "thread=" + name in q.tags], False)      # without the rest of the shaft
        a, b = text.split("{}", 1)
        target, angles, arrow = self._touch(face)
        length = r._height(r.ends[1]) - r._height(r.ends[0])
        out = _Callout(self, target, angles, [], length, a + name + " \xd7 {}" + b, self.drawing.digits if digits is None else digits, part[0].model, tol=tol, at=at, arrow=arrow)
        out.values = dict(length=length, diameter=2 * r.radius)
        return out

    def _threads(self, S):
        """Thin circles for the marks of threads that are seen along their axis and begin at the end towards the eye."""
        proj, out = self.projection, []
        if proj._f is not None:
            return out
        x, y, w = proj.frame[1:]
        for i, (s, _, M) in zip(proj._numbers, proj.parts):
            for r in rounds(s) if s.faces_with("thread") else ():
                name = next((t[7:] for f in r.faces for t in f.tags if t.startswith("thread=")), None)
                if name is None or abs(M[:3, :3] @ r.axis @ w) < 1 - 1e-9:
                    continue
                try:
                    form, D, P = parse(name.removesuffix("-LH"))
                except ValueError:                                                       # a profile of the user's own: its depth is not in the name
                    continue
                rim = {e.index for f in r.faces if "thread" in f.tags for e in f.edges}
                R = D / 2 if r.hollow else D / 2 - FORMS[form][1] * P
                turn = {}
                for c in proj.curves:
                    if c.visible and c.part == i and c.kind != "seam" and c.ellipse and isinstance(c.entity, Edge) and c.entity.index in rim:
                        o, _, _, s0, s1 = c.ellipse
                        q = turn.setdefault(round(float(np.array(c.entity.midpoint) @ r.axis) / proj._d.size, 7), [o, 0.0])      # a rim can be two edges
                        q[1] += abs(s1 - s0)
                o = next((o for o, a in turn.values() if a > 1.5 * math.pi - 1e-6), None)
                if o is not None:
                    out.append(("THREAD", "arc", S * o, S * R, math.radians(100), math.radians(370)))      # the gap is off the centre lines
        return out

    def chamfer(self, face, text="{}", digits=None, at=None):
        """Callout of a chamfer: length and angle.

        Parameters
        ----------
        face : Face or tuple
            The chamfer: a plane between two planes, or a cone at the end of a cylinder. In an assembly ``(part, face)``.
        text : str, default "{}"
            Pattern.
        digits : int, optional
            Decimals.
        at : tuple of float, optional
            Place of the end of the leader in mm from the point to which it points.

        Returns
        -------
        Dimension
            With the length as value; `values` has the angle too.

        Raises
        ------
        ValueError
            If the face is no chamfer.

        See Also
        --------
        structcad.features.chamfers : How it is measured.
        """
        self._parallel()
        f, part = self._place(face)
        if not isinstance(f, Face):
            raise ValueError(f"chamfer(): a face is needed, not {type(f).__name__}")
        c = chamfers(part[0], [f])[0]
        digits = self.drawing.digits if digits is None else digits
        target, angles, _ = self._touch(face, math.hypot(_val(c.size), _val(c.other)))
        if "{}" not in text:
            raise ValueError(f"text {text!r}: write {{}} where the measured number goes, so that the drawing agrees with the model")
        a, b = text.split("{}", 1)
        r = _Callout(self, target, angles, [], c.size, a + "{} \xd7 " + _number(_val(c.angle), digits, True) + b, digits, part[0].model, at=at, kind="edge")
        r.values = dict(length=c.size, angle=c.angle, other=c.other)
        return r

    # -- annotations
    def _touch(self, a, width=None):
        """Where a leader meets an entity: function of S and an angle, directions of the leader, and the end of the line there. width: take the line with about this length."""
        if isinstance(a, Dimension):
            raise ValueError("this annotation needs an edge or a face, not a dimension")
        e, part = self._place(a)
        proj, M = self.projection, part[2]
        world = lambda x: M[:3, :3] @ np.asarray(x, float) + M[:3, 3]
        lo, hi = self._box()
        away = lambda p: math.atan2(*(p - (lo + hi) / 2 + 1e-9)[::-1])
        if isinstance(e, Hole):
            e = e.steps[0].faces[0]
        if not isinstance(e, (Edge, Face)):
            p = proj.image([[_val(c) for c in self._point(a)[0]]])[0]
            self._inside(p)
            return (lambda S, f: self._at(S, p)), _around(round(away(p) / (math.pi / 12)) * math.pi / 12), "arrow"
        part_no = next(i for i, q in enumerate(self._whole) if q is part)
        ok = lambda c: c.part == part_no and (self._region is None or self._region.side(c.point_at(0.5)[0]) > 0)
        curves = [c for c in proj.curves if ok(c) and not c.covered]
        faces = [e]
        if isinstance(e, Face):
            q = next((r for r in rounds(part[0]) if e in r.faces), None) if e.type not in ("plane", "nurbs") else None
            faces = q.faces if q else [e]
            n = M[:3, :3] @ np.array(e.normal)
            if e.type == "plane" and n @ proj.frame[3] > 0.3:                            # seen as an area: a dot on it
                p = proj.image([world(e.point)])[0]
                if self._region is None or self._region.side(p) > 0:
                    return (lambda S, f: self._at(S, p)), _around(math.radians(45)), "dot"
        edges = {x.index for f in faces for x in f.edges} if isinstance(e, Face) else {e.index}
        mine = [c for c in curves if (isinstance(c.entity, Face) and c.entity in faces) or isinstance(c.entity, Edge) and c.entity.index in edges]
        if isinstance(e, Face) and e.type != "plane" and any(isinstance(c.entity, Face) for c in mine):
            mine = [c for c in mine if isinstance(c.entity, Face)]                       # the outline of a cylinder rather than its rim
        if isinstance(e, Face) and e.type == "plane" and mine:                           # seen from its edge: only what lies along the image of the plane
            z = np.array([n @ proj.frame[1], n @ proj.frame[2]])
            if np.linalg.norm(z) > 1 - 1e-6:
                mine = [c for c in mine if abs((c.point_at(1)[0] - c.point_at(0)[0]) @ z) < 1e-6 * proj._d.size and c.length > 1e-6 * proj._d.size]
        if mine:
            c = max(mine, key=lambda c: (c.visible, c.length if width is None else -abs(c.length - width)))
            used = self._touched.setdefault((c.part, c.kind, repr(c.entity)), [])        # a second symbol on the same line gets a place of its own
            g = next((g for g in (0.5, 0.25, 0.75, 0.375, 0.625) if g not in used), 0.5)
            used.append(g)
            p, t = c.point_at(g)[0], c.tangent_at(g)[0]
            if self._region is not None and self._region.side(p) < 0:
                p = min(c.point_at(np.linspace(0, 1, 41)), key=lambda q: np.linalg.norm(q - self._region.c))
            f = math.atan2(t[0], -t[1])
            if math.cos(f - away(p)) < 0:
                f += math.pi
            if isinstance(e, Face) and e.type == "plane" and np.linalg.norm(z) > 0.5:    # from the free side
                f = math.atan2(z[1], z[0])
            return (lambda S, g: self._at(S, p)), [f + math.radians(k) for k in (0, 30, -30, 45, -45, 60, -60, 15, -15, 75, -75)], "arrow"
        p = proj.image([world(e.point if isinstance(e, Face) else e.point_at(0.5))])[0]        # covered by something, or cut away
        self._inside(p)
        return (lambda S, f: self._at(S, p)), _around(away(p)), "arrow"

    def _hang(self, block, text, a, at, arrow=None, join=None):
        """Put a block below a dimension, or at the end of a leader from an entity."""
        if isinstance(a, Dimension):
            if a.view is not self:
                raise ValueError(f"the dimension {a.text!r} belongs to another view")
            if isinstance(a, (_Radial, _Callout)):
                r = Annotation.__new__(Annotation)
                r.view, r.text, r.at = self, text, None
                r._draw = lambda S, field, box: ([], 0.0)                                # drawn with the text of the dimension
                _check_text(text)
                self.annotations.append(r)
                a._below.append(block)
                return r
            if not isinstance(a, _Linear):
                raise ValueError(f"the dimension {a.text!r} cannot carry a frame: use a linear dimension, a diameter or a hole")
            f = math.atan2(*a.u[::-1])
            return Annotation(self, text, lambda S, g: a.B if math.cos(g - f) > 0 else a.A, [f, f + math.pi], block, at, arrow or "arrow", join)
        target, angles, end = self._touch(a)
        return Annotation(self, text, target, [angles[0]] + ([angles[0] + math.pi] if end == "arrow" else []) if arrow == "datum" else angles, block, at, arrow or end, join)

    def geometric(self, feature, kind, value, datums=(), diameter=False, modifier=None, text=None, at=None):
        """Geometric tolerance in a frame.

        Parameters
        ----------
        feature : Face, Edge, Dimension or tuple
            What has the tolerance. A dimension of a cylinder or slot stands for its axis or middle plane; the frame is then placed at the dimension.
        kind : str
            ``"straightness"``, ``"flatness"``, ``"roundness"``, ``"cylindricity"``, ``"line_profile"``, ``"surface_profile"``, ``"parallelism"``, ``"perpendicularity"``, ``"angularity"``,
            ``"position"``, ``"concentricity"``, ``"symmetry"``, ``"circular_runout"`` or ``"total_runout"``.
        value : float
            Width of the tolerance zone in the unit of the model.
        datums : sequence of str
            Letters of the datums in their order, for example ``("A", "B")``. ``"A-B"`` is a common datum, ``"A(M)"`` has the maximum material condition.
        diameter : bool, default False
            The zone is a cylinder: the sign for the diameter stands before the value.
        modifier : {"M", "L", "E", "P", "F", "R"}, optional
            Letter in a circle after the value.
        text : str, optional
            Text above the frame, for example ``"4x"``.
        at : tuple of float, optional
            Place of the end of the leader in mm from the point to which it points.

        Returns
        -------
        Annotation
            The frame.

        Raises
        ------
        ValueError
            If the kind is unknown, if it needs datums or cannot have them, if a cylindrical zone makes no sense, or if the face has the wrong shape.

        See Also
        --------
        datum

        Notes
        -----
        The frame has the symbol, the value and the datums in this order, as in the usual practice for geometrical tolerancing [1]_. Tolerances of form have no datum; those of direction and
        run-out need one. When the drawing is written, every datum in a frame must have been defined with :meth:`datum`.

        References
        ----------
        .. [1] ISO 1101:2017, Geometrical product specifications (GPS) - Geometrical tolerancing - Tolerances of form, orientation, location and run-out.

        Examples
        --------
        >>> import structcad as sc
        >>> s = sc.Model().box(60, 40, 12)
        >>> v = sc.Drawing(s).view("front")
        >>> a = v.datum(s.faces_with("zmin")[0], "A")
        >>> v.geometric(s.faces_with("zmax")[0], "parallelism", 0.05, ["A"])
        <Annotation 'parallelism 0.05 A'>
        """
        row, said = _tolerance_row(kind, _val(value), datums, diameter, modifier)
        kinds = dict(flatness=("plane",), roundness=("cylinder", "cone", "sphere"), cylindricity=("cylinder",))
        e = None if isinstance(feature, Dimension) else self._place(feature)[0]
        if isinstance(e, Face) and kind in kinds:
            k = next((r.kind for r in rounds(self._place(feature)[1][0]) if e in r.faces), e.type)
            if k not in kinds[kind]:
                raise ValueError(f"{kind}: face {e.index} is a {k}, not a {' or '.join(kinds[kind])}")
        b = _frame([row])
        if text:
            t, inner = _tokens(text), b.make
            b = _Block(max(b.w, _long(t)), b.h + LINE, lambda p: inner(p) + _rich(t, p + np.array([0, 2 * TEXT + 1])), base=-b.h / 2)
        r = self._hang(b, (text + " " if text else "") + said, feature, at)
        r.datums = [x for d in datums for x in re.sub(r"\(\w\)", "", d).split("-")]
        return r

    def datum(self, feature, letter, at=None):
        """Mark a face, an edge or the axis of a dimensioned cylinder as datum.

        Parameters
        ----------
        feature : Face, Edge, Dimension or tuple
            The datum; a dimension stands for the axis or middle plane of what it measures.
        letter : str
            One or two capital letters, used once in the drawing.
        at : tuple of float, optional
            Place of the end of the leader in mm from the point to which it points.

        Returns
        -------
        Annotation
            The letter in a frame, connected to the feature by a filled triangle.

        Raises
        ------
        ValueError
            If the letter is in use or not a capital letter.

        See Also
        --------
        geometric
        """
        if not re.fullmatch(r"[A-Z]{1,2}", letter):
            raise ValueError(f"datum {letter!r}: use one or two capital letters")
        if letter in self.drawing._datums:
            raise ValueError(f"datum {letter!r} is defined already")
        b = _frame([[_tokens(letter)]])
        r = self._hang(b, f"datum {letter}", feature, at, "datum", "center" if b.w == b.h else None)
        self.drawing._datums.append(letter)
        return r

    def finish(self, face, texture, process="removal", at=None):
        """Symbol for the texture of a surface.

        Parameters
        ----------
        face : Face, Edge or tuple
            The surface.
        texture : str
            Requirement, for example ``"Ra 1.6"``. The value is in micrometres.
        process : {"removal", "none", "any"}
            Material must be removed (bar across the symbol), must not be removed (circle), or both are allowed.
        at : tuple of float, optional
            Place of the end of the leader in mm from the point to which it points.

        Returns
        -------
        Annotation
            The symbol.

        Raises
        ------
        ValueError
            If the process is unknown or the texture is not a parameter with a value.

        See Also
        --------
        Drawing : The argument `finish` is for all other surfaces.
        """
        b = _finish_block(texture, process)
        return self._hang(b, f"finish {texture}, {dict(removal='material removed', none='material not removed', any='any process')[process]}", face, at)

    def weld(self, edge, kind, size="", length="", other=None, around=False, site=False, tail="", at=None):
        """Symbol of a weld.

        Parameters
        ----------
        edge : Edge, Vertex, Face or tuple
            The joint.
        kind : str
            ``"fillet"``, ``"square"``, ``"v"``, ``"bevel"``, ``"y"``, ``"half_y"``, ``"u"``, ``"j"``, ``"plug"`` or ``"spot"``: the weld on the side of the arrow, or None.
        size : str
            Text before the symbol, for example ``"a5"`` for the throat or ``"z7"`` for the leg of a fillet weld.
        length : str
            Text after it, for example ``"200"`` or ``"3x50(30)"`` for three pieces of 50 with gaps of 30.
        other : str or tuple of str, optional
            ``(kind, size, length)`` of the weld on the other side.
        around : bool, default False
            All around the part: circle at the bend.
        site : bool, default False
            Made on site: flag at the bend.
        tail : str
            Text behind the fork at the end, for example the number of the process.
        at : tuple of float, optional
            Place of the end of the leader in mm from the point to which it points.

        Returns
        -------
        Annotation
            The symbol on its two reference lines.

        Raises
        ------
        ValueError
            If a kind is unknown, or there is a weld on neither side.

        Notes
        -----
        The system with two reference lines [1]_: symbols on the continuous line are for the side of the arrow, those on the dashed line below it for the other side. If the welds on both sides are
        equal, the dashed line is left out and the symbols stand on both sides of the continuous one. Sizes are texts and not measured: welds are not part of the model.

        References
        ----------
        .. [1] ISO 2553:2019, Welding and allied processes - Symbolic representation on drawings - Welded joints; system A.
        """
        sides = [(kind, size, length) if kind else None, (*([other] if isinstance(other, str) else other), "", "")[:3] if other else None]
        if not any(sides):
            raise ValueError("a weld symbol needs a weld on one of the sides")
        for q in sides:
            if q and q[0] not in WELDS:
                raise ValueError(f"unknown weld {q[0]!r}: use {', '.join(WELDS)}")
        said = "weld " + ", ".join(f"{name}: " + " ".join(x for x in q if x) for name, q in zip(("arrow side", "other side"), sides) if q) + (", all around" if around else "") + (", on site" if site else "") + (f", {tail}" if tail else "")
        return self._hang(_weld_block(sides, around, site, tail), said, edge, at)

    def note(self, feature, text, at=None):
        """Text with a leader.

        Parameters
        ----------
        feature : Face, Edge, Vertex, Hole or tuple
            To what it belongs.
        text : str
            One or more lines. Names in angle brackets give symbols: ``<depth>``, ``<cbore>``, ``<csink>``.
        at : tuple of float, optional
            Place of the end of the leader in mm from the point to which it points.

        Returns
        -------
        Annotation
            The note. A number in it is not checked against the model; for measured numbers there are dimensions.
        """
        lines = [_tokens(t) for t in text.split("\n")]
        return self._hang(_text_block(lines), "; ".join(map(_said, lines)), feature, at)

    def balloon(self, part, number=None, at=None):
        """Number of a part of an assembly in a circle.

        Parameters
        ----------
        part : str or int
            Name or number of the part in the assembly.
        number : int, optional
            Number to write. Default: that of the parts list, see :meth:`structcad.assembly.Product.bill`.
        at : tuple of float, optional
            Place of the end of the leader in mm from the point to which it points.

        Returns
        -------
        Annotation
            The balloon.

        Raises
        ------
        ValueError
            If the part is unknown or not visible in this view.

        See Also
        --------
        balloons, Drawing.parts_list
        """
        k = [i for i, p in enumerate(self._whole) if part in (i, p[1])]
        if not k:
            raise ValueError(f"part {part!r}: no part of the drawing has this name; the numbers go from 0 to {len(self._whole) - 1}")
        shape, name, _ = self._whole[k[0]]
        if number is None:
            rows = self.drawing._bill()
            number = next(r.number for r in rows if k[0] in r.parts)
        q = [c for c in self.projection.curves if c.part in k and c.visible and (self._region is None or self._region.side(c.point_at(0.5)[0]) > 0)]
        if not q:
            raise ValueError(f"view {self.name}: part {name!r} is not visible")
        c = max(q, key=lambda c: c.length)
        p = c.point_at(0.5)[0]
        lo, hi = self._box()
        t = _tokens(str(number))
        r = max(4.0, _long(t) / 2 + 1.2)
        b = _Block(2 * r, 2 * r, lambda p: [("DIMENSION", "arc", p + r, r, 0.0, 2 * math.pi)] + _rich(t, p + np.array([r, r - TEXT / 2]), anchor="middle"))
        return Annotation(self, f"item {number}", lambda S, f: self._at(S, p), _around(math.atan2(*(p - (lo + hi) / 2 + 1e-9)[::-1])), b, at, "arrow", "centre")

    def balloons(self):
        """A balloon for every item of the parts list that is visible in this view.

        Returns
        -------
        list of Annotation
            One for each item, at the first visible part that has it.

        See Also
        --------
        balloon
        """
        out = []
        seen = {c.part for c in self.projection.curves if c.visible}
        for r in self.drawing._bill():
            k = next((i for i in r.parts if i in seen), None)
            if k is not None:
                out.append(self.balloon(k, r.number))
        return out

    def center_line(self, a, b=None):
        """Centre line or line of symmetry that is not found from the model.

        Parameters
        ----------
        a : Vertex, Edge, Hole or tuple
            First point, see :meth:`linear`. Without `b` a centre mark is drawn there.
        b : Vertex, Edge, Hole or tuple, optional
            Second point.

        Returns
        -------
        View
            This view, so that calls can be chained.

        See Also
        --------
        Drawing : Centre lines of round faces are found without this method.
        """
        p, q = (None if x is None else np.array([_val(c) for c in self._flat_point(self._point(x)[0])[:2]]) for x in (a, b))
        self._lines.append(("mark", p) if q is None else ("line", p, q))
        return self

    # -- sections inside the view
    def half_section(self, through=None, split=None, side="right"):
        """Show one half of the view in section and the other from outside.

        Parameters
        ----------
        through : tuple, optional
            Point of the cutting plane, which is parallel to the drawing. Default: the middle of the part.
        split : tuple, optional
            Point through which the line between the halves goes. Default: the middle of the part.
        side : {"right", "left", "top", "bottom"}
            Half in section.

        Returns
        -------
        View
            This view.

        Raises
        ------
        ValueError
            If the plane does not cut a solid, if the view is a section or detail or already has a section inside, or in a perspective view.

        See Also
        --------
        broken_out, Drawing.section

        Notes
        -----
        Meant for parts that are symmetric about the line between the halves; this is not checked. A centre line separates the halves, never an edge, and hidden lines are left out in both.
        """
        if side not in ("right", "left", "top", "bottom"):
            raise ValueError(f"side={side!r}: use 'right', 'left', 'top' or 'bottom'")
        lo, hi = self.projection.bbox
        c = (lo + hi) / 2 if split is None else self.projection.image([[_val(x) for x in split]])[0]
        k, s = (0, 1) if side == "right" else (0, -1) if side == "left" else (1, 1) if side == "top" else (1, -1)
        L = 4 * self.projection._d.size
        a, b = c - L, c + L
        (a if s > 0 else b)[k] = c[k]
        self._section_inside(_Region(np.array([a, (b[0], a[1]), b, (a[0], b[1])])), through, "half")
        p, q = lo.copy(), hi.copy()
        p[k] = q[k] = c[k]
        self._lines.append(("line", p, q))
        return self

    def broken_out(self, center, radius=None, through=None):
        """Open a part of the view to show what is inside.

        Parameters
        ----------
        center : tuple or list of tuple
            Middle of the opening, or three or more points on its outline; points in space that are projected into the view.
        radius : float, optional
            About half the width of the opening in the unit of the model, if a middle is given.
        through : tuple, optional
            Point of the cutting plane, which is parallel to the drawing. Default: `center`, or the first point of the outline.

        Returns
        -------
        View
            This view.

        Raises
        ------
        ValueError
            If the plane does not cut a solid inside the outline, or as for :meth:`half_section`.

        See Also
        --------
        half_section, Drawing.section

        Notes
        -----
        The outline is a freehand line in the drawing and has no meaning for the part. Inside it everything in front of the plane is taken away.
        """
        many = not isinstance(center[0], (int, float, Expr))
        if many == (radius is not None) or many and len(center) < 3:
            raise ValueError("broken_out() needs a middle and a radius, or at least three points of the outline")
        p = self.projection.image([[_val(x) for x in q] for q in (center if many else [center])])
        if not many:
            f = np.arange(14) * 2 * math.pi / 14
            r = _val(radius) * (1 + 0.07 * np.cos(np.arange(14) * 2.4))                  # a little uneven, as drawn by hand
            p = p[0] + np.stack([r * np.cos(f), r * np.sin(f)], 1)
        t = (np.roll(p, -1, 0) - np.roll(p, 1, 0)) / 6
        q = np.roll(p, -1, 0)
        flat = _flat(np.stack([p, p + t, q - np.roll(t, -1, 0), q], 1), 6)[:-1]
        self._section_inside(_Region(flat), through if through is not None else center[0] if many else center, "broken")
        return self

    def _section_inside(self, region, through, kind):
        if self._cut or self._region is not None or self._inner:
            raise ValueError(f"view {self.name} is a section or detail, or has a section inside already")
        self._parallel()
        w = tuple(-c for c in _unit(self.projection._dir))
        if through is None:
            b = np.array([self.drawing.shape.bbox[0], self.drawing.shape.bbox[1]])
            through = tuple(float(c) for c in b.mean(0))
        left, cuts, kept = _halves(self._whole, (tuple(through), w))
        if not any(cuts):
            raise ValueError(f"view {self.name}: the plane through {tuple(round(_val(c), 9) for c in through)} does not cut a solid")
        proj = Projection(_Placed(left, kept), self.projection._dir, self.projection._up, None, self.projection._o)
        faces = _cut_faces(left, cuts, self.projection._dir, self.projection._up, self.projection._o)
        # the outline of a face goes through the region, or the region lies in a face: a ray from it meets the outline an odd number of times
        q = [c.point_at(np.linspace(0, 1, 33)) for f, _, _ in faces for c in f.curves]
        a, b = np.concatenate([x[:-1] for x in q]), np.concatenate([x[1:] for x in q])
        on = (a[:, 1] > region.a[0, 1]) != (b[:, 1] > region.a[0, 1])
        odd = np.count_nonzero(a[on, 0] + (region.a[0, 1] - a[on, 1]) / (b[on, 1] - a[on, 1]) * (b[on, 0] - a[on, 0]) > region.a[0, 0]) % 2
        if kind == "broken" and not odd and not any(region.side(p) > 0 for p in a):
            raise ValueError(f"view {self.name}: inside the outline the plane does not cut a solid")
        self._height = float((np.array([_val(c) for c in through]) - self.projection.frame[0]) @ self.projection.frame[3])
        self._inner.append((region, proj, faces, kind))

    # -- what is drawn
    def _seen(self):
        """Hidden lines are drawn."""
        return self.drawing.hidden and not self._cut and self.name != "iso" and not any(k == "half" for *_, k in self._inner)

    def _base(self, S):
        """Curves and hatching, for S mm of paper per unit of the model."""
        d = self.drawing
        if self._parent is not None:
            return self._region.scaled(S).clip(self._parent._base(S))
        out = _prims(self.projection, S, self._seen(), d.smooth, 0.01) + self._threads(S)
        hatch = lambda cut: [q for face, turn, gap in cut for q in _hatch([S * _flat(c.bezier(0.01 / S)) for c in face.curves], turn, gap)]
        out += hatch(self._cut)
        for region, proj, cuts, kind in self._inner:
            R = region.scaled(S)
            out = R.clip(out, -1) + R.clip(_prims(proj, S, False, d.smooth, 0.01) + hatch(cuts))
            if kind == "broken":                                                         # the outline where it runs over the part
                m = (region.a + region.b) / 2
                on = self._material(m)
                out += [("BREAK", "line", S * a, S * b) for a, b, k in zip(region.a, region.b, on) if k]
        return out

    def _material(self, points):
        """Do the lines of sight through points of the drawing plane meet a part?"""
        o, x, y, w = self.projection.frame
        far = 4 * self.projection._d.size + max(abs(float((M[:3, 3] - o) @ w)) for _, _, M in self._whole) + sum(np.abs(np.subtract(b, o)).max() for s, _, _ in self._whole for b in s.bbox)
        X, hit = o + points[:, :1] * x + points[:, 1:] * y + far * w, np.zeros(len(points), bool)
        for s, _, M in self._whole:
            Y = (X - M[:3, 3]) @ M[:3, :3]
            hit |= np.array([f >= 0 for _, f in _core.first_hits(near(s), Y.tolist(), (-(w @ M[:3, :3])).tolist())])
        return hit

    def _shortened(self, prims, S):
        """Without what Drawing.shorten() leaves out, and with break lines."""
        gaps = self._gaps()
        if not any(gaps):
            return prims
        size = self.projection._d.size
        big = 1e3 * S * size + 1e4
        breaks = []
        for k, g in enumerate(gaps):
            for a, b, gap in g:
                y = []
                for c in self.projection.curves:                                         # only lines that run straight through may be left out
                    if c.covered or not (c.visible and c.kind != "seam" or self._seen() and c.kind not in ("smooth", "seam")):
                        continue
                    q = c.point_at(np.linspace(0, 1, 9))
                    lo, hi = q[:, k].min(), q[:, k].max()
                    if hi <= a + 1e-9 * size or lo >= b - 1e-9 * size:
                        continue
                    if c.form != "line" or abs(q[0, 1 - k] - q[-1, 1 - k]) > 1e-9 * size or lo > a or hi < b:
                        raise ValueError(f"view {self.name}: shorten() would leave out more than a part of constant section: {c!r} of {c.entity!r}")
                    y.append(q[0, 1 - k])
                if y:
                    for x in (a, b):
                        p, q = np.zeros(2), np.zeros(2)
                        p[k] = q[k] = x
                        p[1 - k], q[1 - k] = min(y), max(y)
                        breaks += _freehand(self._at(S, p), self._at(S, q))
        keep = []
        for g in gaps:
            e = [-big] + [S * x for a, b, _ in g for x in (a, b)] + [big]
            keep.append([(e[i], e[i + 1], sum(S * (b - a) - gap for a, b, gap in g[: i // 2])) for i in range(0, len(e), 2)])
        out = []
        for x0, x1, dx in keep[0]:
            for y0, y1, dy in keep[1]:
                out += _moved(_Region(np.array([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])).clip(prims), np.array([-dx, -dy]))
        return out + breaks

    def _centres(self, S):
        """Centre lines and marks: circles that are seen as such, and axes of round faces that lie in the drawing."""
        out, proj, size = [], self.projection, self.projection._d.size
        if self.projection._f is not None:
            return out
        extra = [("CENTER", "line", self._at(S, q[1]), self._at(S, q[2])) for q in self._lines if q[0] in ("line", "trail")]
        marks = [(q[1], 0.0, 0.0) for q in self._lines if q[0] == "mark"]
        d = self.drawing
        if d.center_lines and self.name != "iso":
            shown = [c for c in proj.curves if not c.covered and c.kind != "seam" and (c.visible or self._seen())]
            circles = {}
            for c in shown:
                if c.ellipse and c.kind != "smooth":
                    o, a, b, s0, s1 = c.ellipse
                    r = math.hypot(*a)
                    if abs(math.hypot(*b) - r) <= 1e-7 * r and abs(a @ b) <= 1e-7 * r * r:
                        circles.setdefault((*np.round(o / size, 6), round(r / size, 6)), [o, r, 0.0])[2] += abs(s1 - s0)
            wide = {}
            for o, r, turn in circles.values():
                if turn >= math.pi - 1e-3:
                    q = wide.setdefault(tuple(np.round(o / size, 6)), [o, r])
                    q[1] = max(q[1], r)
            around, turned = self._patterns(wide)
            out += [("CENTER", "arc", self._at(S, c), S * r, 0.0, 2 * math.pi) for c, r in around]
            marks += [(o, r, turned.get(k, 0.0)) for k, (o, r) in wide.items()]
            # axes across the line of sight
            o, x, y, w = proj.frame
            seen = {(c.part, isinstance(c.entity, Face), c.entity.index) for c in proj.curves if c.visible or self._seen()}
            segments = []
            for i, (s, _, M) in enumerate(self._whole) if self._inner else zip(proj._numbers, proj.parts):
                for q in rounds(s):
                    z = M[:3, :3] @ q.axis
                    if q.kind == "sphere" or q.turn < math.pi - 1e-3 or np.linalg.norm([z @ x, z @ y]) < 1e-6:
                        continue
                    c = M[:3, :3] @ q.origin + M[:3, 3] - o
                    on = bool(self._cut or self._inner) and abs(z @ w) < 1e-9 and abs(c @ w - self._height) < 1e-6 * size
                    if not (on or any((i, True, f.index) in seen for f in q.faces) or any((i, False, e.index) in seen for f in q.faces for e in f.edges)):
                        continue
                    if self._cut and abs(z @ w) < 1e-9 and c @ w > self._height + 1e-6 * size:
                        continue
                    segments.append([np.array([p @ x, p @ y]) for p in (c + e * z for e in q.ends)])
            extra += [("CENTER", "line", a, b) for a, b in _joined([(self._at(S, a), self._at(S, b)) for a, b in segments], 10.0)]
        for o, r, f in marks:
            c, e = self._at(S, o), S * r + 3
            for g in (f, f + math.pi / 2):
                u = e * np.array([math.cos(g), math.sin(g)])
                extra.append(("CENTER", "line", c - u, c + u))
        long = []                                                                        # marks and axes on one line are one line
        for a, b in _joined([(q[2], q[3]) for q in extra], 0.0):
            long.append((a, b))
        for a, b in long:
            u = (b - a) / max(np.linalg.norm(b - a), 1e-12)
            is_mark = any(np.linalg.norm((a + b) / 2 - self._at(S, o)) < 1e-6 and abs(np.linalg.norm(b - a) / 2 - S * r - 3) < 1e-6 for o, r, _ in marks)
            out.append(("CENTER", "line", a, b) if is_mark else ("CENTER", "line", a - 3 * u, b + 3 * u))
        if self._region is not None:
            R = _Region(centre=S * self._region.c, radius=S * self._region.r)
            out = R.clip(out)
        return out

    def _patterns(self, wide):
        """Holes at equal angles around another centre: (centre, radius) of the circles through them, and the directions of their marks."""
        around, turned = [], {}
        keys = list(wide)
        size = self.projection._d.size
        for k in keys:
            c = wide[k][0]
            ring = {}
            for j in keys:
                if j != k:
                    e = wide[j][0] - c
                    ring.setdefault((round(math.hypot(*e) / size, 6), round(wide[j][1] / size, 6)), []).append((math.atan2(e[1], e[0]), j))
            for (r, _), q in ring.items():
                n = len(q)
                f = np.sort([a for a, _ in q])
                if n >= 3 and np.abs(np.diff(np.append(f, f[0] + 2 * math.pi)) - 2 * math.pi / n).max() < 1e-5 and r * size > wide[k][1]:
                    if not any(j in turned for _, j in q):
                        around.append((c, r * size))
                        turned.update({j: a for a, j in q})
        return around, turned

    def _prims(self, s):
        """All lines of the view for s mm of paper per unit of the model; (0, 0) is the origin of the projection."""
        S = self._scale(s)
        base = self._shortened(self._base(S), S)
        centres = self._centres(S)
        a, b = self._box()
        lo, hi = self._at(S, a), self._at(S, b)
        marks = []
        for name, p, n in self._marks:                                                   # cutting planes seen from their edge
            t = np.array([-n[1], n[0]])
            P = self._at(S, p)
            c = [P @ t + q for q in (min(0, *(np.array([x, y]) @ t - P @ t for x in (lo[0], hi[0]) for y in (lo[1], hi[1]))) - 6,
                                     max(0, *(np.array([x, y]) @ t - P @ t for x in (lo[0], hi[0]) for y in (lo[1], hi[1]))) + 6)]
            ends = [(P @ n) * n + x * t for x in c]
            marks.append(("CUTTING", "line", *ends))
            for e, k in zip(ends, (-1, 1)):
                marks += [("DIMENSION", "line", e, e + 7 * n), _arrow(e, -n), ("SHEET", "text", e + 10 * n - k * 2.8 * t - np.array([0, 2.5]), 5.0, 0.0, "middle", name)]
        for kind, name, *q in self._letters:
            if kind == "circle":                                                         # what a detail view shows
                c, r = self._at(S, q[0]), S * q[1]
                k = np.array([math.cos(0.8), math.sin(0.8)])
                marks += [("DIMENSION", "arc", c, r, 0.0, 2 * math.pi), ("SHEET", "text", c + (r + 1.5) * k, 5.0, 0.0, "start", name)]
            else:                                                                        # direction of an auxiliary view
                n = q[0]
                m = (lo + hi) / 2
                reach = min((abs((hi - lo)[i] / 2 / n[i]) for i in (0, 1) if abs(n[i]) > 1e-9), default=0)
                tip = m - n * (reach + 5)
                marks += [("DIMENSION", "line", tip, tip - 11 * n), _arrow(tip, n), ("SHEET", "text", tip - 15 * n - np.array([0, 2.5]), 5.0, 0.0, "middle", name)]
        out = base + centres + marks
        if self._region is not None:
            out += self._region.scaled(S).outline("BREAK")
        out += self._annotate(S, base, centres, marks, lo, hi)
        if self.title:
            a, b = _extent(out)
            title = self.title if self._region is None else f"{self.title} ({_ratio(S / self.drawing.unit)})"
            out.append(("SHEET", "text", np.array([(lo[0] + hi[0]) / 2, b[1] + 3]), 5.0, 0.0, "middle", title))
        return out

    def _annotate(self, S, base, centres, marks, lo, hi):
        """Dimensions and annotations at free places."""
        field, out, bad = _Field(), [], []
        weight = dict(VISIBLE=100, OUTLINE=100, HIDDEN=40, SMOOTH=30, BEND=30, THREAD=30, HATCH=8, BREAK=40)
        for layer in {p[0] for p in base}:
            field.add([p for p in base if p[0] == layer], weight.get(layer, 100))
        field.add(centres, 30)
        field.add(marks, 150)

        def put(what, prims, cost):
            out.extend(prims)
            field.add(prims, 150)
            if cost >= 1000:
                bad.append(what.text)
        edge = {}                                                                        # how far each side of the view is used
        sides = {}
        for x in self.dimensions:
            if isinstance(x, _Ordinate):
                sides.setdefault((x.along, tuple(x.n)), []).append(x)
        for (along, n), q in sides.items():
            n, u = np.array(n), q[0].u
            far = max(lo @ n, hi @ n)
            zero = [self._at(S, z[1]) for z in self._lines if z[0] == "zero" and "xy"[z[2]] == along and z[3] == np.sign(n.sum())]
            want = sorted([(self._at(S, x.P) @ u, 1, x) for x in q] + [(p @ u, 0, p) for p in zero], key=lambda z: z[0])
            at = _spread([w[0] for w in want], TEXT + 1.5)
            for (_, real, x), c in zip(want, at):
                if real:
                    put(x, x._draw_at(S, c, far), 0)
                else:
                    end = u * c + n * (far + 10)
                    turn = math.pi / 2 if along == "x" else 0.0
                    up = np.array([-math.sin(turn), math.cos(turn)])
                    ahead = n @ [math.cos(turn), math.sin(turn)] > 0
                    line = [x + n, u * (x @ u) + n * (far + 3), u * c + n * (far + 7), end]
                    prims = [("DIMENSION", "line", a, b) for a, b in zip(line, line[1:])] + [("DIMENSION", "text", end + n - up * TEXT / 2, TEXT, turn, "start" if ahead else "end", "0")]
                    out.extend(prims)
                    field.add(prims, 150)
            edge[tuple(n)] = 11 + max(_long(x._tokens) for x in q)
        # rows of linear dimensions
        linear = [x for x in self.dimensions if isinstance(x, _Linear)]
        rows, taken = [], []
        for x in linear:
            x._set(S)
            if x.row is not None:
                if not any(r is x.row for r, _ in rows):
                    rows.append((x.row, []))
                next(m for r, m in rows if r is x.row).append(x)
            else:
                rows.append((None, [x]))
        rows = [m for _, m in rows]
        span = lambda m: (min(x.span[0] for x in m) if len(m) == 1 else min(x.a for x in m), max(x.span[1] for x in m) if len(m) == 1 else max(x.b for x in m))
        for m in sorted(rows, key=lambda m: (m[0].y is None, max(x.b for x in m) - min(x.a for x in m))):
            n = m[0].n
            a, b = span(m)
            crowded = len(m) > 1 and any(not x.fits for x in m)                          # texts above each other
            tall = 2 * 4.7 if crowded else 0.0
            if m[0].y is None:
                y = max(m[0].edge + 10, max(lo @ n, hi @ n) + edge[tuple(n)] + 4 if tuple(n) in edge else -math.inf)
                again = True
                while again:                                                             # the first row that is free, further out than all shorter ones it covers
                    again = False
                    for n2, y2, t2, a2, b2 in taken:
                        if abs(n2 @ n - 1) < 1e-9 and a < b2 - 0.1 and a2 < b - 0.1 and y2 - ROW - tall + 0.1 < y < y2 + ROW + t2 - 0.1:
                            y, again = y2 + ROW + t2, True
                if abs(n).max() < 1 - 1e-9:                                              # inclined: away from lines of the part
                    x = m[0]
                    tries = []
                    for k in range(6):
                        x.y = y + ROW * k
                        x._lines(False)
                        c = x._write(field, False)[2]
                        tries.append((c + 2 * k, x.y))
                        if c < 1:
                            break
                    y = min(tries)[1]
                for x in m:
                    x.y = y
            up_out = 1.0 if n[1] > 0 or n[0] < 0 else -1.0                               # texts stand above the line: towards the part below and at the right
            taken.append((n, m[0].y, tall if up_out > 0 else 0.0, a, b))
            if up_out < 0 and tall and m[0].offset is None:
                for x in m:
                    x.y += tall
                taken[-1] = (n, m[0].y, 0.0, a, b)
        drawn = [(x, x._lines(len(m) > 1)) for m in rows for x in m]
        for _, p in drawn:
            field.add(p, 150)
        inner = {id(x) for m in rows if len(m) > 1 for x in m}
        for x, p in drawn:
            text, mid, cost = x._write(field, id(x) in inner)
            field.add(text, 150)
            if cost >= 1000:
                bad.append(x.text)
            turn = math.atan2(*x.u[::-1])
            out += x._group(S, p + text, "linear" if x.along else "aligned", [x.p, x.q, x.B, mid], x.b - x.a, turn=turn)
        rest = [x for x in self.dimensions if not isinstance(x, (_Linear, _Ordinate))]
        for x in sorted(rest, key=lambda x: (not isinstance(x, _Angular), getattr(x, "at", None) is None)) + sorted(self.annotations, key=lambda x: x.at is None):
            prims, cost = x._draw(S, field, (lo, hi))
            put(x, prims, cost)
        self._crowded = bad
        return out


def _spread(x, gap):
    """Places at least gap apart, as near as possible to the wanted ones x in increasing order."""
    groups = []
    for v in x:
        groups.append([v, 1])                                                            # middle and number of texts that touch
        while len(groups) > 1 and groups[-1][0] - groups[-2][0] < gap * (groups[-1][1] + groups[-2][1]) / 2:
            (b, m), (a, n) = groups.pop(), groups.pop()
            groups.append([(a * n + b * m) / (m + n), m + n])
    return [c + (i - (n - 1) / 2) * gap for c, n in groups for i in range(n)]


def _joined(segments, gap):
    """Segments on one line that overlap, or are closer than gap, as one."""
    rows = {}
    for a, b in segments:
        L = np.linalg.norm(b - a)
        if L < 1e-9:
            continue
        u = (b - a) / L
        u = u if (round(u[0], 6), u[1]) > (0, 0) else -u
        rows.setdefault((*np.round(u, 5), round(float(-u[1] * a[0] + u[0] * a[1]), 3) + 0.0), (u, float(-u[1] * a[0] + u[0] * a[1]), []))[2].append(sorted((a @ u, b @ u)))
    out = []
    for u, h, q in rows.values():
        n, run = np.array([-u[1], u[0]]), []
        for a, b in sorted(q):
            if run and a <= run[-1][1] + gap + 1e-6:
                run[-1][1] = max(run[-1][1], b)
            else:
                run.append([a, b])
        out += [(u * a + n * h, u * b + n * h) for a, b in run]
    return out


def _check_thread(thread, d):
    """The hole of the diameter d in mm can have the thread."""
    D, P = parse(thread)[1:]
    if not (abs(d - D) <= 1e-6 * D or D - 1.1 * P <= d <= D - 0.85 * P):
        raise ValueError(f"thread {thread!r}: the hole has the diameter {d:.6g}, neither {D:g} nor about {D - P:.6g} for the drill")


def _tolerance_row(kind, value, datums, diameter, modifier):
    """Cells of a tolerance frame, and the same as text."""
    if kind not in _NEED:
        raise ValueError(f"unknown tolerance {kind!r}: use {', '.join(_NEED)}")
    if isinstance(datums, str):
        raise ValueError(f"datums={datums!r}: give a list of letters")
    if not value > 0:
        raise ValueError(f"{kind}: the width of the zone must be positive, here {value:.6g}")
    if _NEED[kind] == 0 and datums:
        raise ValueError(f"{kind} is a tolerance of form and has no datum")
    if _NEED[kind] == 2 and not datums:
        raise ValueError(f"{kind} needs a datum")
    if len(datums) > 3:
        raise ValueError(f"{kind}: at most three datums")
    if diameter and kind not in _WITH_DIAMETER:
        raise ValueError(f"{kind} has no cylindrical zone")
    if modifier is not None and (len(modifier) != 1 or modifier not in "MLEPFR"):
        raise ValueError(f"modifier {modifier!r}: use M, L, E, P, F or R")
    for d in datums:
        if not re.fullmatch(r"[A-Z]{1,2}(\([MLF]\))?(-[A-Z]{1,2}(\([MLF]\))?)?", d):
            raise ValueError(f"datum {d!r}: write a letter, 'A(M)' or 'A-B'")
    v = ("\xd8" if diameter else "") + f"{value:.6g}"
    cells = [[("sym", kind)], [v] + ([("sym", modifier)] if modifier else [])] + [_tokens(re.sub(r"\((\w)\)", r"<\1>", d)) for d in datums]
    return cells, " ".join([kind.replace("_", " "), v + (f"({modifier})" if modifier else ""), *datums])


def _finish_block(texture, process):
    if process not in ("removal", "none", "any"):
        raise ValueError(f"process={process!r}: use 'removal', 'none' or 'any'")
    if not re.fullmatch(r"[A-Z][a-z]\w*(max)? ?\d+(\.\d+)?.*", texture):
        raise ValueError(f"texture {texture!r}: write a parameter and its value, for example 'Ra 1.6'")
    w = _width(texture)
    h, a = 9.0, math.tan(math.radians(30))

    def make(p):
        t = p + np.array([4 * a + 0.5, 0])                                               # the tip on the line
        up = t + np.array([h * a, h])
        out = [("DIMENSION", "line", t + (-4 * a, 4), t), ("DIMENSION", "line", t, up), ("DIMENSION", "line", up, up + (w + 2, 0)), ("DIMENSION", "text", up + (1, -1.2 - TEXT), TEXT, 0.0, "start", texture)]
        if process == "removal":
            out.append(("DIMENSION", "line", t + (-4 * a, 4), t + (4 * a, 4)))
        elif process == "none":
            out.append(("DIMENSION", "arc", t + (0, 4 / 1.5 + 0.1), 4 / 3, 0.0, 2 * math.pi))
        return out
    return _Block((4 + h) * a + w + 3, h, make, True, 0.0)


def _weld_block(sides, around, site, tail):
    H, same = 4.0, sides[0] == sides[1]
    texts = [[_tokens(x) if x else [] for x in q[1:]] if q else [[], []] for q in sides]
    left = max(_long(t[0]) for t in texts) + 5
    middle = max(WELDS[q[0]][0] for q in sides if q)
    right = max(_long(t[1]) for t in texts) + 3
    w = left + middle + 1 + right
    end = _width(tail) + 3 if tail else 0
    gap = 0.0 if same else 1.5
    low = 0.0 if not sides[1] else H + 1

    def make(p, side):
        tip, p = p[0] + (0 if side > 0 else w + end), p + np.array([0 if side > 0 else end, 0])    # the tail is at the end that is away from the arrow
        y0 = p[1] + low + gap
        out = [("DIMENSION", "line", np.array([p[0], y0]), np.array([p[0] + w, y0]))]
        if not same:
            out.append(("OTHERSIDE", "line", np.array([p[0] + 3, y0 - gap]), np.array([p[0] + w - 1, y0 - gap])))
        for q, t, y, f in ((sides[0], texts[0], y0, 1), (sides[1], texts[1], y0 - gap, -1)):
            if not q:
                continue
            width, *strokes = WELDS[q[0]]
            x = p[0] + left + (middle - width) / 2
            for k, *a in strokes:
                if k == "line":
                    z = np.array([x, y]) + a[0] * [width, f * H]
                    out += [("DIMENSION", "line", b, c) for b, c in zip(z, z[1:])]
                else:
                    r = a[1] * (H if q[0] in ("spot",) else width)
                    c = np.array([x + a[0][0] * width, y + f * a[0][1] * H])
                    a0, a1 = (a[2], a[3]) if f > 0 else (-a[3], -a[2])
                    out.append(("DIMENSION", "arc", c, r, a0, a1))
            base = y + (0.8 if f > 0 else -0.8 - TEXT)
            for t1, x1, anchor in ((t[0], p[0] + left - 1, "end"), (t[1], p[0] + left + middle + 1, "start")):
                if t1:
                    out += _rich(t1, np.array([x1, base]), anchor=anchor)
        k = np.array([tip, y0])
        if around:
            out.append(("DIMENSION", "arc", k, 1.5, 0.0, 2 * math.pi))
        if site:
            out += [("DIMENSION", "line", k, k + (0, 7)), ("DIMENSION", "fill", np.array([k + (0, 7), k + (-4, 5.5), k + (0, 4)]))]
        if tail:
            e = np.array([tip + side * w, y0])
            out += [("DIMENSION", "line", e, e + (2 * side, 2.5)), ("DIMENSION", "line", e, e + (2 * side, -2.5)), *_rich(_tokens(tail), e + (3 * side, -TEXT / 2), anchor="start" if side > 0 else "end")]
        return out
    return _Block(w + end, low + gap + H + 1, make, True, -low - gap, end)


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


def _halves(parts, plane, whole=()):
    """What is left of the parts behind a plane, the cut faces of each, and their numbers. whole: names of parts that are not cut, but taken away if they lie in front."""
    p, n = plane
    left, cuts, kept = [], [], []
    P, N = np.array([_val(c) for c in p]), np.array([_val(c) for c in n])
    for i, (s, name, M) in enumerate(parts):
        R = M[:3, :3]
        if name in whole:
            lo, hi = s.bbox
            X = np.array([[(lo, hi)[i][k] for k, i in enumerate(j)] for j in np.ndindex(2, 2, 2)]) @ R.T + M[:3, 3]
            if ((X - P) @ N).min() < 0:
                left.append((s, name, M))
                cuts.append([])
                kept.append(i)
            continue
        if np.array_equal(M, np.eye(4)):
            q, k = tuple(p), tuple(n)
        else:                                                                            # the plane in the coordinates of the part
            q = tuple(sum((p[j] - float(M[j, 3])) * float(R[j, i]) for j in range(3)) for i in range(3))
            k = tuple(sum(n[j] * float(R[j, i]) for j in range(3)) for i in range(3))
        h = s.model._new("_half", s, q, k)
        if h._ent()[0] or h._ent()[1]:
            left.append((h, name, M))
            cuts.append([f for f in h.faces if "#cut" in f.tags])
            kept.append(i)
    return left, cuts, kept


def _cut_faces(left, cuts, direction, up, origin=(0, 0, 0)):
    """Outlines, direction and spacing of the hatching of cut faces."""
    out = []
    for i, ((s, _, M), faces) in enumerate(zip(left, cuts)):
        for f in faces:
            sheet = Shape(s.model, _core.Body.of([f.index], [], []))
            out.append((Projection(_Placed([(sheet, "", M)]), direction, up, None, origin, seams=True), math.pi / 4 if i % 2 == 0 else 3 * math.pi / 4, 3.0 if i % 4 < 2 else 2.0))
    return out


class _Placed:
    """Parts with placements, in place of an assembly."""

    def __init__(self, parts, numbers=None):
        self.placed, self.numbers = lambda: parts, numbers


class Drawing:
    """Sheets with views, sections, dimensions, tolerances and a title block.

    See :doc:`/making_drawings`.

    Parameters
    ----------
    shape : Shape or Assembly
        What is drawn.
    sheet : str, default "A3"
        "A4" to "A0", landscape.
    projection : {"first", "third"}
        First angle (ISO, Europe): the view from above is below the front view. Third angle (USA): it is above.
    scale : float, optional
        Size on paper divided by the real size, for example 0.5. Default: for each sheet the largest of 1, 2, 5, 10 .. and their inverses with which everything fits.
    unit : float, default 1
        Length unit of the model in millimetres, 1000 for metres. It gives the scale; dimensions are written in the unit of the model.
    digits : int, default 2
        Decimals of the dimensions; zeros at the end are left out.
    hidden : bool, default True
        Draw hidden edges and outlines, dashed. Sections and the view "iso" are always without them.
    smooth : bool, default True
        Draw the visible edges between tangent faces, as thin lines. Bend lines of a blank are drawn in any case, in the layer BEND.
    title, number, author, date : str
        Texts for the title block.
    center_lines : bool, default True
        Draw centre lines and marks of round faces, found on the model.
    general : {"f", "m", "c", "v"}, optional
        Class of the general tolerance: fine, medium, coarse, very coarse. It is written in the title block and gives :attr:`Dimension.limits`.
    material : str
        Text for the title block.
    finish : str
        Texture of all surfaces without an own symbol, for example ``"Ra 3.2"``, for the title block.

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

    The arrangement of the views follows [2]_, the scales [1]_, the general tolerances [3]_. A cylinder, cone or torus gets a centre line if its faces go at least half around, so that a rounded corner has none
    but the round end of a lug has one; circles seen as such get a mark. Equal circles at equal angles around another centre lie on a common circle, which is drawn.

    DXF files have the format of AutoCAD release 12, with ellipses and other curves as polylines within 0.01 mm on paper.

    References
    ----------
    .. [1] ISO 5455:1979, Technical drawings - Scales.
    .. [2] ISO 5456-2:1996, Technical drawings - Projection methods - Part 2: Orthographic representations.
    .. [3] ISO 2768-1:1989, General tolerances - Part 1: Tolerances for linear and angular dimensions without individual tolerance indications.

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model(L=80.0, r=6.0)
    >>> part = m.box(m["L"], 40, 20) - m.cylinder(m["r"], 20, origin=(m["L"] / 2, 20, 0))
    >>> d = sc.Drawing(part, title="Plate", general="m").standard()
    >>> x = d.views["front"].linear((0, 0, 0), (m["L"], 0, 0), along="x")
    >>> h = d.views["top"].holes()
    >>> a = d.section(((0, 20, 0), (0, -1, 0)), "A")
    >>> d.scale_text
    '1:1'
    >>> d.export("plate.pdf")                                 # doctest: +SKIP
    """

    def __init__(self, shape, sheet="A3", projection="first", scale=None, unit=1.0, digits=2, hidden=True, smooth=True, title="", number="", author="", date="", center_lines=True, general=None, material="", finish=""):
        if sheet not in SHEETS:
            raise ValueError(f"unknown sheet {sheet!r}: use {', '.join(SHEETS)}")
        if projection not in ("first", "third"):
            raise ValueError(f"projection={projection!r}: use 'first' or 'third'")
        if scale is not None and not scale > 0 or not unit > 0:
            raise ValueError("scale and unit must be positive")
        if general not in (None, "f", "m", "c", "v"):
            raise ValueError(f"general tolerance class {general!r}: use 'f', 'm', 'c' or 'v'")
        self.shape, self.sheet, self.projection, self.unit, self.digits, self.hidden, self.smooth, self.center_lines, self.general = shape, sheet, projection, unit, digits, hidden, smooth, center_lines, general
        self.fields = dict(title=title, number=number, author=author, date=date, material=material, finish=finish)
        if finish:
            _finish_block(finish, "removal")
        for t in self.fields.values():
            _check_text(t)
        self._scale, self.views, self._sheets, self._short, self._datums, self._table, self._rows = scale, {}, 0, [], [], None, None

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
            for v in self.views.values():                                                # a section or detail makes room
                if v._sheet == self._sheets and v.cell == cell:
                    v.cell = self._free([cell])
        else:
            cell = self._free()
        self.views[name] = v = View(self, name, proj, cell, "" if name in VIEWS else name)
        if perspective is None:
            v._lines += [("trail", *proj.image(t)) for t in getattr(self.shape, "trails", ())]    # of an exploded assembly
        return v

    def _free(self, used=()):
        """Cell for a view without a fixed place: beside the front view, then below and further right."""
        used = [*used, *(v.cell for v in self.views.values() if v._sheet == self._sheets)]
        if not used:
            return 0, 0
        down = -1 if self.projection == "first" else 1
        c = max((c for c, r in used if r == 0), default=0) + 1
        far = max(c for c, _ in used)
        return next(((x, down) for x in range(1, far + 1) if (x, down) not in used), (max(c, 1), 0))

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

    def new_sheet(self):
        """Begin another sheet: views added from now on are placed there.

        Returns
        -------
        Drawing
            This drawing, so that calls can be chained.

        Raises
        ------
        ValueError
            If the sheet before it has no views.

        Notes
        -----
        Every sheet has its own scale. Names of views are used once in the whole drawing. A PDF file has a page for each sheet; SVG and DXF give a file for each.
        """
        if not any(v._sheet == self._sheets for v in self.views.values()):
            raise ValueError("the last sheet has no views yet")
        self._sheets += 1
        return self

    def _check_name(self, name):
        if name in self.views:
            raise ValueError(f"view {name!r} exists already: choose another name")
        _check_text(name)

    def section(self, plane, name="A", up=None, uncut=()):
        """Add a view of the part cut by a plane, with the cut faces hatched.

        Parameters
        ----------
        plane : tuple
            ``(point, normal)``. What is on the side of the normal is taken away, and the rest is seen from there.
        name : str, default "A"
            Letter; the view gets the title "A-A".
        up : tuple, optional
            Upward direction in the drawing. Default: z, or y for a horizontal plane.
        uncut : sequence of str, optional
            Names of parts of an assembly that are drawn whole, as is usual for bolts, nuts and shafts.

        Returns
        -------
        View
            The section view. The plane is marked in all other views that see it from its edge.

        Raises
        ------
        ValueError
            If the name is in use, the plane does not cut any solid, or a name in `uncut` is unknown.

        See Also
        --------
        structcad.api.Shape.section : the cut face alone.
        View.half_section, View.broken_out

        Notes
        -----
        The parts of an assembly are cut one by one and hatched in different directions. Sheets are cut too; their edges are drawn without hatching.
        """
        self._check_name(name)
        if len(plane) != 2 or any(len(tuple(x)) != 3 or any(isinstance(c, (tuple, list)) for c in x) for x in plane):
            raise ValueError(f"section {name}: one plane is needed, (point, normal), not {plane!r}; stepped and aligned sections are not available")
        p, n = (tuple(x) for x in plane)
        parts = _parts(self.shape)
        for q in uncut:
            if q not in {name for _, name, _ in parts}:
                raise ValueError(f"section {name}: no part has the name {q!r}")
        left, cuts, kept = _halves(parts, (p, n), uncut)
        if not any(cuts):
            raise ValueError(f"section {name}: the plane through {tuple(round(_val(c), 9) for c in p)} does not cut a solid")
        d = tuple(-c for c in n)
        proj = Projection(_Placed(left, kept), d, up)
        v = View(self, name, proj, self._free(), f"{name}-{name}")
        v._whole, v._cut, v._plane = parts, _cut_faces(left, cuts, d, up), (p, n)
        v._height = float((np.array([_val(c) for c in p]) - proj.frame[0]) @ proj.frame[3])
        self.views[name] = v
        return v

    def detail(self, view, center, radius, name="B", scale=None):
        """Add an enlarged view of a small region of another view.

        Parameters
        ----------
        view : View or str
            View that shows the region; a section keeps its hatching.
        center : tuple
            Middle of the region, a point in space.
        radius : float or Expr
            Radius of the region in the unit of the model.
        name : str, default "B"
            Letter at the circle in the other view, and title of the new one.
        scale : float, optional
            Size on paper divided by the real size, for example 5. Default: the next usual scale that is at least twice that of the sheet.

        Returns
        -------
        View
            The detail. Dimensions in it have the real values.

        Raises
        ------
        ValueError
            If the name is in use, the scale is not positive, or nothing is in the region.
        """
        self._check_name(name)
        v = self.views[view] if isinstance(view, str) else view
        if v._parent is not None or v.projection._f is not None:
            raise ValueError(f"view {v.name}: a detail is taken from a parallel view that is not a detail itself")
        if scale is not None and not scale > 0:
            raise ValueError("the scale of a detail must be positive")
        c, r = v.projection.image([[_val(x) for x in center]])[0], _val(radius)
        q = View(self, name, v.projection, self._free(), name)
        q._parent, q._region, q._enlarged, q._whole, q._cut = v, _Region(centre=c, radius=r), scale or 0.0, v._whole, v._cut
        if v._cut:
            q._height = v._height
        if not r > 0 or not q._base(1.0):
            raise ValueError(f"detail {name}: nothing is within {r:.6g} of {tuple(round(_val(x), 9) for x in center)}")
        v._letters.append(("circle", name, c, r))
        self.views[name] = q
        return q

    def auxiliary(self, view, face, name="C"):
        """Add a view at right angles to an inclined face, which shows it in its true shape.

        Parameters
        ----------
        view : View or str
            View that sees the face from its edge.
        face : Face or tuple
            Plane face, or the direction of sight: a vector that lies in the drawing plane of the view.
        name : str, default "C"
            Letter at the arrow in the other view, and title of the new one.

        Returns
        -------
        View
            The auxiliary view, turned as if it were unfolded from the other view.

        Raises
        ------
        ValueError
            If the name is in use, the face is not plane, or it is not seen from its edge.

        Notes
        -----
        The view stands in the next free place of the sheet and not in line with the other view; an arrow with the letter gives the direction of sight. The direction follows the parameters of the model, so lengths in it have
        complete derivatives.
        """
        self._check_name(name)
        v = self.views[view] if isinstance(view, str) else view
        if isinstance(face, Face):
            f, part = v._place(face)
            if f.type != "plane":
                raise ValueError(f"auxiliary view {name}: face {f.index} is a {f.type}, not a plane")
            n = _core.surface_def(part[0].model._m, f.index)[4]
            s = 1.0 if np.dot([_val(c) for c in n], next(g for g in part[0].faces if g == f).normal) > 0 else -1.0
            M = part[2]
            d = tuple(sum((-s * float(M[i, j]) * n[j] for j in range(3)), 0.0) for i in range(3))
        else:
            d = _unit(face)
        X, Y, W = v.projection._axes()
        x, y = _dot(d, X), _dot(d, Y)
        if abs(_val(_dot(d, W))) > 1e-9:
            raise ValueError(f"auxiliary view {name}: view {v.name} does not see the face from its edge")
        # the common direction of both views keeps its place on paper, and what is nearer to the eye of the first view lies further along the sight
        e = _unit(_cross(W, d))
        a, b = _val(_dot(e, Y)), _val(y)
        up = tuple(_dot(e, Y) * p + y * q for p, q in zip(e, W)) if math.hypot(a, b) > 1e-9 else W
        proj = Projection(self.shape, d, up)
        q = View(self, name, proj, self._free(), name)
        k = np.array([_val(x), _val(y)])
        v._letters.append(("arrow", name, k / np.linalg.norm(k)))
        self.views[name] = q
        return q

    def shorten(self, axis, start, end, gap=6.0):
        """Leave out a part of constant section of a long part, in all views that see its length.

        Parameters
        ----------
        axis : {"x", "y", "z"}
            Axis of the model along which the part is long.
        start, end : float or Expr
            Coordinates between which nothing is drawn.
        gap : float, default 6
            Distance of the break lines on paper in mm.

        Returns
        -------
        Drawing
            This drawing, so that calls can be chained.

        Raises
        ------
        ValueError
            If the interval is empty or meets another one. When the drawing is written: if something begins, ends or is inclined in what is left out.

        Notes
        -----
        Dimensions keep their real values, also across the break. The views stay in line with each other. The isometric view, details and auxiliary views that do not have the axis along the paper show the whole part.
        """
        if axis not in ("x", "y", "z"):
            raise ValueError(f"axis={axis!r}: use 'x', 'y' or 'z'")
        a, b = _val(start), _val(end)
        if not b > a:
            raise ValueError(f"shorten: the part from {a:.6g} to {b:.6g} is empty")
        k = "xyz".index(axis)
        for i, c, d, _ in self._short:
            if i == k and a < _val(d) and _val(c) < b:
                raise ValueError(f"shorten: the part from {a:.6g} to {b:.6g} meets that from {_val(c):.6g} to {_val(d):.6g}")
        self._short.append((k, start, end, float(gap)))
        return self

    def _bill(self):
        if isinstance(self.shape, Shape):
            raise ValueError("a parts list needs an assembly")
        if self._rows is None:
            self._rows = self.shape.bill()
        return self._rows

    def parts_list(self, materials=None):
        """Put a parts list above the title block of the first sheet.

        Parameters
        ----------
        materials : dict, optional
            ``{name of a part: (material, density)}``, see :meth:`structcad.assembly.Product.bill`. With densities the list has the masses.

        Returns
        -------
        Drawing
            This drawing, so that calls can be chained.

        Raises
        ------
        ValueError
            If the drawing is not one of an assembly.

        See Also
        --------
        View.balloons
        """
        self._bill()
        self._table = self._rows = self.shape.bill(materials)
        for r in self._table:
            _check_text(r.name + r.material)
        return self

    # -- the sheet
    def _block(self, k):
        """Height of the title block with the parts list."""
        more = any(self.fields[n] for n in ("material", "finish")) or self.general
        return BLOCK[1] + (12 if more else 0) + (7 * (len(self._table) + 1) if self._table and k == 0 else 0)

    def _layout(self, k=0):
        """Scale, primitives in place."""
        if not self.views:
            self.standard()
        every = list(self.views.values())
        views = [v for v in every if v._sheet == k]
        if not views:
            raise ValueError(f"sheet {k + 1} has no views")
        for v in views:                                                                  # cutting planes seen from their edge
            v._marks = []
            o, x, y, w = v.projection.frame
            for q in every:
                if q._cut and q._parent is None and q is not v and v.projection._f is None and v.name != "iso" and v._parent is None:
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
            if not self._scale and not self._may_fit(views, s * self.unit, hi - lo):
                continue
            r = self._fit(views, s * self.unit, lo, hi, self._block(k))
            if r:
                return s, r
        if self._scale:
            raise ValueError(f"the views do not fit on {self.sheet} at the scale {_ratio(self._scale)}: use a smaller scale or a larger sheet")
        raise ValueError(f"the views and dimensions do not fit on {self.sheet} at any scale: use a larger sheet or fewer views")

    def _may_fit(self, views, s, room):
        """Quick test with the boxes of the views alone."""
        for k in (0, 1):
            size = {}
            for v in views:
                S = v._scale(s)
                a, b = (v._at(S, q) for q in v._box())
                size[v.cell[k]] = max(size.get(v.cell[k], 0.0), (b - a)[k])
            if sum(size.values()) + 12 * (len(size) - 1) > room[k]:
                return False
        return True

    def _fit(self, views, s, lo, hi, block):
        """Views in columns and rows; those in line with the front view share its coordinate."""
        P = [v._prims(s) for v in views]
        B = [_extent(p) for p in P]
        shift = []
        for v, (a, b) in zip(views, B):
            _, x, y, w = v.projection.frame
            flat = v.projection._f is None and v._parent is None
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
        if (total > room + 1e-9).any():
            return None
        left = room - total
        q = [d + np.array([at[0][v.cell[0]], at[1][v.cell[1]]]) for v, d in zip(views, shift)]
        for f, g in ((0.5, 0.5), (0.5, 1.0), (0.0, 0.5), (0.0, 1.0)):                    # in the middle, else as far as needed from the title block
            base = lo + left * (f, g)
            if all((a + base + z)[1] > 10 + block + 3 or (b + base + z)[0] < W - 10 - BLOCK[0] - 3 for (a, b), z in zip(B, q)):
                return [r for p, z in zip(P, q) for r in _moved(p, base + z)]
        return None

    @property
    def scale_text(self):
        """Scale of the first sheet as written in the title block.

        Returns
        -------
        str
            For example "1:2".
        """
        return _ratio(self._layout()[0])

    def _paper(self, k=0):
        s, out = self._layout(k)
        crowded = [f"{v.name}: {t}" for v in self.views.values() if v._sheet == k for t in v._crowded]
        if crowded:
            _warn(f"no free place for {len(crowded)} texts, which cover others ({'; '.join(crowded[:3])}): use a larger sheet or scale, or place them with offset= or at=")
        W, H = SHEETS[self.sheet]
        line = lambda *q: out.append(("SHEET", "line", np.array(q[:2], float), np.array(q[2:], float)))
        text = lambda x, y, t, h=TEXT: out.append(("SHEET", "text", np.array([x, y], float), h, 0.0, "start", t))
        for a, b, c, d in ((20, 10, W - 10, 10), (W - 10, 10, W - 10, H - 10), (W - 10, H - 10, 20, H - 10), (20, H - 10, 20, 10)):
            line(a, b, c, d)
        x, y = W - 10 - BLOCK[0], 10
        line(x, y, x, y + 32), line(x, y + 32, W - 10, y + 32), line(x, y + 16, W - 10, y + 16), line(x + 120, y, x + 120, y + 32)
        line(x + 60, y, x + 60, y + 16), line(x + 150, y, x + 150, y + 32)
        fields = [(0, 16, "Title", self.fields["title"], 5.0, 116), (0, 0, "Author", self.fields["author"], TEXT, 56), (60, 0, "Date", self.fields["date"], TEXT, 56),
                  (120, 16, "Scale", _ratio(s), TEXT, 26), (120, 0, "Sheet", self.sheet + (f"  {k + 1}/{self._sheets + 1}" if self._sheets else ""), TEXT, 26), (150, 0, "Number", self.fields["number"], TEXT, 26)]
        top = y + 32
        if self._block(1) > BLOCK[1]:
            line(x, top, x, top + 12), line(x, top + 12, W - 10, top + 12), line(x + 60, top, x + 60, top + 12), line(x + 120, top, x + 120, top + 12)
            fields += [(0, 28, "General tolerances", f"ISO 2768-{self.general}" if self.general else "", TEXT, 56), (60, 28, "Material", self.fields["material"], TEXT, 56)]
            text(x + 122, top + 8.5, "Surfaces", 1.8)
            if self.fields["finish"]:
                b = _finish_block(self.fields["finish"], "removal")
                out += [("SHEET", *q[1:]) for q in b.make(np.array([x + 134, top + 1]))]
            top += 12
        for u, v, label, t, h, room in fields:
            text(x + u + 2, y + v + (12 if v != 28 else 12.5), label, 1.8)
            text(x + u + 2, y + v + (4 if v != 28 else 6), t, min(h, h * room / max(_width(t, h), 1e-9)))    # long texts get smaller letters
        # the sign of the projection: a truncated cone and its view from the small end
        f = 1 if self.projection == "first" else -1
        c, a = np.array([x + 165 + 6 * f, y + 24.0]), x + 165 - 6 * f
        out.extend(("SHEET", "arc", c, r, 0.0, 2 * math.pi) for r in (2.0, 4.0))
        q = [np.array([a + u, y + 24.0 + v]) for u, v in ((-4, -2), (4, -4), (4, 4), (-4, 2))]
        out.extend(("SHEET", "line", q[i], q[(i + 1) % 4]) for i in range(4))
        if self._table and k == 0:                                                       # the first item at the bottom, so that others can be added above
            heavy = any(r.mass is not None for r in self._table)
            cols = [(0, 14, "Item"), (14, 14, "Quantity"), (28, 82 if heavy else 107, "Name"), (110 if heavy else 135, 45, "Material")] + ([(155, 25, "Mass")] if heavy else [])
            n = len(self._table) + 1
            rows = [[label for *_, label in cols]] + [[str(r.number), str(r.count), r.name, r.material] + ([f"{r.count * r.mass:.4g}" if r.mass is not None else ""] if heavy else []) for r in self._table]
            for i, r in enumerate(rows):
                for (u, w, _), t in zip(cols, r):
                    h = 2.5 if i == 0 else TEXT
                    text(x + u + 1.5, top + 7 * i + 1.8, t, min(h, h * (w - 3) / max(_width(t, h), 1e-9)))
                line(x, top + 7 * (i + 1), W - 10, top + 7 * (i + 1))
            for u in [u for u, *_ in cols]:
                line(x + u, top, x + u, top + 7 * n)
        return out, np.zeros(2), np.array([W, H], float)

    def export(self, path, associative=False):
        """Write the drawing.

        Parameters
        ----------
        path : str
            File; the extension ``.svg``, ``.pdf`` or ``.dxf`` gives the format. All have the real size of the sheet in millimetres.
        associative : bool, default False
            DXF: write dimensions as DIMENSION entities, which programs measure again when the geometry is stretched. Otherwise they are lines and texts.

        Returns
        -------
        str or list of str
            The path; several paths if the drawing has more than one sheet and the format is SVG or DXF.

        Raises
        ------
        ValueError
            If the extension is unknown, if `associative` is asked for another format than DXF, if the views do not fit on the sheet, or if a tolerance frame names a datum that is not defined.

        Warns
        -----
        UserWarning
            If a text could not be placed without covering another one.

        Notes
        -----
        A drawing without views gets the standard ones.

        A DIMENSION entity has the points between which it is measured, a style with the factor from paper to model, and the text with ``<>`` in the place of the number; a block shows it to programs that do not make
        their own. Dimensions across a break, callouts with several lines and dimensions with a pattern without the sign for the diameter keep a fixed text or stay lines. Release 12 has no link from a dimension to a certain line: a program
        moves the points of the dimension together with the geometry if both are selected.
        """
        used = {x for v in self.views.values() for a in v.annotations for x in getattr(a, "datums", ())}
        if used - set(self._datums):
            raise ValueError(f"a tolerance names datum {', '.join(sorted(used - set(self._datums)))}, which no view defines: use datum()")
        if os.path.splitext(str(path))[1].lower() not in (".svg", ".pdf", ".dxf"):
            raise ValueError(f"{path}: drawings are written as .svg, .pdf or .dxf")
        return write_files(path, [self._paper(k) for k in range(self._sheets + 1)], associative, self.digits)

    def _repr_svg_(self):
        pages = [self._paper(k) for k in range(self._sheets + 1)]
        if len(pages) == 1:
            p, lo, hi = pages[0]
            return _svg(_plain(p), lo, hi)
        h = pages[0][2][1] + 5                                                           # one above the other
        prims = [q for i, (p, _, _) in enumerate(pages) for q in _moved(_plain(p), np.array([0, h * (len(pages) - 1 - i)]))]
        return _svg(prims, np.zeros(2), np.array([pages[0][2][0], h * len(pages) - 5]))


def _ratio(s):
    return f"{s:.6g}:1" if s >= 1 else f"1:{1 / s:.6g}"
