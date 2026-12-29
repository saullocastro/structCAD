"""Still pictures of shapes, assemblies and meshes, without a display: shading, soft shadows, ambient occlusion, crisp edges, transparent parts, and
fields with a legend. The pictures are computed with numpy; matplotlib writes legends, labels and files."""
import io
import numpy as np
from . import _core
from ._extras import needed_by
from .gltf import _GREY
from .io import Assembly, color_of, parse_color
from .tess import tessellate
from .view import _BLUE, _RIM, _SIGNED, _TRI

_INK = "#1b2027"


def _linear(c):
    c = np.asarray(c, np.float32)
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055)**2.4).astype(np.float32)


def _srgb(c):
    c = np.clip(c, 0, 1)
    return np.where(c <= 0.0031308, 12.92 * c, 1.055 * np.maximum(c, 1e-9)**(1 / 2.4) - 0.055)


def _unit(v):
    return v / np.maximum(np.linalg.norm(v, axis=-1, keepdims=True), 1e-30)


def _ramp(colors, n=256):
    """Table of n colours through the given ones."""
    c = np.array([parse_color(q) for q in colors])
    x = np.linspace(0, len(c) - 1, n)
    return np.stack([np.interp(x, np.arange(len(c)), c[:, k]) for k in range(3)], 1)


def _table(cmap, lo, hi):
    if cmap is None:
        cmap = _SIGNED if lo < 0 < hi else _BLUE[::-1] if hi <= 0 and lo < 0 else _BLUE
    if isinstance(cmap, str):
        with needed_by("a colour map given by its name"):
            from matplotlib import colormaps
        return colormaps[cmap](np.linspace(0, 1, 256))[:, :3]
    return _ramp(cmap)


def _fragments(P, W, H, chunk=3_000_000):
    """Pixels whose centre lies in the triangles P (n, 3, 2): yields (triangle, pixel, barycentric coordinates of corners 1 and 2) in pieces."""
    P = P.astype(np.float64)
    y = P[..., 1]
    r0 = np.maximum(np.ceil(y.min(1) - 0.5), 0).astype(np.intp)
    r1 = np.minimum(np.floor(y.max(1) - 0.5), H - 1).astype(np.intp)
    e1, e2 = P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]
    det = e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0]
    ok = np.flatnonzero((r1 >= r0) & (np.abs(det) > 1e-12) & (P[..., 0].max(1) > 0) & (P[..., 0].min(1) < W))
    rows = (r1 - r0 + 1)[ok]
    # l_i = a_i x + b_i y + c_i for the three corners
    A = np.empty((len(P), 3, 3))
    with np.errstate(divide="ignore", invalid="ignore"):
        A[:, 1] = np.stack([e2[:, 1], -e2[:, 0], e2[:, 0] * P[:, 0, 1] - e2[:, 1] * P[:, 0, 0]], 1) / det[:, None]
        A[:, 2] = np.stack([-e1[:, 1], e1[:, 0], e1[:, 1] * P[:, 0, 0] - e1[:, 0] * P[:, 0, 1]], 1) / det[:, None]
        A[:, 0] = -A[:, 1] - A[:, 2]
    A[:, 0, 2] += 1
    ends = np.cumsum(rows)
    start = 0
    while start < len(ok):
        stop = max(start + 1, int(np.searchsorted(ends, (ends[start - 1] if start else 0) + 400_000)))
        t = np.repeat(ok[start:stop], rows[start:stop])
        first = np.repeat(np.cumsum(rows[start:stop]) - rows[start:stop], rows[start:stop])
        r = r0[t] + np.arange(len(t)) - first
        a, c = A[t, :, 0], A[t, :, 1] * (r + 0.5)[:, None] + A[t, :, 2] + 1e-9
        with np.errstate(divide="ignore", invalid="ignore"):
            x = -c / a
        lo = np.where(a > 0, x, np.where((a == 0) & (c < 0), np.inf, -np.inf)).max(1)
        hi = np.where(a < 0, x, np.inf).min(1)
        lo = np.maximum(np.ceil(np.clip(lo, -1, W + 1) - 0.5), 0).astype(np.intp)
        hi = np.minimum(np.floor(np.clip(hi, -1, W + 1) - 0.5), W - 1).astype(np.intp)
        n = np.maximum(hi - lo + 1, 0)
        cut = np.cumsum(n)
        i = 0
        while i < len(n):
            j = max(i + 1, int(np.searchsorted(cut, (cut[i - 1] if i else 0) + chunk)))
            m = n[i:j]
            q = np.repeat(np.arange(i, j), m)
            if len(q):
                col = lo[q] + np.arange(len(q)) - np.repeat(np.cumsum(m) - m, m)
                T, s = t[q], col + 0.5
                yield T, r[q] * W + col, (a[q, 1] * s + c[q, 1]).astype(np.float32), (a[q, 2] * s + c[q, 2]).astype(np.float32)
            i = j
        start = stop


class Picture:
    """A finished picture, the result of :meth:`Scene.render`.

    A notebook shows it by itself if it is the last value of a cell.

    Parameters
    ----------
    pixels : numpy.ndarray
        Colours from 0 to 255, shape (height, width, 3), or (height, width, 4) with a transparent background.
    project : callable
        Function of points (n, 3) that returns their pixels (n, 2), x to the right and y down.

    Attributes
    ----------
    pixels : numpy.ndarray
        Colours as above.
    project : callable
        Function as above.

    See Also
    --------
    Scene
    """

    def __init__(self, pixels, project):
        self.pixels, self.project = pixels, project

    def __repr__(self):
        return f"<Picture {self.pixels.shape[1]} x {self.pixels.shape[0]}>"

    def _bytes(self, kind, **options):
        with needed_by("a picture file"):
            from PIL import Image
        f = io.BytesIO()
        Image.fromarray(self.pixels).save(f, kind, **options)
        return f.getvalue()

    def _repr_mimebundle_(self, include=None, exclude=None):
        if self.pixels.shape[2] == 4:
            return {"image/png": self._bytes("png", optimize=True)}
        return {"image/jpeg": self._bytes("jpeg", quality=88, subsampling=0, optimize=True)}

    def export(self, path, **options):
        """Write the picture to a file.

        Parameters
        ----------
        path : str or path-like
            File name; the ending gives the format, for example ``.png``, ``.jpg`` or ``.webp``.
        **options
            Options of Pillow for this format, for example ``quality=85``.

        Returns
        -------
        str or path-like
            ``path``.

        Raises
        ------
        ValueError
            If the format is not known, or cannot be transparent although the picture is.
        """
        with needed_by("a picture file"):
            from PIL import Image
        if self.pixels.shape[2] == 4 and str(path).lower().endswith((".jpg", ".jpeg")):
            raise ValueError("a JPEG file cannot be transparent: give the scene a background, or use .png or .webp")
        Image.fromarray(self.pixels).save(path, **options)
        return path


class Scene:
    r"""Collects shapes and meshes and draws them.

    See :doc:`/export`.

    Parameters
    ----------
    view : tuple of float, default (25, -55)
        Elevation and azimuth of the eye in degrees. With (0, -90) x points to the right and z up.
    background : str, tuple or None, default "white"
        A colour, ``"studio"`` for a light gradient, or None for a transparent picture.
    ground : bool or float, default False
        Draws the shadow on a horizontal plane below the scene; a number is its height z.
    perspective : float, optional
        Distance of the eye as a multiple of the size of the scene, for example 3. None, the default, gives a parallel projection.
    light : tuple of float, default (52, -35)
        Elevation above the horizon and azimuth of the main light, degrees; the azimuth counts from the direction of the eye.

    See Also
    --------
    structcad.view.show : Interactive views.
    structcad.api.Shape.project : Drawings with exact hidden lines.

    Notes
    -----
    Triangles come from :func:`structcad.tess.tessellate`, with the exact normals of the surfaces, or from the elements of a mesh. For every sample of
    the picture the nearest triangle is found with a depth buffer [1]_; transparent parts are sorted by depth in every sample and laid over each other.

    The light that reaches a point from the sky is the mean over directions :math:`\omega_i` distributed evenly with the weight of a diffuse surface,

    .. math::
        A(x) = \frac{\sum_i V(x, \omega_i) \max(0, n \cdot \omega_i)}{\sum_i \max(0, n \cdot \omega_i)}

    where the visibility :math:`V` is 0 if something lies between the point and the sky. It is read from one depth map for each direction. This is ambient
    occlusion computed as in [2]_, with real geometry and not from the picture. The main light has a size of a few degrees, and the same method with
    directions inside this cone gives soft shadows. Transparent parts cast a shadow in proportion to their opacity in neither: they are left out.

    Depth maps have a finite resolution: contact shadows smaller than about 1/250 of the scene are lost. Fields are drawn with the colours of the legend, slightly
    darkened by light and shadow; values are read from the colour, not from the brightness.

    References
    ----------
    .. [1] E. Catmull, "A subdivision algorithm for computer display of curved surfaces", PhD thesis, University of Utah, 1974.
    .. [2] M. Pharr and S. Green, "Ambient occlusion", in R. Fernando (ed.), *GPU Gems*, chapter 17, Addison-Wesley, 2004.

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.render import Scene
    >>> part = sc.Model().box(3, 2, 1).fillet(0.2)
    >>> picture = Scene(ground=True).add(part, color="#5b8fc7").render(300)      # doctest: +SKIP
    >>> picture.export("part.png")                                                 # doctest: +SKIP
    """

    def __init__(self, view=(25, -55), background="white", ground=False, perspective=None, light=(52, -35)):
        e, a = np.radians(view)
        z = np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])
        x = np.array([-np.sin(a), np.cos(a), 0.0])
        self._R = np.array([x, np.cross(z, x), z])
        self.background, self.ground, self.perspective = background, ground, perspective
        b, c = np.radians(light[0]), a + np.radians(light[1])
        self._light = np.array([np.cos(b) * np.cos(c), np.cos(b) * np.sin(c), np.sin(b)])
        self._parts, self._lines, self._labels, self._legend, self._facets = [], [], [], None, {}

    def add(self, what, color=_GREY, colors=None, opacity=1.0, field=None, cmap=None, limits=None, legend=None, levels=None, displacements=None, X=None,
            at=(0, 0, 0), edges=True, elements=None, gloss=0.35, faces=None, clip=None, deflection=None):
        """Add a shape, an assembly or a mesh.

        Parameters
        ----------
        what : Shape, Assembly or FEMesh
            Solids, sheets or wires. Of a solid mesh its surface is drawn. A mesh of :func:`structcad.mesh.from_arrays` has the colours of its sets, as in :func:`structcad.view.show_mesh`.
        color : str or tuple, default light grey
            Colour of faces without another one; of wires the colour of the lines.
        colors : dict, optional
            ``{tag: colour}``, see :func:`structcad.io.color_of`; for an assembly also ``{name of a part: colour}``.
        opacity : float, default 1
            From 0, invisible, to 1.
        field : array (n_nodes,), optional
            Values at the nodes of a mesh, shown as colours.
        cmap : str or list, optional
            Name of a colour map of matplotlib, or a list of colours. The default is one hue for values of one sign, and two hues about zero for both.
        limits : tuple of float, optional
            Smallest and largest value of the colours; the range of the field by default. Values outside get the colour of the limit.
        legend : str, optional
            Title of the legend, with the unit. No legend is drawn without it.
        levels : int, optional
            Number of bands of colour; smooth by default.
        displacements : array (n_nodes, 3), optional
            Moves the nodes of a mesh.
        X : array (n_nodes, 3), optional
            Positions of the nodes instead of those of the mesh.
        at : tuple of 3 floats, default (0, 0, 0)
            Moves the part in the picture.
        edges : bool or float, default True
            Draws the edges of the shape; a number is the width in pixels of a picture 1200 pixels wide.
        elements : bool or float, optional
            Draws the outlines of the elements of a mesh, by default without a field; a number is the width as for `edges`.
        gloss : float, default 0.35
            Strength of the highlight, from 0 to 1.
        faces : callable, optional
            ``rule(face) -> bool``: only these faces and their edges are drawn. In a mesh without a shape a face is what belongs to the same sets, with their names in ``face.tags``.
        clip : tuple, optional
            ``(point, normal)``: what lies on the side of the normal is cut away. The cut is open: use a cut with a solid for a closed one.
        deflection : float, optional
            Largest distance of the triangles from a shape; default 1/1000 of its size.

        Returns
        -------
        Scene
            This scene, so that calls can be chained.

        Raises
        ------
        ValueError
            If a field or displacements are given for a shape, or an array has the wrong length or values that are not finite.
        """
        from .mesh import FEMesh
        at = np.asarray(at, float)
        if isinstance(what, Assembly):
            for shape, name, M in what.placed():
                self._shape(shape, (colors or {}).get(name, color), colors, opacity, at, edges, gloss, faces, clip, deflection, M)
            return self
        if not isinstance(what, FEMesh):
            if field is not None or displacements is not None or X is not None:
                raise ValueError("fields, displacements and positions belong to a mesh, not to a shape")
            self._shape(what, color, colors, opacity, at, edges, gloss, faces, clip, deflection, None)
            return self
        mesh, n = what, len(what.nodes)
        Y = np.array(mesh.nodes if X is None else X, float)
        for a, want, name in ((Y, (n, 3), "X"), (field, (n,), "field"), (displacements, (n, 3), "displacements")):
            if a is not None and np.shape(a) != want:
                raise ValueError(f"{name} must have the shape {want}, not {np.shape(a)}")
            if a is not None and not np.isfinite(a).all():
                raise ValueError(f"{name} has values that are not finite numbers")
        Y = Y + (0 if displacements is None else displacements) + at
        table = None
        if field is not None:
            field = np.asarray(field, float)
            lo, hi = (float(field.min()), float(field.max())) if limits is None else map(float, limits)
            if limits is None and lo < 0 < hi and cmap is None:
                lo, hi = -max(-lo, hi), max(-lo, hi)
            table = _table(cmap, lo, hi)
            if levels:
                table = _table(cmap, lo, hi)[np.linspace(0, 255, levels).round().astype(int)]
            s = np.clip((field - lo) / ((hi - lo) or 1), 0, 1)
            if legend:
                self._legend = (legend, lo, hi, table)
        width = 0.5 if elements is None and field is None or elements is True else float(elements or 0)
        owners, normals, every = {}, {}, () if mesh._sets is not None else mesh.shape.faces
        if mesh._sets is not None:                                    # no shape: elements with the same sets take the place of a face
            from .patches import patches
            shown, lines, border, _ = patches(mesh, Y - at)
            own = field is None and colors is None and color == _GREY
        for f in [f for f in (shown if mesh._sets is not None else every) if faces is None or faces(f)]:
            if mesh._sets is None:
                for e in f.edges:
                    owners.setdefault(e.index, []).append(f.index)
                cells, smooth, hue = mesh.cells_of(f).values(), (), None
            else:
                cells, smooth, hue = f.cells, f.smooth, f.color if own else None
            tri = np.concatenate([c[:, _TRI[c.shape[1]]].reshape(-1, 3) for c in cells])
            shift = np.concatenate([np.repeat(g * n, len(_TRI[c.shape[1]])) for c, g in zip(cells, smooth)])[:, None] if smooth else 0     # a node has one normal for each smooth part
            v, t = np.unique(tri + shift, return_inverse=True)
            v, t = v % n, t.reshape(-1, 3)
            N = np.zeros((len(v), 3))
            A = np.cross(Y[tri[:, 1]] - Y[tri[:, 0]], Y[tri[:, 2]] - Y[tri[:, 0]])
            for j in range(3):
                np.add.at(N, t[:, j], A)
            if mesh._sets is None:
                full = np.zeros(Y.shape)
                full[v] = _unit(N)
                normals[f.index] = f.type, full
            self._faces(Y[v], _unit(N), t, parse_color(color_of(f.tags, colors) or hue or color), opacity, gloss, None if field is None else (s[v], table), clip)
            if width:
                r = np.concatenate([np.concatenate([np.c_[c[:, a], c[:, b]] for a, b in zip(q, q[1:])]) for c in cells for q in [_RIM[c.shape[1]]]])
                r = np.unique(np.sort(r, axis=1), axis=0)
                self._segments(Y[r[:, 0]], Y[r[:, 1]], _INK, width, 0.55, opacity, clip)
        if edges and mesh._sets is not None:
            w = 1.2 if edges is True else float(edges)
            if faces is None and len(border):
                q = np.concatenate([border[border[:, 2] < 0][:, :2], *(border[border[:, 2] >= 0][:, k] for k in ([0, 2], [2, 1]))])
                self._segments(Y[q[:, 0]], Y[q[:, 1]], _INK, w, 1.0, opacity, clip)
            for f in lines if faces is None else ():
                for c in f.cells:
                    c = c[:, [0, 2, 1]] if c.shape[1] == 3 else c
                    c = color_of(f.tags, colors) or (f.color if own else None) or (_INK if shown else color), Y[c[:, :-1].ravel()], Y[c[:, 1:].ravel()]
                    self._segments(*c[1:], c[0], w, 1.0, 1.0, clip)
        elif edges:
            for e in mesh.shape.edges:
                if e.index in mesh._e and (e.index in owners or not every):
                    c = mesh._e[e.index]
                    c = c[:, [0, 2, 1]] if c.shape[1] == 3 else c
                    i, j = c[:, :-1].ravel(), c[:, 1:].ravel()
                    wire = not every
                    strength = 1.0 if wire else _strength([normals[k] for k in owners[e.index]], np.r_[i, j[-1]], 0.3)
                    if strength:
                        self._segments(Y[i], Y[j], color if wire else _INK, 1.2 if edges is True else float(edges), strength, 1.0 if wire else opacity, clip)
        return self

    def label(self, point, text, offset=(40, -40), size=11, color=_INK, align=None):
        """Add a text with a thin line to a point.

        Parameters
        ----------
        point : tuple of 3 floats
            Point in the scene.
        text : str
            Text; mathematics between dollar signs as in matplotlib.
        offset : tuple of 2 floats, default (40, -40)
            Position of the text from the point to the right and down, in pixels of a picture 1000 pixels wide.
        size : float, default 11
            Size of the letters in points, for a picture 1000 pixels wide.
        color : str or tuple, default dark grey
            Colour of the text and the line.
        align : {"left", "center", "right"}, optional
            Side of the text that is at the offset; by default the one nearest to the point.

        Returns
        -------
        Scene
            This scene.
        """
        self._labels.append((np.asarray(point, float), text, offset, size, color, align))
        return self

    def curve(self, points, color=_INK, width=1.5, arrow=False, hidden=False):
        """Add a line through points.

        Parameters
        ----------
        points : array (n, 3)
            Points.
        color : str or tuple, default dark grey
            Colour.
        width : float, default 1.5
            Width in pixels of a picture 1200 pixels wide; it grows with the picture.
        arrow : bool, default False
            Draws a solid arrowhead at the last point, with 6 times the width.
        hidden : bool, default False
            Draws the line also where it lies behind something.

        Returns
        -------
        Scene
            This scene.
        """
        P = np.asarray(points, float)
        self._lines.append((P[:-1], P[1:], np.array(parse_color(color)), width, 1.0, "over" if hidden else "opaque", arrow))
        return self

    # ------------------------------------------------------------------------------------------------------------ collecting
    def _shape(self, s, color, colors, opacity, at, edges, gloss, faces, clip, deflection, M):
        move = (lambda P: P + at) if M is None else (lambda P: P @ M[:3, :3].T + M[:3, 3] + at)
        turn = (lambda N: N) if M is None else (lambda N: N @ M[:3, :3].T)
        w = 1.2 if edges is True else float(edges)
        if s.dim < 2:
            for e in s.edges:
                P = move(np.array([e.point_at(q) for q in np.linspace(0, 1, 2 if e.type == "line" else 97)]))
                self._segments(P[:-1], P[1:], color, w, 1.0, 1.0, clip)
            return
        key = id(s), deflection                                       # parts of assemblies are often repeated; the shape is kept too, else another one could get its number
        if key not in self._facets:
            self._facets[key] = tessellate(s, np.linalg.norm(np.ptp(np.array(s.bbox), axis=0)) / 1000 if deflection is None else deflection, 0.09), s
        F = self._facets[key][0]
        info = {f.index: f for f in s.faces}
        keep = {i for i, f in info.items() if faces is None or faces(f)}
        owners = {}
        for i in keep:
            for e in info[i].edges:
                owners.setdefault(e.index, []).append(i)
        used = set(owners)
        normals = {}
        for f, t, v, n in F.faces:
            if f in keep:
                self._faces(move(F.nodes[v]), turn(n), t, parse_color(color_of(info[f].tags, colors) or color), opacity, gloss, None, clip)
                full = np.zeros(F.nodes.shape)
                full[v] = n
                normals[f] = info[f].type, full
        if w:
            for e, i in F.edges.items():
                if e in used:
                    P = move(F.nodes[i])
                    strength = _strength([normals[f] for f in owners[e] if f in normals], i, 0.02)
                    if strength:
                        self._segments(P[:-1], P[1:], _INK, w, strength, opacity, clip)

    def _faces(self, X, N, T, color, opacity, gloss, field, clip):
        X, N, T = np.asarray(X, float), np.asarray(N, float), np.asarray(T)
        s = None if field is None else np.asarray(field[0], float)
        if clip is not None:
            X, N, T, s = _clip(X, N, T, s, clip)
        if len(T):
            self._parts.append(dict(X=X, N=N, T=T, color=np.array(color), opacity=float(opacity), gloss=float(gloss), s=s, table=None if field is None else field[1]))

    def _segments(self, A, B, color, width, alpha, opacity, clip):
        if clip is not None:
            p, n = np.asarray(clip[0], float), _unit(np.asarray(clip[1], float))
            a, b = (A - p) @ n, (B - p) @ n
            keep = (a <= 0) | (b <= 0)
            A, B, a, b = A[keep], B[keep], a[keep], b[keep]
            with np.errstate(divide="ignore", invalid="ignore"):
                C = A + (a / (a - b))[:, None] * (B - A)
            A, B = np.where((a > 0)[:, None], C, A), np.where((b > 0)[:, None], C, B)
        if len(A):
            self._lines.append((A, B, np.array(parse_color(color)), width, alpha, "opaque" if opacity >= 1 else "glass", False))

    # ------------------------------------------------------------------------------------------------------------ drawing
    def render(self, width=1200, height=None, box=None, margin=0.04, samples=2, quality=1.0):
        """Draw the scene.

        Parameters
        ----------
        width : int, default 1200
            Width in pixels.
        height : int, optional
            Height; by default as the scene needs.
        box : array (2, 3), optional
            Corners of a box that must fit, instead of the parts, so that several pictures have the same scale.
        margin : float, default 0.04
            Empty border as a part of the width of the scene.
        samples : int, default 2
            Samples in a pixel along each direction, for smooth edges.
        quality : float, default 1
            Number of directions of light relative to the default of 72 for the sky and 20 for the main light.

        Returns
        -------
        Picture

        Raises
        ------
        ValueError
            If the scene is empty.
        """
        if not self._parts and not self._lines:
            raise ValueError("the scene is empty: add a shape or a mesh first")
        P = np.concatenate([p["X"] for p in self._parts] + [q for l in self._lines for q in l[:2]]) if box is None else np.asarray(box, float)
        lo, hi = P.min(0), P.max(0)
        centre, size = (lo + hi) / 2, float(np.linalg.norm(hi - lo)) or 1.0
        if box is not None:
            P = np.array([[box[i][0], box[j][1], box[k][2]] for i in (0, 1) for j in (0, 1) for k in (0, 1)], float)
        R, D = self._R, None if self.perspective is None else self.perspective * size

        def eye(X):
            q = (X - centre) @ R.T
            iz = np.ones(len(q)) if D is None else D / np.maximum(D - q[:, 2], 1e-3 * D)
            return np.c_[q[:, :2] * iz[:, None], q[:, 2]], iz
        q = eye(P)[0]
        a, b = q[:, :2].min(0), q[:, :2].max(0)
        pad = margin * (b - a).max()
        a, b = a - pad, b + pad
        bar = int(0.13 * width) if self._legend else 0
        inner = width - bar
        if height is None:
            height = int(np.ceil(inner * (b - a)[1] / (b - a)[0]))
        k = int(samples)
        scale = min(inner / (b - a)[0], height / (b - a)[1])
        mid, W, H = (a + b) / 2, width * k, height * k

        def pixel(X):
            q, iz = eye(np.asarray(X, float).reshape(-1, 3))
            return np.c_[inner / 2 + (q[:, 0] - mid[0]) * scale, height / 2 - (q[:, 1] - mid[1]) * scale], q[:, 2], iz
        parts = list(self._parts)
        if self.ground is not False:
            z = lo[2] if self.ground is True else float(self.ground)
            g = 4 * size
            X = np.array([[-g, -g, 0], [g, -g, 0], [g, g, 0], [-g, g, 0]]) + [centre[0], centre[1], z - 1e-4 * size]
            if D is not None:                                          # only what lies in front of the eye has a picture
                far = 0.9 * D - (X - centre) @ R[2]
                X = np.array([q for i in range(4) for j in [(i + 1) % 4] for q in ([X[i]] if far[i] > 0 else []) + ([X[i] + far[i] / (far[i] - far[j]) * (X[j] - X[i])] if far[i] * far[j] < 0 else [])])
            parts.append(dict(X=X, N=np.tile([0, 0, 1.0], (len(X), 1)), T=np.array([[0, i, i + 1] for i in range(1, len(X) - 1)]), color=np.ones(3), opacity=1.0, gloss=0.0, s=None, table=None, ground=True))
        if not parts:                                                  # only lines: a triangle that is not seen
            parts = [dict(X=np.array([centre]), N=np.array([[0, 0, 1.0]]), T=np.zeros((1, 3), int), color=np.ones(3), opacity=0.0, gloss=0.0, s=None, table=None)]
        S = _Soup(parts)
        xy, depth, iz = pixel(S.X)
        xy = xy * k
        solid = S.opacity[S.part] >= 1
        zbuf, tri = np.full(W * H, -np.inf, np.float32), np.full(W * H, -1, np.int32)
        b1, b2 = np.zeros(W * H, np.float32), np.zeros(W * H, np.float32)

        def hits(which):
            T = S.T[which]
            Z, I = depth[T], iz[T]
            for t, p, u, v in _fragments(xy[T], W, H):
                if D is not None:                                      # perspective: interpolate 1/z
                    w0, w1, w2 = (1 - u - v) * I[t, 0], u * I[t, 1], v * I[t, 2]
                    s = w0 + w1 + w2
                    u, v = (w1 / s).astype(np.float32), (w2 / s).astype(np.float32)
                yield which[t], p, u, v, (Z[t, 0] + u * (Z[t, 1] - Z[t, 0]) + v * (Z[t, 2] - Z[t, 0])).astype(np.float32)
        _core.nearest(xy, depth, iz, S.T, np.flatnonzero(solid), D is not None, W, H, zbuf, tri, b1, b2)
        glass = [f for f in ([a[(z > zbuf[p]) & (z < np.inf)] for a in (t, p, u, v, z)] for t, p, u, v, z in hits(np.flatnonzero(~solid))) if len(f[0])] if not solid.all() else []

        shade = _Lights(S, solid, self._light, R, size, quality)
        back = self._backdrop(W, H)
        image = back[..., :3].reshape(-1, 3).copy()
        alpha = np.zeros(W * H, np.float32) if self.background is None else None
        on = np.flatnonzero(tri >= 0)
        if len(on):
            sky, sun = shade.sampled(tri, b1, b2, on, W, H, k)
            c = shade.colour(tri[on], b1[on], b2[on], sky, sun)
            floor = S.ground[S.part[tri[on]]]
            dark = 1 - (0.60 * np.clip(1 - sky, 0, 1) + 0.38 * np.clip(1 - sun, 0, 1))
            if alpha is None:
                image[on] = np.where(floor[:, None], image[on] * dark[:, None], c)
            else:
                image[on] = np.where(floor[:, None], 0, c)
                alpha[on] = np.where(floor, 1 - dark, 1)
        lines = _Strokes(W, H, k, size)
        for A, B, colour, w, al, kind, arrow in self._lines:
            if arrow:
                continue
            lines.add(pixel(A), pixel(B), colour, w, al, kind)
        seen = S.ground[S.part[tri]] | (tri < 0)
        lines.outline(np.where(seen, -np.inf, zbuf), parse_color(_INK))
        lines.draw(image, alpha, zbuf, ("opaque",))
        if glass:
            t, p, u, v, z = (np.concatenate(q) for q in zip(*glass))
            o = np.lexsort((-z, p))
            t, p, u, v = t[o], p[o], u[o], v[o]
            new = np.r_[True, p[1:] != p[:-1]]
            rank = np.arange(len(p)) - np.maximum.accumulate(np.where(new, np.arange(len(p)), 0))
            sun = np.ones(len(t), np.float32)
            c, a, N = shade.colour(t, u, v, 0.9 * sun, 0.8 * sun, normals=True)
            a = S.opacity[S.part[t]]
            a = a + (1 - a) * 0.6 * (1 - np.abs(N @ R[2]))**3          # more opaque at grazing angles, as glass
            for r in range(min(rank.max(), 15), -1, -1):
                w = np.flatnonzero(rank == r)
                q, m = p[w], a[w][:, None]
                image[q] = image[q] * (1 - m) + c[w] * m
                if alpha is not None:
                    alpha[q] = alpha[q] * (1 - m[:, 0]) + m[:, 0]
        lines.draw(image, alpha, zbuf, ("glass", "over"))
        for A, B, colour, w, al, kind, arrow in self._lines:
            if arrow:
                lines.arrow(image, alpha, pixel(np.r_[A[:1], B]), colour, w, zbuf if kind == "opaque" else None)
        out = image.reshape(height, k, width, k, 3).mean((1, 3))
        if alpha is not None:
            cover = alpha.reshape(height, k, width, k).mean((1, 3))[..., None]
            raw = (image * alpha[:, None]).reshape(height, k, width, k, 3).mean((1, 3)) / np.maximum(cover, 1e-6)
            out = np.concatenate([_srgb(raw), cover], 2)
        else:
            out = _srgb(out)
        return self._finish(out, width, height, lambda X: pixel(X)[0])

    def _backdrop(self, W, H):
        if self.background != "studio":
            c = (1, 1, 1) if self.background is None else parse_color("#ffffff" if self.background == "white" else self.background)
            return np.broadcast_to(_linear(c), (H, W, 3))
        x, y = np.meshgrid(np.linspace(-1, 1, W, dtype=np.float32), np.linspace(-1, 1, H, dtype=np.float32))
        s = np.clip(0.75 * np.hypot(x, y + 0.15)**1.6, 0, 1)[..., None]
        return _linear(parse_color("#f6f8fa")) * (1 - s) + _linear(parse_color("#cfd7e0")) * s

    def _finish(self, out, width, height, project):
        """Legend and labels with matplotlib, which has the fonts."""
        px = np.round(np.clip(out, 0, 1) * 255).astype(np.uint8)
        if not self._legend and not self._labels:
            return Picture(px, project)
        with needed_by("a picture with a legend or labels"):
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            from matplotlib.figure import Figure
            from matplotlib.colors import ListedColormap, Normalize
            from matplotlib.cm import ScalarMappable
        dpi = 72 * width / 1000                                       # sizes in points refer to a width of 1000 pixels
        fig = Figure((width / dpi, height / dpi), dpi=dpi)
        canvas = FigureCanvasAgg(fig)
        fig.patch.set_alpha(0)
        for point, text, (dx, dy), s, color, align in self._labels:
            x, y = project(point)[0]
            align = align or ("center" if abs(dx) < 12 else "left" if dx > 0 else "right")
            f = width / 1000
            fig.add_artist(_line(fig, [x, x + dx * f], [y, y + dy * f], width, height, color))
            t = fig.text((x + (dx + 4 * np.sign(dx) * (align != "center")) * f) / width, 1 - (y + dy * f) / height, text, fontsize=s * 1.25, color=color, ha=align,
                         va="center" if align != "center" else "bottom" if dy < 0 else "top")
            t.set_linespacing(1.3)
        if self._legend:
            name, lo, hi, table = self._legend
            ax = fig.add_axes([1 - 0.115, 0.16, 0.016, 0.62])
            cb = fig.colorbar(ScalarMappable(Normalize(lo, hi), ListedColormap(table)), cax=ax)
            cb.outline.set_visible(False)
            ax.tick_params(labelsize=13, length=0, pad=5, colors=_INK)
            fig.text(1 - 0.115, 0.81, name, fontsize=14, color=_INK, va="bottom", ha="left", linespacing=1.25)
        canvas.draw()
        over = np.asarray(canvas.buffer_rgba()).astype(float) / 255
        over = over[:height, :width]
        full = out
        a = over[..., 3:]
        if out.shape[2] == 3:
            full = full * (1 - a) + over[..., :3] * a
        else:
            A = a + full[..., 3:] * (1 - a)
            full = np.concatenate([(over[..., :3] * a + full[..., :3] * full[..., 3:] * (1 - a)) / np.maximum(A, 1e-6), A], 2)
        return Picture(np.round(np.clip(full, 0, 1) * 255).astype(np.uint8), project)


def _line(fig, x, y, W, H, color):
    from matplotlib.lines import Line2D
    return Line2D(np.array(x) / W, 1 - np.array(y) / H, transform=fig.transFigure, color=color, lw=0.9)


def _strength(sides, nodes, angle):
    """How dark an edge is drawn: 1, less between faces that are tangent, 0 on the seam of a surface that is divided only in the model."""
    if len(sides) != 2:
        return 1.0
    (a, N), (b, M) = sides
    c = np.abs((N[nodes] * M[nodes]).sum(1))
    if np.median(c) < np.cos(angle) or c.min() < np.cos(3 * angle):
        return 1.0
    return 0.0 if a == b else 0.3


def _blur(a, r):
    """Mean over squares with the side 2 r + 1, twice, of an image (h, w, channels)."""
    for axis in (0, 1, 0, 1):
        n = a.shape[axis]
        c = np.concatenate([np.zeros_like(np.take(a, [0], axis)), np.cumsum(a, axis, dtype=np.float64)], axis)
        i = np.arange(n)
        a = np.take(c, np.minimum(i + r + 1, n), axis) - np.take(c, np.maximum(i - r, 0), axis)
    return a


def _clip(X, N, T, s, plane):
    """Triangles cut by a plane; the pieces keep interpolated normals and values."""
    p, n = np.asarray(plane[0], float), _unit(np.asarray(plane[1], float))
    d = (X - p) @ n
    out = (d[T] > 0).sum(1)
    parts = [T[out == 0]]
    Q = np.c_[X, N, np.zeros(len(X)) if s is None else s]
    more = []
    k = len(Q)
    for count in (1, 2):
        t = T[out == count]
        if not len(t):
            continue
        odd = d[t] > 0 if count == 1 else d[t] <= 0                     # the corner that is alone on its side
        i = odd.argmax(1)
        a, b, c = (t[np.arange(len(t)), (i + j) % 3] for j in range(3))
        ab, ac = (Q[a] + (d[a] / (d[a] - d[q]))[:, None] * (Q[q] - Q[a]) for q in (b, c))
        more += [ab, ac]
        u, v = k + np.arange(len(t)), k + len(t) + np.arange(len(t))
        k += 2 * len(t)
        parts += [np.c_[a, u, v]] if count == 2 else [np.c_[u, b, c], np.c_[u, c, v]]
    Q = np.concatenate([Q, *more])
    return Q[:, :3], _unit(Q[:, 3:6]), np.concatenate(parts), None if s is None else Q[:, 6]


class _Soup:
    """All triangles in common arrays, with the attributes of the parts."""

    def __init__(self, parts):
        shift = np.cumsum([0] + [len(p["X"]) for p in parts])
        self.X = np.concatenate([p["X"] for p in parts])
        self.N = np.concatenate([p["N"] for p in parts]).astype(np.float32)
        self.T = np.concatenate([p["T"] + i for p, i in zip(parts, shift)])
        self.part = np.repeat(np.arange(len(parts)), [len(p["T"]) for p in parts])
        self.opacity = np.array([p["opacity"] for p in parts], np.float32)
        self.gloss = np.array([p["gloss"] for p in parts], np.float32)
        self.color = _linear([p["color"] for p in parts])
        self.ground = np.array([p.get("ground", False) for p in parts])
        self.s = np.concatenate([np.zeros(len(p["X"])) if p["s"] is None else p["s"] for p in parts]).astype(np.float32)
        tables, self.table = {}, np.full(len(parts), -1)
        for i, p in enumerate(parts):
            if p["table"] is not None:
                self.table[i] = tables.setdefault(id(p["table"]), (len(tables), p["table"]))[0]
        self.tables = [_linear(t) for _, t in tables.values()]

    def at(self, what, t, u, v):
        r = _core.at_samples(what.reshape(len(what), -1), self.T, t, u, v).astype(what.dtype, copy=False)
        return r if what.ndim > 1 else r[:, 0]


class _Lights:
    """Sky and main light with depth maps, and the colour of points."""

    def __init__(self, S, solid, light, R, size, quality):
        self.S, self.light, self.eye, self.R = S, light, R[2], R
        X, T = S.X, S.T[solid & ~S.ground[S.part]]
        self.lo = X[T].reshape(-1, 3).min(0) if len(T) else np.zeros(3)
        hi = X[T].reshape(-1, 3).max(0) if len(T) else np.ones(3)
        self.mid, self.r = ((self.lo + hi) / 2).astype(np.float32), float(np.linalg.norm(hi - self.lo)) / 2 * 1.02
        self.any = len(T) > 0
        self.quality = quality
        if self.any:
            P = X[T]
            self.area = np.linalg.norm(np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]), axis=1) / 2
            self.P = P.astype(np.float32) - self.mid
        n = max(8, int(72 * quality))
        i = np.arange(n) + 0.5                                        # golden spiral
        f = np.pi * (1 + 5**0.5) * i
        side = 1 - 1.35 * i / n                                       # even over the sphere down to 20 degrees below the horizon
        self.sky = np.stack([np.sqrt(1 - side**2) * np.cos(f), np.sqrt(1 - side**2) * np.sin(f), side], 1)
        m = max(6, int(20 * quality))
        i = np.arange(m) + 0.5
        a, b = np.linalg.svd(np.eye(3) - np.outer(light, light))[0][:, :2].T
        r = np.tan(np.radians(4.5)) * np.sqrt(i / m)
        f = np.pi * (1 + 5**0.5) * i
        self.sun = _unit(light + (r * np.cos(f))[:, None] * a + (r * np.sin(f))[:, None] * b)

    def _samples(self, texel, density=2.2):
        """Points spread over the triangles, about `density` for every texel."""
        n = np.maximum(1, np.ceil(density * self.area / texel**2)).astype(np.intp)
        t = np.repeat(np.arange(len(n)), n)
        i = np.arange(len(t)) - np.repeat(np.cumsum(n) - n, n) + 1
        u, v = (i * 0.7548776662466927 + t * 0.317) % 1, (i * 0.5698402909980532 + t * 0.731) % 1
        w = u + v > 1
        u, v = np.where(w, 1 - u, u).astype(np.float32)[:, None], np.where(w, 1 - v, v).astype(np.float32)[:, None]
        P = self.P
        return P[t, 0] + u * (P[t, 1] - P[t, 0]) + v * (P[t, 2] - P[t, 0])

    def visible(self, X, N, dirs, res, weighted):
        """Part of the light from the directions that reaches the points."""
        if not self.any:
            return np.ones(len(X), np.float32)
        tex = 2 * self.r / res
        Q = self._samples(tex)
        X = X.astype(np.float32) - self.mid + N * (1.6 * tex)
        total, got = np.zeros(len(X), np.float32) + 1e-6, np.zeros(len(X), np.float32) + 1e-6
        rng = np.random.default_rng(0)
        for d in dirs:
            a, b = np.linalg.svd(np.eye(3) - np.outer(d, d))[0][:, :2].T
            t = rng.uniform(0, 2 * np.pi)
            a, b = np.cos(t) * a + np.sin(t) * b, np.cos(t) * b - np.sin(t) * a
            M = np.stack([a / tex, b / tex, d], 1).astype(np.float32)
            _core.depth_pass(Q, X, N, M, d, res, tex, rng.random((2, len(X)), dtype=np.float32) - 0.5, weighted, total, got)
        return got / total

    def sampled(self, tri, b1, b2, on, W, H, k):
        """Sky and main light at the samples `on`: computed once for each pixel and smoothed along the surfaces."""
        S = self.S
        w, h = W // k, H // k
        c = ((np.arange(h) * k + k // 2)[:, None] * W + np.arange(w) * k + k // 2).ravel()
        c = np.where(tri[c] >= 0, c, 0)
        good = tri[c] >= 0
        g = np.flatnonzero(good)
        t = tri[c[g]]
        X, N = S.at(S.X, t, b1[c[g]], b2[c[g]]), self._normal(t, b1[c[g]], b2[c[g]])
        sky = self.visible(X, N, self.sky, 300, True)
        sun = self.visible(X, N, self.sun, 700, False)
        light = np.zeros((h * w, 2), np.float32)
        light[g, 0], light[g, 1] = sky, sun
        XX, NN = np.full((h * w, 3), 1e9, np.float32), np.zeros((h * w, 3), np.float32)
        XX[g], NN[g] = X - self.mid, N
        L, XX, NN = light.reshape(h, w, 2), XX.reshape(h, w, 3), NN.reshape(h, w, 3)
        for step in (1, 2):                                           # smoothing that does not cross edges
            L = _core.smooth_light(L, XX, NN, step, 0.006 * self.r)
        floor = np.zeros(h * w, bool)
        floor[g] = S.ground[S.part[t]]
        if floor.any():                                               # the ground has no detail of its own: blurred more, and fading at the border
            floor = floor.reshape(h, w, 1)
            for i, r in ((0, max(2, w // 70)), (1, max(1, w // 400))):
                q = _blur(L[..., i:i + 1] * floor, r) / np.maximum(_blur(floor.astype(np.float32), r), 1e-9)
                L[..., i:i + 1] = np.where(floor, q, L[..., i:i + 1])
            x, y = np.minimum(np.arange(w), np.arange(w)[::-1]) / (0.06 * w), np.minimum(np.arange(h), np.arange(h)[::-1]) / (0.06 * w)
            fade = np.clip(np.minimum(x[None], y[:, None]), 0, 1)[..., None]
            L = np.where(floor, 1 - (1 - L) * fade * fade * (3 - 2 * fade), L).astype(np.float32)
        i, j = on // W, on % W
        i, j = i // k, j // k
        same = tri[on]
        X1 = (S.at(S.X, same, b1[on], b2[on]) - self.mid).astype(np.float32)
        near = _core.light_of_pixels(L, XX, NN, X1, self._normal(same, b1[on], b2[on]), i, j, 0.01 * self.r)   # of the neighbours, those that lie on the same surface
        return near[:, 0], near[:, 1]

    def _normal(self, t, u, v):
        S = self.S                                                    # sheets are lit on the side that is seen
        return _core.sample_normals(S.X, S.N, S.T, t, u, v, self.eye)

    def colour(self, t, u, v, sky, sun, normals=False):
        S = self.S
        N = self._normal(t, u, v)
        p = S.part[t]
        base = S.color[p]
        plain = np.ones(len(t), bool)
        for i, table in enumerate(S.tables):
            w = np.flatnonzero(S.table[p] == i)
            s = S.at(S.s, t[w], u[w], v[w])
            base[w] = table[np.clip((s * len(table)).astype(int), 0, len(table) - 1)]
            plain[w] = False
        nl = np.clip(N @ self.light.astype(np.float32), 0, 1)
        fill = np.clip(N @ _unit(self.R[2] * 0.9 - self.R[0] * 0.5 + self.R[1] * 0.2).astype(np.float32), 0, 1)
        half = _unit(self.light + self.eye).astype(np.float32)
        shine = np.clip(N @ half, 0, 1)**60 * sun * S.gloss[p]
        amb = sky * (0.42 + 0.16 * N[:, 2])
        lum = amb + 0.72 * nl * sun + 0.16 * fill * (0.4 + 0.6 * sky)
        soft = 0.62 + 0.42 * np.clip(lum, 0, 1) * (0.55 + 0.45 * sky)    # fields keep the colours of the legend
        c = base * np.where(plain, lum, soft)[:, None] + (shine * np.where(plain, 0.5, 0.0))[:, None]
        rim = np.clip(1 - np.abs(N @ self.eye.astype(np.float32)), 0, 1)**4 * 0.10 * sky * plain
        c = c + rim[:, None]
        return (c, None, N) if normals else c


class _Strokes:
    """Lines with a depth test, drawn at the resolution of the samples."""

    def __init__(self, W, H, k, size):
        self.W, self.H, self.k, self.size, self.items, self.rim = W, H, k, size, [], None

    def add(self, a, b, color, width, alpha, kind):
        self.items.append((a[0] * self.k, a[1], b[0] * self.k, b[1], _linear(color), width * self.W / 1200, alpha, kind))

    def outline(self, z, color):
        """Samples next to a jump of the depth: the outlines of curved faces."""
        Z = z.reshape(self.H, self.W)
        on = np.zeros(Z.shape, bool)
        big = np.nan_to_num(Z, neginf=-10 * self.size)
        for axis in (0, 1):
            d = np.diff(big, axis=axis)
            lap = np.abs(np.diff(d, axis=axis)) > 0.012 * self.size
            c = [slice(None)] * 2
            c[axis] = slice(1, -1)
            on[tuple(c)] |= lap & np.isfinite(Z[tuple(c)])
        self.rim = np.flatnonzero(on), _linear(color)

    def _low(self, z):
        Z = z.reshape(self.H, self.W)
        P = np.pad(Z, 1, constant_values=-np.inf)
        m = Z.copy()
        for dy in range(3):
            for dx in range(3):
                np.minimum(m, P[dy:dy + self.H, dx:dx + self.W], out=m)
        return m.ravel()

    def draw(self, image, alpha, zbuf, kinds):
        low = self._low(zbuf)
        cover = {}
        if "opaque" in kinds and self.rim is not None:
            i, c = self.rim
            image[i] = image[i] * 0.35 + c * 0.65
        for xa, za, xb, zb, color, width, al, kind in self.items:
            if kind not in kinds:
                continue
            n = np.maximum(np.ceil(np.abs(xb - xa).max(1) * 1.4), 1).astype(np.intp) + 1
            s = np.repeat(np.arange(len(n)), n)
            f = ((np.arange(len(s)) - np.repeat(np.cumsum(n) - n, n)) / (n[s] - 1))[:, None]
            x = xa[s] + f * (xb[s] - xa[s])
            z = za[s] + f[:, 0] * (zb[s] - za[s])
            ij = np.floor(x).astype(np.intp)
            ok = (ij[:, 0] >= 0) & (ij[:, 0] < self.W) & (ij[:, 1] >= 0) & (ij[:, 1] < self.H)
            x, z, ij = x[ok], z[ok], ij[ok]
            if kind != "over":
                ok = z > low[ij[:, 1] * self.W + ij[:, 0]] - 0.0025 * self.size
                x, ij = x[ok], ij[ok]
            r = width / 2
            m = int(np.ceil(r + 0.5))
            mask = cover.setdefault((tuple(color), al), np.zeros(self.W * self.H, bool))
            for dy in range(-m, m + 1):
                for dx in range(-m, m + 1):
                    near = (ij[:, 0] + dx + 0.5 - x[:, 0])**2 + (ij[:, 1] + dy + 0.5 - x[:, 1])**2 <= max(r, 0.5)**2
                    p, q = ij[near, 0] + dx, ij[near, 1] + dy
                    ok = (p >= 0) & (p < self.W) & (q >= 0) & (q < self.H)
                    mask[q[ok] * self.W + p[ok]] = True
        for (color, al), mask in cover.items():
            i = np.flatnonzero(mask)
            image[i] = image[i] * (1 - al) + np.array(color, np.float32) * al
            if alpha is not None:
                alpha[i] = np.maximum(alpha[i], al)

    def arrow(self, image, alpha, points, color, width, zbuf):
        """A line with a filled head."""
        x, z, _ = points
        x = x * self.k
        w = width * self.W / 1200
        d = _unit(x[-1] - x[-2])
        base = x[-1] - 6.5 * w * d
        n = np.array([-d[1], d[0]])
        shaft = np.r_[x[:-1], [base]]
        quads = []
        for a, b in zip(shaft, shaft[1:]):
            m = _unit(b - a)
            m = np.array([-m[1], m[0]]) * w / 2
            quads += [[a - m, a + m, b + m], [a - m, b + m, b - m]]
        T = np.array(quads + [[base - 2.6 * w * n, base + 2.6 * w * n, x[-1]]])
        c = _linear(color)
        level = float(np.interp(0.5, [0, 1], [z[0], z[-1]]))
        for _, p, _, _ in _fragments(T, self.W, self.H):
            p = np.unique(p)
            if zbuf is not None:
                p = p[zbuf[p] < level + 0.02 * self.size]
            image[p] = c
            if alpha is not None:
                alpha[p] = 1
