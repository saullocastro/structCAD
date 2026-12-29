"""Interactive views of shapes and meshes: one self-contained HTML page with the code of viewer.js, which the web application uses as well. Nothing is loaded
from elsewhere. The same scene is written to a compact file by :mod:`structcad.viewfile`."""
import base64
import html
import json
import os
import warnings
import numpy as np
from .gltf import _GREY
from .io import Assembly, _names, color_of, _layers_of, parse_color
from .tess import tessellate

_EDGE, _MESH, _ARROW = (0.1, 0.1, 0.1), (0.45, 0.45, 0.45), (0.85, 0.35, 0.05)
_BLUE = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]                   # one hue for magnitudes: light is near zero
_SIGNED = ["#0e3d7e", "#2370cd", "#6aabf1", "#efefef", "#ee8c86", "#cb3132", "#7e1717"]                 # two hues about a neutral zero
# corners of the flat triangles that show an element, and its outline
_TRI = {3: [[0, 1, 2]], 6: [[0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5]], 4: [[0, 1, 2], [0, 2, 3]], 8: [[0, 4, 7], [4, 1, 5], [5, 2, 6], [6, 3, 7], [4, 5, 7], [5, 6, 7]],
        9: [[0, 4, 8], [4, 1, 8], [1, 5, 8], [5, 2, 8], [2, 6, 8], [6, 3, 8], [3, 7, 8], [7, 0, 8]]}
_RIM = {3: [0, 1, 2, 0], 6: [0, 3, 1, 4, 2, 5, 0], 4: [0, 1, 2, 3, 0], 8: [0, 4, 1, 5, 2, 6, 3, 7, 0], 9: [0, 4, 1, 5, 2, 6, 3, 7, 0]}
_MOTION = 3e5                                               # points times parameters up to which the motion of the surface is added without being asked for


def _file(name):
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), name), encoding="utf-8") as f:
        return f.read()


class View:
    """A view, the result of :func:`show` and :func:`show_mesh`.

    A notebook shows it by itself if it is the last value of a cell; :meth:`save` writes it as a page or as a file for the web application.

    Parameters
    ----------
    data : dict
        The scene: layers of triangles and lines, colours, labels and exact values, as :mod:`structcad.viewfile` describes them; arrays are numpy arrays.
    height : int
        Height in a notebook, pixels.

    Attributes
    ----------
    data : dict
        The scene.
    height : int
        Height in a notebook, pixels.
    """

    def __init__(self, data, height):
        self.data, self.height, self._html = data, int(height), None

    @property
    def html(self):
        """The complete page.

        Returns
        -------
        str
            HTML with the data and the code; it loads nothing.
        """
        if self._html is None:
            def plain(a):                                   # arrays as text
                if isinstance(a, np.ndarray):
                    return _f32(a) if a.dtype.kind == "f" else _u32(a)
                return {k: plain(v) for k, v in a.items()} if isinstance(a, dict) else [plain(v) for v in a] if isinstance(a, list) else a
            text = json.dumps(plain(self.data), separators=(",", ":"), allow_nan=False).replace("<", "\\u003c")        # names cannot end the script
            self._html = _file("view.html").replace("__STYLE__", _file("viewer.css")).replace("__VIEWER__", _file("viewer.js")).replace("__DATA__", text)
        return self._html

    def export(self, path):
        """Write the view to a file.

        Parameters
        ----------
        path : str or path-like
            File name. ``.scview`` gives the file of :func:`structcad.viewfile.write_view`, for the web application; everything else, usually
            ``.html``, a page that a browser opens by itself.

        Returns
        -------
        str or path-like
            ``path``.
        """
        if str(path).lower().endswith(".scview"):
            from .viewfile import write_scene
            return write_scene(self.data, path)
        with open(path, "w", encoding="utf-8") as f:
            f.write(self.html)
        return path

    def _repr_html_(self):
        return (f'<iframe title="structCAD view" sandbox="allow-scripts allow-downloads" style="width:100%;height:{self.height}px;border:1px solid #c2c2c2" '
                f'srcdoc="{html.escape(self.html, quote=True)}"></iframe>')

    def __repr__(self):
        return f"<View, {len(self.html) / 1e6:.1f} MB: shown by notebooks, .export('view.html') for a browser>"


def _f32(a):
    return base64.b64encode(np.ascontiguousarray(a, "<f4").tobytes()).decode()


def _u32(a):
    return base64.b64encode(np.ascontiguousarray(a, "<u4").tobytes()).decode()


def _rgb(c):
    return [round(255 * x) for x in parse_color(c)]


class _Scene:
    """Collects layers of triangles and lines; points are moved to the middle and scaled to a radius of 1."""

    def __init__(self, lo, hi):
        self.mid, self.r = (np.asarray(lo) + np.asarray(hi)) / 2, float(np.linalg.norm(np.asarray(hi) - lo)) / 2 or 1.0
        self.layers, self.labels, self.info = [], [], []

    def add(self, name, kind, X, parts, colors, labels=None, normals=None, moves=None, info=None, mid=None, motion=None, **more):
        """parts: one array of triangles or segments per entity; labels, info: per entity, or None if they cannot be picked; moves: displacements; motion:
        {parameter: derivatives of the points}; mid: origin of the points, default the middle of the scene."""
        d = dict(name=name, kind=kind, x=np.asarray((X - (self.mid if mid is None else mid)) / self.r, "f4"), t=np.asarray(np.concatenate(parts), "u4").ravel(), count=[len(c) for c in parts], color=colors, id=None)
        if labels is not None:
            d["id"] = len(self.labels)
            self.labels += labels
            self.info += info or [None] * len(labels)
        if normals is not None:
            d["n"] = np.asarray(normals, "f4")
        if moves is not None:
            d["u"] = np.asarray(moves / self.r, "f4")
        if motion:
            d["d"] = {k: np.asarray(v / self.r, "f4") for k, v in motion.items()}
        self.layers.append(dict(d, **more))

    def view(self, faces, note, view, height, **more):
        if view not in ("iso", "+x", "-x", "+y", "-y", "+z", "-z"):
            raise ValueError("view must be 'iso', '+x', '-x', '+y', '-y', '+z' or '-z'")
        from . import __version__
        return View(dict(format="structcad-view", version=1, generator=f"structCAD {__version__}", mid=self.mid.tolist(), radius=self.r, layers=self.layers, labels=self.labels, info=self.info, faces=faces, note=note, view=view,
                         **{k: v for k, v in more.items() if v is not None}), height)


def _params(values, ranges):
    """Parameters for the sliders."""
    ranges = dict(ranges or {})
    bad = set(ranges) - set(values)
    if bad:
        raise KeyError(f"ranges: unknown parameters {sorted(bad)}")
    out = []
    for k, v in values.items():
        q = dict(name=k, value=float(v))
        if k in ranges:
            q["min"], q["max"] = (float(x) for x in ranges[k])
            if not (np.isfinite([q["min"], q["max"]]).all() and q["min"] < q["max"]):
                raise ValueError(f"the range of {k!r} must be two numbers, the smaller one first")
        out.append(q)
    return out


def _rates(mesh, points, motion):
    """{parameter: derivatives of the nodes} for the sliders and arrows, and a remark if they cannot be given. motion: True, False or None, which means if the scene stays small."""
    names = mesh.names
    if motion is False or not names or motion is None and points * len(names) > _MOTION:
        return {}, "" if motion is not None or not names else " \u00b7 without derivatives, ask for them with motion=True"
    with warnings.catch_warnings():                         # what is degenerate is said by the operations, not by looking at the result
        warnings.simplefilter("ignore")
        try:
            J = mesh.jacobian()
        except (RuntimeError, ValueError) as e:
            if motion:
                raise
            return {}, f" \u00b7 no derivatives: {e}"
    if not np.isfinite(J).all():
        return {}, " \u00b7 no derivatives: they are not finite"
    return {k: J[:, :, i] for i, k in enumerate(names) if J[:, :, i].any()}, ""


def _label(kind, i, info):
    t = _names(info["tags"])
    return f"{kind} {i} \u00b7 {info['type']}" + ("\n" + ", ".join(t) if t else "") + "".join(f"\nlayer {l}" for l in _layers_of(info["tags"]))


def _known(index, look, exact):
    """What is stored about an entity: its number in the model, type, tags and exact values."""
    return dict(index=index, type=look["type"], tags=list(look["tags"]), **exact.get(index, {})) if index not in exact or "type" not in exact[index] else dict(index=index, tags=list(look["tags"]), **exact[index])


def _strip(n, first=0):
    i = np.arange(first, first + n - 1)
    return np.c_[i, i + 1]


def _size(X):
    d = np.ptp(X, axis=0)
    return " \u00d7 ".join(f"{x:.4g}" for x in d)


def show(shape, colors=None, color=_GREY, deflection=None, angle=0.35, view="iso", height=480, motion=None, ranges=None, exact=None, script=None, units="", name=None):
    """Interactive view of a shape or an assembly.

    Drag to turn, with shift or the right button to move, wheel to zoom. The face or edge under the pointer is marked and named with
    its index, type and tags; a click gives its exact measures, a second one with shift the distance or angle. The panel has sliders for the
    parameters, a section plane, the parts and the tags.

    Parameters
    ----------
    shape : Shape or Assembly
        Solids, sheets and wires.
    colors : dict, optional
        ``{tag: "#rrggbb" or (r, g, b)}``, see :func:`structcad.io.color_of`; tags ``"color=#rrggbb"`` count as well.
    color : str or tuple, default light grey
        Colour of all other faces.
    deflection, angle : float
        Accuracy of the triangles, see :func:`structcad.tess.tessellate`.
    view : {"iso", "+x", "-x", "+y", "-y", "+z", "-z"}, default "iso"
        First direction to look from.
    height : int, default 480
        Height in a notebook, pixels.
    motion : bool, optional
        Add the derivatives of the surface with respect to the parameters, for sliders and arrows. Default: if the view stays small.
    ranges : dict, optional
        ``{parameter: (smallest, largest)}`` for the sliders; default from half to twice the value.
    exact : bool, optional
        Add areas, lengths, radii and axes of the exact geometry, for measuring. Default: what takes at most two seconds; True: everything.
    script : str, optional
        Python source of the model. The web application shows it, and runs it after a click.
    units : str, default ""
        Unit of length, only written behind the numbers.
    name : str, optional
        Title; default the name of the assembly.

    Returns
    -------
    View
        Shown by a notebook if it is the last value of a cell; ``.export(path)`` writes a page, or a file for the web application.

    Raises
    ------
    ValueError
        If the shape has no edges or an option is not valid.
    KeyError
        If `ranges` names an unknown parameter.

    See Also
    --------
    show_mesh, structcad.viewfile.write_view, structcad.gltf.write_gltf

    Notes
    -----
    The page holds the triangles and the WebGL code of the viewer, and loads nothing. What is under the pointer is found by drawing the numbers
    of the entities as colours into a hidden image; an edge within 5 pixels goes before the face.
    A browser keeps about 16 WebGL views at a time: in long notebooks the oldest ones turn blank until they are shown again.

    A slider moves the surface to first order, :math:`x + \\Delta p\\,\\partial x/\\partial p`, with the exact derivatives of the points on the surface. The arrows show
    their part normal to the surface, which is the motion of the shape itself; the tangential part depends on how the points are carried along. On plane
    faces the normal part is linear between the points of a triangle, so it is exact everywhere there.

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model(r=2.0)
    >>> v = (m.box(10, 8, 3) - m.cylinder(m["r"], 3, origin=(5, 4, 0))).show(colors={"side": "#c08030"}, ranges={"r": (0.5, 3.5)})
    >>> v.export("view.html")                                 # doctest: +SKIP
    """
    from .viewfile import exact_values
    many = isinstance(shape, Assembly)
    parts = shape.placed() if many else [(shape, name or "", np.eye(4))]
    if not parts:
        raise ValueError("nothing to show: the assembly is empty")
    bodies, at, values, remark = [], {}, {}, ""
    for s, _, _ in parts:
        if id(s) in at:
            continue
        at[id(s)] = len(bodies)
        m = s.model._m
        if s.dim >= 2:
            F = tessellate(s, deflection, angle)
            faces, lines, X = F.faces, F.edges, F.nodes
            own = {k if values.get(k, v) == v else f"{k} (part {len(bodies) + 1})": k for k, v in s.model.values.items()}      # models may use one name for different things
            d, why = _rates(F.mesh, sum(len(v) for _, _, v, _ in faces), motion) if motion is not False and s.model.values else ({}, "")
            remark = remark or why
            values.update({q: s.model.values[k] for q, k in own.items()})
            rate = {q: d[k] for q, k in own.items() if k in d}
            deviation = F.deviation
        else:
            faces, lines, rate, deviation = [], {}, {}, 0.0
            P = []
            for e in s.edges:
                lines[e.index] = np.arange(len(P), len(P) + (2 if e.type == "line" else 65))
                P += [m.edge_point(e.index, q) for q in ([0, 1] if e.type == "line" else np.linspace(0, 1, 65))]
            X = np.array(P)
        if not lines:
            raise ValueError("nothing to show: the shape has no edges")
        bodies.append((s, X, faces, lines, rate, exact_values(s, None if exact else 2.0) if exact is not False else ({}, {}), deviation))
    box = np.concatenate([[c @ M[:3, :3].T + M[:3, 3] for c in ((X.min(0), X.max(0)) if (M[:3, :3] == np.eye(3)).all() else X)] for s, _, M in parts for X in [bodies[at[id(s)]][1]]])
    S = _Scene(box.min(0), box.max(0))
    mids = [S.mid if len(parts) == 1 else (b[1].min(0) + b[1].max(0)) / 2 for b in bodies]
    for k, (s, X, faces, lines, rate, info, _) in enumerate(bodies):
        if faces:
            v, n = np.concatenate([q[2] for q in faces]), np.cumsum([0] + [len(q[2]) for q in faces])
            look = [s.model._m.face_info(q[0]) for q in faces]
            S.add("faces", "triangles", X[v], [q[1] + a for q, a in zip(faces, n)], [_rgb(color_of(i["tags"], colors) or color) for i in look], [_label("face", q[0], i) for q, i in zip(faces, look)], np.concatenate([q[3] for q in faces]),
                  info=[_known(q[0], i, info[0]) for q, i in zip(faces, look)], mid=mids[k], motion={p: d[v] for p, d in rate.items()}, body=k)
    faces = len(S.labels)
    for k, (s, X, _, lines, rate, info, _) in enumerate(bodies):
        v, n = np.concatenate(list(lines.values())), np.cumsum([0] + [len(q) for q in lines.values()])
        look = [s.model._m.edge_info(e) for e in lines]
        S.add("edges", "lines", X[v], [_strip(len(q), a) for q, a in zip(lines.values(), n)], [_rgb(_EDGE)] * len(lines), [_label("edge", e, i) for e, i in zip(lines, look)],
              info=[_known(e, i, info[1]) for e, i in zip(lines, look)], mid=mids[k], motion={p: d[v] for p, d in rate.items()}, body=k)
    return S.view(faces, _size(box) + (f" {units}" if units else "") + remark, view, height, name=name or (shape.name if many else None), units=units or None, script=script, params=_params(values, ranges) or None, deviation=max(b[6] for b in bodies),
                  bodies=[dict(mid=np.asarray(q).tolist(), closed=b[0]._b.n_solids > 0 and not b[0]._b.free_faces) for q, b in zip(mids, bodies)],
                  parts=[dict(name=n, body=at[id(s)], at=np.asarray(M[:3], float).ravel().tolist()) for s, n, M in parts])


def _field(v):
    """Colours and range of a field: one hue from zero for one sign, two hues about zero for both."""
    ok = np.isfinite(v)
    if not ok.all():
        raise ValueError(f"the field has {int((~ok).sum())} values that are not finite numbers")
    lo, hi = float(v.min()), float(v.max())
    if lo < 0 < hi:
        h = max(-lo, hi)
        lo, hi, ramp = -h, h, _SIGNED
    else:
        ramp = _BLUE[::-1] if hi <= 0 and lo < 0 else _BLUE
    return dict(ramp=[_rgb(c) for c in ramp], range=[lo, hi])


def show_mesh(mesh, field=None, vectors=None, param=None, name=None, scale=None, arrows=1500, X=None, color=_GREY, colors=None, view="iso", height=480,
              displacements=None, factor=None, fields=None, motion=None, ranges=None, exact=None, script=None, units="", title=None):
    """Interactive view of a mesh, with a nodal field as colours and nodal vectors as arrows.

    The face or edge of the shape under the pointer is named with its tags, together with the nearest node, its position and its value.

    Parameters
    ----------
    mesh : FEMesh
        Of solids (their surface is shown), sheets or wires. Also one without a shape, from :func:`structcad.mesh.from_arrays`.
    field : array (n_nodes,), optional
        Values shown as colours.
    vectors : array (n_nodes, 3), optional
        Vectors at the nodes, e.g. ``mesh.sensitivity("r")`` or a gradient dJ/dX.
    param : str, optional
        Name of a design parameter: shows dX/d(param) as vectors, and its length as field, unless these are given.
    name : str, optional
        Title of the field.
    scale : float, optional
        Length of an arrow per unit of `vectors`; default: the longest arrow has 1/10 of the size of the mesh.
    arrows : int, default 1500
        Largest number of arrows; of more nodes, every k-th one gets an arrow, and the page says so.
    X : array (n_nodes, 3), optional
        Node positions to show instead of those of the mesh, e.g. ``mesh.morph(r=11)`` or deformed ones.
    color : str or tuple, default light grey
        Colour of the faces if there is no field.
    colors : dict, optional
        ``{tag: "#rrggbb" or (r, g, b)}``, see :func:`structcad.io.color_of`.
    view : {"iso", "+x", "-x", "+y", "-y", "+z", "-z"}, default "iso"
        First direction to look from.
    height : int, default 480
        Height in a notebook, pixels.
    displacements : array (n_nodes, 3), optional
        Displacements of the nodes, e.g. of an analysis or a buckling mode: the mesh is shown deformed, with a slider for the factor from 0 to twice
        `factor`.
    factor : float, optional
        First factor of the displacements; default: 1 if the largest one has at least 1/20 of the size of the mesh, else such that it has 1/10.
    fields : dict, optional
        More nodal fields, ``{name: array (n_nodes,)}``, to choose from in the panel.
    motion : bool, optional
        Add the derivatives of the nodes with respect to the parameters, for sliders and arrows. Default: if the view stays small.
    ranges : dict, optional
        ``{parameter: (smallest, largest)}`` for the sliders.
    exact : bool, optional
        Add the exact measures of the faces and edges of the shape. Default: what takes at most two seconds; True: everything.
    script : str, optional
        Python source of the model, for the web application.
    units : str, default ""
        Unit of length, only written behind the numbers.
    title : str, optional
        Title of the view.

    Returns
    -------
    View

    Raises
    ------
    ValueError
        If an array has the wrong shape or values that are not finite.
    KeyError
        If a parameter is unknown.

    See Also
    --------
    show, structcad.viewfile.write_view, structcad.io.write_vtk

    Notes
    -----
    A field with one sign is shown with one hue, light at the smaller magnitude; one with both signs with two hues on a range that is symmetric about zero.
    Quadratic elements are divided with their shape functions, so curved sides are drawn curved and the field between the nodes is that of the
    element. Linear quadrilaterals are drawn as two triangles. With `displacements` the light still
    comes from the undeformed surface, arrows stay in place, and the positions under the pointer are the undeformed ones.

    In a mesh without a shape, elements that belong to the same named sets take the place of a face, and the names of the sets that of the tags. The outer sides of solid elements are
    shown, and all elements of surfaces and lines. Without `field`, `colors` and `color` each set has a colour, eight at most and the others grey. An element in several sets has that
    of the smallest one. Sets of nodes only are not shown.
    """
    from .viewfile import exact_values
    start = X is None
    X = mesh.nodes if X is None else np.asarray(X, float)
    n = len(mesh.nodes)
    if param is not None:
        if param not in mesh.names:
            raise KeyError(f"unknown parameter {param!r}")
        d = mesh.sensitivity(param)
        vectors = d if vectors is None else vectors
        if field is None:
            field, name = np.linalg.norm(d, axis=1), name or f"|dX/d{param}|"
    field = None if field is None else np.asarray(field, float)
    vectors = None if vectors is None else np.asarray(vectors, float)
    move = None if displacements is None else np.asarray(displacements, float)
    others = [(str(k), np.asarray(v, float)) for k, v in (fields or {}).items()]
    for a, want, what in ((X, (n, 3), "X"), (move, (n, 3), "displacements"), (field, (n,), "field"), (vectors, (n, 3), "vectors"), *((v, (n,), f"field {k!r}") for k, v in others)):
        if a is not None and a.shape != want:
            raise ValueError(f"{what} must have shape {want}, not {a.shape}")
        if a is not None and not np.isfinite(a).all():
            raise ValueError(f"{what} has values that are not finite numbers")
    if field is None and others:
        (name, field), others = others[0], others[1:]
    if mesh._sets is None:
        m, s = mesh.model._m, mesh.shape
        closed = s._b.n_solids > 0 and not s._b.free_faces
        info = exact_values(s, None if exact else 2.0) if exact is not False and start else ({}, {})                   # other positions: the exact values are not theirs
        shown_faces, shown_lines, kind = [(f.index, m.face_info(f.index), list(mesh.cells_of(f).values()), None, None) for f in s.faces], [(e.index, m.edge_info(e.index), [mesh._e[e.index]]) for e in s.edges if e.index in mesh._e], ("face", "edge")
    else:                                                   # no shape: elements with the same sets take the place of a face
        from .patches import patches
        F, E, _, closed = patches(mesh, X)
        own = field is None and colors is None and color == _GREY
        shown_faces, shown_lines, info, kind = [(f.index, vars(f), f.cells, f.smooth, f.color if own else None) for f in F], [(e.index, vars(e), e.cells) for e in E], ({}, {}), ("elements", "lines")
    P, N, T, C, L, I, node, rim, mids = [], [], [], [], [], [], [], [], []
    k, kinds = 0, {}
    for f, i, cells, smooth, hue in shown_faces:
        if not cells:
            continue
        smooth = [g[:, None] * n for g in smooth] if smooth else [0] * len(cells)             # a node has one point for each smooth part, with a normal of its own
        tri = np.concatenate([c[:, _TRI[c.shape[1]]].reshape(-1, 3) for c in cells])
        every, t = np.unique(np.concatenate([(c + g)[:, _TRI[c.shape[1]]].reshape(-1, 3) for c, g in zip(cells, smooth)]), return_inverse=True)
        v, t = every % n, t.reshape(-1, 3)
        A = np.cross(X[tri[:, 1]] - X[tri[:, 0]], X[tri[:, 2]] - X[tri[:, 0]])
        q = np.zeros((len(v), 3))
        for j in range(3):                                  # mean normal per face, weighted by the areas
            np.add.at(q, t[:, j], A)
        P.append(X[v])
        N.append(q / np.maximum(np.linalg.norm(q, axis=1), 1e-300)[:, None])
        T.append(t + k)
        node.append(v)
        C.append(_rgb(color_of(i["tags"], colors) or hue or color))
        L.append(_label(kind[0], f, i))
        I.append(_known(f, i, info[0]))
        for c, g in zip(cells, smooth):
            w, r = c.shape[1], _RIM[c.shape[1]]
            kinds.setdefault(w, {})[len(L) - 1] = np.searchsorted(every, c + g) + k
            rim.append(np.concatenate([np.c_[c[:, a], c[:, b]] for a, b in zip(r, r[1:])]))
            if w > 4:
                mids.append(np.concatenate([c[:, [r[a], r[a + 2], r[a + 1]]] for a in range(0, len(r) - 1, 2)]))
        k += len(v)

    def curved(kinds, n):
        """Cells of quadratic elements, per number of nodes, for the shape functions in the viewer."""
        return [dict(n=w, t=np.concatenate(list(d.values())).ravel().astype("u4"), count=[len(d[i]) if i in d else 0 for i in range(n)]) for w, d in kinds.items()] if any(w > 4 for w in kinds) else []
    EN, ET, EL, EI, arcs = [], [], [], [], {}
    e0 = 0
    for e, i, cells in shown_lines:
        if mesh._sets is None:                              # one line after the other
            c, = cells
            if c.shape[1] == 3:
                r = np.arange(len(c))
                arcs[len(EL)] = np.c_[2 * r, 2 * r + 2, 2 * r + 1] + e0
                c = c[:, [0, 2, 1]]
            EN.append(np.r_[c[:, :-1].ravel(), c[-1, -1]])
            ET.append(_strip(len(EN[-1]), e0))
        else:
            EN.append(np.unique(np.concatenate([c.ravel() for c in cells])))
            at = [np.searchsorted(EN[-1], c) + e0 for c in cells]
            ET.append(np.concatenate([c if c.shape[1] == 2 else np.concatenate([c[:, [0, 2]], c[:, [2, 1]]]) for c in at]))
            if all(c.shape[1] == 3 for c in at):
                arcs[len(EL)] = np.concatenate(at)
        EL.append(_label(kind[1], e, i))
        EI.append(_known(e, i, info[1]))
        e0 += len(EN[-1])
    if not EN and not P:
        raise ValueError("nothing to show: the mesh has no elements")
    shown = np.concatenate(node + EN)
    more, thin, box = {}, "", X[shown]
    if move is not None:
        big, size = np.linalg.norm(move[shown], axis=1).max(), np.linalg.norm(np.ptp(X[shown], axis=0))
        factor = float(factor) if factor is not None else 1.0 if big >= 0.05 * size or big == 0 else 0.1 * size / big
        if not (np.isfinite(factor) and factor > 0):
            raise ValueError(f"factor must be a positive number, not {factor}")
        more["move"], box = dict(scale=factor), np.concatenate([box, box + factor * move[shown]])
    S, shift = _Scene(box.min(0), box.max(0)), lambda i: None if move is None else move[i]
    if field is not None:
        more["field"] = dict(_field(field[shown]), name=name or "field")
        more["fields"] = [dict(_field(v[shown]), name=k_, value=np.asarray(v[shown], "f4")) for k_, v in others] or None
    rate, remark = _rates(mesh, len(shown), motion) if start else ({}, "")
    goes = lambda i: {p: d[i] for p, d in rate.items()}
    faces = len(L)
    if P:
        v = shown[:k]
        S.add("faces", "triangles", np.concatenate(P), T, C, L, np.concatenate(N), shift(v), I, motion=goes(v), field=field is not None, cells=curved(kinds, faces))
        r = np.unique(np.sort(np.concatenate(rim), axis=1), axis=0)
        v, r = np.unique(r, return_inverse=True)
        c = np.concatenate(mids) if mids else np.zeros((0, 3), int)
        c = c[np.unique(c[:, 2], return_index=True)[1]]       # one side per middle node
        if len(c) and 2 * len(c) < len(r.reshape(-1, 2)):       # linear elements next to quadratic ones: their sides stay straight
            c = np.zeros((0, 3), int)
        S.add("elements", "lines", X[v], [r.reshape(-1, 2)], [_rgb(_MESH)], moves=shift(v), motion=goes(v), cells=[dict(n=3, t=np.searchsorted(v, c).ravel().astype("u4"), count=[len(c)])] if len(c) else [])
    if EN:                                                  # a mesh of wires carries the field on its lines
        v = np.concatenate(EN)
        S.add("edges", "lines", X[v], ET, [_rgb(_EDGE)] * len(ET), EL, moves=shift(v), info=EI, motion=goes(v), field=field is not None and not P, offset=k,
              cells=[dict(n=3, t=np.concatenate(list(arcs.values())).ravel().astype("u4"), count=[len(arcs[i]) for i in range(len(EL))])] if len(arcs) == len(EL) else [])
    if vectors is not None:
        u = np.unique(shown)
        d = vectors[u]
        step = -(-np.count_nonzero(d.any(1)) // max(1, int(arrows)))
        l = np.linalg.norm(d, axis=1)
        top = l.max()
        if top > 0:
            h = 0.2 * S.r / top if scale is None else float(scale)
            u, d, l = u[l > 1e-6 * top], d[l > 1e-6 * top] * h, l[l > 1e-6 * top] * h
            if step > 1:
                u, d, l = u[::step], d[::step], l[::step]
                thin = f" \u00b7 arrows at every {step}. node"
            z = np.eye(3)[np.argmin(np.abs(d), axis=1)]
            w = np.cross(d, z)
            w *= (abs(l) / np.linalg.norm(w, axis=1))[:, None]
            a, b = X[u], X[u] + d
            Q = np.concatenate([a, b, b - 0.25 * d + 0.1 * w, b - 0.25 * d - 0.1 * w])
            j, c = np.arange(len(u)), len(u)
            S.add("vectors", "lines", Q, [np.concatenate([np.c_[j, j + c], np.c_[j + c, j + 2 * c], np.c_[j + c, j + 3 * c]])], [_rgb(_ARROW)])
    more["nodes"] = dict(x=np.asarray(X[shown], "f4"), number=np.asarray(shown, "u4"))
    if field is not None:
        more["nodes"]["value"] = np.asarray(field[shown], "f4")
    count = ", ".join(f"{len(c)} {t}" for t, c in mesh.cells.items())
    return S.view(faces, f"{len(np.unique(shown))} of {n} nodes shown \u00b7 {count} \u00b7 {_size(X[shown])}{f' {units}' if units else ''}{thin}{remark}", view, height, name=title, units=units or None, script=script,
                  params=_params(dict(zip(mesh.names, mesh.p)), ranges) or None, bodies=[dict(mid=S.mid.tolist(), closed=closed)], **more)
