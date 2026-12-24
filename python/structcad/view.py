"""Interactive views of shapes and meshes: one self-contained HTML page (view.html, own WebGL code, nothing is loaded from elsewhere)."""
import base64
import html
import json
import os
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


class View:
    """A page with a view, the result of :func:`show` and :func:`show_mesh`.

    A notebook shows it by itself if it is the last value of a cell; :meth:`save` writes it for a browser.

    Parameters
    ----------
    data : dict
        Layers of triangles and lines, colours and labels, as ``view.html`` reads them.
    height : int
        Height in a notebook, pixels.

    Attributes
    ----------
    html : str
        The complete page.
    height : int
        Height in a notebook, pixels.
    """

    def __init__(self, data, height):
        with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "view.html"), encoding="utf-8") as f:
            page = f.read()
        text = json.dumps(data, separators=(",", ":"), allow_nan=False).replace("<", "\\u003c")        # names cannot end the script
        self.html, self.height = page.replace("__DATA__", text), int(height)

    def save(self, path):
        """Write the page to a file.

        Parameters
        ----------
        path : str or path-like
            File name, usually ending in ``.html``.

        Returns
        -------
        str or path-like
            ``path``.
        """
        with open(path, "w", encoding="utf-8") as f:
            f.write(self.html)
        return path

    def _repr_html_(self):
        return (f'<iframe title="structCAD view" sandbox="allow-scripts" style="width:100%;height:{self.height}px;border:1px solid #c2c2c2" '
                f'srcdoc="{html.escape(self.html, quote=True)}"></iframe>')

    def __repr__(self):
        return f"<View, {len(self.html) / 1e6:.1f} MB: shown by notebooks, .save('view.html') for a browser>"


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
        self.layers, self.labels = [], []

    def add(self, name, kind, X, cells, colors, labels=None, normals=None, values=None, moves=None):
        """cells: one array of triangles or segments per entity; labels: text per entity, or None if they cannot be picked; moves: displacements."""
        d = dict(name=name, kind=kind, x=_f32((X - self.mid) / self.r), t=_u32(np.concatenate(cells)), count=[len(c) for c in cells], color=colors, id=None)
        if labels is not None:
            d["id"] = len(self.labels)
            self.labels += labels
        if normals is not None:
            d["n"] = _f32(normals)
        if values is not None:
            d["v"] = _f32(values)
        if moves is not None:
            d["u"] = _f32(moves / self.r)
        self.layers.append(d)

    def view(self, faces, note, view, height, **more):
        if view not in ("iso", "+x", "+y", "+z"):
            raise ValueError("view must be 'iso', '+x', '+y' or '+z'")
        return View(dict(layers=self.layers, labels=self.labels, faces=faces, note=note, view=view, **more), height)


def _label(kind, i, info, part=""):
    t = _names(info["tags"])
    return f"{part}{kind} {i} \u00b7 {info['type']}" + ("\n" + ", ".join(t) if t else "") + "".join(f"\nlayer {l}" for l in _layers_of(info["tags"]))


def _strip(n, first=0):
    i = np.arange(first, first + n - 1)
    return np.c_[i, i + 1]


def _size(X):
    d = np.ptp(X, axis=0)
    return " \u00d7 ".join(f"{x:.4g}" for x in d)


def show(shape, colors=None, color=_GREY, deflection=None, angle=0.35, view="iso", height=480):
    """Interactive view of a shape or an assembly.

    Drag to turn, with shift or the right button to move, wheel to zoom. The face or edge under the pointer is marked and named with
    its index, type and tags.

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
    view : {"iso", "+x", "+y", "+z"}, default "iso"
        First direction to look from.
    height : int, default 480
        Height in a notebook, pixels.

    Returns
    -------
    View
        Shown by a notebook if it is the last value of a cell; ``.save(path)`` writes the page.

    Raises
    ------
    ValueError
        If the shape has no edges or an option is unknown.

    See Also
    --------
    show_mesh, structcad.gltf.write_gltf

    Notes
    -----
    The page holds the triangles and about 200 lines of WebGL code, and loads nothing. What is under the pointer is found by drawing the numbers
    of the entities as colours into a hidden image; an edge within 5 pixels goes before the face.
    A browser keeps about 16 WebGL views at a time: in long notebooks the oldest ones turn blank until their cell is shown again.

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model(r=2.0)
    >>> v = (m.box(10, 8, 3) - m.cylinder(m["r"], 3, origin=(5, 4, 0))).show(colors={"side": "#c08030"})
    >>> v.save("view.html")                                 # doctest: +SKIP
    """
    parts = shape.placed() if isinstance(shape, Assembly) else [(shape, "", np.eye(4))]
    if not parts:
        raise ValueError("nothing to show: the assembly is empty")
    done, P, N, T, C, L, EX, ET, EL = {}, [], [], [], [], [], [], [], []
    n = en = 0
    for s, name, M in parts:
        m, title = s.model._m, name + " \u00b7 " if name else ""
        if id(s) not in done:
            if s.dim >= 2:
                F = tessellate(s, deflection, angle)
                lines = {e: F.nodes[i] for e, i in F.edges.items()}
                faces = [(f, F.nodes[v], nor, t) for f, t, v, nor in F.faces]
            else:
                faces, lines = [], {e.index: np.array([m.edge_point(e.index, q) for q in ([0, 1] if e.type == "line" else np.linspace(0, 1, 65))]) for e in s.edges}
            done[id(s)] = faces, lines
        for f, X, nor, t in done[id(s)][0]:
            i = m.face_info(f)
            P.append(X @ M[:3, :3].T + M[:3, 3])
            N.append(nor @ M[:3, :3].T)
            T.append(t + n)
            C.append(_rgb(color_of(i["tags"], colors) or color))
            L.append(_label("face", f, i, title))
            n += len(X)
        for e, X in done[id(s)][1].items():
            EX.append(X @ M[:3, :3].T + M[:3, 3])
            ET.append(_strip(len(X), en))
            EL.append(_label("edge", e, m.edge_info(e), title))
            en += len(X)
    if not EX:
        raise ValueError("nothing to show: the shape has no edges")
    X = np.concatenate(P + EX)
    S = _Scene(X.min(0), X.max(0))
    if P:
        S.add("faces", "triangles", np.concatenate(P), T, C, L, normals=np.concatenate(N))
    S.add("edges", "lines", np.concatenate(EX), ET, [_rgb(_EDGE)] * len(ET), EL)
    return S.view(len(L), _size(X), view, height)


def _field(v):
    """Position 0..1 of every value in the colour scale, the colours and the range: one hue from zero for one sign, two hues about zero for both."""
    ok = np.isfinite(v)
    if not ok.all():
        raise ValueError(f"the field has {int((~ok).sum())} values that are not finite numbers")
    lo, hi = float(v.min()), float(v.max())
    if lo < 0 < hi:
        h = max(-lo, hi)
        lo, hi, ramp = -h, h, _SIGNED
    else:
        ramp = _BLUE[::-1] if hi <= 0 and lo < 0 else _BLUE
    d = hi - lo
    return ((v - lo) / d if d > 0 else np.zeros(len(v))), dict(ramp=[_rgb(c) for c in ramp], range=[lo, hi])


def show_mesh(mesh, field=None, vectors=None, param=None, name=None, scale=None, arrows=1500, X=None, color=_GREY, colors=None, view="iso", height=480,
              displacements=None, factor=None):
    """Interactive view of a mesh, with a nodal field as colours and nodal vectors as arrows.

    The face or edge of the shape under the pointer is named with its tags, together with the nearest node, its position and its value.

    Parameters
    ----------
    mesh : FEMesh
        Of solids (their surface is shown), sheets or wires.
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
    view : {"iso", "+x", "+y", "+z"}, default "iso"
        First direction to look from.
    height : int, default 480
        Height in a notebook, pixels.
    displacements : array (n_nodes, 3), optional
        Displacements of the nodes, e.g. of an analysis or a buckling mode: the mesh is shown deformed, with a slider for the factor from 0 to twice
        `factor`.
    factor : float, optional
        First factor of the displacements; default: 1 if the largest one has at least 1/20 of the size of the mesh, else such that it has 1/10.

    Returns
    -------
    View

    Raises
    ------
    ValueError
        If an array has the wrong shape or values that are not finite.
    KeyError
        If the parameter is unknown.

    See Also
    --------
    show, structcad.io.write_vtk

    Notes
    -----
    A field with one sign is shown with one hue, light at the smaller magnitude; one with both signs with two hues on a range that is symmetric about zero.
    Colours are interpolated linearly in flat triangles: quadratic elements are divided at their mid-side nodes. With `displacements` the light still
    comes from the undeformed surface, arrows stay in place, and the positions under the pointer are the undeformed ones.
    """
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
    for a, want, what in ((X, (n, 3), "X"), (move, (n, 3), "displacements"), (field, (n,), "field"), (vectors, (n, 3), "vectors")):
        if a is not None and a.shape != want:
            raise ValueError(f"{what} must have shape {want}, not {a.shape}")
        if a is not None and not np.isfinite(a).all():
            raise ValueError(f"{what} has values that are not finite numbers")
    m, s = mesh.model._m, mesh.shape
    P, N, T, C, L, node, rim = [], [], [], [], [], [], []
    k = 0
    for f in s.faces:
        cells = list(mesh.cells_of(f).values())
        if not cells:
            continue
        tri = np.concatenate([c[:, _TRI[c.shape[1]]].reshape(-1, 3) for c in cells])
        v, t = np.unique(tri, return_inverse=True)
        t = t.reshape(-1, 3)
        A = np.cross(X[tri[:, 1]] - X[tri[:, 0]], X[tri[:, 2]] - X[tri[:, 0]])
        q = np.zeros((len(v), 3))
        for j in range(3):                                  # mean normal per face, weighted by the areas
            np.add.at(q, t[:, j], A)
        P.append(X[v])
        N.append(q / np.maximum(np.linalg.norm(q, axis=1), 1e-300)[:, None])
        T.append(t + k)
        node.append(v)
        i = m.face_info(f.index)
        C.append(_rgb(color_of(i["tags"], colors) or color))
        L.append(_label("face", f.index, i))
        for c in cells:
            r = _RIM[c.shape[1]]
            rim.append(np.concatenate([np.c_[c[:, a], c[:, b]] for a, b in zip(r, r[1:])]))
        k += len(v)
    EN, ET, EL = [], [], []
    e0 = 0
    for e in s.edges:
        if e.index in mesh._e:
            c = mesh._e[e.index]
            c = c[:, [0, 2, 1]] if c.shape[1] == 3 else c
            i = np.r_[c[:, :-1].ravel(), c[-1, -1]]
            EN.append(i)
            ET.append(_strip(len(i), e0))
            EL.append(_label("edge", e.index, m.edge_info(e.index)))
            e0 += len(i)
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
        at, more["field"] = _field(field[shown])
        more["field"]["name"] = name or "field"
    faces = len(L)
    if P:
        S.add("faces", "triangles", np.concatenate(P), T, C, L, np.concatenate(N), at[:k] if field is not None else None, shift(shown[:k]))
        r = np.unique(np.sort(np.concatenate(rim), axis=1), axis=0)
        v, r = np.unique(r, return_inverse=True)
        S.add("elements", "lines", X[v], [r.reshape(-1, 2)], [_rgb(_MESH)], moves=shift(v))
    if EN:                                                  # a mesh of wires carries the field on its lines
        S.add("edges", "lines", X[np.concatenate(EN)], ET, [_rgb(_EDGE)] * len(ET), EL, values=at[k:] if field is not None and not P else None, moves=shift(np.concatenate(EN)))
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
    more["nodes"] = dict(x=_f32(X[shown]), number=_u32(shown))
    if field is not None:
        more["nodes"]["value"] = _f32(field[shown])
    # the page looks nodes up by their place in x: faces first, then edges
    S.layers = [dict(d, offset=k if d["name"] == "edges" else 0) for d in S.layers]
    count = ", ".join(f"{len(c)} {t}" for t, c in mesh.cells.items())
    return S.view(faces, f"{len(np.unique(shown))} of {n} nodes shown \u00b7 {count} \u00b7 {_size(X[shown])}{thin}", view, height, **more)
