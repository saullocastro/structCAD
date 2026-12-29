"""Export of geometry (STEP, IGES, STL, glTF, OBJ, VRML), alone or as an :class:`Assembly`, and of meshes (Abaqus .inp, Nastran .bdf, legacy .vtk,
Gmsh .msh 2.2). STEP, STL and the mesh formats are written here, the others in iges_out.py and gltf.py.

Colours and layers are tags of faces: ``"color=#rrggbb"`` and ``"layer=NAME"``. Like all tags they are kept by every operation; the writers
turn them into colours and layers of the file, and STEP import makes them from the file."""
import os
import re
import numpy as np
from . import _core
from .arguments import warn as _warn
from .assembly import Product


def export(shape, path, **kw):
    """Write a Shape or an Assembly; the format follows from the extension.

    See :doc:`/export`.

    Parameters
    ----------
    shape : Shape or Assembly
        What to write.
    path : str
        ``.step``/``.stp``, ``.igs``/``.iges``, ``.glb``/``.gltf``, ``.obj``, ``.wrl``/``.vrml``, ``.scview`` for the web viewer or, for shapes only, ``.stl``.
    **kw
        Options of the writer of that format.

    Returns
    -------
    str
        The path.

    Raises
    ------
    ValueError
        If the extension is unknown or the shape has neither solids nor sheets.

    See Also
    --------
    write_step, write_stl, structcad.iges_out.write_iges, structcad.gltf.write_gltf, structcad.gltf.write_obj, structcad.gltf.write_vrml, structcad.viewfile.write_view
    """
    from . import gltf, iges_out, viewfile
    ext = os.path.splitext(path)[1].lower()
    f = {".step": write_step, ".stp": write_step, ".stl": write_stl, ".igs": iges_out.write_iges, ".iges": iges_out.write_iges, ".glb": gltf.write_gltf, ".gltf": gltf.write_gltf,
         ".obj": gltf.write_obj, ".wrl": gltf.write_vrml, ".vrml": gltf.write_vrml, ".scview": viewfile.write_view}.get(ext)
    if f is None:
        raise ValueError(f"unknown geometry format {ext!r} (use .step, .igs, .glb, .gltf, .obj, .wrl, .stl or .scview)")
    f(shape, path, **kw)
    return path


# ---------------------------------------------------------------- colours, layers, assemblies
def parse_color(c):
    """Colour as three numbers.

    Parameters
    ----------
    c : str or sequence of float
        ``"#rrggbb"`` or red, green and blue from 0 to 1.

    Returns
    -------
    tuple of float
        Red, green and blue from 0 to 1.

    Raises
    ------
    ValueError
        If it is not a colour.
    """
    if isinstance(c, str):
        if not re.fullmatch(r"#[0-9a-fA-F]{6}", c):
            raise ValueError(f"unknown colour {c!r} (use '#rrggbb' or three numbers from 0 to 1)")
        return tuple(int(c[i:i + 2], 16) / 255 for i in (1, 3, 5))
    r = tuple(float(x) for x in c)
    if len(r) != 3 or not all(0 <= x <= 1 for x in r):
        raise ValueError(f"unknown colour {c!r} (use '#rrggbb' or three numbers from 0 to 1)")
    return r


def _hex_rgb(rgb):
    return "#" + "".join(f"{round(255 * c):02x}" for c in rgb)


def color_of(tags, colors=None):
    """Colour of a face.

    Parameters
    ----------
    tags : list of str
        Tags of the face.
    colors : dict, optional
        ``{tag: colour}``, a colour being ``"#rrggbb"`` or three numbers from 0 to 1 (sRGB). The first tag of the face that has an
        entry decides; without one, the last tag of the form ``"color=#rrggbb"``.

    Returns
    -------
    tuple of float or None
        Red, green and blue from 0 to 1.
    """
    for t in tags:
        if colors and t in colors:
            return parse_color(colors[t])
    own = [t[6:] for t in tags if t.startswith("color=")]
    return parse_color(own[-1]) if own else None


def _layers_of(tags):
    return [t[6:] for t in tags if t.startswith("layer=")]


def _names(tags):
    return [t for t in tags if not t.startswith(("color=", "layer=", "pmi="))]


def _rigid(M):
    return np.abs(M[:3, :3] @ M[:3, :3].T - np.eye(3)).max() < 1e-9 and np.linalg.det(M[:3, :3]) > 0


class Assembly(Product):
    """Shapes with names and placements, and relations between them.

    A shape that is added several times is written once and placed several times. Parts may belong to different models, and may be
    assemblies themselves.

    See :doc:`/placing_parts`.

    Parameters
    ----------
    name : str, default "assembly"
        Name of the product.

    Attributes
    ----------
    parts : list of tuple
        ``(shape or assembly, name, matrix)``.
    constraints : list of structcad.assembly.Constraint
        Relations between the parts, see :meth:`~structcad.assembly.Product.mate`, :meth:`~structcad.assembly.Product.align`, :meth:`~structcad.assembly.Product.coaxial`, :meth:`~structcad.assembly.Product.distance` and :meth:`~structcad.assembly.Product.angle`.
    solution : structcad.assembly.Solution or None
        Result of the last :meth:`~structcad.assembly.Product.solve`.
    trails : list of numpy.ndarray
        Lines (2, 3) of an exploded assembly, see :meth:`exploded`.

    See Also
    --------
    export : the formats; all but STL keep the structure or at least the placements.
    structcad.assembly.Product : parts list, constraints, mass and interference; the methods of that class belong to this one.

    Notes
    -----
    The matrices in `parts` are numbers. The derivatives of positions that were given as expressions, or that follow from constraints, are kept beside them, see :meth:`~structcad.assembly.Product.motion`.
    An assembly is not part of the recipe of a shape; :meth:`~structcad.assembly.Product.rebuild` makes it again for other parameters.

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model()
    >>> bolt = m.cylinder(2, 20)
    >>> a = sc.Assembly("frame").add(m.box(40, 20, 5), "plate").add(bolt, "bolt", at=(10, 10, 0)).add(bolt, "bolt", at=(30, 10, 0))
    >>> len(a.parts)
    3
    >>> a.export("frame.step")                              # doctest: +SKIP
    """

    def __init__(self, name="assembly"):
        self.name, self.parts, self._first = name, [], {}  # _first: name of the first use of every part
        self.constraints, self.solution, self.trails = [], None, []
        self._given, self._fixed, self._motion = [], set(), None  # positions as they were given; numbers of fixed parts; derivatives of the positions

    def __repr__(self):
        n = [k for _, k, _ in self.parts]
        return f"<Assembly {self.name!r}: {len(n)} part{'s' * (len(n) != 1)}{': ' * bool(n)}{', '.join(map(str, n[:8]))}{', ...' * (len(n) > 8)}{f'; {len(self.constraints)} constraints' if self.constraints else ''}>"

    def add(self, part, name=None, at=(0, 0, 0), angle=0.0, axis=(0, 0, 1), placement=None):
        """Place a part.

        Parameters
        ----------
        part : Shape or Assembly
            What to place.
        name : str, optional
            Name of this use of the part; default the name of the assembly, or "part1", "part2", ..
        at : sequence of 3 floats or Expr, default (0, 0, 0)
            Position of the origin of the part.
        angle : float or Expr, default 0
            Rotation about `axis` through the origin of the part, radians, before it is moved.
        axis : sequence of 3 floats or Expr, default (0, 0, 1)
            Axis of the rotation.
        placement : array (4, 4), optional
            Homogeneous matrix used instead of `at`, `angle` and `axis`; a rotation and a translation.

        Returns
        -------
        Assembly
            This assembly, so that calls can be chained.

        Raises
        ------
        ValueError
            If the placement is not a rotation and translation, or the assembly would contain itself.
        """
        if isinstance(part, Assembly) and (part is self or part._has(self)):
            raise ValueError(f"assembly {self.name!r} cannot contain itself")
        if placement is None:
            z = np.array([float(x) for x in axis])
            if not np.linalg.norm(z) > 0:
                raise ValueError("the axis of a placement has no direction")
            z = z / np.linalg.norm(z)
            K = np.array([[0, -z[2], z[1]], [z[2], 0, -z[0]], [-z[1], z[0], 0]])
            M = np.eye(4)
            a = float(angle)
            M[:3, :3] += np.sin(a) * K + (1 - np.cos(a)) * K @ K
            M[:3, 3] = [float(x) for x in at]
        else:
            M = np.array([[float(x) for x in r] for r in placement])
        if M.shape != (4, 4) or not np.isfinite(M).all() or np.abs(M[3] - [0, 0, 0, 1]).max() > 0 or not _rigid(M):
            raise ValueError("a placement must be a rotation and a translation; mirror or scale the shape itself")
        if name is None:
            name = self._first.get(id(part)) or (part.name if isinstance(part, Assembly) else f"part{len(self._first) + 1}")
        self._first.setdefault(id(part), str(name))
        self.parts.append((part, str(name), M))
        self._given.append((tuple(at), angle, tuple(axis)) if placement is None else ((0.0, 0.0, 0.0), 0.0, (0.0, 0.0, 1.0)))
        self._motion = None
        return self

    def _has(self, o):
        return any(q is o or isinstance(q, Assembly) and q._has(o) for q, _, _ in self.parts)

    @property
    def depth(self):
        """Levels of parts below this one.

        Returns
        -------
        int
            1 if no part is an assembly.
        """
        return 1 + max([q.depth for q, _, _ in self.parts if isinstance(q, Assembly)], default=0)

    def placed(self):
        """All shapes with their full placement.

        Returns
        -------
        list of tuple
            ``(shape, name, matrix)``; names of subassemblies are joined by ``/``.
        """
        out = []
        for q, n, M in self.parts:
            out += [(s, f"{n}/{k}", M @ T) for s, k, T in q.placed()] if isinstance(q, Assembly) else [(q, n, M)]
        return out

    def project(self, direction, up=None, perspective=None, origin=(0, 0, 0), seams=False):
        """Visible and hidden edges and outlines of all parts together.

        Parameters
        ----------
        direction : str or tuple
            Direction of sight. All arguments are explained in :meth:`structcad.api.Shape.project`.
        up : tuple, optional
            Upward direction.
        perspective : float or Expr, optional
            Distance of the eye.
        origin : tuple, optional
            Origin of the drawing plane.
        seams : bool, default False
            Give the edges inside one surface too.

        Returns
        -------
        structcad.drawing.Projection
            Curves by class; each has the number of its part.

        Raises
        ------
        ValueError
            As :meth:`structcad.api.Shape.project`.

        See Also
        --------
        structcad.drawing.Drawing
        """
        from .drawing import Projection
        return Projection(self, direction, up, perspective, origin, seams)

    @property
    def bbox(self):
        """Axis-aligned box around the placed boxes of the shapes.

        Returns
        -------
        tuple of numpy.ndarray
            Smallest and largest coordinates, shape (3,) each.

        Raises
        ------
        ValueError
            If the assembly is empty.
        """
        X = [np.array([[c[i][k] for k, i in enumerate(j)] for j in np.ndindex(2, 2, 2)]) @ M[:3, :3].T + M[:3, 3] for s, _, M in self.placed() for c in [s.bbox]]
        if not X:
            raise ValueError("the assembly is empty")
        X = np.concatenate(X)
        return X.min(0), X.max(0)

    def export(self, path, **kw):
        """Write a file, see :func:`export`.

        See :doc:`/export`.

        Parameters
        ----------
        path : str
            File; its extension gives the format.
        **kw
            Options of the writer.

        Returns
        -------
        str
            The path.

        Examples
        --------
        >>> import structcad as sc
        >>> import tempfile, os
        >>> d = tempfile.TemporaryDirectory()
        >>> path = os.path.join(d.name, 'a.step')
        >>> b = sc.Model().box(3, 2, 1)
        >>> _ = sc.Assembly('two').add(b, 'low').add(b, 'high', at=(0, 0, 1)).export(path)
        >>> round(sc.read_step(path).volume, 9)
        12.0
        >>> d.cleanup()
        """
        return export(self, path, **kw)

    def show(self, **kw):
        """Interactive view, see :func:`structcad.view.show`.

        See :doc:`/export`.

        Parameters
        ----------
        **kw
            Options of that function.

        Returns
        -------
        structcad.view.View
            Page; notebooks show it by themselves, `save` writes it to a file.

        Examples
        --------
        >>> import structcad as sc
        >>> b = sc.Model().box(3, 2, 1)
        >>> view = sc.Assembly('two').add(b, 'low').add(b, 'high', at=(0, 0, 1)).show()
        """
        from .view import show
        return show(self, **kw)


def export_mesh(mesh, path, **kw):
    """Write a mesh to a file.

    Parameters
    ----------
    mesh : FEMesh
        Mesh.
    path : str or path-like
        File. Its extension gives the format: ``.inp`` for :func:`write_inp`, ``.bdf`` or ``.nas`` for :func:`write_bdf`,
        ``.vtk`` for :func:`write_vtk`, ``.msh`` for :func:`write_msh`, ``.scview`` for :func:`structcad.viewfile.write_view`.
    **kw
        Options of the writer.

    Returns
    -------
    str or path-like
        ``path``.

    Raises
    ------
    ValueError
        If the extension is unknown.

    See Also
    --------
    write_inp, write_bdf, write_vtk, write_msh, structcad.viewfile.write_view, export
    """
    from .viewfile import write_view
    ext = os.path.splitext(path)[1].lower()
    f = {".inp": write_inp, ".bdf": write_bdf, ".nas": write_bdf, ".vtk": write_vtk, ".msh": write_msh, ".scview": write_view}.get(ext)
    if f is None:
        raise ValueError(f"unknown mesh format {ext!r} (use .inp, .bdf, .vtk, .msh or .scview)")
    f(mesh, path, **kw)
    return path


def _face_uses(shape):
    """(face, sign) with sign +1 when the outward normal is the chart normal; sheets keep the chart normal."""
    r = []
    for i in range(shape._b.n_solids):
        for sh in shape._b.shells(i):
            r += [tuple(u) for u in sh]
    return r + [(f, 1) for f in shape._b.free_faces]


def _far(X):
    """Are the points so far from the origin, a hundred times their extent, that numbers of 32 bits or 9 digits hold their shape badly?"""
    lo, hi = X.min(0), X.max(0)
    return max(np.abs(lo).max(), np.abs(hi).max()) > 100 * np.linalg.norm(hi - lo)


def write_stl(shape, path, binary=True, size=None, angle=0.2, deflection=None):
    """Write a triangulated surface in the STL format.

    Parameters
    ----------
    shape : Shape
        Solids and sheets.
    path : str or path-like
        File.
    binary : bool, optional
        If True, the default, the binary format with single precision; otherwise text.
    size : float, optional
        Largest edge of a triangle: gives the triangles of good shape of :func:`structcad.mesh.mesh_shape` instead, without a bound of their distance.
    angle : float, optional
        Largest turning angle per triangle on curved faces, in radians; 0.2 by default.
    deflection : float, optional
        Largest distance between the triangles and the shape; default 1/500 of the diagonal of the bounding box. See :func:`structcad.tess.tessellate`.

    Raises
    ------
    ValueError
        For an assembly, a shape without faces, or if `size` and `deflection` are both given.

    Warns
    -----
    UserWarning
        If the shape is so far from the origin that single precision turns or flattens triangles.

    See Also
    --------
    write_step : Exact geometry.
    structcad.tess.tessellate : The triangles.

    Notes
    -----
    Neighbouring faces have common points on their edges, so the surface of a solid is watertight. The
    normals point out of the solids.
    """
    if isinstance(shape, Assembly):
        raise ValueError("STL holds a single shape: export the parts of the assembly one by one, or use .glb or .obj")
    if size is None:
        from .tess import tessellate
        F = tessellate(shape, deflection, angle)
        X, t = F.nodes, F.triangles
    else:
        if deflection is not None:
            raise ValueError("STL: give either size or deflection")
        o = _core.MeshOpts()
        o.size, o.angle, o.surface_only, o.sweep = float(size), angle, True, False
        M = _core.make_mesh(shape.model._m, shape._b, o)
        X, T = M.nodes, M.tri_cells()
        t = np.vstack([T[f] if s > 0 else T[f][:, ::-1] for f, s in _face_uses(shape)])
    P = X[t]
    n = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
    n = n / np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    if binary:
        a = np.zeros(len(t), dtype=[("n", "<f4", 3), ("p", "<f4", (3, 3)), ("a", "<u2")])
        a["n"], a["p"] = n, P
        if _far(X):
            Q = a["p"].astype(float)
            q = np.cross(Q[:, 1] - Q[:, 0], Q[:, 2] - Q[:, 0])
            if bad := int(((q * n).sum(1) <= 0.9 * np.linalg.norm(q, axis=1)).sum()):
                _warn(f"STL: the shape is so far from the origin, up to {np.abs(X).max():.6g}, that {bad} of {len(t)} triangles are turned or flattened by the single precision of the binary format; "
                      "move it closer to the origin or use binary=False")
        with open(path, "wb") as f:
            f.write(b"structCAD".ljust(80) + np.uint32(len(t)).tobytes() + a.tobytes())
    else:
        row = "vertex %.15g %.15g %.15g\n" if _far(X) else "vertex %.9g %.9g %.9g\n"
        with open(path, "w") as f:
            f.write("solid structCAD\n")
            for q, p in zip(n, P):
                f.write("facet normal %.9g %.9g %.9g\nouter loop\n" % tuple(q) + "".join(row % tuple(v) for v in p) + "endloop\nendfacet\n")
            f.write("endsolid structCAD\n")


# ---------------------------------------------------------------- STEP
def _curve_report(r):
    """What the writers return about the edges, from the EdgeReport of the kernel."""
    for i, d, L in r.far:
        _warn(f"edge {i} is written as a curve that is up to {d:.1e} away from it, {d / L:.0e} of its length")
    return {"edges": r.edges, "fitted": r.fitted, "error": r.error, "edge": r.edge if r.error else None}


def _step_shape(s, shape, colors, layers, done):
    """Solids and sheets of a shape: (items of its representation, kind of representation, styled items). layers: {name: items}, extended. done: EdgeReport."""
    m = shape.model._m
    part, ent, looks = _core.StepPart(s, m, done), {}, {}

    def faces(uses):
        """Text of the pointers to the faces, which are written with their edges."""
        new = part.faces(uses)
        for u, p in zip(uses, new):
            t = m.face_tags(u[0])
            ent[u], looks[u] = p, (color_of(t, colors), _layers_of(t), _names(t))
        return ",".join(new)
    items, styles = [], []

    def dress(item, uses):
        """Colour and layers of the item if all of its faces agree, else of the faces."""
        def style(q, rgb):
            c = s.add("COLOUR_RGB('',%s)" % ",".join(_core.step_number(x) for x in rgb))
            a = s.add(f"FILL_AREA_STYLE('',({s.add(f'''FILL_AREA_STYLE_COLOUR('',{c})''')}))")
            u = s.add(f"SURFACE_STYLE_USAGE(.BOTH.,{s.add(f'''SURFACE_SIDE_STYLE('',({s.add(f'SURFACE_STYLE_FILL_AREA({a})')}))''')})")
            styles.append(s.add(f"STYLED_ITEM('color',({s.add(f'PRESENTATION_STYLE_ASSIGNMENT(({u}))')}),{q})"))
        rgb = {looks[u][0] for u in uses}
        for u in [None] if len(rgb) == 1 else uses:
            c = looks[u or uses[0]][0]
            if c is not None:
                style(ent[u] if u else item, c)
        on_layer = {}
        for u in uses:
            for l in dict.fromkeys(looks[u][1]):
                on_layer.setdefault(l, []).append(ent[u])
        for l, on in on_layer.items():
            layers.setdefault(l, []).extend([item] if len(on) == len(uses) else on)
    for i in range(shape._b.n_solids):
        shells = [[tuple(u) for u in q] for q in shape._b.shells(i)]
        sh = [s.add(f"CLOSED_SHELL('',({faces(q)}))") for q in shells]
        uses = [u for q in shells for u in q]
        name = _core.step_string(",".join(t for t in looks[uses[0]][2] if all(t in looks[u][2] for u in uses)) or f"solid{i}")
        if len(sh) == 1:
            items.append(s.add(f"MANIFOLD_SOLID_BREP('{name}',{sh[0]})"))
        else:
            v = ",".join(s.add(f"ORIENTED_CLOSED_SHELL('',*,{q},.T.)") for q in sh[1:])
            items.append(s.add(f"BREP_WITH_VOIDS('{name}',{sh[0]},({v}))"))
        dress(items[-1], uses)
    if shape._b.free_faces:
        sh = s.add(f"OPEN_SHELL('',({faces([(f, 1) for f in shape._b.free_faces])}))")
        items.append(s.add(f"SHELL_BASED_SURFACE_MODEL('sheets',({sh}))"))
        dress(items[-1], [(f, 1) for f in shape._b.free_faces])
    if not items:
        raise ValueError("nothing to export: STEP output supports solids and sheets")
    kind = "ADVANCED_BREP_SHAPE_REPRESENTATION" if shape._b.n_solids and not shape._b.free_faces else "MANIFOLD_SURFACE_SHAPE_REPRESENTATION" if not shape._b.n_solids else "SHAPE_REPRESENTATION"
    return items, kind, styles, {f: p for (f, _), p in ent.items()}


def _step_length(s, units):
    """Length unit: a metre with a prefix, or a multiple of the millimetre."""
    pre = {"mm": ".MILLI.", "cm": ".CENTI.", "m": "$", "um": ".MICRO."}
    si = lambda u: s.add(f"(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT({pre[u]},.METRE.))")
    if units in pre:
        return si(units)
    name, f = {"in": ("INCH", 25.4), "ft": ("FOOT", 304.8)}[units]
    q = s.add(f"LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({_core.step_number(f)}),{si('mm')})")
    return s.add(f"(CONVERSION_BASED_UNIT('{name}',{q}) LENGTH_UNIT() NAMED_UNIT({s.add('DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)')}))")


def write_step(shape, path, units="mm", name=None, colors=None, pmi=None, validation=None):
    """Write solids and sheets, or an assembly of them, as a STEP file (AP214, or AP242 with `pmi`).

    See :doc:`/export`.

    Parameters
    ----------
    shape : Shape or Assembly
        What to write.
    path : str
        File name.
    units : {"mm", "cm", "m", "in", "ft", "um"}, default "mm"
        Unit of the numbers of the model; the numbers themselves are written unchanged.
    name : str, optional
        Product name; default "structCAD part", or the name of the assembly.
    colors : dict, optional
        ``{tag: "#rrggbb" or (r, g, b)}``, see :func:`color_of`. Without it only tags ``"color=#rrggbb"`` give colours.
    pmi : structcad.pmi.Pmi or list of Pmi, optional
        Dimensions, tolerances, datums, notes and materials; for an assembly one for each shape that has some.
    validation : bool, optional
        Write volume, surface area and centroid of every shape, with which a reader can check the result; :meth:`structcad.api.Model.read_step` does so. Default: if `pmi` is given.

    Returns
    -------
    dict
        What the edges became: ``"edges"`` with the numbers of lines, circles, ellipses and splines, ``"fitted"`` the number of splines that are
        approximations, ``"error"`` the largest distance found between a written curve and its edge, in units of the model, and ``"edge"`` the index of that edge.

    Raises
    ------
    ValueError
        If there is nothing to write (wires and points only), the unit is unknown, or a Pmi belongs to a shape that is not written.

    Warns
    -----
    UserWarning
        If the curve of an edge is farther away than :math:`10^{-7}` of its length.

    See Also
    --------
    structcad.api.Model.read_step, structcad.pmi.Pmi, structcad.iges_out.write_iges, Assembly

    Notes
    -----
    Planes, cylinders, cones, spheres, tori and splines are written as such, and so are lines, circles, ellipses and spline curves. An edge known only as
    the intersection of two surfaces is written exactly if it is a line, a circle, a plane section of a cylinder, cone or sphere, a curve along u or v of a
    spline surface, or a plane section of an extruded spline: such a curve is accepted if it lies on both surfaces to :math:`10^{-12}` of the size of the
    coordinates. Other edges are interpolated by splines of degree 5, through exact points at the averages of the knots; spans are divided until the
    curve is closer than :math:`10^{-9}` of its length at four places per span. Where the edge crosses a knot line of a surface the spline has a multiple knot. Offsets of spline surfaces are written as splines of degree 7,
    fitted to :math:`10^{-9}` of the size. Knots of splines that the shape does not need are removed.

    Faces are named by their tags, separated by commas. A solid is named by the tags that all of its faces have. Colours are styled items on the
    solid if all of its faces agree, else on the faces; layers are presentation layer assignments. Every shape of an assembly is one product, every
    use of it an occurrence with an item defined transformation [1]_.

    References
    ----------
    .. [1] ISO 10303-43, Integrated generic resources: Representation structures; ISO 10303-46, Visual presentation.

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model()
    >>> m.box(3, 2, 1).export("box.step", colors={"zmax": "#c03020"})      # doctest: +SKIP
    """
    from .pmi import write as write_pmi, write_properties
    if units not in ("mm", "cm", "m", "in", "ft", "um"):
        raise ValueError(f"unknown unit {units!r} (use mm, cm, m, in, ft or um)")
    s, layers, done, used, count, edges = _core.StepText(), {}, {}, set(), {}, _core.EdgeReport()
    top = isinstance(shape, Assembly)
    info = {id(p.shape): p for p in ([] if pmi is None else pmi if isinstance(pmi, (list, tuple)) else [pmi])}
    lost = set(info) - {id(q) for q, _, _ in (shape.placed() if top else [(shape, "", None)])}
    if lost:
        raise ValueError(f"write_step: {info[lost.pop()]!r} belongs to a shape that is not written; make it for this shape, or use its rebuild()")
    validation = bool(info) if validation is None else validation
    if top and not shape.parts:
        raise ValueError("nothing to export: the assembly is empty")
    lo, hi = shape.bbox
    u = [_step_length(s, units), s.add("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))"), s.add("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())")]
    tol = s.add(f"UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({_core.step_number(1e-6 * np.linalg.norm(hi - lo))}),{u[0]},'distance_accuracy_value','')")
    ctx = s.add(f"(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(({tol})) GLOBAL_UNIT_ASSIGNED_CONTEXT(({','.join(u)})) REPRESENTATION_CONTEXT('',''))")
    app = s.add(f"APPLICATION_CONTEXT('{'managed model based 3d engineering' if info else 'automotive design'}')")
    s.add(f"APPLICATION_PROTOCOL_DEFINITION('international standard','{'ap242_managed_model_based_3d_engineering' if info else 'automotive_design'}',{2013 if info else 2000},{app})")
    home = s.axis((0, 0, 0), (0, 0, 1), (1, 0, 0))

    def product(q, title):
        """(product definition, representation) of a shape or assembly, written once."""
        if id(q) in done:
            return done[id(q)]
        key, k = title, count.get(title, 1)
        while key in used:                                  # different products need different identifiers
            k += 1
            key = f"{title} ({k})"
        used.add(key)
        count[title] = k
        prod = s.add(f"PRODUCT('{_core.step_string(key)}','{_core.step_string(title)}','',({s.add(f'''PRODUCT_CONTEXT('',{app},'mechanical')''')}))")
        s.add(f"PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,({prod}))")
        pd = s.add(f"PRODUCT_DEFINITION('design','',{s.add(f'''PRODUCT_DEFINITION_FORMATION('','',{prod})''')},{s.add(f'''PRODUCT_DEFINITION_CONTEXT('part definition',{app},'design')''')})")
        if isinstance(q, Assembly):
            kids = [(product(p, n), n, s.axis(M[:3, 3], M[:3, 2], M[:3, 0])) for p, n, M in q.parts]
            rep = s.add(f"SHAPE_REPRESENTATION('{_core.step_string(key)}',({','.join(dict.fromkeys([home] + [a for _, _, a in kids]))}),{ctx})")
            for (d, r), n, a in kids:
                occ.append(n)
                use = s.add(f"NEXT_ASSEMBLY_USAGE_OCCURRENCE('{len(occ)}','{_core.step_string(n)}','',{pd},{d},$)")
                rel = s.add(f"(REPRESENTATION_RELATIONSHIP('','',{r},{rep}) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION({s.add(f'''ITEM_DEFINED_TRANSFORMATION('','',{home},{a})''')}) "
                            "SHAPE_REPRESENTATION_RELATIONSHIP())", True)
                s.add(f"CONTEXT_DEPENDENT_SHAPE_REPRESENTATION({rel},{s.add(f'''PRODUCT_DEFINITION_SHAPE('','',{use})''')})")
        else:
            items, kind, styles, ent = _step_shape(s, q, colors, layers, edges)
            rep = s.add(f"{kind}('',({','.join([home] + items)}),{ctx})")
            if styles:
                s.add(f"MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',({','.join(styles)}),{ctx})")
        pds = s.add(f"PRODUCT_DEFINITION_SHAPE('','',{pd})")
        s.add(f"SHAPE_DEFINITION_REPRESENTATION({pds},{rep})")
        if not isinstance(q, Assembly):
            if id(q) in info:
                write_pmi(s, info[id(q)], pds, pd, rep, ctx, u, ent)
            if validation:
                write_properties(s, q, pds, ctx, u[0])
        done[id(q)] = pd, rep
        return done[id(q)]
    occ = []                                                # names of the occurrences so far: their number is the identifier
    product(shape, name or (shape.name if top else "structCAD part"))
    for l, q in layers.items():
        s.add(f"PRESENTATION_LAYER_ASSIGNMENT('{_core.step_string(l)}','',({','.join(dict.fromkeys(q))}))")
    with open(path, "w", encoding="ascii") as f:
        f.write("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'structCAD','structCAD','');\n"
                f"FILE_SCHEMA(('{'AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }' if info else 'AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'}'));\nENDSEC;\nDATA;\n")
        f.write(s.text())
        f.write("ENDSEC;\nEND-ISO-10303-21;\n")
    return _curve_report(edges)


# ---------------------------------------------------------------- meshes
_VTK = {"line2": 3, "line3": 21, "tri3": 5, "tri6": 22, "quad4": 9, "quad8": 23, "quad9": 28, "tet4": 10, "tet10": 24, "hex8": 12, "hex20": 25,
        "wedge6": 13, "wedge15": 26, "pyramid5": 14, "pyramid13": 27}
_GMSH = {"line2": 1, "line3": 8, "tri3": 2, "tri6": 9, "quad4": 3, "quad8": 16, "quad9": 10, "tet4": 4, "tet10": 11, "hex8": 5, "hex20": 17,
         "wedge6": 6, "wedge15": 18, "pyramid5": 7, "pyramid13": 19}
_GPERM = {"tet10": [0, 1, 2, 3, 4, 5, 6, 7, 9, 8], "hex20": [0, 1, 2, 3, 4, 5, 6, 7, 8, 11, 16, 9, 17, 10, 18, 19, 12, 15, 13, 14],
          "wedge15": [0, 1, 2, 3, 4, 5, 6, 8, 12, 7, 13, 14, 9, 11, 10], "pyramid13": [0, 1, 2, 3, 4, 5, 8, 9, 6, 10, 7, 11, 12]}
_ABQ = {"line2": "B31", "line3": "B32", "tri3": "S3", "tri6": "STRI65", "quad4": "S4R", "quad8": "S8R", "quad9": "S9R5", "tet4": "C3D4", "tet10": "C3D10",
        "hex8": "C3D8R", "hex20": "C3D20R", "wedge6": "C3D6", "wedge15": "C3D15", "pyramid5": "C3D5"}


def _known(solver, mesh, names):
    """Refuse elements without a counterpart, before anything is written."""
    bad = [t for t in mesh.cells if t not in names]
    if bad:
        raise ValueError(f"no {solver} element for {', '.join(bad)}: the file was not written")


def _line_names(e, every=False):
    """The tags of an edge for which a file of Gmsh gets line elements. "blend" is a mark of the kernel on the ends of fillets."""
    return [t for t in _names(_set_tags(e, every)) if t != "blend"]


def _every(mesh):
    """The elements that a file of Gmsh gets: those of a shape, also on the faces of solids, or all that a mesh without a shape has."""
    if mesh._sets is not None:
        return {**mesh.line_cells, **mesh.surface_cells, **mesh.solid_cells}
    lines = mesh.line_cells if any(_line_names(e, True) for e in mesh.shape.edges) else {}      # only those of edges with a tag are written
    return {**mesh.surface_cells, **mesh.solid_cells, **lines} or mesh.line_cells


def _used(mesh, cells=None):
    """Nodes that belong to elements, and the map from node index to 0-based position in the file."""
    u = np.unique(np.concatenate([c.ravel() for c in (cells or mesh.cells).values()]))
    r = -np.ones(len(mesh.nodes), int)
    r[u] = np.arange(len(u))
    return u, r


def _every_tag(sets):
    """Whether the names that extrusions, revolutions, sweeps and lofts give to their faces make sets too."""
    if sets not in ("given", "all"):
        raise ValueError(f'sets must be "given" or "all", not {sets!r}')
    return sets == "all"


def _set_tags(e, every=False):
    """The tags of a face or an edge that make sets."""
    return list(e.tags) if every else [t for t in e.tags if t not in e._i["automatic"]]


def _tag_sets(mesh, every=False):
    T = {}
    for f in mesh.shape.faces:
        for t in _names(_set_tags(f, every)):               # colours and layers are no node sets
            T.setdefault(t, []).append(f)
    for e in mesh.shape.edges:
        for t in _names(_set_tags(e, every)):
            T.setdefault(t, []).append(e)
    return T


def _node_sets(mesh, every=False):
    """Indices of the nodes of every tag of the meshed entities, or of the sets of a mesh without a shape."""
    if mesh._sets is not None:
        return {t: s["nodes"] for t, s in mesh._sets.items()}
    return {t: np.unique(np.concatenate([mesh.nodes_of(e) for e in ent])) for t, ent in _tag_sets(mesh, every).items()}


def _labels(names, own, what):
    """Names of sets as Abaqus reads them. It drops spaces and the case of letters unless a name is in quotation marks, and two sets with one name are one set without a word."""
    plain = lambda t: t.replace(" ", "").upper()
    count, out = {}, {}
    for t in names:
        count[plain(t)] = count.get(plain(t), 0) + 1
    for t in names:
        if not t.strip() or len(t) > 80 or not t.isprintable() or '"' in t or t.startswith("__") and t.endswith("__"):
            raise ValueError(f"the tag {t!r} cannot be the name of a set in Abaqus, which takes 1 to 80 characters without quotation marks and not two underscores at both ends: "
                             "the file was not written; use another tag or sets=False")
        if t in own:
            raise ValueError(f"the tag {t!r} is the name of the set of all {what} in this file: the file was not written; use another tag or sets=False")
        if not t.isascii():
            _warn(f"the tag {t!r} has other characters than ASCII, which Abaqus does not support: it may refuse the file or not find the set; use another tag or sets=False")
        out[t] = t if re.fullmatch(r"[A-Za-z][A-Za-z0-9_:-]*", t) and count[plain(t)] == 1 and plain(t) not in own else f'"{t}"'
    return out


def _material_labels(names):
    """Names of materials as Abaqus reads them. Quotation marks help with blanks and commas, but not with the first character and a period."""
    if isinstance(names, str) or not all(isinstance(t, str) for t in names):
        raise TypeError(f"numbering: materials: a list of names is needed, not {names!r}")
    for t in names:
        if not re.match("[A-Za-z]", t) or "." in t or len(t) > 80 or not (t.isascii() and t.isprintable()) or '"' in t:
            raise ValueError(f"numbering: {t!r} cannot be the name of a material in Abaqus, which begins with a letter, also in quotation marks, and has up to 80 characters of ASCII without periods and quotation marks")
    return _labels(dict.fromkeys(names), set(), "materials")


def _num16(x):
    """Number in the 16 characters of the large field format of Nastran, with 12 or more digits where it can."""
    a = abs(x)
    return ("%.*f" % (13 - len(str(int(a))), x) if 1e-2 <= a < 1e9 else "%.9E" % (x if a > 1e-90 else 0.0)).rjust(16)


def _property(q):
    """A property number of Nastran."""
    if isinstance(q, (bool, np.bool_)) or not isinstance(q, (int, np.integer)) or not 0 < q < 10**8:
        raise ValueError(f"pid: a property number is an integer from 1 to 99999999, not {q!r}")
    return int(q)


def _around(solids):
    """For every solid that lies inside of others, with no free face: the tags that can come from the solid on the other side, because more of its faces have them."""
    count, home, out = {}, {}, {}
    for i, v in enumerate(solids):
        for f in v.faces:
            count[f.index] = count.get(f.index, 0) + 1
            home.setdefault(f.index, []).append(i)
    for i, v in enumerate(solids):
        faces = v.faces
        if all(count[f.index] > 1 for f in faces):
            mine = {f.index for f in faces}
            out[i] = {t for j in {j for f in faces for j in home[f.index]} - {i} for f in solids[j].faces if f.index not in mine for t in f.tags}
    return out


def _property_sets(mesh, every=False):
    """The same for Nastran, where the only solid has a name as well."""
    S, n = _element_sets(mesh, every)
    if not S and mesh._sets is None and len(mesh.shape.solids) == 1:
        S = {"part:0": np.arange(n)}
    return S, n


def _element_sets(mesh, every=False):
    """Numbers in the file, from 0, of the elements that belong to every tag of the meshed entities, or to every solid if there are several."""
    from .structural import mesh_sets
    start, n = {}, 0
    for t, c in mesh.cells.items():
        start[t] = n
        n += len(c)
    dim = 3 if mesh.solid_cells else 2 if mesh.surface_cells else 1
    if mesh._sets is not None:
        return {k: np.sort(np.concatenate([start[t] + i for t, i in s["elements"].items()])) for k, s in mesh._sets.items() if s["dim"] == dim}, n
    sets = {k: s for k, s in mesh_sets(mesh, "all" if every else "given").items() if s["dim"] == dim and _names([k])}
    if dim == 3:
        if len(sets) == 1:                                                # one solid: E_<TYPE> says the same
            sets = {}
        own = [[start[t] + i for t, i in q["elements"].items()] for q in (mesh_sets(mesh)[f"part:{i}"] for i in range(len(mesh.shape.solids)))]
        out = {k: np.sort(np.concatenate(own[int(k[5:])])) for k in sets}
        solids = mesh.shape.solids
        around = _around(solids) if len(solids) > 1 else {}
        for i, v in enumerate(solids):                                    # a tag of every face of a solid is a tag of the solid
            tags = set(_names(set.intersection(*(set(_set_tags(f, every)) for f in v.faces))))
            if doubt := tags & around.get(i, set()):
                _warn(f"sets of elements: solid {i} lies inside of other parts, and the tag{'s' if len(doubt) > 1 else ''} {', '.join(map(repr, sorted(doubt)))} of its faces can be that of the part "
                      f"around it: its elements are left out of this set. 'part:{i}' names them")
            for t in sorted(tags - doubt):
                out.setdefault(t, []).extend(own[i])
        return {k: q if k in sets else np.sort(np.concatenate(q)) for k, q in out.items()}, n
    return {k: np.sort(np.concatenate([start[t] + i for t, i in s["elements"].items()])) for k, s in sets.items()}, n


def _named_sets(mesh, every=False):
    """Sets of nodes (indices) and of elements (places in the file, from 0) by tag, and their names for Abaqus."""
    nodes, elements = _node_sets(mesh, every), _element_sets(mesh, every)[0]
    return nodes, elements, _labels(nodes, {"NALL"}, "nodes"), _labels(elements, {f"E_{t.upper()}" for t in mesh.cells}, "elements of a type")


def _group_names(mesh, every=False):
    """Names of the physical groups of Gmsh in their order, with their dimensions."""
    tags = {t: s["dim"] for t, s in mesh._sets.items() if s["dim"]} if mesh._sets is not None else {t: 2 if hasattr(e[0], "normal") else 1 for t, e in _tag_sets(mesh, every).items()}
    if bad := [t for t in tags if '"' in t or not t.isprintable() or len(t.encode()) > 253]:       # Gmsh 4.15 cuts longer ones, and two groups can become one
        raise ValueError(f"the tag {bad[0]!r} cannot be the name of a physical group in Gmsh, which ends at a quotation mark, a line break or after 253 bytes: the file was not written")
    return tags


def _groups(mesh, tags, every=False):
    """What goes into a file of Gmsh, in its order: (type, first row, end) in the arrays of elements, and the numbers of the physical group and of the entity."""
    ids = {t: i + 1 for i, t in enumerate(tags)}
    if mesh._sets is not None:                                              # an element has the first set that contains it
        for cells in (mesh.line_cells, mesh.surface_cells, mesh.solid_cells):
            for t, c in cells.items():
                own = np.zeros(len(c), int)
                for name, s in reversed(mesh._sets.items()):
                    if t in s["elements"]:
                        own[s["elements"][t]] = ids[name]
                cut = [0, *(np.flatnonzero(np.diff(own)) + 1), len(c)]
                yield from ((t, a, b, own[a], max(own[a], 1)) for a, b in zip(cut, cut[1:]))
        return
    dim = 3 if mesh._v else 2 if (mesh._t or mesh._q) else 1
    for e in mesh.shape.faces if dim >= 2 else mesh.shape.edges:
        names = _names(_set_tags(e, every))
        for t, a, b in mesh._places[min(dim, 2) - 1].get(e.index, ()):
            yield t, a, b, ids[names[0]] if names else 0, e.index + 1
    if dim == 3:
        yield from ((t, 0, len(c), 0, 1) for t, c in mesh.solid_cells.items())
    for e in mesh.shape.edges if dim >= 2 else ():                          # last, so that the numbers of the others do not depend on them
        if own := [t for t in _line_names(e, every) if tags[t] == 1]:
            yield from ((t, a, b, ids[own[0]], e.index + 1) for t, a, b in mesh._places[0].get(e.index, ()))


def numbering(mesh, format=".inp", sets="given", materials=()):
    """Numbers and names that a mesh file gives to nodes, elements and sets.

    For programs that add to such a file, for example loads, sections or ties, or that read results.

    See :doc:`/guide/07_import_export`.

    Parameters
    ----------
    mesh : FEMesh
        Mesh.
    format : {".inp", ".bdf", ".nas", ".vtk", ".msh"}, optional
        Kind of file, Abaqus by default.
    sets : {"given", "all"}, optional
        As in :func:`write_inp` and :func:`write_msh`: ``"all"`` for the file that was written with it.
    materials : sequence of str, optional
        Names of materials that you will write into the ``.inp`` file yourself, as a mesh has none. They come back in the form that Abaqus reads.

    Returns
    -------
    dict
        - ``"nodes"``: number of every node of ``mesh.nodes``, shape (n_nodes,); -1 for a node that is not written, as no element uses it;
        - ``"elements"``: ``{type: numbers}``, the numbers of the elements in the order of ``mesh.cells``. In ``.msh`` files of solids the types of ``mesh.surface_cells`` too, and
          those of ``mesh.line_cells`` if an edge has a tag, with 0 for lines that are not written;
        - ``"node_sets"`` and ``"element_sets"``: ``{tag: numbers}``, ascending;
        - ``"node_set_names"`` and ``"element_set_names"``: ``{tag: name in the file}``. In ``.inp`` files a name that needs them has quotation marks;
        - ``"material_names"``: the same for `materials`, ``{}`` without them.

        Abaqus: with the sets that are always there, ``NALL`` and ``E_<TYPE>``. Nastran: the file has no sets; the element sets are those that ``pid`` of :func:`write_bdf` takes.
        VTK: no sets, and all numbers begin at 0. Gmsh: the element sets are the physical groups, with the elements that belong to them.

    Raises
    ------
    ValueError
        If the format is unknown, for a tag or a material that the file cannot have as a name, if `materials` are given for another format than ``.inp``, or
        for elements that Nastran does not have.
    TypeError
        If `mesh` is no mesh, or `materials` is not a list of texts.

    See Also
    --------
    write_inp, write_bdf, write_vtk, write_msh
    structcad.mesh.FEMesh.numbers : The nodes in the order of the file, the inverse of ``"nodes"``.
    structcad.mesh.FEMesh.reorder : Results in the order of the file.
    structcad.mesh.FEMesh.rows_of : Elements of a face or a solid, as rows of ``mesh.cells``.

    Notes
    -----
    The numbers follow from the mesh alone and are the same in every file of the same format. In ``.inp``, ``.bdf`` and ``.msh`` files nodes and elements are counted from 1.

    Abaqus [1]_ drops the blanks of a name and the case of its letters unless it stands in quotation marks, and a comma ends it. Therefore names with other characters than letters, digits and ``_ : -``
    are quoted, and those that differ by blanks and case only. A quoted name must be written with its quotation marks wherever it is used. Even then a name can have 80 characters at most, that
    of a material must begin with a letter, and only ASCII is supported: a tag with other characters gives a warning, a material is refused.

    References
    ----------
    .. [1] Dassault Systemes, *Abaqus Modeling*, "Input Syntax Rules", 2025.

    Examples
    --------
    The elements of the face ``web`` and the name of its set:

    >>> import structcad as sc
    >>> from structcad.io import numbering
    >>> m = sc.Model()
    >>> tee = m.rect(4, 2).tag("skin").fragment(m.rect(4, 1, origin=(0, 1, 0), normal=(0, -1, 0)).tag("web no 1"))
    >>> mesh = tee.mesh(1.0, element="quad")
    >>> k = numbering(mesh)
    >>> k["element_sets"]["web no 1"].tolist(), k["element_set_names"]["web no 1"]
    ([1, 2, 3, 4], '"web no 1"')
    >>> rows = mesh.rows_of("web no 1")["quad4"]
    >>> k["elements"]["quad4"][rows].tolist()
    [1, 2, 3, 4]

    A material for a section of this set:

    >>> steel = numbering(mesh, materials=["Steel, S355"])["material_names"]["Steel, S355"]
    >>> print(f"*SHELL SECTION, ELSET={k['element_set_names']['web no 1']}, MATERIAL={steel}")
    *SHELL SECTION, ELSET="web no 1", MATERIAL="Steel, S355"
    """
    from .mesh import FEMesh
    if not isinstance(mesh, FEMesh):
        raise TypeError(f"numbering: a mesh is needed, not {type(mesh).__name__}")
    format = format.lower() if isinstance(format, str) else format                # as the extension of a file
    if format not in (".inp", ".bdf", ".nas", ".vtk", ".msh"):
        raise ValueError(f"numbering: unknown mesh format {format!r} (use .inp, .bdf, .nas, .vtk or .msh)")
    if len(materials) and format != ".inp":
        raise ValueError(f"numbering: materials: {format} files have no names of materials, only .inp files")
    if format in (".bdf", ".nas"):
        _known("Nastran", mesh, _NASTRAN)
    first = 0 if format == ".vtk" else 1
    r = _used(mesh, _every(mesh) if format == ".msh" else None)[1]
    nodes, elements, n = np.where(r < 0, -1, r + first), {}, first
    written = lambda x: (lambda q: q[q >= 0])(nodes[x])
    all_tags = _every_tag(sets)
    out = dict(nodes=nodes, elements=elements, node_sets={}, element_sets={}, node_set_names={}, element_set_names={}, material_names=_material_labels(materials))
    if format == ".msh":
        tags = _group_names(mesh, all_tags)
        every = _every(mesh)
        elements.update({t: np.zeros(len(c), int) for t, c in every.items()})
        groups = {}
        for t, a, b, group, _ in _groups(mesh, tags, all_tags):
            elements[t][a:b] = np.arange(n, n + b - a)
            groups.setdefault(group, []).append(elements[t][a:b])
            n += b - a
        out["element_sets"] = {t: np.concatenate(groups[i + 1]) for i, t in enumerate(tags) if i + 1 in groups}
        out["element_set_names"] = {t: t for t in out["element_sets"]}
        return out
    for t, c in mesh.cells.items():
        elements[t] = np.arange(n, n + len(c))
        n += len(c)
    if format == ".inp":
        nset, eset, a, b = _named_sets(mesh, all_tags)
        out["node_sets"] = {"NALL": np.sort(written(slice(None))), **{t: q for t, x in nset.items() if len(q := written(x))}}
        out["element_sets"] = {**{f"E_{t.upper()}": q.copy() for t, q in elements.items()}, **{t: q + 1 for t, q in sorted(eset.items())}}
        out["node_set_names"], out["element_set_names"] = {t: a.get(t, t) for t in out["node_sets"]}, {t: b.get(t, t) for t in out["element_sets"]}
    elif format != ".vtk":
        out["element_sets"] = {t: q + 1 for t, q in _property_sets(mesh, all_tags)[0].items()}
        out["element_set_names"] = {t: t for t in out["element_sets"]}
    return out


def write_inp(mesh, path, types=None, sets=True):
    """Write a mesh as input of Abaqus.

    Every tag gives a node set with its name, and every type of element an element set ``E_<TYPE>``. All nodes are in the set
    ``NALL``. The tags of the faces of a sheet, and of the edges of a wire, give element sets too, with the same name, for the sections. So does a tag that all faces of a
    solid have, as from ``solid.tag("core")`` before a fragment. Several solids also have the element sets ``part:0``, ``part:1``, ... in the order of ``shape.solids``.
    A name with spaces or other special characters, or one that differs from another one by spaces and capital letters only, is written in quotation marks, as Abaqus asks for.

    Parameters
    ----------
    mesh : FEMesh
        Mesh; the elements of the highest dimension are written.
    path : str or path-like
        File.
    types : dict, optional
        Element names that replace the default ones, e.g. ``{"quad4": "S4"}``. The defaults are B31, B32, S3, STRI65, S4R, S8R,
        S9R5, C3D4, C3D10, C3D8R, C3D20R, C3D6, C3D15 and C3D5; Abaqus has no pyramid with 13 nodes, so these are refused.
    sets : bool or {"given", "all"}, optional
        True, the default, or ``"given"`` writes the sets of the tags that were given by the user or by an imported file. ``"all"`` writes also those of the names ``"side"``, ``"start"`` and ``"end"`` that
        extrusions, revolutions, sweeps and lofts give to their faces; one such set can go through many parts. False writes no sets of tags and solids.

    Raises
    ------
    ValueError
        If an element has no name in Abaqus, or a tag cannot be the name of a set there: longer than 80 characters, with a quotation mark, or equal to ``NALL`` or ``E_<TYPE>``.
        Nothing is written then.

    Warns
    -----
    UserWarning
        If a solid lies inside of others and has a tag of theirs on all its faces: its elements are not in the set of this tag. Also if a tag has characters that are not ASCII, which
        Abaqus does not support; the file has the encoding UTF-8.

    See Also
    --------
    export_mesh
    """
    ab = {**_ABQ, **(types or {})}
    _known("Abaqus", mesh, ab)
    u, r = _used(mesh)
    nodes, elements, node_name, element_name = _named_sets(mesh, sets is not True and _every_tag(sets)) if sets else ({},) * 4
    with open(path, "w", encoding="utf-8") as f:
        f.write("*HEADING\nstructCAD\n*NODE, NSET=NALL\n")
        f.writelines("%d, %.12g, %.12g, %.12g\n" % (i + 1, *mesh.nodes[n]) for i, n in enumerate(u))
        k = 0
        for t, c in mesh.cells.items():
            f.write(f"*ELEMENT, TYPE={ab[t]}, ELSET=E_{t.upper()}\n")
            for row in (r[c] + 1)[:, [0, 2, 1] if t == "line3" else slice(None)]:        # the middle node of a beam is the second one
                k += 1
                w = [k, *row]
                f.write(",\n ".join(", ".join(map(str, w[i:i + 15])) for i in range(0, len(w), 15)) + "\n")
        for name, n in nodes.items():
            n = r[n]
            n = n[n >= 0] + 1
            if len(n):
                f.write(f"*NSET, NSET={node_name[name]}\n")
                f.writelines(", ".join(map(str, n[i:i + 12])) + "\n" for i in range(0, len(n), 12))
        for name, n in sorted(elements.items()):
            f.write(f"*ELSET, ELSET={element_name[name]}\n")
            f.writelines(", ".join(map(str, n[i:i + 12] + 1)) + "\n" for i in range(0, len(n), 12))


_NASTRAN = {"line2": "CBAR", "tri3": "CTRIA3", "tri6": "CTRIA6", "quad4": "CQUAD4", "quad8": "CQUAD8", "tet4": "CTETRA", "tet10": "CTETRA",
            "hex8": "CHEXA", "hex20": "CHEXA", "wedge6": "CPENTA", "wedge15": "CPENTA", "pyramid5": "CPYRAM", "pyramid13": "CPYRAM"}


def write_bdf(mesh, path, pid=1):
    """Write a mesh as bulk data of Nastran.

    Parameters
    ----------
    mesh : FEMesh
        Mesh; the elements of the highest dimension are written.
    path : str or path-like
        File.
    pid : int or dict, optional
        Property number of all elements, 1 by default, or ``{tag: number}`` with the names of the element sets of :func:`write_inp`: tags of the faces of a sheet, of
        the edges of a wire or of whole solids, or ``"part:0"`` for a solid by its place. The first tag of the dict
        that an element has counts. The properties themselves are not written.

    Raises
    ------
    ValueError
        For ``line3`` and ``quad9`` elements, which have no counterpart here, if an element has none of the tags in `pid`, or if a property number is not an integer from 1 to 99999999. Nothing is written then.
    KeyError
        If no element has a tag given in `pid`.

    See Also
    --------
    export_mesh

    Notes
    -----
    Nodes are written as GRID in the large field format, elements as CBAR, CTRIA3, CTRIA6, CQUAD4, CQUAD8, CTETRA, CHEXA and
    CPENTA in the small field format. The orientation vector of a CBAR is the z axis, for bars along z the x axis. The mid-side nodes of hexahedra and wedges are put into the order of Nastran. Tags are not
    written, but choose the property numbers.

    Examples
    --------
    >>> import structcad as sc, os, tempfile
    >>> m = sc.Model()
    >>> tee = m.rect(4, 2).tag("skin").fragment(m.rect(4, 1, origin=(0, 1, 0), normal=(0, -1, 0)).tag("web"))
    >>> with tempfile.TemporaryDirectory() as d:
    ...     path = os.path.join(d, "tee.bdf")
    ...     _ = tee.mesh(1.0, element="quad").export(path, pid={"skin": 1, "web": 2})
    ...     with open(path) as f:
    ...         rows = [line.split() for line in f if line.startswith("CQUAD4")]
    >>> [sum(r[2] == k for r in rows) for k in ("1", "2")]
    [8, 4]
    """
    pm = {"hex20": [*range(12), 16, 17, 18, 19, 12, 13, 14, 15], "wedge15": [*range(9), 12, 13, 14, 9, 10, 11]}
    _known("Nastran", mesh, _NASTRAN)
    u, r = _used(mesh)
    own = None
    if isinstance(pid, dict):
        S, n = _property_sets(mesh, True)                                  # a name in pid is asked for
        own = np.zeros(n, int)
        for t, q in reversed(pid.items()):
            if t not in S:
                raise KeyError(f"pid: no element has the tag {t!r}; there are {', '.join(map(repr, sorted(S))) or 'none'}")
            own[S[t]] = _property(q)
        if not own.all():
            raise ValueError(f"pid: {(own == 0).sum()} of {n} elements have none of the tags {', '.join(map(repr, pid))}")

    else:
        pid = _property(pid)
    with open(path, "w") as f:
        f.write("$ structCAD\nBEGIN BULK\n")
        for i, n in enumerate(u):
            x, y, z = mesh.nodes[n]
            f.write(f"{'GRID*':<8}{i + 1:>16}{0:>16}{_num16(x)}{_num16(y)}*\n{'*':<8}{_num16(z)}\n")
        k = 0
        for t, c in mesh.cells.items():
            for row in (r[c] + 1)[:, pm.get(t, slice(None))]:
                k += 1
                w = [k, pid if own is None else own[k - 1], *row]
                if t == "line2":                                          # a vector in the plane of bending, not along the bar
                    d = mesh.nodes[u[row[1] - 1]] - mesh.nodes[u[row[0] - 1]]
                    w += ["0.", "0.", "1."] if np.hypot(d[0], d[1]) > 1e-3 * abs(d[2]) else ["1.", "0.", "0."]
                L = [w[i:i + 8] for i in range(0, len(w), 8)]
                f.write(f"{_NASTRAN[t]:<8}" + "\n        ".join("".join(f"{q:>8}" for q in l) for l in L) + "\n")
        f.write("ENDDATA\n")


def write_vtk(mesh, path, point_data=None):
    """Write a mesh in the legacy VTK format.

    Parameters
    ----------
    mesh : FEMesh
        Mesh; the elements of the highest dimension are written.
    path : str or path-like
        File, text.
    point_data : dict, optional
        Fields ``{name: array}`` of shape (n_nodes,) or (n_nodes, 3), e.g. the result of
        :meth:`structcad.mesh.FEMesh.sensitivity`.

    Raises
    ------
    ValueError
        If a field has another shape.

    See Also
    --------
    export_mesh
    """
    u, r = _used(mesh)
    C = [(t, row) for t, c in mesh.cells.items() for row in r[c]]
    fields = {}
    for k, v in (point_data or {}).items():
        v = np.asarray(v)
        if not str(k):
            raise ValueError("point_data: a field needs a name that is not empty")
        if v.shape not in ((len(mesh.nodes),), (len(mesh.nodes), 3)):
            raise ValueError(f"point_data: the field {k!r} has the shape {v.shape} instead of ({len(mesh.nodes)},) or ({len(mesh.nodes)}, 3)")
        fields["".join(c if c.isascii() and c.isprintable() and c not in ' "%' else "".join(f"%{b:02X}" for b in c.encode()) for c in str(k))] = v[u]      # as VTK itself writes a name with spaces
    with open(path, "w") as f:
        f.write(f"# vtk DataFile Version 3.0\nstructCAD\nASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS {len(u)} double\n")
        np.savetxt(f, mesh.nodes[u], fmt="%.12g")
        f.write(f"CELLS {len(C)} {sum(len(c) + 1 for _, c in C)}\n")
        f.writelines(f"{len(c)} " + " ".join(map(str, c)) + "\n" for _, c in C)
        f.write(f"CELL_TYPES {len(C)}\n")
        f.writelines(f"{_VTK[t]}\n" for t, _ in C)
        if fields:
            f.write(f"POINT_DATA {len(u)}\n")
            for k, v in fields.items():
                f.write(f"VECTORS {k} double\n" if v.ndim == 2 else f"SCALARS {k} double 1\nLOOKUP_TABLE default\n")
                np.savetxt(f, v, fmt="%.12g")


def write_msh(mesh, path, sets="given"):
    """Write a mesh in the format 2.2 of Gmsh, as text.

    Parameters
    ----------
    mesh : FEMesh
        Mesh. The elements of the faces are written also for solids, and line elements on the edges that have a tag, but not for
        ``"blend"``, which fillets give to the edges at their ends.
    path : str or path-like
        File.
    sets : {"given", "all"}, optional
        Which tags are physical groups. ``"all"`` includes the names ``"side"``, ``"start"`` and ``"end"`` that the operation gave to a face and not the user, see :func:`write_inp`.

    Raises
    ------
    ValueError
        If a tag has a quotation mark, a line break or more than 253 bytes, which Gmsh would cut.

    See Also
    --------
    export_mesh

    Notes
    -----
    Every tag is a physical group. An element has the group of the first tag of its face or edge only, as the format allows one
    group per element. Solid elements have no group. A tag that faces and edges have is a group of the faces.
    """
    every = _every(mesh)
    u, r = _used(mesh, every)
    tags = _group_names(mesh, every_tag := _every_tag(sets))
    ids = {t: i + 1 for i, t in enumerate(tags)}
    rows = []
    for t, a, b, phys, ent in _groups(mesh, tags, every_tag):
        for row in (r[every[t][a:b]] + 1)[:, _GPERM.get(t, slice(None))]:
            rows.append(f"{_GMSH[t]} 2 {phys} {ent} " + " ".join(map(str, row)))
    with open(path, "w", encoding="utf-8") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        if ids:
            f.write(f"$PhysicalNames\n{len(ids)}\n" + "".join(f'{tags[t]} {i} "{t}"\n' for t, i in ids.items()) + "$EndPhysicalNames\n")
        f.write(f"$Nodes\n{len(u)}\n")
        f.writelines("%d %.16g %.16g %.16g\n" % (i + 1, *mesh.nodes[n]) for i, n in enumerate(u))
        f.write(f"$EndNodes\n$Elements\n{len(rows)}\n" + "".join(f"{i + 1} {q}\n" for i, q in enumerate(rows)) + "$EndElements\n")


from . import arguments as _arguments  # noqa: E402

_arguments.guard(Assembly, _arguments.ASSEMBLY)
