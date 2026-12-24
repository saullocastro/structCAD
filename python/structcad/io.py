"""Export of geometry (STEP, IGES, STL, glTF, OBJ, VRML), alone or as an :class:`Assembly`, and of meshes (Abaqus .inp, Nastran .bdf, legacy .vtk,
Gmsh .msh 2.2). STEP, STL and the mesh formats are written here, the others in iges_out.py and gltf.py.

Colours and layers are tags of faces: ``"color=#rrggbb"`` and ``"layer=NAME"``. Like all tags they are kept by every operation; the writers
turn them into colours and layers of the file, and STEP import makes them from the file."""
import os
import re
import numpy as np
from . import _core


def export(shape, path, **kw):
    """Write a Shape or an Assembly; the format follows from the extension.

    Parameters
    ----------
    shape : Shape or Assembly
        What to write.
    path : str
        ``.step``/``.stp``, ``.igs``/``.iges``, ``.glb``/``.gltf``, ``.obj``, ``.wrl``/``.vrml`` or, for shapes only, ``.stl``.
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
    write_step, write_stl, structcad.iges_out.write_iges, structcad.gltf.write_gltf, structcad.gltf.write_obj, structcad.gltf.write_vrml
    """
    from . import gltf, iges_out
    ext = os.path.splitext(path)[1].lower()
    f = {".step": write_step, ".stp": write_step, ".stl": write_stl, ".igs": iges_out.write_iges, ".iges": iges_out.write_iges, ".glb": gltf.write_gltf, ".gltf": gltf.write_gltf,
         ".obj": gltf.write_obj, ".wrl": gltf.write_vrml, ".vrml": gltf.write_vrml}.get(ext)
    if f is None:
        raise ValueError(f"unknown geometry format {ext!r} (use .step, .igs, .glb, .gltf, .obj, .wrl or .stl)")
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
    return [t for t in tags if not t.startswith(("color=", "layer="))]


def _rigid(M):
    return np.abs(M[:3, :3] @ M[:3, :3].T - np.eye(3)).max() < 1e-9 and np.linalg.det(M[:3, :3]) > 0


class Assembly:
    """Shapes with names and placements, for export and display.

    A shape that is added several times is written once and placed several times. Parts may belong to different models, and may be
    assemblies themselves.

    Parameters
    ----------
    name : str, default "assembly"
        Name of the product.

    See Also
    --------
    export : the formats; all but STL keep the structure or at least the placements.

    Notes
    -----
    Placements are numbers: an expression is evaluated when the part is added. An assembly is not part of the recipe of a shape; after a
    change of parameters build it again from the rebuilt shapes.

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
        self.name, self.parts = name, []

    def add(self, part, name=None, at=(0, 0, 0), angle=0.0, axis=(0, 0, 1), placement=None):
        """Place a part.

        Parameters
        ----------
        part : Shape or Assembly
            What to place.
        name : str, optional
            Name of this use of the part; default the name of the assembly, or "part1", "part2", ..
        at : sequence of 3 floats, default (0, 0, 0)
            Position of the origin of the part.
        angle : float, default 0
            Rotation about `axis` through the origin of the part, radians, before it is moved.
        axis : sequence of 3 floats, default (0, 0, 1)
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
            old = [n for q, n, _ in self.parts if q is part]
            name = old[0] if old else part.name if isinstance(part, Assembly) else f"part{len({id(q) for q, _, _ in self.parts}) + 1}"
        self.parts.append((part, str(name), M))
        return self

    def _has(self, o):
        return any(q is o or isinstance(q, Assembly) and q._has(o) for q, _, _ in self.parts)

    def depth(self):
        """Levels of parts below this one.

        Returns
        -------
        int
            1 if no part is an assembly.
        """
        return 1 + max([q.depth() for q, _, _ in self.parts if isinstance(q, Assembly)], default=0)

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
        """
        return export(self, path, **kw)

    def show(self, **kw):
        """Interactive view, see :func:`structcad.view.show`.

        Parameters
        ----------
        **kw
            Options of that function.

        Returns
        -------
        structcad.view.View
            Page; notebooks show it by themselves, `save` writes it to a file.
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
        ``.vtk`` for :func:`write_vtk`, ``.msh`` for :func:`write_msh`.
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
    write_inp, write_bdf, write_vtk, write_msh, export
    """
    ext = os.path.splitext(path)[1].lower()
    f = {".inp": write_inp, ".bdf": write_bdf, ".nas": write_bdf, ".vtk": write_vtk, ".msh": write_msh}.get(ext)
    if f is None:
        raise ValueError(f"unknown mesh format {ext!r} (use .inp, .bdf, .vtk or .msh)")
    f(mesh, path, **kw)
    return path


def _face_uses(shape):
    """(face, sign) with sign +1 when the outward normal is the chart normal; sheets keep the chart normal."""
    r = []
    for i in range(shape._b.n_solids):
        for sh in shape._b.shells(i):
            r += [tuple(u) for u in sh]
    return r + [(f, 1) for f in shape._b.free_faces]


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
        with open(path, "wb") as f:
            f.write(b"structCAD".ljust(80) + np.uint32(len(t)).tobytes() + a.tobytes())
    else:
        with open(path, "w") as f:
            f.write("solid structCAD\n")
            for q, p in zip(n, P):
                f.write("facet normal %.9g %.9g %.9g\nouter loop\n" % tuple(q) + "".join("vertex %.9g %.9g %.9g\n" % tuple(v) for v in p) + "endloop\nendfacet\n")
            f.write("endsolid structCAD\n")


# ---------------------------------------------------------------- STEP
def _remove_knots(p, k, H, tol=1e-12):
    """Drop repeated interior knots that the shape does not need. Splines whose knots move with the design are stored in Bezier
    form; other programs would take their joints for kinks. H: homogeneous control points along the first axis."""
    k = [float(q) for q in k]
    size = np.abs(H).max()
    for q in sorted(set(k[p + 1:-p - 1])):
        while p <= k.count(q):
            t = list(k)
            t.remove(q)
            n = len(H)
            s = len([x for x in t if x <= q]) - 1               # inserting q into t gives k
            T = np.zeros((n, n - 1))
            for i in range(n):
                a = 1.0 if i <= s - p else 0.0 if i > s else (q - t[i]) / (t[i + p] - t[i])
                if i < n - 1:
                    T[i, i] = a
                if i > 0:
                    T[i, i - 1] = 1 - a
            G = np.linalg.lstsq(T, H.reshape(n, -1), rcond=None)[0]
            if np.abs(T @ G - H.reshape(n, -1)).max() > tol * size:
                break
            k, H = t, G.reshape((n - 1,) + H.shape[1:])
    return k, H


def _fit_edge(at, n, tol=1e-8):
    """Cubic B-spline of an exact edge at(fractions): points are added where it is more than tol (of the length) away."""
    f = np.linspace(0, 1, n)
    P = at(f)
    for _ in range(12):
        cp, k, p = _interp_cubic(P)
        g = (f[1:] + f[:-1]) / 2
        G = at(g)
        u = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
        size, u = u[-1], u / u[-1]
        z = (u[1:] + u[:-1]) / 2
        for _ in range(3):                                      # nearest point of the spline
            X, h = _bspline(p, k, cp, z), 1e-4 * np.diff(u)
            T = (_bspline(p, k, cp, z + h) - _bspline(p, k, cp, z - h)) / (2 * h)[:, None]
            z = np.clip(z + ((G - X) * T).sum(1) / (T * T).sum(1), u[:-1], u[1:])
        bad = np.linalg.norm(G - _bspline(p, k, cp, z), axis=1) > tol * size
        if not bad.any() or len(f) > 2000:
            break
        bad[1:] |= bad[:-1].copy()                              # neighbours too: graded, not abrupt, changes of the spacing
        bad[:-1] |= bad[1:].copy()
        f = np.sort(np.r_[f, g[bad]])
        P = at(f)
    return cp, k, p


def _bspline(p, k, cp, x):
    s = np.clip(np.searchsorted(k, x, "right") - 1, p, len(cp) - 1)
    d = [cp[s - p + j] for j in range(p + 1)]
    for r in range(1, p + 1):
        for j in range(p, r - 1, -1):
            a, b = k[s - p + j], k[s + j + 1 - r]
            w = ((x - a) / (b - a))[:, None]
            d[j] = (1 - w) * d[j - 1] + w * d[j]
    return d[p]


def _interp_cubic(P):
    """Cubic B-spline through points (chord-length parameters, averaged knots): control points, knots."""
    n = len(P)
    u = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    u /= u[-1]
    p = min(3, n - 1)
    K = np.r_[[0.0] * (p + 1), [u[j:j + p].mean() for j in range(1, n - p)], [1.0] * (p + 1)]
    A = np.zeros((n, n))
    for i, x in enumerate(u):
        s = min(max(np.searchsorted(K, x, "right") - 1, p), n - 1)
        N = [1.0]
        for d in range(1, p + 1):
            M = [0.0] * (d + 1)
            for k in range(d):
                a, b = K[s - d + 1 + k], K[s + 1 + k]
                w = N[k] / (b - a)
                M[k] += (b - x) * w
                M[k + 1] += (x - a) * w
            N = M
        A[i, s - p:s + 1] = N
    return np.linalg.solve(A, P), K, p


class _Step:
    def __init__(self):
        self.lines, self.memo = [], {}

    def add(self, s, new=False):
        """Pointer to an entity; equal ones are shared unless new (topology of different parts must stay apart)."""
        if s in self.memo and not new:
            return self.memo[s]
        self.lines.append(s)
        self.memo[s] = f"#{len(self.lines)}"
        return self.memo[s]

    @staticmethod
    def r(x):
        s = repr(float(x))
        if "e" in s:
            a, b = s.split("e")
            return (a if "." in a else a + ".") + "E" + b
        return s

    def seq(self, x):
        return "(" + ",".join(x) + ")"

    def pt(self, p):
        return self.add("CARTESIAN_POINT('',%s)" % self.seq(self.r(c) for c in p))

    def dir(self, d):
        d = np.asarray(d, float)
        return self.add("DIRECTION('',%s)" % self.seq(self.r(c) for c in d / np.linalg.norm(d)))

    def axis(self, o, z, x):
        return self.add(f"AXIS2_PLACEMENT_3D('',{self.pt(o)},{self.dir(z)},{self.dir(x)})")

    @staticmethod
    def knots(k):
        v, m = [], []
        for q in k:
            if v and q == v[-1]:
                m[-1] += 1
            else:
                v.append(q)
                m.append(1)
        return m, v

    def bcurve(self, p, k, cp, w=()):
        m, v = self.knots(k)
        c = self.seq(self.pt(q) for q in cp)
        ks = f"({','.join(map(str, m))}),{self.seq(self.r(q) for q in v)},.UNSPECIFIED."
        if not len(w):
            return self.add(f"B_SPLINE_CURVE_WITH_KNOTS('',{p},{c},.UNSPECIFIED.,.F.,.F.,{ks})")
        return self.add(f"(BOUNDED_CURVE() B_SPLINE_CURVE({p},{c},.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS({ks}) CURVE() "
                        f"GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE({self.seq(self.r(q) for q in w)}) REPRESENTATION_ITEM(''))")

    def bsurf(self, d):
        nu, nv = d["nu"], d["nv"]
        w = np.array(d["w"]) if d["w"] else np.ones(nu * nv)
        H = np.c_[np.array(d["cp"]) * w[:, None], w].reshape(nu, nv, 4)
        ku, H = _remove_knots(d["pu"], d["ku"], H)
        kv, G = _remove_knots(d["pv"], d["kv"], H.transpose(1, 0, 2))
        H = G.transpose(1, 0, 2)
        w = H[..., 3].ravel()
        d = dict(d, ku=ku, kv=kv, nu=H.shape[0], nv=H.shape[1], cp=(H[..., :3].reshape(-1, 3) / w[:, None]), w=list(w) if d["w"] else [])
        (mu, vu), (mv, vv) = self.knots(d["ku"]), self.knots(d["kv"])
        nv = d["nv"]
        rows = self.seq(self.seq(self.pt(q) for q in d["cp"][i * nv:(i + 1) * nv]) for i in range(d["nu"]))
        ks = f"({','.join(map(str, mu))}),({','.join(map(str, mv))}),{self.seq(self.r(q) for q in vu)},{self.seq(self.r(q) for q in vv)},.UNSPECIFIED."
        if not d["w"]:
            return self.add(f"B_SPLINE_SURFACE_WITH_KNOTS('',{d['pu']},{d['pv']},{rows},.UNSPECIFIED.,.F.,.F.,.F.,{ks})")
        w = self.seq(self.seq(self.r(q) for q in d["w"][i * nv:(i + 1) * nv]) for i in range(d["nu"]))
        return self.add(f"(BOUNDED_SURFACE() B_SPLINE_SURFACE({d['pu']},{d['pv']},{rows},.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS({ks}) "
                        f"GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE({w}) REPRESENTATION_ITEM('') SURFACE())")

    def surface(self, d, X):
        """Surface entity and its normal at the point X."""
        o, ex, ey, ez = (np.array(d[k]) for k in ("o", "ex", "ey", "ez"))
        t = d["type"]
        if t == "plane":
            z = np.cross(ex, ey)
            return self.add(f"PLANE('',{self.axis(o, z, ex)})"), z
        r = X - o
        h = r - ez * (r @ ez)
        if t in ("cone", "apex"):
            b = d["b"] if t == "cone" else np.tan(d["a"])
            if t == "cone":
                c, R = o, d["a"]
            else:
                q = abs(r @ ez)
                c, R = o + ez * q, q * b
            if b == 0:
                return self.add(f"CYLINDRICAL_SURFACE('',{self.axis(c, ez, ex)},{self.r(R)})"), h
            z = ez if b > 0 else -ez
            return (self.add(f"CONICAL_SURFACE('',{self.axis(c, z, ex)},{self.r(R)},{self.r(np.arctan(abs(b)))})"),
                    h / np.linalg.norm(h) - ez * b)
        if t == "sphere":
            return self.add(f"SPHERICAL_SURFACE('',{self.axis(o, ez, ex)},{self.r(d['a'])})"), r
        if t == "torus":
            return (self.add(f"TOROIDAL_SURFACE('',{self.axis(o, ez, ex)},{self.r(d['a'])},{self.r(d['b'])})"),
                    r - h / np.linalg.norm(h) * d["a"])
        return self.bsurf(d), None


def _step_text(t):
    """Text of a STEP string: quotes doubled, other than ASCII characters as \\X2\\ codes."""
    t = t.replace("\\", "\\\\").replace("'", "''")
    return re.sub(r"[^ -~]+", lambda q: "\\X2\\" + q[0].encode("utf-16-be").hex().upper() + "\\X0\\", t)


def _step_shape(s, shape, colors, layers):
    """Solids and sheets of a shape: (items of its representation, kind of representation, styled items). layers: {name: items}, extended."""
    m = shape.model._m
    vert, edge, ent, looks = {}, {}, {}, {}

    def V(v):
        if v not in vert:
            vert[v] = s.add(f"VERTEX_POINT('v{v}',{s.pt(m.vertex_x(v))})", True)
        return vert[v]

    def E(e):
        if e not in edge:
            d, (a, b) = _core.curve_data(m, e), m.edge_info(e)["verts"]
            same = ".T."
            if d["type"] in ("line", "segment"):
                p, q = np.array(m.vertex_x(a)), np.array(m.vertex_x(b))
                c = s.add(f"LINE('',{s.pt(p)},{s.add(f'''VECTOR('',{s.dir(q - p)},1.)''')})")
            elif d["type"] == "ellipse":
                x, y = np.array(d["ex"]), np.array(d["ey"])
                ra, rb = d["a"], d["b"]
                if ra == rb:
                    c = s.add(f"CIRCLE('',{s.axis(d['o'], np.cross(x, y), x)},{s.r(ra)})")
                else:
                    if rb > ra:
                        x, y, ra, rb = y, -x, rb, ra
                    c = s.add(f"ELLIPSE('',{s.axis(d['o'], np.cross(x, y), x)},{s.r(ra)},{s.r(rb)})")
                same = ".T." if d["t1"] > d["t0"] else ".F."
            elif d["type"] == "nurbs":
                c = s.bcurve(d["p"], d["k"], d["cp"], d["w"])
                same = ".T." if d["t1"] > d["t0"] else ".F."
            else:
                cp, k, p = _fit_edge(lambda f: np.array(_core.curve_data(m, e, list(f))["points"]), len(d["points"]))
                c = s.bcurve(p, k, cp)
            edge[e] = s.add(f"EDGE_CURVE('e{e}',{V(a)},{V(b)},{c},{same})", True)
        return edge[e]

    def F(f, sign):
        i = m.face_info(f)
        n = np.array(i["normal"]) * sign
        g, z = s.surface(_core.surface_data(m, f), np.array(i["point"]))
        z = np.array(i["normal"]) if z is None else z
        B = []
        for k, loop in enumerate(i["loops"]):
            h = [(e, not r) for e, r in loop] if sign > 0 else [(e, r) for e, r in reversed(loop)]
            o = ",".join(s.add(f"ORIENTED_EDGE('',*,*,{E(e)},{'.T.' if fw else '.F.'})") for e, fw in h)
            B.append(s.add(f"{'FACE_OUTER_BOUND' if k == 0 else 'FACE_BOUND'}('',{s.add(f'''EDGE_LOOP('',({o}))''')},.T.)"))
        tag = _step_text(",".join(_names(i["tags"])))
        looks[f, sign] = color_of(i["tags"], colors), _layers_of(i["tags"]), _names(i["tags"])
        ent[f, sign] = s.add(f"ADVANCED_FACE('{tag}',({','.join(B)}),{g},{'.T.' if n @ z > 0 else '.F.'})")
        return ent[f, sign]

    items, styles = [], []

    def dress(item, uses):
        """Colour and layers of the item if all of its faces agree, else of the faces."""
        def style(q, rgb):
            c = s.add("COLOUR_RGB('',%s)" % ",".join(s.r(x) for x in rgb))
            a = s.add(f"FILL_AREA_STYLE('',({s.add(f'''FILL_AREA_STYLE_COLOUR('',{c})''')}))")
            u = s.add(f"SURFACE_STYLE_USAGE(.BOTH.,{s.add(f'''SURFACE_SIDE_STYLE('',({s.add(f'SURFACE_STYLE_FILL_AREA({a})')}))''')})")
            styles.append(s.add(f"STYLED_ITEM('color',({s.add(f'PRESENTATION_STYLE_ASSIGNMENT(({u}))')}),{q})"))
        rgb = {looks[u][0] for u in uses}
        for u in [None] if len(rgb) == 1 else uses:
            c = looks[u or uses[0]][0]
            if c is not None:
                style(ent[u] if u else item, c)
        for l in dict.fromkeys(l for u in uses for l in looks[u][1]):
            on = [ent[u] for u in uses if l in looks[u][1]]
            layers.setdefault(l, []).extend([item] if len(on) == len(uses) else on)
    for i in range(shape._b.n_solids):
        shells = [[tuple(u) for u in q] for q in shape._b.shells(i)]
        sh = [s.add(f"CLOSED_SHELL('',({','.join(F(f, g) for f, g in q)}))") for q in shells]
        uses = [u for q in shells for u in q]
        name = _step_text(",".join(t for t in looks[uses[0]][2] if all(t in looks[u][2] for u in uses)) or f"solid{i}")
        if len(sh) == 1:
            items.append(s.add(f"MANIFOLD_SOLID_BREP('{name}',{sh[0]})"))
        else:
            v = ",".join(s.add(f"ORIENTED_CLOSED_SHELL('',*,{q},.T.)") for q in sh[1:])
            items.append(s.add(f"BREP_WITH_VOIDS('{name}',{sh[0]},({v}))"))
        dress(items[-1], uses)
    if shape._b.free_faces:
        sh = s.add(f"OPEN_SHELL('',({','.join(F(f, 1) for f in shape._b.free_faces)}))")
        items.append(s.add(f"SHELL_BASED_SURFACE_MODEL('sheets',({sh}))"))
        dress(items[-1], [(f, 1) for f in shape._b.free_faces])
    if not items:
        raise ValueError("nothing to export: STEP output supports solids and sheets")
    kind = "ADVANCED_BREP_SHAPE_REPRESENTATION" if shape._b.n_solids and not shape._b.free_faces else "MANIFOLD_SURFACE_SHAPE_REPRESENTATION" if not shape._b.n_solids else "SHAPE_REPRESENTATION"
    return items, kind, styles


def _step_length(s, units):
    """Length unit: a metre with a prefix, or a multiple of the millimetre."""
    pre = {"mm": ".MILLI.", "cm": ".CENTI.", "m": "$", "um": ".MICRO."}
    si = lambda u: s.add(f"(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT({pre[u]},.METRE.))")
    if units in pre:
        return si(units)
    name, f = {"in": ("INCH", 25.4), "ft": ("FOOT", 304.8)}[units]
    q = s.add(f"LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({s.r(f)}),{si('mm')})")
    return s.add(f"(CONVERSION_BASED_UNIT('{name}',{q}) LENGTH_UNIT() NAMED_UNIT({s.add('DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)')}))")


def write_step(shape, path, units="mm", name=None, colors=None):
    """Write solids and sheets, or an assembly of them, as a STEP file (AP214).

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

    Raises
    ------
    ValueError
        If there is nothing to write (wires and points only) or the unit is unknown.

    See Also
    --------
    structcad.Model.read_step, structcad.iges_out.write_iges, Assembly

    Notes
    -----
    Planes, cylinders, cones, spheres, tori and splines are written as such, and so are lines, circles, ellipses and spline
    curves. Edges known only as the intersection of two surfaces are approximated by cubic splines, to which points are added
    until the curve is closer than :math:`10^{-8}` of its length. Offsets of spline surfaces are written as splines of degree 7,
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
    if units not in ("mm", "cm", "m", "in", "ft", "um"):
        raise ValueError(f"unknown unit {units!r} (use mm, cm, m, in, ft or um)")
    s, layers, done, used = _Step(), {}, {}, set()
    top = isinstance(shape, Assembly)
    if top and not shape.parts:
        raise ValueError("nothing to export: the assembly is empty")
    lo, hi = shape.bbox
    u = [_step_length(s, units), s.add("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))"), s.add("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())")]
    tol = s.add(f"UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({s.r(1e-6 * np.linalg.norm(hi - lo))}),{u[0]},'distance_accuracy_value','')")
    ctx = s.add(f"(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(({tol})) GLOBAL_UNIT_ASSIGNED_CONTEXT(({','.join(u)})) REPRESENTATION_CONTEXT('',''))")
    app = s.add("APPLICATION_CONTEXT('automotive design')")
    s.add(f"APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,{app})")
    home = s.axis((0, 0, 0), (0, 0, 1), (1, 0, 0))

    def product(q, title):
        """(product definition, representation) of a shape or assembly, written once."""
        if id(q) in done:
            return done[id(q)]
        key, k = title, 1
        while key in used:                                  # different products need different identifiers
            k += 1
            key = f"{title} ({k})"
        used.add(key)
        prod = s.add(f"PRODUCT('{_step_text(key)}','{_step_text(title)}','',({s.add(f'''PRODUCT_CONTEXT('',{app},'mechanical')''')}))")
        s.add(f"PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,({prod}))")
        pd = s.add(f"PRODUCT_DEFINITION('design','',{s.add(f'''PRODUCT_DEFINITION_FORMATION('','',{prod})''')},{s.add(f'''PRODUCT_DEFINITION_CONTEXT('part definition',{app},'design')''')})")
        if isinstance(q, Assembly):
            kids = [(product(p, n), n, s.axis(M[:3, 3], M[:3, 2], M[:3, 0])) for p, n, M in q.parts]
            rep = s.add(f"SHAPE_REPRESENTATION('{_step_text(key)}',({','.join(dict.fromkeys([home] + [a for _, _, a in kids]))}),{ctx})")
            for (d, r), n, a in kids:
                occ.append(n)
                use = s.add(f"NEXT_ASSEMBLY_USAGE_OCCURRENCE('{len(occ)}','{_step_text(n)}','',{pd},{d},$)")
                rel = s.add(f"(REPRESENTATION_RELATIONSHIP('','',{r},{rep}) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION({s.add(f'''ITEM_DEFINED_TRANSFORMATION('','',{home},{a})''')}) "
                            "SHAPE_REPRESENTATION_RELATIONSHIP())", True)
                s.add(f"CONTEXT_DEPENDENT_SHAPE_REPRESENTATION({rel},{s.add(f'''PRODUCT_DEFINITION_SHAPE('','',{use})''')})")
        else:
            items, kind, styles = _step_shape(s, q, colors, layers)
            rep = s.add(f"{kind}('',({','.join([home] + items)}),{ctx})")
            if styles:
                s.add(f"MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',({','.join(styles)}),{ctx})")
        s.add(f"SHAPE_DEFINITION_REPRESENTATION({s.add(f'''PRODUCT_DEFINITION_SHAPE('','',{pd})''')},{rep})")
        done[id(q)] = pd, rep
        return done[id(q)]
    occ = []                                                # names of the occurrences so far: their number is the identifier
    product(shape, name or (shape.name if top else "structCAD part"))
    for l, q in layers.items():
        s.add(f"PRESENTATION_LAYER_ASSIGNMENT('{_step_text(l)}','',({','.join(dict.fromkeys(q))}))")
    with open(path, "w", encoding="ascii") as f:
        f.write("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'structCAD','structCAD','');\n"
                "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n")
        f.writelines(f"#{i + 1}={x};\n" for i, x in enumerate(s.lines))
        f.write("ENDSEC;\nEND-ISO-10303-21;\n")


# ---------------------------------------------------------------- meshes
_VTK = {"line2": 3, "line3": 21, "tri3": 5, "tri6": 22, "quad4": 9, "quad8": 23, "quad9": 28, "tet4": 10, "tet10": 24, "hex8": 12, "hex20": 25,
        "wedge6": 13, "wedge15": 26}
_GMSH = {"line2": 1, "line3": 8, "tri3": 2, "tri6": 9, "quad4": 3, "quad8": 16, "quad9": 10, "tet4": 4, "tet10": 11, "hex8": 5, "hex20": 17,
         "wedge6": 6, "wedge15": 18}
_GPERM = {"tet10": [0, 1, 2, 3, 4, 5, 6, 7, 9, 8], "hex20": [0, 1, 2, 3, 4, 5, 6, 7, 8, 11, 16, 9, 17, 10, 18, 19, 12, 15, 13, 14],
          "wedge15": [0, 1, 2, 3, 4, 5, 6, 8, 12, 7, 13, 14, 9, 11, 10]}
_ABQ = {"line2": "B31", "line3": "B32", "tri3": "S3", "tri6": "STRI65", "quad4": "S4R", "quad8": "S8R", "quad9": "S9R5", "tet4": "C3D4", "tet10": "C3D10",
        "hex8": "C3D8R", "hex20": "C3D20R", "wedge6": "C3D6", "wedge15": "C3D15"}


def _known(solver, mesh, names):
    """Refuse elements without a counterpart, before anything is written."""
    bad = [t for t in mesh.cells if t not in names]
    if bad:
        raise ValueError(f"no {solver} element for {', '.join(bad)}: the file was not written")


def _used(mesh):
    """Nodes that belong to elements, and the map from node index to 0-based position in the file."""
    u = np.unique(np.concatenate([c.ravel() for c in mesh.cells.values()]))
    r = -np.ones(len(mesh.nodes), int)
    r[u] = np.arange(len(u))
    return u, r


def _tag_sets(mesh):
    T = {}
    for f in mesh.shape.faces:
        for t in _names(f.tags):                            # colours and layers are no node sets
            T.setdefault(t, []).append(f)
    for e in mesh.shape.edges:
        for t in _names(e.tags):
            T.setdefault(t, []).append(e)
    return T


def write_inp(mesh, path, types=None, sets=True):
    """Write a mesh as input of Abaqus.

    Every tag gives a node set with its name, and every type of element an element set ``E_<TYPE>``. All nodes are in the set
    ``NALL``.

    Parameters
    ----------
    mesh : FEMesh
        Mesh; the elements of the highest dimension are written.
    path : str or path-like
        File.
    types : dict, optional
        Element names that replace the default ones, e.g. ``{"quad4": "S4"}``. The defaults are B31, B32, S3, STRI65, S4R, S8R,
        S9R5, C3D4, C3D10, C3D8R, C3D20R, C3D6 and C3D15.
    sets : bool, optional
        If False, no node sets of tags are written. True by default.

    Raises
    ------
    ValueError
        If an element has no name in Abaqus. Nothing is written then.

    See Also
    --------
    export_mesh
    """
    ab = {**_ABQ, **(types or {})}
    _known("Abaqus", mesh, ab)
    u, r = _used(mesh)
    with open(path, "w") as f:
        f.write("*HEADING\nstructCAD\n*NODE, NSET=NALL\n")
        f.writelines("%d, %.12g, %.12g, %.12g\n" % (i + 1, *mesh.nodes[n]) for i, n in enumerate(u))
        k = 0
        for t, c in mesh.cells.items():
            f.write(f"*ELEMENT, TYPE={ab[t]}, ELSET=E_{t.upper()}\n")
            for row in r[c] + 1:
                k += 1
                w = [k, *row]
                f.write(",\n ".join(", ".join(map(str, w[i:i + 15])) for i in range(0, len(w), 15)) + "\n")
        for name, ent in _tag_sets(mesh).items() if sets else ():
            n = r[np.unique(np.concatenate([mesh.nodes_of(e) for e in ent]))]
            n = n[n >= 0] + 1
            if len(n):
                f.write(f"*NSET, NSET={name}\n")
                f.writelines(", ".join(map(str, n[i:i + 12])) + "\n" for i in range(0, len(n), 12))


def write_bdf(mesh, path, pid=1):
    """Write a mesh as bulk data of Nastran.

    Parameters
    ----------
    mesh : FEMesh
        Mesh; the elements of the highest dimension are written.
    path : str or path-like
        File.
    pid : int, optional
        Property number of all elements, 1 by default. The property itself is not written.

    Raises
    ------
    ValueError
        For ``line3`` and ``quad9`` elements, which have no counterpart here. Nothing is written then.

    See Also
    --------
    export_mesh

    Notes
    -----
    Nodes are written as GRID in the large field format, elements as CBAR, CTRIA3, CTRIA6, CQUAD4, CQUAD8, CTETRA, CHEXA and
    CPENTA in the small field format. The mid-side nodes of hexahedra and wedges are put into the order of Nastran. Tags are not
    written.
    """
    nm = {"line2": "CBAR", "tri3": "CTRIA3", "tri6": "CTRIA6", "quad4": "CQUAD4", "quad8": "CQUAD8", "tet4": "CTETRA", "tet10": "CTETRA",
          "hex8": "CHEXA", "hex20": "CHEXA", "wedge6": "CPENTA", "wedge15": "CPENTA"}
    pm = {"hex20": [*range(12), 16, 17, 18, 19, 12, 13, 14, 15], "wedge15": [*range(9), 12, 13, 14, 9, 10, 11]}
    _known("Nastran", mesh, nm)
    u, r = _used(mesh)

    def num(x):
        s = "%.9E" % x
        return s.rjust(16)
    with open(path, "w") as f:
        f.write("$ structCAD\nBEGIN BULK\n")
        for i, n in enumerate(u):
            x, y, z = mesh.nodes[n]
            f.write(f"{'GRID*':<8}{i + 1:>16}{0:>16}{num(x)}{num(y)}*\n{'*':<8}{num(z)}\n")
        k = 0
        for t, c in mesh.cells.items():
            for row in (r[c] + 1)[:, pm.get(t, slice(None))]:
                k += 1
                w = [k, pid, *row] + (["0.", "0.", "1."] if t == "line2" else [])
                L = [w[i:i + 8] for i in range(0, len(w), 8)]
                f.write(f"{nm[t]:<8}" + "\n        ".join("".join(f"{q:>8}" for q in l) for l in L) + "\n")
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

    See Also
    --------
    export_mesh
    """
    u, r = _used(mesh)
    C = [(t, row) for t, c in mesh.cells.items() for row in r[c]]
    with open(path, "w") as f:
        f.write(f"# vtk DataFile Version 3.0\nstructCAD\nASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS {len(u)} double\n")
        np.savetxt(f, mesh.nodes[u], fmt="%.12g")
        f.write(f"CELLS {len(C)} {sum(len(c) + 1 for _, c in C)}\n")
        f.writelines(f"{len(c)} " + " ".join(map(str, c)) + "\n" for _, c in C)
        f.write(f"CELL_TYPES {len(C)}\n")
        f.writelines(f"{_VTK[t]}\n" for t, _ in C)
        if point_data:
            f.write(f"POINT_DATA {len(u)}\n")
            for k, v in point_data.items():
                v = np.asarray(v)[u]
                f.write(f"VECTORS {k} double\n" if v.ndim == 2 else f"SCALARS {k} double 1\nLOOKUP_TABLE default\n")
                np.savetxt(f, v, fmt="%.12g")


def write_msh(mesh, path):
    """Write a mesh in the format 2.2 of Gmsh, as text.

    Parameters
    ----------
    mesh : FEMesh
        Mesh. The elements of the faces are written also for solids.
    path : str or path-like
        File.

    See Also
    --------
    export_mesh

    Notes
    -----
    Every tag is a physical group. An element has the group of the first tag of its face or edge only, as the format allows one
    group per element. Solid elements have no group.
    """
    u, r = _used(mesh)
    tags = _tag_sets(mesh)
    ids = {t: i + 1 for i, t in enumerate(tags)}
    rows = []
    dim = 3 if mesh._v else 2 if (mesh._t or mesh._q) else 1

    def put(cells, phys, ent):
        for t, c in cells.items():
            for row in (r[c] + 1)[:, _GPERM.get(t, slice(None))]:
                rows.append(f"{_GMSH[t]} 2 {phys} {ent} " + " ".join(map(str, row)))
    for f in mesh.shape.faces if dim >= 2 else ():
        put(mesh.cells_of(f), ids[_names(f.tags)[0]] if _names(f.tags) else 0, f.index + 1)
    if dim == 3:
        put(mesh.solid_cells, 0, 1)
    if dim == 1:
        for e in mesh.shape.edges:
            put(mesh.cells_of(e), ids[_names(e.tags)[0]] if _names(e.tags) else 0, e.index + 1)
    with open(path, "w") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        if ids:
            f.write(f"$PhysicalNames\n{len(ids)}\n" + "".join(f'{2 if hasattr(tags[t][0], "normal") else 1} {i} "{t}"\n' for t, i in ids.items()) + "$EndPhysicalNames\n")
        f.write(f"$Nodes\n{len(u)}\n")
        f.writelines("%d %.16g %.16g %.16g\n" % (i + 1, *mesh.nodes[n]) for i, n in enumerate(u))
        f.write(f"$EndNodes\n$Elements\n{len(rows)}\n" + "".join(f"{i + 1} {q}\n" for i, q in enumerate(rows)) + "$EndElements\n")
