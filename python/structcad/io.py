"""Export of geometry (STEP, STL) and of meshes (Abaqus, Nastran, VTK, Gmsh).

:meth:`structcad.api.Shape.export` and :meth:`structcad.mesh.FEMesh.export` choose the writer from the extension of the
file. Coordinates are written as they are, without conversion. Meshes are written with their initial nodes.
"""
import os
import numpy as np
from . import _core


def export(shape, path, **kw):
    """Write a shape to a file.

    Parameters
    ----------
    shape : Shape
        Solids and sheets.
    path : str or path-like
        File. Its extension gives the format: ``.step`` or ``.stp`` for :func:`write_step`, ``.stl`` for :func:`write_stl`.
    **kw
        Options of the writer.

    Returns
    -------
    str or path-like
        ``path``.

    Raises
    ------
    ValueError
        If the extension is unknown or there is nothing to export.

    See Also
    --------
    write_step, write_stl, export_mesh
    """
    ext = os.path.splitext(path)[1].lower()
    f = {".step": write_step, ".stp": write_step, ".stl": write_stl}.get(ext)
    if f is None:
        raise ValueError(f"unknown geometry format {ext!r} (use .step or .stl)")
    f(shape, path, **kw)
    return path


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


def write_stl(shape, path, binary=True, size=None, angle=0.2):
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
        Largest edge of a triangle. By default the diagonal of the bounding box, so that only ``angle`` counts.
    angle : float, optional
        Largest turning angle per triangle on curved faces, in radians; 0.2 by default.

    See Also
    --------
    write_step : Exact geometry.

    Notes
    -----
    The triangles come from a surface mesh with common nodes on the edges, so the surface of a solid is watertight. Their
    normals point out of the solids.
    """
    m = shape.model._m
    uses = _face_uses(shape)
    lo, hi = shape.bbox
    o = _core.MeshOpts()
    o.size, o.angle, o.surface_only, o.sweep = float(size or np.linalg.norm(hi - lo)), angle, True, False
    M = _core.make_mesh(m, shape._b, o)
    X, T = M.nodes, M.tri_cells()
    t = np.vstack([T[f] if s > 0 else T[f][:, ::-1] for f, s in uses])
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

    def add(self, s):
        if s in self.memo:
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


def write_step(shape, path, units="mm", name="structCAD part"):
    """Write exact geometry in the STEP format, application protocol AP214.

    Parameters
    ----------
    shape : Shape
        Solids and sheets. Wires and points are not written.
    path : str or path-like
        File.
    units : {"mm", "m"}, optional
        Unit that is declared in the file, ``"mm"`` by default. The numbers are not converted.
    name : str, optional
        Name of the product.

    Raises
    ------
    ValueError
        If the shape has no solids and no sheets.
    KeyError
        If the unit is not known.

    See Also
    --------
    structcad.api.Model.read_step : Read a STEP file.

    Notes
    -----
    Planes, cylinders, cones, spheres, tori and splines are written as such, and so are lines, circles, ellipses and spline
    curves. Edges known only as the intersection of two surfaces, also the circular rim where a
    cylinder goes through a plane, are approximated by cubic splines, to which points are added until
    the curve is closer than :math:`10^{-8}` of its length. Offsets of spline surfaces are written as splines of degree 7,
    fitted to :math:`10^{-9}` of the size. Knots of splines that the shape does not need are removed.

    The tags of a face, joined by commas, are the name of the face.

    Examples
    --------
    >>> import os, tempfile
    >>> import structcad as sc
    >>> m = sc.Model()
    >>> with tempfile.TemporaryDirectory() as d:
    ...     f = m.box(1, 2, 3).export(os.path.join(d, "box.step"))
    ...     s = m.read_step(f)
    >>> print(round(s.volume, 9), len(s.faces_with("zmax")))
    6.0 1
    """
    m, s = shape.model._m, _Step()
    vert, edge = {}, {}

    def V(v):
        if v not in vert:
            vert[v] = s.add(f"VERTEX_POINT('v{v}',{s.pt(m.vertex_x(v))})")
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
            edge[e] = s.add(f"EDGE_CURVE('e{e}',{V(a)},{V(b)},{c},{same})")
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
        tag = ",".join(i["tags"]).replace("'", "''")
        return s.add(f"ADVANCED_FACE('{tag}',({','.join(B)}),{g},{'.T.' if n @ z > 0 else '.F.'})")

    items = []
    for i in range(shape._b.n_solids):
        sh = [s.add(f"CLOSED_SHELL('',({','.join(F(f, g) for f, g in q)}))") for q in shape._b.shells(i)]
        if len(sh) == 1:
            items.append(s.add(f"MANIFOLD_SOLID_BREP('solid{i}',{sh[0]})"))
        else:
            v = ",".join(s.add(f"ORIENTED_CLOSED_SHELL('',*,{q},.T.)") for q in sh[1:])
            items.append(s.add(f"BREP_WITH_VOIDS('solid{i}',{sh[0]},({v}))"))
    if shape._b.free_faces:
        sh = s.add(f"OPEN_SHELL('',({','.join(F(f, 1) for f in shape._b.free_faces)}))")
        items.append(s.add(f"SHELL_BASED_SURFACE_MODEL('sheets',({sh}))"))
    if not items:
        raise ValueError("nothing to export: STEP output supports solids and sheets")
    pre = {"mm": ".MILLI.", "m": "$"}[units]
    lo, hi = shape.bbox
    u = [s.add(f"(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT({pre},.METRE.))"), s.add("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))"),
         s.add("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())")]
    tol = s.add(f"UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({s.r(1e-6 * np.linalg.norm(hi - lo))}),{u[0]},'distance_accuracy_value','')")
    ctx = s.add(f"(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(({tol})) GLOBAL_UNIT_ASSIGNED_CONTEXT(({','.join(u)})) REPRESENTATION_CONTEXT('',''))")
    ax = s.axis((0, 0, 0), (0, 0, 1), (1, 0, 0))
    kind = "ADVANCED_BREP_SHAPE_REPRESENTATION" if shape._b.n_solids and not shape._b.free_faces else "MANIFOLD_SURFACE_SHAPE_REPRESENTATION" if not shape._b.n_solids else "SHAPE_REPRESENTATION"
    rep = s.add(f"{kind}('',({','.join([ax] + items)}),{ctx})")
    app = s.add("APPLICATION_CONTEXT('automotive design')")
    s.add(f"APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,{app})")
    nm = name.replace("'", "''")
    prod = s.add(f"PRODUCT('{nm}','{nm}','',({s.add(f'''PRODUCT_CONTEXT('',{app},'mechanical')''')}))")
    s.add(f"PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,({prod}))")
    pd = s.add(f"PRODUCT_DEFINITION('design','',{s.add(f'''PRODUCT_DEFINITION_FORMATION('','',{prod})''')},{s.add(f'''PRODUCT_DEFINITION_CONTEXT('part definition',{app},'design')''')})")
    s.add(f"SHAPE_DEFINITION_REPRESENTATION({s.add(f'''PRODUCT_DEFINITION_SHAPE('','',{pd})''')},{rep})")
    with open(path, "w") as f:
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


def _used(mesh):
    """Nodes that belong to elements, and the map from node index to 0-based position in the file."""
    u = np.unique(np.concatenate([c.ravel() for c in mesh.cells.values()]))
    r = -np.ones(len(mesh.nodes), int)
    r[u] = np.arange(len(u))
    return u, r


def _tag_sets(mesh):
    T = {}
    for f in mesh.shape.faces:
        for t in f.tags:
            T.setdefault(t, []).append(f)
    for e in mesh.shape.edges:
        for t in e.tags:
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

    See Also
    --------
    export_mesh
    """
    ab = {**_ABQ, **(types or {})}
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
        For ``line3`` and ``quad9`` elements, which have no counterpart here.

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
            if t not in nm:
                raise ValueError(f"no Nastran element for {t}")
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
        put(mesh.cells_of(f), ids[f.tags[0]] if f.tags else 0, f.index + 1)
    if dim == 3:
        put(mesh.solid_cells, 0, 1)
    if dim == 1:
        for e in mesh.shape.edges:
            put(mesh.cells_of(e), ids[e.tags[0]] if e.tags else 0, e.index + 1)
    with open(path, "w") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        if ids:
            f.write(f"$PhysicalNames\n{len(ids)}\n" + "".join(f'{2 if hasattr(tags[t][0], "normal") else 1} {i} "{t}"\n' for t, i in ids.items()) + "$EndPhysicalNames\n")
        f.write(f"$Nodes\n{len(u)}\n")
        f.writelines("%d %.16g %.16g %.16g\n" % (i + 1, *mesh.nodes[n]) for i, n in enumerate(u))
        f.write(f"$EndNodes\n$Elements\n{len(rows)}\n" + "".join(f"{i + 1} {q}\n" for i, q in enumerate(rows)) + "$EndElements\n")
