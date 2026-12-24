"""Export of shaded models: glTF 2.0 (.glb, .gltf), Wavefront OBJ (.obj, .mtl) and VRML 97 (.wrl), with the normals of the exact surfaces."""
import base64
import json
import os
import re
import numpy as np
from . import _core
from .io import Assembly, _face_uses, _names, color_of, parse_color

_GREY = (0.72, 0.74, 0.77)
_METRE = {"mm": 1e-3, "cm": 1e-2, "m": 1.0, "in": 0.0254, "ft": 0.3048, "um": 1e-6}


class Facets:
    """Triangles of a shape, face by face, the result of :func:`tessellate`.

    Parameters
    ----------
    nodes : array (n, 3)
        Points on the exact edges and faces; neighbouring faces share the points of their edge, so solids are watertight.
    faces : list of (face, triangles, points, normals)
        Per face its index in the model, its triangles (k, 3) as rows of `points`, counterclockwise seen from outside, the numbers of the
        points in `nodes` (p,) and the unit normals (p, 3) of the exact surface there. Sheets are seen from the side of the chart normal.
    edges : dict
        ``{edge: node numbers along it}``.
    deviation : float
        Largest distance found between a triangle or a chord and the shape.
    """

    def __init__(self, nodes, faces, edges, deviation):
        self.nodes, self.faces, self.edges, self.deviation = nodes, faces, edges, deviation


def tessellate(shape, deflection=None, angle=0.35):
    """Triangles for display, with normals of the exact surfaces.

    Parameters
    ----------
    shape : Shape
        Solids and sheets.
    deflection : float, optional
        Largest distance between the triangles and the shape, in the unit of the model; default 1/500 of the diagonal of the bounding box.
    angle : float, default 0.35
        Largest turn of the normal along the side of a triangle, radians.

    Returns
    -------
    Facets

    Raises
    ------
    ValueError
        If the shape has no faces, or `deflection` or `angle` is not positive.

    Notes
    -----
    The triangles are those of the surface mesher with elements as large as the shape, so only curvature divides them. A chord of length h
    over a radius r lies h^2 / (8 r) off the arc. The distance of the middles of triangles and sides from their face is measured, and faces that
    miss the deflection d get a size smaller by the factor 0.9 sqrt(d / distance), until all of them keep it. The first size is 0.7 of the longest side,
    because the mesher makes sides up to 1.4 times longer than the size.

    Normals are those of the surfaces at the nodes and are not averaged over faces, so sharp edges stay sharp and tangent faces look smooth.
    The tip of a cone has no normal: each triangle that ends there gets a point of its own with the mean of its other two normals.
    """
    lo, hi = shape.bbox
    size = float(np.linalg.norm(hi - lo))
    d = size / 500 if deflection is None else float(deflection)
    if not d > 0 or not float(angle) > 0:
        raise ValueError("deflection and angle must be positive")
    uses = _face_uses(shape)
    if not uses:
        raise ValueError("nothing to show or export: the shape has neither solids nor sheets")
    m = shape.model._m
    o = _core.MeshOpts()
    o.size, o.angle, o.surface_only, o.sweep, o.flat_growth = size, float(angle), True, False, 5.0
    ids = list(dict.fromkeys(f for f, _ in uses))
    curved = [f for f in ids if m.face_info(f)["type"] != "plane"]
    fsize, foot, sample = {}, {}, {}
    esize, round_ = {}, [e.index for e in shape.edges if e.type != "line"]
    best = None
    for _ in range(8):
        M = _core.make_mesh(m, shape._b, o)
        X, T, L = M.nodes, M.tri_cells(), M.edge_cells()
        worst = 0.0
        for f in curved:
            t = T[f]
            P = X[t]
            Q = np.concatenate([P.mean(1), (P[:, 0] + P[:, 1]) / 2, (P[:, 1] + P[:, 2]) / 2, (P[:, 2] + P[:, 0]) / 2])
            dist = np.linalg.norm(_core.surface_points(m, f, Q)[1] - Q, axis=1).max()
            worst = max(worst, dist)
            if dist > d:
                h = np.linalg.norm(P - np.roll(P, 1, 1), axis=2).max()
                fsize[f] = fsize.get(f, 0.7 * h) * 0.9 * np.sqrt(d / dist)
        for e in round_:                                    # also outlines of plane faces
            a, u = X[L[e][:, 0]], X[L[e][:, 1]] - X[L[e][:, 0]]
            if e not in sample or len(sample[e]) < 4 * len(u):
                sample[e] = np.array([m.edge_point(e, q) for q in np.linspace(0, 1, 4 * len(u) + 1)])
            w = sample[e][:, None] - a                      # nodes are not evenly spaced: distance of dense points from the whole polyline
            q = np.clip((w * u).sum(2) / np.maximum((u * u).sum(1), 1e-300), 0, 1)
            dist = np.linalg.norm(w - q[..., None] * u, axis=2).min(1).max()
            if dist > d:
                esize[e] = esize.get(e, np.linalg.norm(u, axis=1).max()) * 0.9 * np.sqrt(d / dist)
            worst = max(worst, dist)
        if best is None or worst < best[3]:
            best = X, T, L, worst
        if worst <= d:
            break
        o.fsize, o.esize = dict(fsize), dict(esize)
    X, T, L, worst = best
    out = []
    for f, sign in uses:
        if f not in foot:                                   # a face between two solids is used from both sides
            v, t = np.unique(T[f], return_inverse=True)
            t = t.reshape(-1, 3)
            N = _core.surface_points(m, f, X[v])[2]
            for k in np.nonzero((N == 0).all(1))[0]:        # tips
                on = np.nonzero((t == k).any(1))[0]
                q = np.array([N[[i for i in t[j] if i != k]].sum(0) for j in on])
                q /= np.maximum(np.linalg.norm(q, axis=1), 1e-300)[:, None]
                for j, z in zip(on[1:], q[1:]):
                    t[j][t[j] == k] = len(v)
                    v, N = np.append(v, v[k]), np.vstack([N, z])
                N[k] = q[0]
            foot[f] = v, t, N
        v, t, N = foot[f]
        out.append((f, t if sign > 0 else t[:, ::-1], v, N * sign))
    return Facets(X, out, {e: np.r_[c[:, 0], c[-1, 1]] for e, c in L.items()}, worst)


def _groups(shape, colors, color):
    """Triangulated faces by colour: {rgb: [positions in Facets.faces]}."""
    g = {}
    for k, (f, _) in enumerate(_face_uses(shape)):
        g.setdefault(color_of(shape.model._m.face_info(f)["tags"], colors) or color, []).append(k)
    return g


def _placed(shape, name):
    return shape.placed() if isinstance(shape, Assembly) else [(shape, name, np.eye(4))]


def _linear(c):
    """sRGB value to linear light, which glTF wants."""
    return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055)**2.4


def write_gltf(shape, path, deflection=None, angle=0.35, colors=None, color=_GREY, edges=False, units="mm", up="y", name="structCAD part"):
    """Write a shaded model as glTF 2.0: binary (.glb), or JSON with the data inside (.gltf).

    Parameters
    ----------
    shape : Shape or Assembly
        Solids and sheets; the parts of an assembly become nodes, a part used twice is stored once.
    path : str
        File name ending in ``.glb`` or ``.gltf``.
    deflection, angle : float
        Accuracy of the triangles, see :func:`tessellate`.
    colors : dict, optional
        ``{tag: "#rrggbb" or (r, g, b)}``, see :func:`structcad.io.color_of`.
    color : str or tuple, default light grey
        Colour of all other faces.
    edges : bool, default False
        Also write the edges of the shape as lines.
    units : {"mm", "cm", "m", "in", "ft", "um"}, default "mm"
        Unit of the model. glTF has only metres: the root node scales.
    up : {"y", "z"}, default "y"
        "y": the root node turns the z axis of the model upwards, which is y in glTF. "z": no rotation.
    name : str, default "structCAD part"
        Name of the node of a single shape.

    Raises
    ------
    ValueError
        If the shape has no faces or an option is unknown.

    See Also
    --------
    tessellate, write_obj, write_vrml

    Notes
    -----
    One mesh per shape with one primitive per colour. ``extras.faces`` of a primitive lists ``[index of the face, first triangle, number of
    triangles, tags]``. Points are stored as 32-bit floats, relative to the origin of the part. Colours are converted from sRGB to linear light [1]_.
    Faces are drawn from both sides only for shapes with sheets.

    References
    ----------
    .. [1] Khronos Group, glTF 2.0 Specification, https://registry.khronos.org/glTF/specs/2.0/glTF-2.0.html

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model()
    >>> m.sphere(10).export("ball.glb", deflection=0.05, color="#c08030")      # doctest: +SKIP
    """
    if units not in _METRE:
        raise ValueError(f"unknown unit {units!r} (use {', '.join(_METRE)})")
    if up not in ("y", "z"):
        raise ValueError("up must be 'y' or 'z'")
    from . import __version__
    G = dict(asset=dict(version="2.0", generator=f"structCAD {__version__}"), scene=0, scenes=[dict(nodes=[0])], nodes=[], meshes=[], materials=[], accessors=[], bufferViews=[], buffers=[])
    data, mats, done = bytearray(), {}, {}

    def store(a, target, kind, limits=False):
        data.extend(b"\0" * (-len(data) % 4))
        G["bufferViews"].append(dict(buffer=0, byteOffset=len(data), byteLength=a.nbytes, target=target))
        data.extend(a.tobytes())
        q = dict(bufferView=len(G["bufferViews"]) - 1, componentType=5126 if a.dtype == np.dtype("<f4") else 5125, count=len(a), type=kind)
        if limits:
            q.update(min=[float(x) for x in a.min(0)], max=[float(x) for x in a.max(0)])
        G["accessors"].append(q)
        return len(G["accessors"]) - 1

    def material(rgb, sheet, line=False):
        k = rgb, sheet, line
        if k not in mats:
            q = dict(pbrMetallicRoughness=dict(baseColorFactor=[_linear(c) for c in rgb] + [1.0], metallicFactor=0.0 if line else 0.1, roughnessFactor=1.0 if line else 0.55))
            if sheet:
                q["doubleSided"] = True
            G["materials"].append(q)
            mats[k] = len(G["materials"]) - 1
        return mats[k]

    def mesh(s, title):
        if id(s) not in done:
            F, prims = tessellate(s, deflection, angle), []
            for rgb, ks in _groups(s, colors, parse_color(color)).items():
                P, N, I, n, t, info = [], [], [], 0, 0, []
                for k in ks:
                    f, tri, v, nor = F.faces[k]
                    P.append(F.nodes[v])
                    N.append(nor)
                    I.append(tri + n)
                    info.append([f, t, len(tri), _names(s.model._m.face_info(f)["tags"])])
                    n, t = n + len(v), t + len(tri)
                at = dict(POSITION=store(np.concatenate(P).astype("<f4"), 34962, "VEC3", True), NORMAL=store(_unit32(np.concatenate(N)), 34962, "VEC3"))
                prims.append(dict(attributes=at, indices=store(np.concatenate(I).astype("<u4").ravel(), 34963, "SCALAR"), material=material(rgb, bool(s._b.free_faces)), extras=dict(faces=info)))
            if edges and F.edges:
                u, i = np.unique(np.concatenate([np.c_[c[:-1], c[1:]].ravel() for c in F.edges.values()]), return_inverse=True)
                prims.append(dict(attributes=dict(POSITION=store(F.nodes[u].astype("<f4"), 34962, "VEC3", True)), indices=store(i.astype("<u4").ravel(), 34963, "SCALAR"),
                                  material=material((0.1, 0.1, 0.1), False, True), mode=1))
            G["meshes"].append(dict(name=title, primitives=prims))
            done[id(s)] = len(G["meshes"]) - 1
        return done[id(s)]

    def node(**k):
        G["nodes"].append({a: b for a, b in k.items() if b is not None})
        return len(G["nodes"]) - 1

    def tree(parts):
        r = []
        for q, n, M in parts:
            p = None if np.array_equal(M, np.eye(4)) else M.T.ravel().tolist()
            r.append(node(name=n, matrix=p, children=tree(q.parts)) if isinstance(q, Assembly) else node(name=n, matrix=p, mesh=mesh(q, n)))
        return r
    k = _METRE[units]
    R = np.diag([k, k, k, 1.0]) if up == "z" else np.array([[k, 0, 0, 0], [0, 0, k, 0], [0, -k, 0, 0], [0, 0, 0, 1.0]])
    top = isinstance(shape, Assembly)
    if top and not shape.parts:
        raise ValueError("nothing to export: the assembly is empty")
    node(name=shape.name if top else name, matrix=(R.T + 0.0).ravel().tolist())
    G["nodes"][0]["children"] = tree(shape.parts if top else [(shape, name, np.eye(4))])
    data.extend(b"\0" * (-len(data) % 4))
    if os.path.splitext(path)[1].lower() == ".gltf":
        G["buffers"].append(dict(byteLength=len(data), uri="data:application/octet-stream;base64," + base64.b64encode(data).decode()))
        with open(path, "w", encoding="utf-8") as f:
            json.dump(G, f)
        return
    G["buffers"].append(dict(byteLength=len(data)))
    j = json.dumps(G, separators=(",", ":")).encode()
    j += b" " * (-len(j) % 4)
    with open(path, "wb") as f:
        f.write(b"glTF" + np.array([2, 28 + len(j) + len(data), len(j)], "<u4").tobytes() + b"JSON" + j + np.uint32(len(data)).tobytes() + b"BIN\0" + data)


def _unit32(N):
    """Unit normals in 32 bits; the division is repeated after rounding."""
    n = N.astype("<f4")
    return (n / np.linalg.norm(n, axis=1)[:, None]).astype("<f4")


def _word(t):
    """Name without blanks and signs that have a meaning in OBJ or VRML."""
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", t).strip("_") or "part"


def write_obj(shape, path, deflection=None, angle=0.35, colors=None, color=_GREY, name="structCAD part"):
    """Write a shaded model as Wavefront OBJ, with the colours in a file ``.mtl`` next to it.

    Parameters
    ----------
    shape : Shape or Assembly
        Solids and sheets; the parts of an assembly become objects (``o``) at their places.
    path : str
        File name; the materials go to the same name with ``.mtl``.
    deflection, angle : float
        Accuracy of the triangles, see :func:`tessellate`.
    colors : dict, optional
        ``{tag: "#rrggbb" or (r, g, b)}``, see :func:`structcad.io.color_of`.
    color : str or tuple, default light grey
        Colour of all other faces.
    name : str, default "structCAD part"
        Name of the object of a single shape.

    Raises
    ------
    ValueError
        If the shape has no faces.

    Notes
    -----
    Every face is a group (``g``) with its tags as names. The points of edges are shared by the faces, so solids stay closed; only normals
    are repeated. OBJ knows no units.
    """
    base = os.path.splitext(path)[0]
    mats, nv, nn, seen = {}, 0, 0, {}
    with open(path, "w", encoding="ascii") as f:
        f.write(f"# structCAD\nmtllib {os.path.basename(base)}.mtl\n".encode("ascii", "replace").decode())
        for s, title, M in _placed(shape, name):
            F = seen[id(s)] = seen.get(id(s)) or tessellate(s, deflection, angle)
            f.write(f"o {_word(title)}\n")
            f.writelines("v %.9g %.9g %.9g\n" % tuple(x) for x in F.nodes @ M[:3, :3].T + M[:3, 3])
            for rgb, ks in _groups(s, colors, parse_color(color)).items():
                f.write(f"usemtl {mats.setdefault(rgb, f'color{len(mats)}')}\n")
                for k in ks:
                    i, tri, v, N = F.faces[k]
                    f.write(" ".join(["g", f"face{i}"] + [_word(t) for t in _names(s.model._m.face_info(i)["tags"])]) + "\n")
                    f.writelines("vn %.6f %.6f %.6f\n" % tuple(x) for x in N @ M[:3, :3].T)
                    a, b = v[tri] + nv + 1, tri + nn + 1
                    f.writelines("f %d//%d %d//%d %d//%d\n" % q for q in zip(*(c for j in range(3) for c in (a[:, j].tolist(), b[:, j].tolist()))))
                    nn += len(v)
            nv += len(F.nodes)
    with open(base + ".mtl", "w", encoding="ascii") as f:
        for rgb, n in mats.items():
            f.write(f"newmtl {n}\nKa 0 0 0\nKd %.6g %.6g %.6g\nKs 0.1 0.1 0.1\nNs 30\nillum 2\n\n" % rgb)


def write_vrml(shape, path, deflection=None, angle=0.35, colors=None, color=_GREY, edges=False, name="structCAD part"):
    """Write a shaded model as VRML 97.

    Parameters
    ----------
    shape : Shape or Assembly
        Solids and sheets; the uses of a part are transformations of one definition.
    path : str
        File name.
    deflection, angle : float
        Accuracy of the triangles, see :func:`tessellate`.
    colors : dict, optional
        ``{tag: "#rrggbb" or (r, g, b)}``, see :func:`structcad.io.color_of`.
    color : str or tuple, default light grey
        Colour of all other faces.
    edges : bool, default False
        Also write the edges of the shape as lines.
    name : str, default "structCAD part"
        Name of a single shape.

    Raises
    ------
    ValueError
        If the shape has no faces.

    Notes
    -----
    The file follows VRML 97 [1]_: one ``IndexedFaceSet`` per colour with a normal per corner. Placements become an axis and an angle, the eigenvector of the rotation matrix
    for the eigenvalue 1 and the turn about it.

    References
    ----------
    .. [1] ISO/IEC 14772-1:1997, The Virtual Reality Modeling Language.
    """
    done, used = {}, set()

    def rows(X, fmt, sep=",\n"):
        return sep.join(fmt % tuple(x) for x in X)

    def body(s):
        F, out = tessellate(s, deflection, angle), []
        for rgb, ks in _groups(s, colors, parse_color(color)).items():
            v, i = np.unique(np.concatenate([F.faces[k][2] for k in ks]), return_inverse=True)
            tri, nor, nn = [], [], 0
            for k in ks:
                n = len(F.faces[k][2])
                tri.append(np.c_[i[nn:nn + n][F.faces[k][1]], F.faces[k][1] + nn])
                nor.append(F.faces[k][3])
                nn += n
            tri = np.concatenate(tri)
            out.append("Shape {\nappearance Appearance { material Material { diffuseColor %.6g %.6g %.6g } }\ngeometry IndexedFaceSet {\n" % rgb
                       + f"solid {'FALSE' if s._b.free_faces else 'TRUE'}\ncoord Coordinate {{ point [\n{rows(F.nodes[v], '%.9g %.9g %.9g')} ] }}\n"
                       f"normal Normal {{ vector [\n{rows(np.concatenate(nor), '%.6f %.6f %.6f')} ] }}\n"
                       f"coordIndex [\n{rows(tri[:, :3], '%d,%d,%d,-1')} ]\nnormalIndex [\n{rows(tri[:, 3:], '%d,%d,%d,-1')} ]\n}} }}\n")
        if edges and F.edges:
            u, i = np.unique(np.concatenate(list(F.edges.values())), return_inverse=True)
            cut = np.split(i.ravel(), np.cumsum([len(c) for c in F.edges.values()])[:-1])
            out.append("Shape {\nappearance Appearance { material Material { emissiveColor 0.1 0.1 0.1 } }\ngeometry IndexedLineSet {\n"
                       f"coord Coordinate {{ point [\n{rows(F.nodes[u], '%.9g %.9g %.9g')} ] }}\ncoordIndex [\n" + ",\n".join(",".join(map(str, c)) + ",-1" for c in cut) + " ]\n} }\n")
        return "".join(out)

    def group(q, title):
        if id(q) in done:
            return f"USE {done[id(q)]}\n"
        base = n = re.sub(r"^(?=[0-9.-])|[.-]", "_", _word(title))
        k = 1
        while n in used:
            k += 1
            n = f"{base}_{k}"
        used.add(n)
        done[id(q)] = n
        return f"DEF {n} Group {{ children [\n{''.join(place(*x) for x in q.parts) if isinstance(q, Assembly) else body(q)}] }}\n"

    def place(q, title, M):
        w, V = np.linalg.eig(M[:3, :3])
        z = np.real(V[:, np.argmin(abs(w - 1))])
        z = z / np.linalg.norm(z)
        S = M[:3, :3] - M[:3, :3].T
        a = np.arctan2(z @ [S[2, 1], S[0, 2], S[1, 0]] / 2, (np.trace(M[:3, :3]) - 1) / 2)
        return "Transform {\ntranslation %.12g %.12g %.12g\nrotation %.12g %.12g %.12g %.12g\n" % (*M[:3, 3], *z, a) + f"children [\n{group(q, title)}] }}\n"
    if isinstance(shape, Assembly) and not shape.parts:
        raise ValueError("nothing to export: the assembly is empty")
    text = group(shape, shape.name if isinstance(shape, Assembly) else name)
    with open(path, "w", encoding="ascii") as f:
        f.write("#VRML V2.0 utf8\n# structCAD\n" + text)
