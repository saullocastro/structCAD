"""Files for the web application and the exact values that a view needs for measuring.

A ``.scview`` file holds what :func:`structcad.view.show` shows: the triangles and edges of a shape, an assembly or a mesh, with tags, colours, exact
measures, parameters, the derivatives of the surface with respect to them, nodal fields and, if wanted, the script of the model.
The format is described in :func:`write_scene`."""
import gzip
import json
import math
import re
import time
import numpy as np
from . import _core
from .io import Assembly, _face_uses

_MAGIC = b"SCVIEW1\n"
_CODE = {"<f4": "f4", "<f8": "f8", "<u4": "u4", "<u2": "u2", "<i2": "i2"}


def _numbers(text):
    return [float(x) for x in re.findall(r"[-+]?\d+\.?\d*(?:E[-+]?\d+)?", text)]


def _circle(a, b, c):
    """Centre, axis and radius of the circle through three points."""
    a, b, c = (np.asarray(x) for x in (a, b, c))
    u, v = b - a, c - a
    n = np.cross(u, v)
    q = n @ n
    if not q > 0:
        return {}
    o = a + (np.cross(n, u) * (v @ v) + np.cross(v, n) * (u @ u)) / (2 * q)
    return dict(center=o.tolist(), axis=(n / np.sqrt(q)).tolist(), radius=float(np.linalg.norm(a - o)))


def _sweep(a, b, c, o, axis):
    """Angle about the axis from a over b to c, on a circle with the centre o."""
    u, v, w = (np.subtract(x, o) for x in (a, b, c))
    turn = lambda x, y: math.atan2(np.dot(axis, np.cross(x, y)), x @ y)
    first, second = turn(u, v), turn(v, w)
    return first + second + (0 if first * second >= 0 else math.copysign(2 * math.pi, first))


def _plain_area(kind, face, loops, edges, arcs):
    """Area of a plane face with straight and circular edges, or of the side of a cylinder between circles across its axis, by integrals along the outline; None for other faces."""
    area = 0.0
    axis = np.array(face["normal"] if kind == "plane" else face["axis"])
    for loop in loops:
        for e, back in loop:
            q = edges[e]
            if q["type"] not in ("line", "circle"):
                return None
            a, b = q["ends"][::-1] if back else q["ends"]
            t = arcs[e] * (1 if np.dot(q["axis"], axis) > 0 else -1) * (-1 if back else 1) if q["type"] == "circle" else 0.0
            if q["type"] == "circle" and np.abs(np.cross(q["axis"], axis)).max() > 1e-12:
                return None
            if kind == "plane":
                o = face["point"]
                area += axis @ np.cross(np.subtract(a, o), np.subtract(b, o)) / 2 + (q["radius"]**2 * (t - math.sin(t)) / 2 if t else 0.0)
            elif t:
                area += face["radius"] * t * (axis @ np.subtract(q["center"], face["center"]))
    return abs(float(area))


def exact_values(shape, seconds=None):
    """Measures of the faces and edges of a shape, from the exact geometry.

    Parameters
    ----------
    shape : Shape
        Solids, sheets and wires.
    seconds : float, optional
        Stop with numerical integrals after this time; the areas and lengths that are still missing are left out. Default: no limit.

    Returns
    -------
    faces : dict
        ``{index: values}``. Every face has ``type`` and ``area``; a plane also ``point`` and ``normal`` (outwards), a cylinder ``radius``, ``center`` and ``axis``,
        a cone ``angle`` (between axis and side, radians), ``center`` and ``axis``, a sphere ``radius`` and ``center``, a torus ``radius``, ``minor`` (of the tube),
        ``center`` and ``axis``.
    edges : dict
        ``{index: values}``. Every edge has ``type``, ``length`` and ``ends``; a circle also ``radius``, ``center`` and ``axis``, an ellipse ``minor`` as well.

    See Also
    --------
    structcad.api.Shape.measure : The same integrals with derivatives.
    structcad.view.show

    Notes
    -----
    Surfaces and curves are those that the STEP writer finds. The rim of a hole in a plane, which the kernel knows as an intersection, is therefore a circle here.
    Lines and arcs, plane faces between them and the sides of cylinders between circles are measured with closed formulas along the outline; all other areas and lengths
    are the integrals of :meth:`structcad.api.Shape.measure`, one by one. Every integral takes a time proportional to the size of the model.

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.viewfile import exact_values
    >>> faces, edges = exact_values(sc.Model().cylinder(2, 5))
    >>> sorted({v["type"] for v in faces.values()}), sorted({v["radius"] for v in edges.values() if v["type"] == "circle"})
    (['cylinder', 'plane'], [2.0])
    """
    m = shape.model._m
    faces, edges, side = {}, {}, {}
    for f, s in _face_uses(shape):
        side.setdefault(f, s)
    text, part = _core.StepText(), None
    if side:
        part = _core.StepPart(text, m, _core.EdgeReport())
        part.faces(list(side.items()))
    lines = [l.partition("=")[2] for l in text.text().split("\n")]
    get = lambda k: lines[int(k) - 1]

    def frame(k):
        o, z = re.findall(r"#(\d+)", get(k))[:2]
        return dict(center=_numbers(get(o)[15:]), axis=_numbers(get(z)[9:]))
    curve = {}
    for l in lines:
        if l.startswith("EDGE_CURVE"):
            q = re.match(r"EDGE_CURVE\('e(\d+)',#\d+,#\d+,#(\d+)", l)
            c = get(q[2])
            if c.startswith(("CIRCLE", "ELLIPSE")):
                k, r = re.match(r"\w+\('',#(\d+),(.*)\);?$", c).groups()
                r = _numbers(r)
                curve[int(q[1])] = dict(type="circle" if len(r) == 1 else "ellipse", radius=r[0], **({} if len(r) == 1 else {"minor": r[1]}), **frame(k))
            elif c.startswith("LINE"):
                curve[int(q[1])] = dict(type="line")
    end, arcs = None if seconds is None else time.perf_counter() + seconds, {}

    def integral(dim, i):
        if end is None or time.perf_counter() < end:
            return m.props(_core.Body.of(*([i] if d == dim else [] for d in (2, 1, 0))), dim)[0][0]
    for e in m.entities(shape._b)[1]:
        i = m.edge_info(e)
        a, b = (list(m.vertex_x(v)) for v in i["verts"])
        c = curve.get(e) or (dict(type="circle", **_circle(a, m.edge_point(e, 0.5), b)) if i["type"] == "circle" else dict(type=i["type"]))
        if c["type"] == "circle" and "radius" not in c:             # half a circle: its ends and middle do not lie on one line, but others may
            c = dict(type="circle", **_circle(a, m.edge_point(e, 1 / 3), b))
        if c["type"] == "circle":
            arcs[e] = _sweep(a, m.edge_point(e, 0.5), b, c["center"], c["axis"])
        l = math.dist(a, b) if c["type"] == "line" else c["radius"] * abs(arcs[e]) if e in arcs else integral(1, e)
        edges[e] = dict(c, ends=[a, b], **({} if l is None else {"length": l}))
    if part is not None:
        for (f, s), p in zip(side.items(), part.faces(list(side.items()))):
            i = m.face_info(f)
            r = dict(type=i["type"])
            if i["type"] == "plane":
                r.update(point=list(i["point"]), normal=[float(s * x) for x in i["normal"]])
            elif i["type"] != "nurbs":
                c = get(re.findall(r"#(\d+),\.[TF]\.\);?$", get(p[1:]))[0])
                k, v = re.match(r"\w+\('',#(\d+),(.*)\);?$", c).groups()
                v = _numbers(v)
                r.update(frame(k))
                if i["type"] == "cone" and len(v) == 1:             # its slope is zero: the file has a cylinder
                    r["type"] = "cylinder"
                if i["type"] == "sphere":
                    del r["axis"]
                if r["type"] == "cone":
                    r["angle"] = v[1]
                else:
                    r["radius"] = v[0]
                if i["type"] == "torus":
                    r["minor"] = v[1]
            area = _plain_area(r["type"], r, i["loops"], edges, arcs) if r["type"] in ("plane", "cylinder") else None
            if area is None:
                area = integral(2, f)
            faces[f] = r if area is None else dict(r, area=area)
    return faces, edges


def write_scene(data, path=None, compress=True):
    """Write a scene, which :func:`structcad.view.show` makes, as a ``.scview`` file.

    Parameters
    ----------
    data : dict
        ``View.data``.
    path : str or path-like, optional
        File name. Without it the bytes are returned.
    compress : bool, default True
        Compress the file with gzip.

    Returns
    -------
    str, path-like or bytes
        ``path``, or the contents of the file.

    See Also
    --------
    read_scene, write_view

    Notes
    -----
    The file, after gzip [1]_ is undone, consists of 16 bytes, a JSON text and a binary part:

    - the 8 characters ``SCVIEW1`` and a line feed; the digit is the version of the format;
    - the length of the JSON text and that of the binary part, two unsigned 32-bit integers. Everything is little endian;
    - the JSON text in UTF-8, filled up with spaces to a multiple of 8 bytes;
    - the binary part. The JSON text refers to an array in it by ``{"at": first byte, "n": number of values, "type": t}``, with the types ``f4``, ``f8``, ``u4``, ``u2``
      and ``i2``. Normals as ``i2`` are divided by 32767.

    The page of the web viewer in the documentation lists the entries of the JSON text. Readers ignore entries that they do not know.
    A new version of the format gets a new digit only if old readers would show something wrong.

    References
    ----------
    .. [1] P. Deutsch, "GZIP file format specification version 4.3", RFC 1952, 1996. doi:10.17487/RFC1952
    """
    parts, at = [], 0

    def place(a, key=""):
        nonlocal at
        if isinstance(a, np.ndarray):
            if key == "n" and a.dtype.kind == "f":
                a = np.round(np.clip(a, -1, 1) * 32767).astype("<i2")
            elif a.dtype.kind in "ui":
                a = a.astype("<u2" if not len(a) or a.max() < 65536 else "<u4")
            a = np.ascontiguousarray(a, a.dtype.newbyteorder("<")).ravel()
            q = dict(at=at, n=len(a), type=_CODE[a.dtype.str])
            parts.append(a.tobytes() + b"\0" * (-a.nbytes % 8))
            at += len(parts[-1])
            return q
        return {k: place(v, k) for k, v in a.items()} if isinstance(a, dict) else [place(v) for v in a] if isinstance(a, list) else a
    text = json.dumps(place(data), separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode()
    text += b" " * (-len(text) % 8)
    b = _MAGIC + np.array([len(text), at], "<u4").tobytes() + text + b"".join(parts)
    if compress:
        b = gzip.compress(b, 6, mtime=0)
    if path is None:
        return b
    with open(path, "wb") as f:
        f.write(b)
    return path


def read_scene(path):
    """Read a ``.scview`` file.

    Parameters
    ----------
    path : str, path-like or bytes
        File name, or the contents of the file.

    Returns
    -------
    dict
        The scene with numpy arrays, as in ``View.data``; normals stay whole numbers, 32767 times the unit normals.

    Raises
    ------
    ValueError
        If it is not such a file or is damaged.

    See Also
    --------
    write_scene
    """
    if not isinstance(path, bytes):
        with open(path, "rb") as f:
            path = f.read()
    try:
        b = gzip.decompress(path) if path[:2] == b"\x1f\x8b" else path
    except (OSError, EOFError) as e:
        raise ValueError(f"the file is damaged: {e}") from None
    if b[:6] != _MAGIC[:6]:
        raise ValueError("this is not a .scview file")
    if b[:8] != _MAGIC:
        raise ValueError(f"version {b[7:8]!r} of the format is not known")
    n, k = (int(x) for x in np.frombuffer(b, "<u4", 2, 8)) if len(b) >= 16 else (0, 0)
    if len(b) != 16 + n + k:
        raise ValueError(f"the file is damaged: it has {len(b)} bytes instead of {16 + n + k}")

    def fetch(a):
        if isinstance(a, dict):
            if set(a) == {"at", "n", "type"}:
                if "<" + str(a["type"]) not in _CODE:
                    raise ValueError("the file is damaged: unknown type of an array")
                if not all(type(a[q]) is int and a[q] >= 0 for q in ("at", "n")) or a["at"] + a["n"] * int(a["type"][1]) > k:
                    raise ValueError("the file is damaged: an array lies outside of the binary part")
                return np.frombuffer(b, "<" + a["type"], a["n"], 16 + n + a["at"])
            return {k: fetch(v) for k, v in a.items()}
        return [fetch(v) for v in a] if isinstance(a, list) else a
    try:
        data = _loads(b[16:16 + n])
        if not isinstance(data, dict):
            raise ValueError("it is not an object")
        return fetch(data)
    except (json.JSONDecodeError, UnicodeDecodeError, RecursionError) as e:
        raise ValueError(f"the file is damaged: its description cannot be read ({type(e).__name__})") from None


def _loads(text):
    """`json.loads` of bytes from a file: more than 100 levels are a RecursionError before the reader starts, which in a browser would end Python itself."""
    t = b"".join(re.sub(rb"\\.", b"", text, flags=re.S).split(b'"')[::2])                      # what stands outside of the strings
    c = np.frombuffer(t, np.uint8) | 32                                                       # [ and {, ] and } differ in this bit only
    if np.cumsum((c == 123).astype(np.int8) - (c == 125).astype(np.int8), dtype=np.int64).max(initial=0) > 100:
        raise RecursionError("more than 100 levels inside each other")
    return json.loads(text)


def write_view(shape, path, compress=True, **kw):
    """Write a shape, an assembly or a mesh for the web application.

    Parameters
    ----------
    shape : Shape, Assembly or FEMesh
        What to show.
    path : str or path-like
        File name, usually ending in ``.scview``.
    compress : bool, default True
        Compress the file with gzip.
    **kw
        Options of :func:`structcad.view.show` or :func:`structcad.view.show_mesh`, such as ``script``, ``ranges``, ``units``, ``colors``, ``field`` or ``displacements``.

    Returns
    -------
    str or path-like
        ``path``.

    See Also
    --------
    write_scene : The format.
    structcad.view.show

    Notes
    -----
    Unlike a page, the file contains the derivatives for all parameters whatever its size, unless ``motion=False`` is given. A model whose derivatives cannot be computed is
    refused, with the reason.

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model(r=2.0)
    >>> part = m.box(10, 8, 3) - m.cylinder(m["r"], 3, origin=(5, 4, 0))
    >>> part.export("part.scview", ranges={"r": (1, 3.5)}, units="mm")       # doctest: +SKIP
    """
    from .mesh import FEMesh
    from .view import show, show_mesh
    kw.setdefault("motion", bool(shape.names) if isinstance(shape, FEMesh) else True)
    return write_scene((show_mesh if isinstance(shape, FEMesh) else show)(shape, **kw).data, path, compress)
