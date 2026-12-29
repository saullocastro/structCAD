"""Triangle meshes as input: STL, Wavefront OBJ, glTF 2.0 and arrays, and the exact surfaces recognised in them.

The way from a file to a shape has three steps. :func:`read_triangles` returns the triangles with a report on their defects.
:func:`recognize` finds the regions that lie on planes, cylinders, cones, spheres and tori, with estimated errors. :meth:`Recognition.brep` makes faces of
them whose edges are the intersections of the surfaces. `Model.read_stl`, `Model.read_obj`, `Model.read_gltf` and `Model.from_triangles` do all three.

Notes
-----
Files are untrusted input. Every count and index is compared with the size of the file before it is used, no file outside the folder of the file is
opened, and nothing is fetched from a network.
"""
import base64
import binascii
import os
import re
import numpy as np
from . import _core
from .step_in import Brep, simple_surface

KINDS = ("plane", "cylinder", "cone", "sphere", "torus", "free")
_LIMIT = 50_000_000                                         # triangles
_UNIT = {"mm": 1e-3, "cm": 1e-2, "m": 1.0, "in": 0.0254, "ft": 0.3048, "um": 1e-6}


class Triangles:
    """Triangles with common points.

    Parameters
    ----------
    nodes : (n, 3) array
        Points.
    triangles : (m, 3) array of int
        Numbers of the points of each triangle, counter-clockwise seen from outside.
    group : (m,) array of int, optional
        Number of the group of each triangle in ``groups``.
    groups : list of list of str, optional
        Tags of each group: names of solids, objects or materials, and colours.
    tol : float, optional
        Points closer than this are joined. Default: twice the rounding error of the coordinates.
    resolution : float, optional
        Rounding error of the coordinates. By default that of single precision if all of them are such numbers, else of double precision.

    Attributes
    ----------
    nodes, triangles, group, groups, tol, resolution
        As above, after joining.
    size : float
        Diagonal of the bounding box.
    report : dict
        What was found and changed: ``points_joined``, ``degenerate`` (triangles without area that were dropped), ``duplicates`` (dropped), ``turned``
        (triangles whose orientation was reversed), ``holes`` (list of closed or open lines of free sides, as point numbers), ``crowded`` (sides with more than two
        triangles, as pairs of points), ``twisted`` (sides where no orientation fits, as on a Moebius strip), ``parts`` (connected parts), ``closed`` (one bool per part)
        and ``volume`` (one number per part).

    Raises
    ------
    ValueError
        If the arrays have a wrong shape, contain numbers that are not finite, or indices without a point.

    See Also
    --------
    read_triangles, recognize

    Notes
    -----
    Points that are closer than ``tol`` form groups, chains included, and the first point stands for the group.
    Neighbours must run along their common side in opposite directions. Triangles are turned, part by part, so that this holds and the fewest are changed;
    a closed part is then turned as a whole if its volume is negative and it does not lie in another part.
    """

    def __init__(self, nodes, triangles, group=None, groups=None, tol=None, resolution=None):
        X, T = np.asarray(nodes, float), np.asarray(triangles)
        if X.ndim != 2 or X.shape[1] != 3 or T.ndim != 2 or T.shape[1] != 3:
            raise ValueError(f"nodes must have shape (n, 3) and triangles (m, 3), not {X.shape} and {T.shape}")
        if len(T) == 0:
            raise ValueError("there are no triangles")
        if len(T) > _LIMIT or len(X) > 3 * _LIMIT:
            raise ValueError(f"{len(T)} triangles are more than the limit of {_LIMIT}")
        if not np.issubdtype(T.dtype, np.integer):
            raise ValueError("the numbers of the points must be integers")
        if T.min() < 0 or T.max() >= len(X):
            raise ValueError(f"triangle {int(np.argmax((T < 0).any(1) | (T >= len(X)).any(1)))} uses a point that does not exist (there are {len(X)})")
        if not np.isfinite(X).all():
            raise ValueError(f"point {int(np.argmin(np.isfinite(X).all(1)))} has a coordinate that is not finite")
        g = np.zeros(len(T), int) if group is None else np.asarray(group, int)
        self.groups = [list(q) for q in groups] if groups else [[]]
        if g.shape != (len(T),) or g.min() < 0 or g.max() >= len(self.groups):
            raise ValueError("group needs one number per triangle, the place of its tags in groups")
        used = X[np.unique(T)] if len(X) > 3 * len(T) else X
        self.size = float(np.linalg.norm(np.ptp(used, axis=0)))
        if not self.size > 0:
            raise ValueError("all points are the same")
        far = float(np.abs(used).max())
        if resolution is None:
            resolution = far * (2.0**-24 if np.array_equal(X, X.astype("f4")) else 2.0**-52)
        self.resolution = float(resolution)
        self.tol = 2 * self.resolution if tol is None else float(tol)
        if not self.tol >= 0 or not self.tol < 0.1 * self.size:
            raise ValueError(f"the tolerance {self.tol:g} for joining points must not be negative or larger than a tenth of the size ({self.size:g})")
        of, rep = _core.weld(X, self.tol)
        joined = len(X) - len(rep)
        X, T = X[rep], of[T]
        a, b, c = X[T[:, 0]], X[T[:, 1]], X[T[:, 2]]
        good = (T[:, 0] != T[:, 1]) & (T[:, 1] != T[:, 2]) & (T[:, 2] != T[:, 0])
        degenerate = int((~good).sum())
        T, g = T[good], g[good]
        if not len(T):
            raise ValueError("all triangles are without area")
        key = np.sort(T, axis=1).astype(np.int64)
        n = len(X)
        if n < 2_000_000:                                   # one number per triangle sorts faster than rows
            key = key[:, 0] * n * n + key[:, 1] * n + key[:, 2] if n < 2_000_000 else key
            _, first = np.unique(key, return_index=True)
        else:
            _, first = np.unique(key, axis=0, return_index=True)
        double = len(T) - len(first)
        if double:
            first.sort()
            T, g = T[first], g[first]
        e = _core.examine(X, T)
        flip, vol, shut = e["flip"].astype(bool), e["volume"], e["closed"].astype(bool)
        out = shut & (vol < 0)
        if out.any():
            for p in np.nonzero(out)[0]:                    # a cavity keeps its orientation
                if len(vol) > 1 and _depth(X, T, e["part"], shut, p) % 2:
                    out[p] = False
            flip ^= out[e["part"]]
            vol = np.where(out, -vol, vol)
        T = np.where(flip[:, None], T[:, ::-1], T)
        used = np.zeros(len(X), bool)
        used[T] = True
        if not used.all():
            new = np.cumsum(used) - 1
            X, T = X[used], new[T]
            e["free"], e["crowded"] = new[e["free"]], new[e["crowded"]]
        self.nodes, self.triangles, self.group = X, T.astype(np.int32), g
        self.part = e["part"]
        self.report = dict(points_joined=joined, degenerate=degenerate, duplicates=double, turned=int(flip.sum()), holes=_lines(e["free"]), crowded=e["crowded"].tolist(),
                           twisted=e["twisted"], parts=len(vol), closed=shut.tolist(), volume=vol.tolist())

    @property
    def area(self):
        """Area of all triangles.

        Returns
        -------
        float
            Area (length squared).
        """
        X, T = self.nodes, self.triangles
        return float(0.5 * np.linalg.norm(np.cross(X[T[:, 1]] - X[T[:, 0]], X[T[:, 2]] - X[T[:, 0]]), axis=1).sum())

    @property
    def volume(self):
        """Volume inside the closed parts, without their cavities.

        Returns
        -------
        float
            Volume (length cubed); 0 if no part is closed.
        """
        return float(sum(v for v, c in zip(self.report["volume"], self.report["closed"]) if c))

    @property
    def messages(self):
        """Describe the defects and changes in words.

        Returns
        -------
        list of str
            One sentence per kind of defect; empty for a sound mesh.
        """
        r, X, out = self.report, self.nodes, []
        at = lambda i: "(" + ", ".join(f"{x:.5g}" for x in X[i]) + ")"
        if r["degenerate"]:
            out.append(f"{r['degenerate']} triangles without area were dropped")
        if r["duplicates"]:
            out.append(f"{r['duplicates']} repeated triangles were dropped")
        if r["turned"]:
            out.append(f"{r['turned']} triangles were turned round")
        if r["holes"]:
            out.append(f"the surface is open: {len(r['holes'])} holes or borders, the longest with {max(map(len, r['holes'])) - 1} sides at {at(max(r['holes'], key=len)[0])}")
        if r["crowded"]:
            out.append(f"{len(r['crowded'])} sides have more than two triangles, the first at {at(r['crowded'][0][0])}")
        if r["twisted"]:
            out.append(f"the surface has no two sides: at {r['twisted']} sides no orientation fits")
        return out

    def __repr__(self):
        return f"<Triangles: {len(self.triangles)} triangles, {len(self.nodes)} points, {self.report['parts']} parts, {len(self.report['holes'])} holes>"


def _depth(X, T, part, shut, p):
    """Number of other closed parts around a point of part p, by the solid angle."""
    x, n = X[T[np.argmax(part == p), 0]], 0
    for q in np.nonzero(shut)[0]:
        if q == p:
            continue
        a, b, c = (X[T[part == q, k]] - x for k in range(3))
        la, lb, lc = (np.linalg.norm(v, axis=1) for v in (a, b, c))
        w = 2 * np.arctan2((a * np.cross(b, c)).sum(1), la * lb * lc + (a * b).sum(1) * lc + (b * c).sum(1) * la + (c * a).sum(1) * lb).sum()
        n += abs(w) > 2 * np.pi
    return n


def _lines(sides):
    """Joins directed sides to lines; a closed line ends with its first point."""
    nxt, out = {}, []
    for a, b in sides.tolist():
        nxt.setdefault(a, []).append(b)
    ends = {b for q in nxt.values() for b in q}
    for a0 in sorted(nxt, key=lambda a: (a in ends, a)):    # open lines first
        while nxt.get(a0):
            l = [a0]
            while nxt.get(l[-1]):
                l.append(nxt[l[-1]].pop())
                if l[-1] == a0:
                    break
            out.append(l)
    return out


# ---------------------------------------------------------------- files
def _data(path):
    n = os.path.getsize(path)
    if n == 0:
        raise ValueError("the file is empty")
    with open(path, "rb") as f:
        return f.read()


def _beside(path, name, what):
    """Path of a file named in another one. It must be in the same folder or below it."""
    if re.match(r"[A-Za-z][A-Za-z0-9+.-]*:", name) or name.startswith(("/", "\\")) or "\0" in name:
        raise ValueError(f"{what} {name[:60]!r} is not a file next to the model; only those are opened")
    base = os.path.realpath(os.path.dirname(os.path.abspath(path)))
    p = os.path.realpath(os.path.join(base, name.replace("\\", "/")))
    if os.path.commonpath([base, p]) != base:
        raise ValueError(f"{what} {name[:60]!r} is outside the folder of the model")
    return p


def _digits(text):
    """Rounding error of the coordinates in a text, from the largest number of digits among the first numbers: (relative to 10^exponent of a number)."""
    d = 1
    for q in re.findall(rb"(?<![\w.])[-+]?(\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?(?![\w.])", text[:400_000]):
        q = q.replace(b".", b"").lstrip(b"0")
        d = max(d, len(q.rstrip(b"0")))
    return 0.5 * 10.0**(1 - min(d, 16))


def _named(what, fn, *a):
    try:
        return fn(*a)
    except ValueError as e:
        raise ValueError(f"{what}: {e}") from None


def _stl(path):
    b = _data(path)
    n = int.from_bytes(b[80:84], "little") if len(b) >= 84 else -1
    text = b[:512].lstrip()[:5].lower() == b"solid" and b"\0" not in b[:512]
    if n >= 0 and 84 + 50 * n == len(b) or not text:        # a binary file may begin with "solid", so its length decides
        if n < 0 or 84 + 50 * n > len(b):
            raise ValueError(f"the file has {len(b)} bytes: neither text that begins with 'solid', nor binary data"
                             + (f" for the {n} triangles it announces ({84 + 50 * n} bytes)" if n >= 0 else ""))
        if n == 0:
            raise ValueError("the file has no triangles")
        a = np.frombuffer(b, np.dtype([("n", "<f4", 3), ("p", "<f4", (3, 3)), ("a", "<u2")]), n, 84)
        X = a["p"].reshape(-1, 3).astype(float)
        if not np.isfinite(X).all():
            raise ValueError(f"triangle {int(np.argmin(np.isfinite(X).all(1))) // 3} has a coordinate that is not finite")
        notes = [f"{len(b) - 84 - 50 * n} bytes after the last triangle were ignored"] if len(b) > 84 + 50 * n else []
        return X, np.arange(3 * n).reshape(-1, 3), np.zeros(n, int), [[]], np.abs(X).max() * 2.0**-24, notes
    X, of, names = _core.stl_text(b)
    if not len(X):
        raise ValueError("the file has no triangles")
    return X, np.arange(len(X)).reshape(-1, 3), of, [[q] if q else [] for q in names], np.abs(X).max() * max(_digits(b), 2.0**-52), []


def _rgb(c, linear):
    c = np.clip(np.asarray(c, float)[:3], 0, 1)
    if linear:
        c = np.where(c <= 0.0031308, 12.92 * c, 1.055 * c**(1 / 2.4) - 0.055)
    return "color=#%02x%02x%02x" % tuple(int(round(255 * x)) for x in c)


def _mtl(path, names, notes):
    """Colours of the materials."""
    out = {}
    for name in names:
        p = _beside(path, name, "the material file")
        if not os.path.isfile(p):
            notes.append(f"the material file {name[:60]!r} does not exist; the faces get the names of the materials only")
            continue
        now = None
        for line in _data(p).decode("utf-8", "replace").splitlines():
            q = line.split()
            if len(q) > 1 and q[0] == "newmtl":
                now = line.split(None, 1)[1].strip()
            elif len(q) > 3 and q[0] == "Kd" and now is not None:
                try:
                    c = [float(x) for x in q[1:4]]
                except ValueError:
                    continue
                if np.isfinite(c).all():
                    out[now] = _rgb(c, False)
    return out


def _obj(path):
    b = _data(path)
    X, T, of, groups, libs, skipped, many = _core.obj_text(b)
    notes = []
    if not len(T):
        raise ValueError("the file has no faces")
    if skipped:
        notes.append("ignored: " + ", ".join(f"{n} lines with {w}" for w, n in sorted(skipped.items())[:8]))
    if many:
        notes.append(f"{many} polygons were divided into triangles")
    color = _mtl(path, libs, notes)
    tags = []
    for o, g, m in groups:
        t = [o] if o else []
        t += [q for q in g.split() if not re.fullmatch(r"face\d+", q) and q != "default"]
        t += [m] if m else []
        t += [color[m]] if m in color else []
        tags.append(list(dict.fromkeys(t)))
    return X, T, of, tags, np.abs(X).max() * max(_digits(b), 2.0**-52), notes


_COMPONENT = {5120: "i1", 5121: "u1", 5122: "<i2", 5123: "<u2", 5125: "<u4", 5126: "<f4"}
_WIDTH = {"SCALAR": 1, "VEC2": 2, "VEC3": 3, "VEC4": 4, "MAT2": 4, "MAT3": 9, "MAT4": 16}


class _Gltf:
    """Content of a glTF file, with checked references."""

    def __init__(self, path):
        self.path, b, self.bin = path, _data(path), None
        self.notes, self.kept, self.total = [], {}, 0
        if b[:4] == b"glTF":
            v, n = (int(x) for x in np.frombuffer(b, "<u4", 2, 4)) if len(b) >= 12 else (0, 0)
            if v != 2 or n > len(b) or n < 20:
                raise ValueError(f"the header announces version {v} and {n} bytes; the file has {len(b)} bytes, and only version 2 is read")
            at, text = 12, None
            while at + 8 <= n:
                k, kind = int.from_bytes(b[at:at + 4], "little"), b[at + 4:at + 8]
                if at + 8 + k > n:
                    raise ValueError(f"a block at byte {at} announces {k} bytes, more than the file has")
                q = b[at + 8:at + 8 + k]
                if kind == b"JSON" and text is None:
                    text = q
                elif kind == b"BIN\0" and self.bin is None:
                    self.bin = q
                at += 8 + k
            if text is None:
                raise ValueError("the file has no JSON block")
        else:
            text = b
        from .viewfile import _loads
        try:
            self.G = _loads(text.decode("utf-8-sig").encode())
        except (ValueError, RecursionError) as e:
            raise ValueError(f"the JSON text cannot be read: {str(e)[:120]}") from None
        if not isinstance(self.G, dict) or not str((self.G.get("asset") or {}).get("version", "") if isinstance(self.G.get("asset"), dict) else "").startswith("2"):
            raise ValueError("this is no glTF file of version 2 (asset.version)")
        known = {"KHR_mesh_quantization", "KHR_materials_unlit", "KHR_texture_transform"}
        bad = [str(x) for x in self.items(self.G, "extensionsRequired") if str(x) not in known and not str(x).startswith("KHR_materials_")]
        if bad:
            raise ValueError("the file needs extensions that are not supported: " + ", ".join(bad)[:200])

    @staticmethod
    def items(d, key):
        q = d.get(key, [])
        if not isinstance(q, list):
            raise ValueError(f"{key} is not a list")
        return q

    def get(self, key, i):
        q = self.items(self.G, key)
        if not isinstance(i, int) or isinstance(i, bool) or not 0 <= i < len(q) or not isinstance(q[i], dict):
            raise ValueError(f"reference to {key}[{str(i)[:20]}], which does not exist (there are {len(q)})")
        return q[i]

    @staticmethod
    def count(d, key, default=None):
        v = d.get(key, default)
        if not isinstance(v, int) or isinstance(v, bool) or v < 0 or v > 2**40:
            raise ValueError(f"{key} = {str(v)[:30]} is not a valid count")
        return v

    def buffer(self, i):
        if ("b", i) not in self.kept:
            d = self.get("buffers", i)
            n, uri = self.count(d, "byteLength"), d.get("uri")
            if uri is None:
                if i or self.bin is None:
                    raise ValueError(f"buffer {i} has no data")
                b = self.bin
            elif not isinstance(uri, str):
                raise ValueError(f"buffer {i} has an address that is no text")
            elif uri.startswith("data:"):
                head, _, body = uri.partition(",")
                if not head.endswith(";base64"):
                    raise ValueError(f"buffer {i} is written in the file, but not as base64")
                try:
                    b = base64.b64decode(body, validate=True)
                except (binascii.Error, ValueError):
                    raise ValueError(f"buffer {i}: the base64 text is damaged") from None
            else:
                from urllib.parse import unquote
                p = _beside(self.path, unquote(uri), f"buffer {i}:")
                if not os.path.isfile(p):
                    raise ValueError(f"buffer {i}: the file {uri[:60]!r} does not exist")
                b = _data(p)
            if len(b) < n:
                raise ValueError(f"buffer {i} has {len(b)} bytes, {n} are announced")
            self.kept["b", i] = b[:n]
        return self.kept["b", i]

    def view(self, i, at, count, width, kind):
        d = self.get("bufferViews", i)
        b, o, n = self.buffer(self.count(d, "buffer")), self.count(d, "byteOffset", 0), self.count(d, "byteLength")
        t = np.dtype(kind)
        step = self.count(d, "byteStride", 0) or width * t.itemsize
        if o + n > len(b) or step < width * t.itemsize or count and at + step * (count - 1) + width * t.itemsize > n:
            raise ValueError(f"bufferViews[{i}] is too short for {count} entries of {width * t.itemsize} bytes, or lies outside its buffer")
        if not count:
            return np.zeros((0, width), t)
        return np.lib.stride_tricks.as_strided(np.frombuffer(b, "u1", at + step * (count - 1) + width * t.itemsize - at, o + at), (count, width * t.itemsize), (step, 1)).copy().view(t)

    def accessor(self, i, kind):
        if ("a", i) not in self.kept:
            d = self.get("accessors", i)
            n, c = self.count(d, "count"), d.get("componentType")
            if d.get("type") != kind or c not in _COMPONENT:
                raise ValueError(f"accessors[{i}] has the type {str(d.get('type'))[:20]} of {str(c)[:20]}, {kind} is needed")
            if n > 3 * _LIMIT:
                raise ValueError(f"accessors[{i}] announces {n} entries, more than the limit")
            w = _WIDTH[kind]
            if "bufferView" in d:
                a = self.view(d["bufferView"], self.count(d, "byteOffset", 0), n, w, _COMPONENT[c])
            elif "sparse" in d:
                a = np.zeros((n, w), _COMPONENT[c])
            else:
                raise ValueError(f"accessors[{i}] has no data (compressed meshes are not read)")
            s = d.get("sparse")
            if s is not None:
                if not isinstance(s, dict) or not isinstance(s.get("indices"), dict) or not isinstance(s.get("values"), dict) or s["indices"].get("componentType") not in (5121, 5123, 5125):
                    raise ValueError(f"accessors[{i}] has sparse data that cannot be read")
                m = self.count(s, "count")
                k = self.view(s["indices"].get("bufferView"), self.count(s["indices"], "byteOffset", 0), m, 1, _COMPONENT[s["indices"]["componentType"]])[:, 0]
                if m and k.max() >= n:
                    raise ValueError(f"accessors[{i}] replaces entry {k.max()}, but has only {n}")
                a[k] = self.view(s["values"].get("bufferView"), self.count(s["values"], "byteOffset", 0), m, w, _COMPONENT[c])
            if d.get("normalized") and c != 5126:
                a = np.maximum(a / float(np.iinfo(a.dtype).max), -1.0)
            self.kept["a", i] = a
        return self.kept["a", i]

    def matrix(self, d):
        def row(key, n, default):
            v = d.get(key, default)
            try:
                a = np.array(v, float)
            except (TypeError, ValueError):
                a = np.zeros(0)
            if a.shape != (n,) or not np.isfinite(a).all():
                raise ValueError(f"a node has a {key} that is no list of {n} numbers")
            return a
        if "matrix" in d:
            return row("matrix", 16, None).reshape(4, 4).T
        M, (x, y, z, w) = np.eye(4), row("rotation", 4, [0, 0, 0, 1])
        k = x * x + y * y + z * z + w * w
        if not k > 0:
            raise ValueError("a node has the rotation (0, 0, 0, 0)")
        R = np.eye(3) + 2 / k * np.array([[-y * y - z * z, x * y - z * w, x * z + y * w], [x * y + z * w, -x * x - z * z, y * z - x * w], [x * z - y * w, y * z + x * w, -x * x - y * y]])
        M[:3, :3], M[:3, 3] = R * row("scale", 3, [1, 1, 1]), row("translation", 3, [0, 0, 0])
        return M

    def primitive(self, p, k):
        """Points, triangles, group and tags of a primitive; None for points and lines."""
        mode = p.get("mode", 4)
        if mode in (0, 1, 2, 3):
            self.notes.append("points and lines were ignored")
            return None
        if mode not in (4, 5, 6):
            raise ValueError(f"a primitive has the unknown mode {str(mode)[:20]}")
        at = p.get("attributes")
        if not isinstance(at, dict) or "POSITION" not in at:
            raise ValueError("a primitive has no positions")
        X = self.accessor(at["POSITION"], "VEC3").astype(float)
        if "indices" in p:
            I = self.accessor(p["indices"], "SCALAR")[:, 0]
            if I.dtype.kind != "u":
                raise ValueError("the indices of a primitive are not unsigned integers")
            I = I.astype(np.int64)
            if len(I) and I.max() >= len(X):
                raise ValueError(f"a primitive uses point {I.max()}, but has only {len(X)}")
        else:
            I = np.arange(len(X))
        if mode == 4:
            if len(I) % 3:
                raise ValueError(f"a primitive has {len(I)} indices, not a multiple of 3")
            T = I.reshape(-1, 3)
        elif len(I) < 3:
            T = np.zeros((0, 3), int)
        elif mode == 5:
            T = np.c_[I[:-2], I[1:-1], I[2:]]
            T[1::2] = T[1::2, [1, 0, 2]]
        else:
            T = np.c_[np.full(len(I) - 2, I[0]), I[1:-1], I[2:]]
        tags = []
        if "material" in p:
            m = self.get("materials", p["material"])
            if isinstance(m.get("name"), str) and m["name"]:
                tags.append(m["name"])
            c = (m.get("pbrMetallicRoughness") or {}).get("baseColorFactor") if isinstance(m.get("pbrMetallicRoughness", {}), dict) else None
            if isinstance(c, list) and len(c) == 4 and all(isinstance(x, (int, float)) for x in c) and np.isfinite(c).all():
                tags.append(_rgb(c, True))
        g, groups = np.zeros(len(T), int), [tags]
        faces = p["extras"].get("faces") if isinstance(p.get("extras"), dict) else None      # written by structCAD: tags of the faces
        if isinstance(faces, list) and mode == 4:
            for q in faces:
                if isinstance(q, list) and len(q) == 4 and all(isinstance(x, int) for x in q[:3]) and 0 <= q[1] <= q[1] + q[2] <= len(T) and isinstance(q[3], list):
                    g[q[1]:q[1] + q[2]] = len(groups)
                    groups.append(tags + [str(x) for x in q[3]])
        return X, T, g, groups

    def read(self):
        """All triangles in metres, as (points, triangles, group, tags, rounding error)."""
        out, nodes = [], self.items(self.G, "nodes")
        if self.items(self.G, "scenes"):
            roots = self.items(self.get("scenes", self.G.get("scene", 0)), "nodes")
        else:
            child = {c for n in nodes if isinstance(n, dict) for c in self.items(n, "children") if isinstance(c, int)}
            roots = [i for i in range(len(nodes)) if i not in child]
        todo, seen = [(i, np.eye(4), ()) for i in roots[::-1]], set()
        while todo:
            i, M, names = todo.pop()
            d = self.get("nodes", i)
            if i in seen:
                raise ValueError(f"node {i} is used twice: the nodes are no tree")
            seen.add(i)
            with np.errstate(over="ignore", invalid="ignore"):
                M = M @ self.matrix(d)
            if not np.isfinite(M).all():
                raise ValueError(f"the placement of node {i} is not finite")
            if isinstance(d.get("name"), str) and d["name"]:
                names += (d["name"],)
            todo += [(c, M, names) for c in self.items(d, "children")[::-1]]
            if "mesh" in d:
                for p in self.items(self.get("meshes", d["mesh"]), "primitives"):
                    q = self.primitive(p, i) if isinstance(p, dict) else None
                    if q is not None and len(q[1]):
                        self.total += len(q[1])
                        if self.total > _LIMIT:
                            raise ValueError(f"the scene has more than {_LIMIT} triangles")
                        out.append((M, names[-1:], *q))
        if not out:
            raise ValueError("the scene has no triangles")
        X, T, g, groups, n, res = [], [], [], [], 0, 0.0
        for M, names, P, t, k, tags in out:
            A = M[:3, :3]
            X.append(P @ A.T + M[:3, 3])
            res = max(res, float((np.abs(P).max(0) @ np.abs(A).T).max()) * 2.0**-24)
            T.append((t if np.linalg.det(A) >= 0 else t[:, ::-1]) + n)
            g.append(k + len(groups))
            groups += [[*names, *q] for q in tags]
            n += len(P)
        return np.concatenate(X), np.concatenate(T), np.concatenate(g), [list(dict.fromkeys(q)) for q in groups], res


def read_triangles(path, tol=None, units=None, up="y"):
    """Read the triangles of an STL, OBJ or glTF file.

    Parameters
    ----------
    path : str or path-like
        File; its extension gives the format: ``.stl`` (text or binary, found from the content), ``.obj``, ``.glb`` or ``.gltf``.
    tol : float, optional
        Points closer than this are joined, in the unit of the result. Default: twice the rounding error of the coordinates in the file.
    units : {"mm", "cm", "m", "in", "ft", "um"}, optional
        Unit of the result for glTF, whose coordinates are metres; "mm" by default. STL and OBJ state no unit, and their numbers are kept.
    up : {"y", "z"}, default "y"
        "y": glTF has y upwards, which becomes z. "z": no rotation.

    Returns
    -------
    Triangles
        Joined triangles, with ``notes``, a list of messages about the file.

    Raises
    ------
    ValueError
        If the file is damaged or empty, if the format is unknown, if units are given for a format without them, or if a file outside the folder is needed.

    See Also
    --------
    Triangles, recognize, structcad.api.Model.read_stl

    Notes
    -----
    The rounding error is :math:`2^{-24}` of the largest coordinate in single precision, and half of the last digit in text.
    Normals in the files are ignored; the order of the points gives the orientation. In glTF all nodes of the scene are read with their transformations;
    meshes compressed by extensions, morph targets, skins and textures are not [1]_.

    References
    ----------
    .. [1] Khronos Group, glTF 2.0 Specification, https://registry.khronos.org/glTF/specs/2.0/glTF-2.0.html
    """
    p = os.fspath(path)
    kind = os.path.splitext(p)[1].lower()
    if kind not in (".stl", ".obj", ".glb", ".gltf"):
        raise ValueError(f"unknown format {kind!r} (use .stl, .obj, .glb or .gltf)")
    name = os.path.basename(p)
    if kind in (".stl", ".obj"):
        if units is not None:
            raise ValueError(f"{name}: STL and OBJ files state no unit; use scale() on the shape")
        X, T, g, groups, res, notes = _named(name, _stl if kind == ".stl" else _obj, p)
    else:
        if (units or "mm") not in _UNIT:
            raise ValueError(f"unknown unit {units!r} (use {', '.join(_UNIT)})")
        if up not in ("y", "z"):
            raise ValueError("up must be 'y' or 'z'")

        def load():
            q = _Gltf(p)
            return (*q.read(), list(dict.fromkeys(q.notes)))
        X, T, g, groups, res, notes = _named(name, load)
        k = 1 / _UNIT[units or "mm"]
        X, res = X * k, res * k
        if up == "y":
            X = np.c_[X[:, 0], -X[:, 2], X[:, 1]]
    r = _named(name, lambda: Triangles(X, T, g, groups, tol, res))
    r.notes = notes
    return r


# ---------------------------------------------------------------- surfaces
def _hessian(kind, S, X):
    """Second derivatives of the distance functions at points X, for rows S of surfaces."""
    n = len(X)
    o, z, a = S[:, :3], S[:, 9:12], S[:, 12]
    I, r = np.eye(3)[None], X - o
    zz = z[:, :, None] * z[:, None, :]
    h = (r * z).sum(1)
    e = r - h[:, None] * z
    q = np.maximum(np.linalg.norm(e, axis=1), 1e-300)
    e = e / q[:, None]
    ring = (I - zz - e[:, :, None] * e[:, None, :]) / q[:, None, None]
    H = np.zeros((n, 3, 3))
    for k, f in ((1, lambda i: ring[i]), (2, lambda i: ring[i] * np.cos(S[i, 13])[:, None, None])):
        i = kind == k
        H[i] = f(i)
    i = kind == 3
    l = np.maximum(np.linalg.norm(r[i], axis=1), 1e-300)
    m = r[i] / l[:, None]
    H[i] = (I - m[:, :, None] * m[:, None, :]) / l[:, None, None]
    i = kind == 4
    u, v = q[i] - a[i], h[i]
    w = np.maximum(np.hypot(u, v), 1e-300)
    m = (e[i] * u[:, None] + z[i] * v[:, None]) / w[:, None]
    H[i] = (e[i][:, :, None] * e[i][:, None, :] + zz[i] - m[:, :, None] * m[:, None, :]) / w[:, None, None] + ring[i] * (u / w)[:, None, None]
    return H


def _moved(S, D):
    """Surfaces after changes D of their seven parameters: shifts along x, y, z, turns about x and y, sizes."""
    S = S.copy()
    x, y, z = S[:, 3:6], S[:, 6:9], S[:, 9:12]
    S[:, :3] += x * D[:, :1] + y * D[:, 1:2] + z * D[:, 2:3]
    z = z - y * D[:, 3:4] + x * D[:, 4:5]
    z = z / np.linalg.norm(z, axis=1)[:, None]
    x = x - z * (x * z).sum(1)[:, None]
    x = x / np.linalg.norm(x, axis=1)[:, None]
    S[:, 3:6], S[:, 6:9], S[:, 9:12] = x, np.cross(z, x), z
    S[:, 12:14] += D[:, 5:7]
    return S


class _Geometry:
    """Surfaces with the points on them: vertices, edges and the conditions that several surfaces have to meet.

    Every point has a list of surfaces. Where two of them touch without crossing, the point belongs to their line of contact: the normals agree there.
    """

    def __init__(self, S, kind, size):
        self.S, self.kind, self.size = np.array(S, float), np.minimum(np.asarray(kind, np.int32), 5), size

    def distance(self, which, X):
        return _core.surface_distance(self.S, self.kind, np.asarray(which, np.int32), X)

    def contact(self, a, b, X):
        """Newton step from X to the line where the surfaces a and b have the same normal: (direction across it, step, difference of the curvatures)."""
        _, n, _ = self.distance(a, X)
        _, m, _ = self.distance(b, X)
        s = np.where((n * m).sum(1) < 0, -1.0, 1.0)
        H = _hessian(self.kind[a], self.S[a], X) - s[:, None, None] * _hessian(self.kind[b], self.S[b], X)
        w, V = np.linalg.eigh(H)
        i = np.abs(w).argmax(1)
        k, e = np.take_along_axis(w, i[:, None], 1)[:, 0], np.take_along_axis(V, i[:, None, None], 2)[:, :, 0]
        f = ((n - s[:, None] * m) * e).sum(1)
        k0 = np.where(np.abs(k) * self.size > 1e-9, k, np.inf)
        self.other = np.sort(np.abs(w), axis=1)[:, 1]       # curvature along the line: zero unless the surfaces touch in a point only
        t = -f / k0
        A, B, ka, kb = self.S[a], self.S[b], self.kind[a], self.kind[b]
        c = np.abs((A[:, 9:12] * B[:, 9:12]).sum(1))
        # a tube that goes on as a bend, or two bends: the line of contact is a section, whose plane is known; at some of its points the curvatures agree
        i = (ka + kb == 5) & ((ka == 4) | (kb == 4)) & (c < 0.1) & (np.abs(np.where(ka == 4, A[:, 13] - B[:, 12], B[:, 13] - A[:, 12])) < 0.1 * np.where(ka == 4, A[:, 13], B[:, 13]))
        if i.any():
            T, C = np.where((ka == 4)[:, None], A, B)[i], np.where((ka == 4)[:, None], B, A)[i]
            e[i], t[i], k[i], self.other[i] = C[:, 9:12], -((X[i] - T[:, :3]) * C[:, 9:12]).sum(1), 1 / T[:, 12], 0
        r = A[:, :3] - B[:, :3]
        r = r - (r * A[:, 9:12]).sum(1)[:, None] * A[:, 9:12]
        d = np.linalg.norm(r, axis=1)
        i = (ka == 4) & (kb == 4) & (c > 0.99) & (d > 0.05 * np.minimum(A[:, 13], B[:, 13]))
        if i.any():
            q = np.cross(A[i, 9:12], r[i]) / d[i][:, None]
            e[i], t[i], k[i], self.other[i] = q, -((X[i] - A[i, :3]) * q).sum(1), 1 / A[i, 12], 0
        return e, t, k, s

    def place(self, X, on, pairs, steps=30):
        """Move points to the nearest place on their surfaces.

        on: (points, surfaces), two arrays; pairs: (points, a, b): the point lies on the line of contact of a and b.
        """
        X, (p, s), (q, a, b) = X.copy(), on, pairs
        for _ in range(steps):
            d, n, _ = self.distance(s, X[p])
            if len(q):
                e, t, _, _ = self.contact(a, b, X[q])
                t = np.clip(t, -0.05 * self.size, 0.05 * self.size)
                n, d, i = np.concatenate([n, e]), np.concatenate([d, -t]), np.concatenate([p, q])
            else:
                i = p
            A, g = np.zeros((len(X), 3, 3)), np.zeros((len(X), 3))
            np.add.at(A, i, n[:, :, None] * n[:, None, :])
            np.add.at(g, i, n * d[:, None])
            w, V = np.linalg.eigh(A)
            w = np.where(w > 1e-5, 1 / np.maximum(w, 1e-300), 0.0)
            h = np.einsum("nij,nj,nkj,nk->ni", V, w, V, g)
            X -= h
            if not len(h) or np.abs(h).max() < 1e-15 * self.size:
                break
        return X


def _relation(kind, S, a, b):
    """Conditions for two tangent surfaces besides the gap between them: (function of both, whether the gap is a condition too)."""
    ka, kb = kind[a], kind[b]
    if ka not in (1, 2, 4) or kb not in (1, 2, 4):
        return None, True
    c = abs(S[a, 9:12] @ S[b, 9:12])

    def axis(p, q):                                         # of q, across that of p
        return [q[9:12] @ p[3:6], q[9:12] @ p[6:9]]
    if ka == kb == 4 and c > 0.99:
        d = S[a, :3] - S[b, :3]
        d = np.linalg.norm(d - (d @ S[a, 9:12]) * S[a, 9:12])
        if d > 0.05 * min(S[a, 13], S[b, 13]):              # two bends of one tube
            k = 1 if abs(d - S[a, 12] - S[b, 12]) < abs(d - abs(S[a, 12] - S[b, 12])) else 0

            def bends(p, q):
                r = p[:3] - q[:3]
                return [*axis(p, q), r @ p[9:12], np.linalg.norm(r) - (p[12] + q[12] if k else abs(p[12] - q[12])), p[13] - q[13]]
            return bends, False
    if c > 0.99 and not ka == kb == 2:
        return axis, True
    if {ka, kb} == {1, 4} and c < 0.1:                      # a straight tube that continues a bent one

        def tube(p, q):
            if ka == 4:
                p, q = q, p
            r = p[:3] - q[:3]
            r = r - (r @ p[9:12]) * p[9:12]
            return [p[9:12] @ q[9:12], r @ q[9:12], np.linalg.norm(r) - q[12], p[12] - q[13]]
        return tube, False
    return None, True


def _slopes(f, a, b, size):
    """Values of a condition and its derivatives with respect to the parameters of both surfaces."""
    h = np.array([1e-6 * size] * 3 + [1e-6] * 2 + [1e-6 * size] * 2)
    J = [np.array([(np.array(f(*(y, b) if k == 0 else (a, y))) - np.array(f(*(z, b) if k == 0 else (a, z)))) / (2 * h[i]) for i, (y, z) in enumerate(zip(_moved(np.tile(x, (7, 1)), np.diag(h)), _moved(np.tile(x, (7, 1)), -np.diag(h))))]).T
         for k, x in enumerate((a, b))]
    return np.array(f(a, b)), J[0], J[1]


def _curve(P, T, closed, size, tol):
    """Line, circle or smooth spline through points with their directions: (curve, largest distance of a point)."""
    a, b = P[0], P[-1]
    if not closed:
        L = np.linalg.norm(b - a)
        t = (b - a) / L if L > 0 else np.array([1.0, 0, 0])
        r = P - a
        d = np.linalg.norm(r - (r @ t)[:, None] * t, axis=1).max()
        if L > 0 and d <= tol:
            return dict(type="line", o=a.tolist(), ex=t.tolist()), d
    if len(P) >= 4 or closed:
        i, j, k = (0, len(P) // 3, 2 * len(P) // 3) if closed else (0, len(P) // 2, len(P) - 1)
        u, v = P[j] - P[i], P[k] - P[i]
        n = np.cross(u, v)
        m = np.linalg.norm(n)
        if m > 1e-9 * np.linalg.norm(u) * np.linalg.norm(v):
            c = P[i] + np.cross((u @ u) * v - (v @ v) * u, n) / (2 * m * m)
            n, r = n / m, np.linalg.norm(P[i] - c)
            q = P - c
            h = q @ n
            d = np.hypot(h, np.linalg.norm(q - h[:, None] * n, axis=1) - r).max()
            if d <= tol and r < 1e4 * size:
                x = (a - c) / r
                return dict(type="ellipse", o=c.tolist(), ex=x.tolist(), ey=np.cross(n, x).tolist(), a=float(r), b=float(r)), d
    h = np.linalg.norm(np.diff(P, axis=0), axis=1)          # cubic pieces with the given directions
    c = [P[0]]
    for i in range(len(h)):
        c += [P[i] + T[i] * h[i] / 3, P[i + 1] - T[i + 1] * h[i] / 3]
    c.append(P[-1])
    s = np.r_[0, np.cumsum(h)]
    k = np.r_[np.zeros(4), np.repeat(s[1:-1], 2), np.full(4, s[-1])]
    return dict(type="nurbs", p=3, k=k.tolist(), cp=np.array(c).tolist(), w=[]), 0.0


def _directions(P, closed):
    """Unit tangents of the curve through points: of the parabola through each three."""
    d = np.diff(P, axis=0)
    h = np.maximum(np.linalg.norm(d, axis=1), 1e-300)
    s = d / h[:, None]
    if len(P) < 3:
        return np.repeat(s, 2, axis=0)
    if closed:
        T = np.concatenate([[(s[-1] * h[0] + s[0] * h[-1]) / (h[0] + h[-1])], (s[:-1] * h[1:, None] + s[1:] * h[:-1, None]) / (h[1:] + h[:-1])[:, None]])
        T = np.concatenate([T, T[:1]])
    else:
        T = (s[:-1] * h[1:, None] + s[1:] * h[:-1, None]) / (h[1:] + h[:-1])[:, None]
        T = np.concatenate([[2 * s[0] - T[0]], T, [2 * s[-1] - T[-1]]])
    return T / np.maximum(np.linalg.norm(T, axis=1), 1e-300)[:, None]


class Found:
    """One recognised face.

    Parameters
    ----------
    **k
        The attributes.

    Attributes
    ----------
    kind : str
        "plane", "cylinder", "cone", "sphere", "torus", "free" for a triangle that lies on none of them, or "spline" for a region of such triangles.
    origin, axis : ndarray
        Point of the plane and its normal; point on the axis and its direction; or the centre.
    radius, radius_error : float or None
        Radius of a cylinder or sphere, of a cone at ``origin``, or of the centre line of a torus, and its standard deviation (length).
    second, second_error : float or None
        Radius of the section of a torus (length) or half the angle at the tip of a cone (radians), and its standard deviation.
    position_error : float
        Standard deviation of the position: of a plane along its normal, else of the axis or centre, the largest over all directions (length).
    deviation : float
        Largest distance of a point of the mesh from the surface (length).
    bulge : float
        Largest distance of the centre of a triangle from the surface: the deflection of the mesh there (length).
    points, facets : int
        Numbers of points and of plane pieces on the surface.
    area : float
        Area of the triangles.
    tags : list of str
        Tags from the file.
    name : str
        "region k", which is also a tag of its faces in the shape; "" for a free triangle.
    doubts : list of str
        Reasons why the kind of surface is not certain; empty if it is.

    See Also
    --------
    Recognition
    """

    def __init__(self, **k):
        self.__dict__.update({a: x.item() if isinstance(x, np.generic) else x for a, x in k.items()})

    @property
    def sure(self):
        """Whether there is no doubt about the kind of surface.

        Returns
        -------
        bool
        """
        return not self.doubts

    def __repr__(self):
        name = f"{self.name}: " if self.name else ""
        r = "" if self.radius is None else f", radius {self.radius:.7g} +- {self.radius_error:.1g}"
        s = "" if self.second is None else f", {'section' if self.kind == 'torus' else 'half angle'} {self.second:.7g} +- {self.second_error:.1g}"
        return f"<{name}{self.kind}{r}{s}{'' if self.sure else ', not sure: ' + '; '.join(self.doubts)}>"


class Recognition:
    """Faces found in a triangle mesh, with their common edges.

    Made by :func:`recognize`.

    Parameters
    ----------
    mesh : Triangles
        The mesh.
    region : (m,) array of int
        Number of the surface of each triangle.
    kind : (n,) array of int
        0 plane, 1 cylinder, 2 cone, 3 sphere, 4 torus, 5 free triangle.
    S : (n, 15) array
        Origin, three axes, two radii and the side of each surface, as the kernel gives them.
    stat : (n, 9) array
        Numbers of the fits.
    cov : (n, 7, 7) array
        Covariances of the fits.
    tol : float
        Distance within which the points lie on their surface (length).
    fine : bool
        Whether the points are exact, up to rounding.
    angle : float, optional
        Largest angle between neighbouring facets of a curved surface (radians).
    sigma : float, optional
        Standard deviation of the noise of the points; 0 if there is none (length).

    Attributes
    ----------
    mesh : Triangles
        The mesh.
    faces : list of Found
        Recognised faces, then the free triangles.
    region : (m,) array of int
        Number of the face of each triangle.
    tol : float
        Distance within which the points of the mesh had to lie on a surface.
    shift : float
        Largest change of a surface that made neighbours exactly tangent and brought more than three surfaces to a common corner (length).
    conditions : int
        Number of these conditions.
    messages : list of str
        What was uncertain, changed or left out, in words.

    See Also
    --------
    recognize, structcad.api.Model.from_triangles
    """

    def __init__(self, mesh, region, kind, S, stat, cov, tol, fine, angle=0.7, sigma=0.0):
        self._angle, self._patch, self._sigma = angle, {}, sigma
        self._start(mesh, region, kind, S, stat, cov, tol, fine)

    def _start(self, mesh, region, kind, S, stat, cov, tol, fine):
        self.mesh, self.region, self.tol, self._fine = mesh, region, tol, fine
        self._kind, self._stat, self._cov, self._raw = kind, stat, cov, (np.array(S, float),)
        self._area = 0.5 * np.linalg.norm(np.cross(mesh.nodes[mesh.triangles[:, 1]] - mesh.nodes[mesh.triangles[:, 0]], mesh.nodes[mesh.triangles[:, 2]] - mesh.nodes[mesh.triangles[:, 0]]), axis=1)
        self._geo = _Geometry(S, kind, mesh.size)
        self.messages = list(mesh.messages)
        self._outline()
        self._classify()
        self._agree()
        self._describe()

    def joined(self, tol, without=()):
        """The same faces, with a spline surface for each smooth region of free triangles that has four sides.

        Parameters
        ----------
        tol : float
            Largest distance of a point of the mesh from its spline surface (length).
        without : set of int
            Triangles that have to stay free.

        Returns
        -------
        Recognition or None
            None if there is no such region.
        """
        lab = _smooth_regions(self)
        T, n = self.mesh.triangles, len(self._kind)
        ids, first, new, size = np.unique(lab, return_index=True, return_inverse=True, return_counts=True)
        new = new.ravel()
        C, sig, loops = _core.region_outlines(T, len(self.mesh.nodes), new.astype(np.int32), len(ids))
        good = {i for i in np.nonzero(ids >= n)[0].tolist() if size[i] >= 8 and len(loops[i]) == 1 and len(loops[i][0]) == 4 and first[i] not in without}
        while True:                                         # beside a free triangle the edge would have to be a polygon
            bad = {i for i in good if any(len(sig[c]) > 2 or any(ids[t] >= n and t not in good for t in sig[c]) for c, _ in loops[i][0])}
            if not bad:
                break
            good -= bad
        if not good:
            return None
        is_patch = np.zeros(len(ids), bool)
        is_patch[list(good)] = True
        old = self.region
        lab = np.where(is_patch[new], n + new, old)
        ids, region = np.unique(lab, return_inverse=True)
        one = np.zeros(len(ids), int)
        region = region.ravel()
        one[region] = np.arange(len(T))
        src = old[one]
        S, stat, cov, kind = self._raw[0][src].copy(), self._stat[src].copy(), self._cov[src], np.where(ids >= n, 5, self._kind[src])
        for k in np.nonzero(ids >= n)[0]:
            t = region == k
            S[k, 14], stat[k, 2:5] = 1, (len(np.unique(T[t])), t.sum(), self._area[t].sum())
        r = Recognition.__new__(Recognition)
        r._patch, r._patch_tol, r._angle, r._sigma = {int(k): None for k in np.nonzero(ids >= n)[0]}, tol, self._angle, self._sigma
        r._start(self.mesh, region.astype(np.int32), kind.astype(np.int32), S, stat, cov, self.tol, self._fine)
        return r

    def _patches(self, V):
        """Spline surfaces of the joined regions and curves of their edges; the number of control points grows until all are close enough."""
        X, T, G = self.mesh.nodes, self.mesh.triangles, self._geo
        chains, inside = {}, {}
        for r in self._patch:
            for c, _ in self._loops[r][0] if len(self._loops[r]) == 1 else []:
                if c in chains:
                    continue
                ids = self._chains[c]
                P = X[ids].copy()
                P[0], P[-1] = V[self._corner[int(ids[0])]], V[self._corner[int(ids[-1])]]
                on = [s for s in self._sides[c] if self._kind[s] < 5]
                if on and len(P) > 2:
                    P[1:-1] = G.place(P[1:-1], (np.arange(len(P) - 2), np.full(len(P) - 2, on[0])), (np.zeros(0, int),) * 3)
                chains[c] = P
            t = np.nonzero(self.region == r)[0]
            inside[r] = np.unique(T[t], return_inverse=True)
        lost = [r for r in self._patch if len(self._loops[r]) != 1 or len(self._loops[r][0]) != 4]
        if lost:
            raise _Lost(lost, "a free region has not four sides")
        up = {c: c for c in chains}                         # opposite sides have the same knots
        for r in self._patch:
            q = [c for c, _ in self._loops[r][0]]
            for a, b in ((q[0], q[2]), (q[1], q[3])):
                a, b = up[a], up[b]
                up = {c: a if d == b else d for c, d in up.items()}
        turned = {}                                         # and all chains of a group the same direction
        while len(turned) < len(chains):
            if not turned or not grown:
                turned[next(c for c in chains if c not in turned)] = False
            grown = False
            for r in self._patch:
                q = self._loops[r][0]
                for (a, u), (b, v) in ((q[0], q[2]), (q[1], q[3]), (q[2], q[0]), (q[3], q[1])):
                    if a in turned and b not in turned:
                        turned[b], grown = turned[a] ^ (u == v), True
        dense = {}
        for c, P in chains.items():
            s, q = _chords(P)
            dense.setdefault(up[c], []).append((1 - s[::-1], 1 - q[::-1]) if turned[c] else (s, q))

        def knots(c, n):
            t = np.linspace(0, 1, 401)                      # the average of the distributions of the group
            q = np.mean([np.interp(t, *z) for z in dense[up[c]]], axis=0)
            k = np.r_[np.zeros(4), np.interp(np.linspace(0, 1, n - 2)[1:-1], q, t), np.ones(4)]
            return 1 - k[::-1] if turned[c] else k
        for n in (6, 10, 18, 34, 50):
            K = {c: knots(c, n) for c in chains}
            curves, bad = {c: (*_spline_curve(P, K[c]), K[c]) for c, P in chains.items()}, []
            off = {c: np.linalg.norm(P - _matrix(k, s) @ H, axis=1).max() for (c, P), (H, s, k) in zip(chains.items(), curves.values())}
            for r in self._patch:
                w = max(off[c] for c, _ in self._loops[r][0])
                if w > self._patch_tol and (n < 50 or w > 3 * self._patch_tol):         # an edge misses its points already
                    self._patch[r] = None, w, 0.0
                    bad.append(r)
                    continue
                ids, tri = inside[r]
                Y, sides = X[ids].copy(), []
                for k, (c, fw) in enumerate(self._loops[r][0]):
                    at = np.searchsorted(ids, self._chains[c])
                    Y[at] = chains[c]
                    (H, s, _), w = curves[c], fw == (k < 2)    # along increasing parameters
                    sides.append((at, H, s) if w else (at[::-1], H[::-1], 1 - s[::-1]))
                ku, kv = (K[c] if fw else 1 - K[c][::-1] for c, fw in self._loops[r][0][:2])
                self._patch[r] = *_spline_surface(Y, tri.reshape(-1, 3), sides, ku, kv, self._patch_tol), ku, kv
                if self._patch[r][1] > self._patch_tol or self._patch[r][2] > max(0.01 * self.mesh.size, self._patch_tol):
                    bad.append(r)
            if not bad:
                break
        if bad:
            raise _Lost(bad, f"a spline surface with {n} x {n} control points is up to {max(self._patch[r][1] for r in bad):.2g} away from the points and {max(self._patch[r][2] for r in bad):.2g} from the centres of the triangles")
        for r, (_, d, h, _, _) in self._patch.items():
            f = self.faces[r]
            f.kind, f.deviation, f.bulge = "spline", d, h
            self._stat[r, 5] = h
        return n, curves

    # -- topology
    def _outline(self):
        C, sig, self._loops = _core.region_outlines(self.mesh.triangles, len(self.mesh.nodes), self.region, len(self._kind))
        self._chains, self._sides = [np.array(c) for c in C], sig
        known = self._kind < 5
        # surfaces of every corner of the outlines
        T, R = self.mesh.triangles, self.region
        ends = np.unique([c[k] for c in self._chains for k in (0, -1)]).astype(int) if self._chains else np.zeros(0, int)
        self._corner = {v: i for i, v in enumerate(ends.tolist())}
        num = np.full(len(self.mesh.nodes), -1)
        num[ends] = np.arange(len(ends))
        t, k = np.nonzero(num[T] >= 0)
        q = np.unique(np.c_[num[T[t, k]], R[t]], axis=0) if len(t) else np.zeros((0, 2), int)
        q = q[known[q[:, 1]]]
        self._on = q[:, 0], q[:, 1]
        self._ends = self.mesh.nodes[ends]
        self.contracted = 0
        self._contract()

    def _spot(self, on, x):
        """The common point of some surfaces next to x; two that touch there meet on their line of contact."""
        G, s = self._geo, np.array(sorted(on), np.int32)
        a, b = (s[i] for i in np.triu_indices(len(s), 1))
        n, m = (G.distance(q, np.repeat(x[None], len(q), axis=0))[1] for q in (a, b))
        k = np.abs((n * m).sum(1)) > 0.8
        return G.place(x[None], (np.zeros(len(s), int), s), (np.zeros(k.sum(), int), a[k], b[k]), 12)[0]

    def _contract(self):
        """Removes short edges between corners that belong to one place: noise divides a corner of four surfaces.

        Such a corner can be several times the length of `tol` away from where the outlines meet if surfaces touch there. So the length of the edge says little, and neither do the distances
        of its points from the surfaces; but the surfaces around each of its two ends say where the end belongs.
        """
        X, known = self.mesh.nodes, self._kind < 5
        at = [set() for _ in self._ends]
        for v, s in zip(*(q.tolist() for q in self._on)):
            at[v].add(s)
        up, gone = list(range(len(at))), set()

        def top(i):
            while up[i] != i:
                i = up[i]
            return i
        for i in sorted((i for i, c in enumerate(self._chains) if 2 <= len(c) <= 9 and c[0] != c[-1] and len(self._sides[i]) == 2 and known[self._sides[i]].all()), key=lambda i: len(self._chains[i])):
            c = self._chains[i]
            a, b = top(self._corner[int(c[0])]), top(self._corner[int(c[-1])])
            if a == b:
                continue
            s = np.array(sorted(at[a] | at[b]), np.int32)
            P, L = X[c], np.linalg.norm(np.diff(X[c], axis=0), axis=1).sum()
            if len(s) < 4 or L > 4 * self.tol + 2 * np.sqrt(8 * self.tol * self.mesh.size):      # further than any line of contact can move
                continue
            x, y = self._spot(at[a], P[0]), self._spot(at[b], P[-1])
            if np.linalg.norm(x - y) > min(2 * self.tol, 0.5 * L) or np.abs(self._geo.distance(s, np.repeat(0.5 * (x + y)[None], len(s), axis=0))[0]).max() > self.tol or min(np.linalg.norm(P - x, axis=1).min(), np.linalg.norm(P - y, axis=1).min()) > L + 2 * self.tol:
                continue
            up[max(a, b)] = min(a, b)
            at[min(a, b)] |= at[max(a, b)]
            gone.add(i)
        if not gone:
            return
        self.contracted = len(gone)
        self.messages.append(f"{len(gone)} short edges were contracted to corners")
        self._corner = {v: top(i) for v, i in self._corner.items()}
        q = np.array([(v, s) for v in range(len(at)) if up[v] == v for s in sorted(at[v])], int)
        self._on = q[:, 0], q[:, 1]
        keep = [i for i in range(len(self._chains)) if i not in gone and not (len(self._chains[i]) <= 9 and self._chains[i][0] != self._chains[i][-1] and self._corner[int(self._chains[i][0])] == self._corner[int(self._chains[i][-1])])]
        new = {i: k for k, i in enumerate(keep)}
        self._chains, self._sides = [self._chains[i] for i in keep], [self._sides[i] for i in keep]
        self._loops = [[l for l in ([(new[c], w) for c, w in l if c in new] for l in loops) if l] for loops in self._loops]

    def _classify(self):
        """Which edges are lines of contact between tangent surfaces."""
        X, G, known = self.mesh.nodes, self._geo, self._kind < 5
        pts, a, b, of = [], [], [], []
        for i, (c, s) in enumerate(zip(self._chains, self._sides)):
            if len(s) != 2 or s[0] == s[1] or not known[s[0]] or not known[s[1]]:
                continue
            k = np.unique(np.linspace(0, len(c) - 1, 5).astype(int))
            P = X[c[k]] if len(k) > 2 else np.array([X[c[0]], X[c].mean(0), X[c[-1]]])
            pts.append(P)
            a += [s[0]] * len(P)
            b += [s[1]] * len(P)
            of += [i] * len(P)
        self._touch, self._misfit = {}, []
        if not pts:
            return
        P, a, b, of = np.concatenate(pts), np.array(a), np.array(b), np.array(of)
        _, n, _ = G.distance(a, P)
        _, m, _ = G.distance(b, P)
        near = np.abs((n * m).sum(1)) > 0.8
        good = np.zeros(len(P), bool)
        if near.any():
            i = np.arange(near.sum())
            pa, pb, P0 = a[near], b[near], P[near]
            Q = G.place(P0, (i, pa), (i, pa, pb), 12)
            _, _, k, s = G.contact(pa, pb, Q)
            L = np.array([np.linalg.norm(np.ptp(X[self._chains[i]], axis=0)) for i in of[near]])
            flat = G.other * L**2 < 4 * self.tol + 1e-3 * np.abs(k) * L**2
            d, _, ga = G.distance(pa, Q)
            e, _, gb = G.distance(pb, Q)
            v = np.einsum("ni,nij,nj->n", ga, self._cov[pa], ga) + np.einsum("ni,nij,nj->n", gb, self._cov[pb], gb)
            gap = np.abs(d - s * e)
            good[near] = flat & (np.abs(k) * G.size > 1e-6) & (gap <= np.maximum(8 * np.sqrt(np.minimum(v, G.size**2)), 3 * self._fine)) & (gap <= 4 * self.tol) & (np.linalg.norm(Q - P0, axis=1) * np.abs(k) < 0.4)
        for i in np.unique(of):
            if good[of == i].all():
                self._touch[int(i)] = tuple(self._sides[i])
            elif near[of == i].all():
                self._misfit.append(tuple(self._sides[i]))
        self._samples = [(i, P[(of == i)]) for i in self._touch]

    def without_misfits(self):
        """The same faces without those that only imitate a free surface.

        With noise, parts of a free surface, such as a blend between a cylinder and an inclined plane, lie on tori and cylinders within the tolerance. These show themselves: the normals of
        two neighbours agree along their edge, but the surfaces do not touch there. The one with fewer points of such a pair becomes free triangles. If there is no such pair but there are
        free triangles, the smallest curved face that goes on smoothly into them is given up, unless it is large compared with them.

        Returns
        -------
        Recognition or None
            None if there is no such face, or if a quarter of the triangles would become free.
        """
        drop = np.zeros(len(self._kind), bool)
        for a, b in self._misfit:
            q = [k for k in (a, b) if 0 < self._kind[k] < 5]
            if q:
                drop[min(q, key=lambda k: self._stat[k, 2])] = True
        if not drop.any() and (self._kind == 5).any():      # what is left of them: the smallest smooth neighbour of the free triangles
            q = _Sides(self.mesh, self._angle).share(self.region, True, self._kind == 5, len(drop))
            few = np.bincount(self.region, minlength=len(drop)) < 0.25 * (self._kind == 5).sum()
            q = np.nonzero((self._kind > 0) & (self._kind < 5) & (q > 0.1) & few)[0]
            if len(q):
                drop[q[self._stat[q, 2].argmin()]] = True
        if not drop.any() or self._patch or drop[self.region].mean() > 0.25:        # nothing gained if much of the mesh stays triangles
            return None
        q = _set_free(self.mesh, dict(kind=self._kind, surface=self._raw[0], stat=self._stat, cov=self._cov, region=self.region, sigma=self._sigma), drop)
        return Recognition(self.mesh, q["region"], q["kind"], q["surface"], q["stat"], q["cov"], self.tol, self._fine, self._angle, q["sigma"])

    def _corner_pairs(self):
        q = [(self._corner[int(self._chains[i][k])], *s) for i, s in self._touch.items() for k in (0, -1)]
        q = np.array(sorted(set(q)), int).reshape(-1, 3)
        return q[:, 0], q[:, 1], q[:, 2]

    # -- conditions
    def _agree(self):
        """Smallest changes of the surfaces, weighted with their accuracy, that make tangent neighbours tangent and let all surfaces of a corner meet there."""
        G, size = self._geo, self.mesh.size
        S0, C = G.S.copy(), self._cov.copy()
        big = ~(np.abs(C).max((1, 2)) < size**2)
        C[big] = np.eye(7) * (0.1 * size)**2
        D = np.zeros((len(S0), 7))
        P = np.concatenate([p for _, p in self._samples]) if self._touch else np.zeros((0, 3))
        pa = np.array([self._touch[i][0] for i, p in self._samples for _ in p], int) if self._touch else np.zeros(0, int)
        pb = np.array([self._touch[i][1] for i, p in self._samples for _ in p], int) if self._touch else np.zeros(0, int)
        vp, vs = self._on
        count = np.bincount(vp, minlength=len(self._ends))
        many = np.nonzero(count > 3)[0]                     # corners where the surfaces need not meet by themselves
        pairs, E, self.conditions = self._corner_pairs(), self._ends, 0
        # Where axes have to be parallel, the gap depends on the angle between them only to second order, so this is a condition of its own
        extra, tube = [], set()
        for a, b in sorted(set(self._touch.values())):
            f, gap = _relation(self._kind, G.S, int(a), int(b))
            if f is not None:
                extra.append((a, b, f))
            if not gap:
                tube.add((a, b))
        use = np.array([(a, b) not in tube for a, b in zip(pa.tolist(), pb.tolist())], bool)
        P, pa, pb = P[use], pa[use], pb[use]
        near = {}
        for v, a, b in zip(*(q.tolist() for q in pairs)):
            near.setdefault(v, []).append((a, b))
        order = np.argsort(vp, kind="stable")
        start = np.r_[0, np.cumsum(count)]
        corners = []                                        # one of each group of tangent surfaces
        for v in many:
            q = order[start[v]:start[v + 1]]
            up = {r: r for r in vs[q].tolist()}
            for a, b in near.get(v, []):
                a, b = up[a], up[b]
                up = {r: a if x == b else x for r, x in up.items()}
            q = np.array([k for k in q if up[int(vs[k])] == int(vs[k])])
            if len(q) > 1:
                corners.append(q)
        i = np.arange(len(P))
        for turn in range(24):
            P = G.place(P, (i, pa), (i, pa, pb)) if len(P) else P
            _, _, _, s = G.contact(pa, pb, P) if len(P) else (0, 0, 0, np.zeros(0))
            d, _, ga = G.distance(pa, P)
            e, _, gb = G.distance(pb, P)
            rows, regs, G7, g = [i, i], [pa, pb], [ga, -s[:, None] * gb], [d - s * e]
            n = len(P)
            for a, b, f in extra:
                v, Ja, Jb = _slopes(f, G.S[a], G.S[b], size)
                for k in range(len(v)):
                    rows.append(np.array([n, n]))
                    regs.append(np.array([a, b]))
                    G7.append(np.array([Ja[k], Jb[k]]))
                    g.append([v[k]])
                    n += 1
            if corners:
                E = G.place(E, self._on, pairs)
                d, N, dg = G.distance(vs, E[vp])
                for q in corners:
                    U, w, _ = np.linalg.svd(N[q])
                    for l in U[:, int((w > 5e-3).sum()):].T:
                        rows.append(np.full(len(q), n))
                        regs.append(vs[q])
                        G7.append(l[:, None] * dg[q])
                        g.append([l @ d[q]])
                        n += 1
            g = np.concatenate(g)
            self.conditions = n
            if not n:
                break
            if turn and np.abs(g).max() < 3e-14 * size:
                break
            row, reg, J = np.concatenate(rows), np.concatenate(regs), np.concatenate(G7)
            CJ = np.einsum("nij,nj->ni", C[reg], J)
            rhs = np.bincount(row, (J * D[reg]).sum(1), n) - g
            D = np.zeros_like(D)
            np.add.at(D, reg, CJ * _spd(row, reg, J, CJ, rhs, n, len(S0), max(1e-10, 1e-2 * 0.1**turn))[row, None])      # conditions that repeat each other agree only at the solution
            if not np.abs(D).max() < size:                  # noise: conditions that contradict each other
                D[:], G.S, E = 0, S0.copy(), self._ends
                self.messages.append("the conditions between neighbouring surfaces contradict each other: the surfaces were left as they were fitted")
                break
            G.S = _moved(S0, D)
        if self.conditions and np.abs(g).max() > 1e-10 * size:
            self.messages.append(f"the conditions between neighbouring surfaces are met only to {np.abs(g).max():.1e}")
        known = self._kind < 5
        self.shift = float(np.abs(np.c_[D[known, :3], D[known, 5:6], D[known, 3:5] * np.sqrt(self._stat[known, 4])[:, None]]).max()) if known.any() else 0.0

    # -- description
    def _describe(self):
        self.faces, K, st = [], self._kind, self._stat
        area = np.bincount(np.repeat(self.region, 1), minlength=len(K))
        order = np.argsort(self.region, kind="stable")
        start = np.r_[0, np.cumsum(area)]
        g, T, X = self.mesh.group, self.mesh.triangles, self.mesh.nodes
        divided = self._divided()
        for r, (k, s) in enumerate(zip(K, self._geo.S)):
            sd = np.sqrt(np.minimum(np.diag(self._cov[r]), self.mesh.size**2))
            t = order[start[r]:start[r + 1]]
            q = np.bincount(g[t]) if len(self.mesh.groups) > 1 else [1]
            rms, mx, n, facets, ar, bulge, turn, smooth, slow = st[r]
            doubts = []
            if 0 < k < 5:
                if n < (5, 6, 4, 7)[k - 1] + 3 or facets < 4:
                    doubts.append(f"only {int(facets)} facets with {int(n)} points")
                if turn > 0.51 and k < 3:
                    doubts.append(f"neighbouring facets make angles of up to {np.degrees(turn):.0f} degrees: it could be a prism")
                if smooth > 0 and slow > 0.6 * smooth:
                    doubts.append("the surface around it departs from it only slowly: it could be part of a free surface")
                if k == 2 and smooth > 0:
                    h = (X[T[t]].reshape(-1, 3) - s[:3]) @ s[9:12]
                    if np.minimum(h - h.min(), h.max() - h).max() < 1e-3 * np.ptp(h):
                        doubts.append("one band of facets between smooth neighbours: a torus or a sphere can have the same points")
                if sd[5] > 0.01 * s[12]:
                    doubts.append("the radius is known to more than 1 % only")
            free = n - (3, 5, 6, 4, 7, 0)[k]
            if self._sigma > 0 and k < 5 and free > 0 and rms**2 * n / free > self._sigma**2 * (1 + 5 * np.sqrt(2 / free)):
                doubts.append(f"its points are {rms * np.sqrt(n / free) / self._sigma:.2g} times as far from it as the noise explains: it may hide another narrow face")
                self.messages.append(f"region {r}: {doubts[-1]}")
            if r in divided:
                doubts.append(f"noise may have divided one face into this one and region {divided[r]}")
                if divided[r] > r:
                    self.messages.append(f"noise may have divided one face into the regions {r} and {divided[r]}")
            self.faces.append(Found(kind=KINDS[k], origin=s[:3], axis=s[9:12] * (s[14] if k in (0, 5) else 1), radius=s[12] if 0 < k < 5 else None, radius_error=sd[5] if 0 < k < 5 else None, second=s[13] if k in (2, 4) else None,
                                    second_error=sd[6] if k in (2, 4) else None, position_error=float(sd[2] if k in (0, 5) else sd[:3].max()), deviation=mx, bulge=bulge, points=int(n), facets=int(facets), area=ar,
                                    tags=list(self.mesh.groups[int(np.argmax(q))]), doubts=doubts, name=f"region {r}" if k < 5 or r in self._patch else ""))
        n = sum(not f.sure for f in self.faces)
        if n:
            self.messages.append(f"{n} faces are not certain; see doubts of the faces")
        free = (K == 5) & ~np.isin(np.arange(len(K)), list(self._patch))
        n = int(free.sum())
        if n:
            self.messages.append(f"{n} triangles ({100 * st[free, 4].sum() / st[:, 4].sum():.3g} % of the area) lie on no plane, cylinder, cone, sphere or torus")

    def _divided(self):
        """Pairs of regions on one surface, connected by triangles of other regions that lie on it too: {region: other}. Between the two sides of a groove or rib there are none."""
        q, X, T, G = {}, self.mesh.nodes, self.mesh.triangles, self._geo
        known = np.nonzero((self._kind < 5) & (self._stat[:, 2] >= 8))[0]
        if not self._sigma or len(known) < 2:
            return q
        P = [np.unique(T[self.region == r]) for r in known]
        some = np.concatenate([p[np.linspace(0, len(p) - 1, 8).astype(int)] for p in P])
        on = np.zeros((len(self._kind),) * 2, bool)         # points of the second one on the surface of the first one, with the same side out
        for a in known:
            d, n, _ = G.distance(np.full(len(some), a), X[some])
            _, m, _ = G.distance(np.repeat(known, 8), X[some])
            on[a, known] = ((np.abs(d) < self.tol) & ((n * m).sum(1) * G.S[a, 14] * np.repeat(G.S[known, 14], 8) > 0.9)).reshape(-1, 8).all(1) & (self._kind[known] == self._kind[a])
        pairs = np.argwhere(np.triu(on & on.T, 1))
        sides = _Sides(self.mesh, self._angle) if len(pairs) else None
        for a in np.unique(pairs[:, 0]).tolist():
            d, n, _ = G.distance(np.full(len(X), a), X)
            there = (np.abs(d)[T] < self.tol).all(1) & ((n[T].mean(1) * sides.normal).sum(1) * G.S[a, 14] > 0.8)
            k = there[sides.a] & there[sides.b]
            part = _parts(len(T), sides.a[k], sides.b[k])
            mine = np.unique(part[there & (self.region == a)])
            for b in pairs[pairs[:, 0] == a, 1].tolist():
                if a not in q and np.isin(part[there & (self.region == b)], mine).any():
                    q[a], q[b] = b, a
        return q

    def counts(self):
        """Numbers of faces of each kind.

        Returns
        -------
        dict
            ``{kind: number}``; kinds that do not occur are left out.
        """
        names = [f.kind for f in self.faces]
        return {k: n for k in (*KINDS, "spline") if (n := names.count(k))}

    def __repr__(self):
        return f"<Recognition: {', '.join(f'{n} {k}' for k, n in self.counts().items())}; {sum(not f.sure for f in self.faces)} not certain>"

    # -- shape
    def _common_frames(self):
        """Turns the x axes of neighbours with the same axis into one direction.

        The separate fits leave them some 1e-6 radians apart. The import cuts closed faces at the same angle of each frame, which would divide a common ring twice, at places closer than any
        tolerance should have to tell apart.
        """
        S, up = self._geo.S, list(range(len(self._kind)))

        def top(i):
            while up[i] != i:
                i = up[i]
            return i
        for s in self._sides:
            if len(s) == 2 and all(self._kind[r] in (1, 2, 4) for r in s) and abs(S[s[0], 9:12] @ S[s[1], 9:12]) > 0.999:
                a, b = sorted((top(int(s[0])), top(int(s[1]))))
                up[b] = a
        for i in range(len(up)):
            if top(i) != i:
                x, z = S[top(i), 3:6], S[i, 9:12]
                x = x - z * (x @ z)
                S[i, 3:6] = x = x / np.linalg.norm(x)
                S[i, 6:9] = np.cross(z, x)

    def brep(self):
        """Faces with the recognised surfaces, bounded by their intersections.

        Returns
        -------
        structcad.step_in.Brep
            Data for the import into the kernel.

        Raises
        ------
        ValueError
            If the surfaces around a corner do not meet there.

        Notes
        -----
        A corner is the common point of the surfaces around it. An edge between surfaces that cross is their intersection; one between tangent surfaces is their line of
        contact, where the normals agree, which is a line or a circle for these kinds of surfaces. Free triangles keep their points,
        except those on a recognised surface, which are moved onto it.
        """
        B, G, X, size = Brep(), self._geo, self.mesh.nodes, self.mesh.size
        known = self._kind < 5
        pairs = v, a, b = self._corner_pairs()
        self._common_frames()
        V = G.place(self._ends, self._on, pairs) if len(self._ends) else self._ends
        far, reach = np.linalg.norm(V - self._ends, axis=1), np.full(len(V), max(50 * self.tol, 1e-4 * size))
        if len(v):                                          # beside a line of contact the gap grows only with the square of the distance
            np.maximum.at(reach, v, np.minimum(np.sqrt(16 * self.tol / np.maximum(np.abs(G.contact(a, b, V[v])[2]), 1e-300)), 0.05 * size))
        lost = ~(far <= reach)                              # surfaces that meet elsewhere
        for i in np.nonzero(lost & (far < 0.05 * size))[0]:     # unless they stay together all the way: where a cylinder goes on as a torus the gap can grow even more slowly
            on = self._on[1][self._on[0] == i]
            if len(on) > 1:
                P = self._ends[i] + np.linspace(0, 1, 9)[:, None] * (V[i] - self._ends[i])
                P = G.place(P, (np.arange(9), np.full(9, on[0])), (np.zeros(0, int),) * 3)
                lost[i] = np.abs(G.distance(np.tile(on, 9), np.repeat(P, len(on), axis=0))[0]).max() > 2 * self.tol
        if lost.any():
            i = int(np.where(lost, far, 0).argmax())
            raise ValueError(f"the surfaces around the corner at ({', '.join(f'{x:.5g}' for x in self._ends[i])}) meet {far[i]:.2g} away from it")
        self._corners = V
        n, curves = self._patches(V) if self._patch else (0, {})
        B.verts = V.tolist()
        S = G.S.copy()
        free = np.array([r for r in np.nonzero(~known)[0] if r not in self._patch], int)
        if len(free):                                       # planes through the corners, which may have moved
            i = np.full(len(X), -1)
            i[list(self._corner)] = np.arange(len(V))
            first = np.zeros(len(known), int)
            first[self.region] = np.arange(len(self.region))
            P = V[i[self.mesh.triangles[first[free]]]]
            x = P[:, 1] - P[:, 0]
            z = np.cross(x, P[:, 2] - P[:, 0])
            l = np.linalg.norm(z, axis=1)
            if (l < 1e-9 * size * np.linalg.norm(x, axis=1)).any():
                raise ValueError(f"a free triangle at ({', '.join(f'{y:.5g}' for y in P[int(l.argmin()), 0])}) has lost its area")
            x, z = x / np.linalg.norm(x, axis=1)[:, None], z / l[:, None]
            S[free, :3], S[free, 3:6], S[free, 6:9], S[free, 9:12], S[free, 14] = P.mean(1), x, np.cross(z, x), z, 1
            G.S = S
        for r, (k, s) in enumerate(zip(self._kind, S)):
            if r in self._patch:
                B.surf(dict(type="nurbs", pu=3, pv=3, nu=n, nv=n, ku=self._patch[r][3].tolist(), kv=self._patch[r][4].tolist(), cp=self._patch[r][0].reshape(-1, 3).tolist(), w=[]))
                continue
            name = ("plane", "cone", "cone", "sphere", "torus", "plane")[k]
            B.surf(simple_surface(name, s[:3], s[3:6], s[6:9], s[9:12], s[12] if 0 < k < 5 else 0.0, np.tan(s[13]) if k == 2 else s[13] if k == 4 else 0.0))
        num, off = [], []
        for i, (c, s) in enumerate(zip(self._chains, self._sides)):
            a, b = self._corner[int(c[0])], self._corner[int(c[-1])]
            num.append([len(B.edges)])
            two = sorted({r for r in s if known[r]})
            if i in curves:
                H = curves[i][0]
                L = np.linalg.norm(H[-1] - H[0])
                straight = L > 0 and np.linalg.norm(np.cross(H - H[0], (H[-1] - H[0]) / L), axis=1).max() < 1e-10 * size
                B.edges.append((B.curve(dict(type="line", o=B.verts[a], ex=((H[-1] - H[0]) / L).tolist()) if straight else dict(type="nurbs", p=3, k=curves[i][2].tolist(), cp=H.tolist(), w=[])), a, b, True))
                continue
            if len(c) == 2 and (len(two) < 2 and len(s) - len(two) > 0 and (not two or self._kind[two[0]] == 0) or all(self._kind[r] in (0, 5) for r in s)):
                L = np.linalg.norm(V[b] - V[a])
                if not L > 0:
                    raise ValueError(f"an edge at ({', '.join(f'{y:.5g}' for y in V[a])}) has no length")
                B.edges.append((B.curve(dict(type="line", o=B.verts[a], ex=((V[b] - V[a]) / L).tolist())), a, b, True))
                continue
            for P, i0, i1 in self._pieces(c, s, i, a, b, V, B):
                closed = i0 == i1
                q, d = _curve(P, _directions(P, closed), closed, size, 1e-9 * size)
                B.edges.append((B.curve(q), i0, i1, True))
            num[-1] = list(range(num[-1][0], len(B.edges)))
        for r, loops in enumerate(self._loops):
            L = [[(e, fw) for c, fw in l for e in (num[c] if fw else num[c][::-1])] for l in loops]
            B.faces.append((r, bool(S[r, 14] > 0), L, self.faces[r].tags + [self.faces[r].name] * bool(self.faces[r].name)))
        part, shut = np.zeros(len(self._kind), int), np.array(self.mesh.report["closed"])
        part[self.region] = self.mesh.part
        solid = np.nonzero(shut[part])[0]
        if len(solid):
            B.groups.append((True, solid.tolist()))
        for p in np.nonzero(~shut)[0]:
            B.groups.append((False, np.nonzero(part == p)[0].tolist()))
        B.tol = 1e-7 * size
        return B

    def _pieces(self, c, s, i, a, b, V, B):
        """Points of the edge along the chain c between the regions s, on their surfaces; borders are divided at corners."""
        G, known, P = self._geo, self._kind < 5, self.mesh.nodes[c].copy()
        two = sorted({r for r in s if known[r]}) + [r for r in s if not known[r]]
        P[0], P[-1] = V[a], V[b]
        if len(s) == 1:                                     # border: divided where it turns sharply
            d = np.diff(P, axis=0)
            d = d / np.maximum(np.linalg.norm(d, axis=1), 1e-300)[:, None]
            cut = [0, *(np.nonzero((d[1:] * d[:-1]).sum(1) < np.cos(0.6))[0] + 1).tolist(), len(P) - 1]
            if len(P) > 2:
                k = np.arange(1, len(P) - 1)
                if known[s[0]]:
                    P[k] = G.place(P[k], (np.arange(len(k)), np.full(len(k), s[0])), (np.zeros(0, int),) * 3)
            ids = [a, *(len(B.verts) + j for j in range(len(cut) - 2)), b]
            B.verts += [P[k].tolist() for k in cut[1:-1]]
            return [(P[u:v + 1], ids[j], ids[j + 1]) for j, (u, v) in enumerate(zip(cut, cut[1:]))]
        touch = i in self._touch
        for step in range(4):
            if step or len(P) == 2:                         # more points, unless the edge is a line or a circle
                if step and _curve(P, _directions(P, a == b), a == b, G.size, 1e-9 * G.size)[0]["type"] != "nurbs" or len(P) > 60:
                    break
                P = np.insert(P, np.arange(1, len(P)), 0.5 * (P[1:] + P[:-1]), axis=0)
            k = np.arange(1, len(P) - 1)
            j = np.arange(len(k))
            if touch:
                P[k] = G.place(P[k], (j, np.full(len(k), two[0])), (j, np.full(len(k), two[0]), np.full(len(k), two[1])))
            else:
                P[k] = G.place(P[k], (np.tile(j, len(two)), np.repeat(two, len(k))), (np.zeros(0, int),) * 3)
        return [(P, a, b)]


def _basis(k, t):
    """Cubic B-splines on clamped knots k at t in 0..1: (first index, values, first derivatives), the last two of shape (points, 4)."""
    i = np.searchsorted(k[4:-4], t, side="right") + 3
    N, low = np.ones((len(t), 1)), None
    for p in range(1, 4):
        lo, hi = np.stack([k[i - p + 1 + j] for j in range(p)], 1), np.stack([k[i + 1 + j] for j in range(p)], 1)
        low = w = N / (hi - lo)
        N = np.c_[w * (hi - t[:, None]), np.zeros(len(t))] + np.c_[np.zeros(len(t)), w * (t[:, None] - lo)]
    return i - 3, N, 3 * (np.c_[np.zeros(len(t)), low] - np.c_[low, np.zeros(len(t))])


def _bending(k):
    """Integral of the squared second derivative of a cubic spline as a quadratic form of its control points."""
    def diff(p, k):                                         # control points of the derivative of a spline of degree p
        m = len(k) - p - 1
        return p / (k[p + 1:p + m] - k[1:m])[:, None] * (np.eye(m)[1:] - np.eye(m)[:-1])
    D, h = diff(2, k[1:-1]) @ diff(3, k), np.diff(k[3:-3])  # the second derivative is linear between the knots
    M = np.zeros((len(D), len(D)))
    for i in range(len(h)):
        M[i:i + 2, i:i + 2] += h[i] / 6 * np.array([[2, 1], [1, 2]])
    return D.T @ M @ D


def _gram(k):
    """Integral of the products of the cubic B-splines."""
    g, w = np.polynomial.legendre.leggauss(4)
    h = np.diff(k[3:-3])
    t, w = (k[3:-4, None] + 0.5 * h[:, None] * (g + 1)).ravel(), (0.5 * h[:, None] * w).ravel()
    A = _matrix(k, t)
    return A.T * w @ A


def _matrix(k, t):
    i, N, _ = _basis(k, t)
    A = np.zeros((len(t), len(k) - 4))
    np.put_along_axis(A, i[:, None] + np.arange(4), N, 1)
    return A


def _chords(P):
    """Parameters of the points of a polygon by length, and by length and turning: a sharp nose gets its share."""
    h = np.linalg.norm(np.diff(P, axis=0), axis=1)
    e = np.diff(P, axis=0) / h[:, None]
    a = np.r_[0, np.arccos(np.clip((e[1:] * e[:-1]).sum(1), -1, 1)), 0]
    s, q = np.r_[0, np.cumsum(h / h.sum())], np.r_[0, np.cumsum(h / h.sum() + 0.5 * (a[1:] + a[:-1]) / np.pi)]
    return s / s[-1], q / q[-1]


def _spline_curve(P, k):
    """Control points on the knots k of the cubic spline near the points P with the ends kept, and the parameters."""
    s, n, bend = _chords(P)[0], len(k) - 4, _bending(k)[1:-1, 1:-1]
    C = P[0] + (P[-1] - P[0]) * ((k[1:n + 1] + k[2:n + 2] + k[3:n + 3]) / 3)[:, None]
    for turn in range(10):
        if turn and len(P) < 3 * n:                         # few points: the curve reaches them, and moving them along it would only bend it
            break
        if turn:                                            # each point goes to its foot on the curve
            i, N, dN = _basis(k, s)
            i = i[:, None] + np.arange(4)
            r, d = P - np.einsum("pi,pij->pj", N, C[i]), np.einsum("pi,pij->pj", dN, C[i])
            s = np.r_[0, np.clip(s + np.clip((r * d).sum(1) / np.maximum((d * d).sum(1), 1e-300), -0.05, 0.05), 0, 1)[1:-1], 1]
        A = _matrix(k, s)
        G = np.linalg.solve(A[:, 1:-1].T @ A[:, 1:-1] / len(P) + 1e-9 * bend / np.trace(bend) * n**4, A[:, 1:-1].T / len(P))
        for _ in range(40):                                 # corrections with the same weight take the influence of the bending energy away where there are points
            C[1:-1] += G @ (P - A @ C)
    return C, s


def _harmonic(T, nv, known, value):
    """Functions on the points of a triangulated disk: the average of the neighbours inside, given on the border."""
    a = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    a = np.unique(np.sort(a, axis=1), axis=0)
    i, j = np.r_[a[:, 0], a[:, 1]], np.r_[a[:, 1], a[:, 0]]
    d = np.bincount(i, minlength=nv).astype(float)
    inner = ~known
    x = value.copy()

    def apply(y):
        return np.stack([d * y[:, k] - np.bincount(i, y[j, k], nv) for k in range(2)], 1) * inner[:, None]
    r = -apply(x)
    z = r / d[:, None]
    p, rz = z.copy(), (r * z).sum(0)
    stop = 1e-16 * np.maximum(rz, 1e-300)
    for _ in range(4 * nv):
        if (rz <= stop).all():
            break
        q = apply(p)
        w = rz / np.maximum((p * q).sum(0), 1e-300)
        x, r = x + w * p, r - w * q
        z = r / d[:, None]
        old, rz = rz, (r * z).sum(0)
        p = z + rz / np.maximum(old, 1e-300) * p
    return x


def _spline_surface(X, T, sides, ku, kv, tol):
    """Bicubic spline near the points of a region with four sides.

    X, T: points and triangles of the region; sides: (points of the side, control points of its curve, parameters) in the order v = 0, u = 1, v = 1, u = 0, all in
    increasing direction. Returns the control points and the largest distances of the points and of the centres of the triangles.
    """
    a, b, c, d = (q[1] for q in sides)                      # start: the Coons patch of the four curves; the fit adds the smoothest change that reaches the points
    n = len(ku) - 4
    u, v = ((k[1:n + 1] + k[2:n + 2] + k[3:n + 3]) / 3 for k in (ku, kv))
    u, v = u[:, None, None], v[None, :, None]
    C = (1 - v) * a[:, None] + v * c[:, None] + (1 - u) * d[None] + u * b[None] - ((1 - u) * (1 - v) * a[0] + u * (1 - v) * a[-1] + (1 - u) * v * c[0] + u * v * c[-1])
    uv, edge = np.zeros((len(X), 2)), np.zeros(len(X), bool)
    for k, (q, _, s) in enumerate(sides):
        edge[q] = True
        uv[q, k % 2], uv[q, 1 - k % 2] = s, (0, 1, 1, 0)[k]
    uv = _harmonic(T, len(X), edge, uv)
    size = np.linalg.norm(np.ptp(X, axis=0))
    lu, lv = (max(np.linalg.norm(np.diff(sides[k][1], axis=0), axis=1).sum(), np.linalg.norm(np.diff(sides[k + 2][1], axis=0), axis=1).sum()) for k in (0, 1))
    Bu, Bv, Gu, Gv = _bending(ku), _bending(kv), _gram(ku), _gram(kv)
    R = np.kron(Bu, Gv) * (size / lu)**4 + np.kron(Gu, Bv) * (size / lv)**4         # bending energy, for places without points
    inner = np.zeros((n, n), bool)
    inner[1:-1, 1:-1] = True
    inner = inner.ravel()
    at = np.arange(4)[:, None] * n + np.arange(4)

    def value(uv):
        i, N, dN = _basis(ku, uv[:, 0])
        j, M, dM = _basis(kv, uv[:, 1])
        ids = (i * n + j)[:, None] + at.ravel()
        W = [np.einsum("pi,pj->pij", a, b).reshape(len(uv), 16) for a, b in ((N, M), (dN, M), (N, dM))]
        return ids, W

    def foot(X, uv, free, steps):
        c = C.reshape(-1, 3)
        for _ in range(steps):
            ids, W = value(uv)
            S, U, V = (np.einsum("pi,pij->pj", w, c[ids]) for w in W)
            r = X - S
            a, b, d, e, f = (U * U).sum(1), (U * V).sum(1), (V * V).sum(1), (U * r).sum(1), (V * r).sum(1)
            z = np.maximum(a * d - b * b, 1e-12 * a * d + 1e-300)
            h = np.stack([(d * e - b * f) / z, (a * f - b * e) / z], 1)
            uv = np.where(free[:, None], np.clip(uv + np.clip(h, -0.1, 0.1), 0, 1), uv)
        ids, W = value(uv)
        return uv, np.linalg.norm(X - np.einsum("pi,pij->pj", W[0], c[ids]), axis=1)
    uv, _ = foot(X, uv, ~edge, 8)
    for _ in range(6):
        ids, W = value(uv)
        H = np.bincount((ids[:, :, None] * n * n + ids[:, None, :]).ravel(), np.einsum("pi,pj->pij", W[0], W[0]).ravel(), n**4).reshape(n * n, n * n) / len(X) + 1e-9 * R
        c = C.reshape(-1, 3)
        G = np.linalg.inv(H[np.ix_(inner, inner)])
        for _ in range(20):                                 # as for the curves
            r = X - np.einsum("pi,pij->pj", W[0], c[ids])
            if (r[~edge]**2).sum(1).max(initial=0) < (0.1 * tol)**2:
                break
            c[inner] += G @ np.stack([np.bincount(ids.ravel(), (W[0] * r[:, k:k + 1]).ravel(), n * n) for k in range(3)], 1)[inner] / len(X)
        C = c.reshape(n, n, 3)
        uv, d = foot(X, uv, ~edge, 2)
    q = X[T].mean(1)
    return C, float(d.max()), float(foot(q, uv[T].mean(1), np.ones(len(q), bool), 6)[1].max())


class _Lost(ValueError):
    """Free regions that no spline surface fits."""

    def __init__(self, regions, why):
        super().__init__(why)
        self.regions = regions


class _Sides:
    """Common sides of the triangles of a mesh: their triangles a and b, lengths, and whether the surface goes on smoothly there."""

    def __init__(self, mesh, angle):
        T, X = mesh.triangles, mesh.nodes
        N = np.cross(X[T[:, 1]] - X[T[:, 0]], X[T[:, 2]] - X[T[:, 0]])
        self.normal = N = N / np.maximum(np.linalg.norm(N, axis=1), 1e-300)[:, None]
        e = np.sort(T[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
        e = e[:, 0] * len(X) + e[:, 1]
        o = np.argsort(e, kind="stable")
        e = e[o]
        new = np.r_[True, e[1:] != e[:-1], True]
        i = np.nonzero(new)[0]
        i = i[:-1][np.diff(i) == 2]
        self.a, self.b = o[i] // 3, o[i + 1] // 3
        self.length = np.linalg.norm(X[e[i] // len(X)] - X[e[i] % len(X)], axis=1)
        self.even = (N[self.a] * N[self.b]).sum(1) > np.cos(angle)

    def share(self, region, of, among, n):
        """For each region the part of its smooth border (`of` = True) or whole border that is smooth and belongs to a region of the set `among`."""
        A, B = region[self.a], region[self.b]
        k = A != B
        A, B, L, e = A[k], B[k], self.length[k], self.even[k]
        whole = np.bincount(np.r_[A, B], np.r_[L, L] * (np.r_[e, e] if of else 1), n)
        return np.bincount(np.r_[A, B], np.r_[L * e * among[B], L * e * among[A]], n) / np.maximum(whole, 1e-300)


def _give_up(mesh, r, sides):
    """Whether a curved region is only a strip of a free surface.

    The surface around such a strip leaves it slowly on all sides, or it has few points, and next to it there are only free triangles and other strips. A blend next to a plane, a region next to such a blend and a
    region that turns by more than 70 degrees are none.
    """
    kind, st, region = r["kind"], r["stat"], r["region"]
    n = len(kind)
    strip = (kind > 0) & (kind < 5) & (st[:, 7] > 0) & ((st[:, 8] > 0.6 * st[:, 7]) | (st[:, 2] < 100))
    if not strip.any():
        return strip
    count = np.bincount(region, minlength=n)
    mean = np.stack([np.bincount(region, sides.normal[:, k], n) for k in range(3)], 1) / count[:, None]
    mean /= np.maximum(np.linalg.norm(mean, axis=1), 1e-300)[:, None]
    low = np.ones(n)
    np.minimum.at(low, region, (sides.normal * mean[region]).sum(1))
    strip &= low > np.cos(0.6)
    plane = (kind == 0) & (st[:, 2] < 20)                   # small ones among free triangles without an edge between are pieces of the free surface too
    while strip.any():
        among = strip | plane | (kind == 5)
        s, p = strip & (sides.share(region, True, among, n) >= 0.5), plane & (sides.share(region, False, among, n) > 0.5)
        if (s == strip).all() and (p == plane).all():
            break
        strip, plane = s, p
    return strip


def _set_free(mesh, r, strip):
    """The regions with those marked divided into single triangles."""
    region = r["region"].astype(np.int64)
    n, k = len(strip), strip[region]
    lab = np.where(k, n + np.arange(len(region)), region)
    ids, first, new = np.unique(lab, return_index=True, return_inverse=True)
    src, free = region[first], ids >= n
    T, X = mesh.triangles[first[free]], mesh.nodes
    q = {i: r[i][src] for i in ("kind", "surface", "stat", "cov")}
    q["kind"][free], q["stat"][free], q["surface"][free, 14], q["cov"][free] = 5, 0, 1, 1e300 * np.eye(7)
    q["stat"][free, 2:5] = np.c_[np.full(len(T), 3), np.ones(len(T)), 0.5 * np.linalg.norm(np.cross(X[T[:, 1]] - X[T[:, 0]], X[T[:, 2]] - X[T[:, 0]]), axis=1)]
    q["region"], q["sigma"] = new.ravel().astype(np.int32), r["sigma"]
    return q


def _smooth_regions(r):
    """Joins the free triangles of a recognition across smooth edges: labels of the triangles, numbers from that of the regions on for joined ones."""
    sides, reg, n = _Sides(r.mesh, r._angle), r.region, len(r._kind)
    known, plane = r._kind != 5, (r._kind == 0) & (r._stat[:, 2] < 20)      # small planes among free triangles without an edge between are pieces of the free surface
    while True:
        keep = plane & (sides.share(reg, False, ~known | plane, n) > 0.5)
        if (keep == plane).all():
            break
        plane = keep
    free = (~known | plane)[reg]
    k = sides.even & free[sides.a] & free[sides.b]
    return np.where(free, n + _parts(len(reg), sides.a[k], sides.b[k]), reg)


def _parts(n, a, b):
    """Connected parts of n things with the links a[i] - b[i]: the smallest number in the part of each."""
    lab = np.arange(n)
    while True:
        low = np.minimum(lab[a], lab[b])
        new = lab.copy()
        np.minimum.at(new, lab[a], low)
        np.minimum.at(new, lab[b], low)
        new = new[new]
        if (new == lab).all():
            return lab
        lab = new


def _spd(row, reg, J, CJ, rhs, n, nr, eps):
    """Solves G C G' y = rhs, where the entries `row` of G have the coefficients J of the region `reg`. The conditions may repeat each other."""
    dg = np.bincount(row, (J * CJ).sum(1), n)
    s = 1 / np.sqrt(np.maximum(dg, 1e-300))
    if n <= 1500:
        A = np.zeros((n, n))
        order = np.argsort(reg, kind="stable")
        cut = np.nonzero(np.diff(reg[order]))[0] + 1
        for q in np.split(order, cut):
            np.add.at(A, np.ix_(row[q], row[q]), J[q] @ CJ[q].T)
        A = A * s * s[:, None]
        A[np.diag_indices(n)] += eps
        return s * np.linalg.solve(A, s * rhs)

    def apply(y):
        z = np.zeros((nr, 7))
        np.add.at(z, reg, CJ * (s * y)[row, None])
        return s * np.bincount(row, (J * z[reg]).sum(1), n) + eps * y
    b = s * rhs                                             # conjugate gradients
    y, r = np.zeros(n), b.copy()
    p, rr = r.copy(), r @ r
    stop = 1e-26 * rr
    for _ in range(4 * n):
        if rr <= stop:
            break
        q = apply(p)
        k = rr / (p @ q)
        y, r = y + k * p, r - k * q
        rr, old = r @ r, rr
        p = r + rr / old * p
    return s * y


def recognize(mesh, tol=None, angle=0.7):
    """Find the regions of a mesh that lie on planes, cylinders, cones, spheres and tori.

    Parameters
    ----------
    mesh : Triangles
        The mesh.
    tol : float, optional
        Largest distance of a point of the mesh from its surface. By default the smallest of 1e-6 (or 8 times the rounding error, if that is larger), 1e-5,
        1e-4 and 1e-3 of the size for which a surface with many points is found, or everything is recognised.
    angle : float, default 0.7
        Largest angle between neighbouring facets of a curved surface, radians. An edge with a larger angle is sharp.

    Returns
    -------
    Recognition

    Raises
    ------
    ValueError
        If the tolerance is not positive or the angle not between 0 and 1.2.

    See Also
    --------
    structcad.api.Model.from_triangles : The method that makes a shape, with the theory.
    """
    if tol is not None and not 0 < tol < 0.1 * mesh.size:
        raise ValueError(f"the tolerance must be positive and small compared with the size of {mesh.size:g}")
    if not 0 < angle <= 1.2:
        raise ValueError("the angle must lie between 0 and 1.2 radians")
    t0 = max(1e-6 * mesh.size, 8 * mesh.resolution)
    fine = min(0.3 * t0, tol or t0)
    best, sides = None, _Sides(mesh, angle)
    for t in ([tol] if tol else [t0] + [q * mesh.size for q in (1e-5, 1e-4, 1e-3) if q * mesh.size > 2 * t0]):
        r = _core.recognise(mesh.nodes, mesh.triangles, t, fine, angle, True)
        strip = _give_up(mesh, r, sides)
        if strip.any():
            r = _set_free(mesh, r, strip)
        k, st = r["kind"], r["stat"]
        left = st[k == 5, 4].sum() / st[:, 4].sum()
        strong = ((k < 5) & (st[:, 2] >= np.where(k == 0, 10, 20)) & (st[:, 4] > 1e-3 * st[:, 4].sum())).any()
        if best is None or strong or left < 0.01:
            best = r, t
        if strong or left < 0.01:
            break
    r, t = best
    return Recognition(mesh, r["region"], r["kind"], r["surface"], r["stat"], r["cov"], t, fine, angle, r["sigma"])


def build(m, mesh, find=True, tol=None, angle=0.7, rest="triangles", rest_tol=None):
    """Make the body of a mesh in the kernel.

    Parameters
    ----------
    m : _core.Model
        Model in the kernel.
    mesh : Triangles
        The mesh.
    find : bool, default True
        Whether surfaces are recognised.
    tol : float, optional
        As for `Model.from_triangles`.
    angle : float, default 0.7
        As for `Model.from_triangles`.
    rest : {"triangles", "spline"}, default "triangles"
        As for `Model.from_triangles`.
    rest_tol : float, optional
        As for `Model.from_triangles`.

    Returns
    -------
    body : _core.Body
        Solids and sheets.
    info : dict
        ``recognition`` (None without) and ``messages``.

    Raises
    ------
    ValueError
        If an option is unknown.

    See Also
    --------
    structcad.api.Model.from_triangles : The method that calls this, with the theory.

    Notes
    -----
    If the recognised faces do not form a sound shape, the shape gets the triangles as plane faces; a message says so.
    """
    if rest not in ("triangles", "spline"):
        raise ValueError("rest must be 'triangles' or 'spline'")
    notes = list(getattr(mesh, "notes", []))
    if not find:
        return _polyhedron(m, mesh), dict(recognition=None, messages=notes + mesh.messages)
    r = recognize(mesh, tol, angle)
    if rest == "spline":
        b, r = _with_splines(m, r, rest_tol or 1e-3 * mesh.size, notes)
        if b is not None:
            return b, dict(recognition=r, messages=notes + r.messages)
    failed, q = None, r
    for _ in range(5):
        try:
            b, more = _solid(m, q)
            return b, dict(recognition=q, messages=notes + q.messages + more)
        except (ValueError, RuntimeError) as e:
            failed = failed or e
        q = q.without_misfits() if q._sigma else None
        if q is None:
            break
        q.messages.append("regions that did not fit their neighbours are part of a free surface and stay triangles")
    return _polyhedron(m, mesh), dict(recognition=r, messages=notes + r.messages + [f"the recognised surfaces do not form a sound shape ({failed}); the shape has the triangles as plane faces"])


def _with_splines(m, r, tol, notes):
    """Body with spline surfaces for the free regions: (body or None, recognition)."""
    without = set()
    while True:
        q = r.joined(tol, without)
        if q is None:
            if (r._kind == 5).any() and not without:
                notes.append("no region of the remaining triangles is smooth with four sides: they stay plane faces")
            return None, r
        try:
            b, more = _solid(m, q)
        except _Lost as e:                                  # these stay triangles, and their neighbours have to follow
            notes.append(f"{len(e.regions)} free regions stay triangles: {e}")
            without |= set(np.nonzero(np.isin(q.region, e.regions))[0].tolist())
            continue
        except (ValueError, RuntimeError) as e:
            notes.append(f"the spline surfaces do not form a sound shape ({e}): the free triangles stay plane faces")
            return None, r
        d = [q.faces[k] for k in q._patch]
        q.messages.append(f"{len(d)} spline surfaces lie near the points within {max(f.deviation for f in d):.2g} and near the centres of the triangles within {max(f.bulge for f in d):.2g}")
        return b, q


def _solid(m, r):
    """Body of the recognised faces, checked against the mesh."""
    B = r.brep()
    b, notes = _core.import_brep(m, B.curves, B.surfs, B.verts, B.edges, B.faces, B.groups, B.tol)
    for n in notes:
        if "imported as sheets" in n:
            raise ValueError(n)
    if len(r._kind) and not b.n_solids and (all(r.mesh.report["closed"]) or not b.free_faces):
        raise ValueError("they do not enclose a solid")
    V, A = r.mesh.volume, r.mesh.area
    slack = 3 * float((r._stat[:, 5] * r._stat[:, 4]).sum()) + 20 * r.tol * A + 1e-9 * abs(V)
    if b.n_solids:
        v = m.props(_core.body([b.shells(i) for i in range(b.n_solids)], [], [], []), 3)[0][0]
        if not abs(v - V) <= slack:
            raise ValueError(f"their volume is {v:.6g}, that of the mesh {V:.6g}")
    a = m.props(b, 2)[0][0] if b.free_faces else None
    if a is not None and not b.n_solids and not abs(a - A) <= 0.05 * A + 20 * r.tol * r.mesh.size:
        raise ValueError(f"their area is {a:.6g}, that of the mesh {A:.6g}")
    return b, notes


def _polyhedron(m, mesh):
    """Every triangle as a plane face."""
    n = len(mesh.triangles)
    k = np.full(n, 5, np.int32)
    S = np.zeros((n, 15))
    r = Recognition.__new__(Recognition)
    r._patch, r._angle = {}, 0.7
    r.mesh, r.region, r.tol, r._fine, r._kind = mesh, np.arange(n, dtype=np.int32), mesh.tol, mesh.tol, k
    r._geo, r._touch, r.faces = _Geometry(S, k, mesh.size), {}, [Found(tags=mesh.groups[g], name="") for g in mesh.group.tolist()]
    r._outline()
    B = r.brep()
    return _core.import_brep(m, B.curves, B.surfs, B.verts, B.edges, B.faces, B.groups, B.tol)[0]
