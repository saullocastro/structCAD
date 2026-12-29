"""Finite element meshes whose nodes are differentiable functions of the design parameters.

:func:`mesh_shape`, usually called as :meth:`structcad.api.Shape.mesh`, makes a :class:`FEMesh`. The mesh is made once.
For other parameter values its nodes are moved with the same connectivity (:meth:`FEMesh.morph`), and the derivatives of
this motion are available as a matrix (:meth:`FEMesh.jacobian`) or as an adjoint product (:meth:`FEMesh.vjp`).
"""
import functools
import operator
import os
import sys
import warnings
import weakref
import numpy as np
from . import _core
from .arguments import plain, value, warn as _warn

_PER = {"line2": 2, "line3": 3, "tri3": 3, "tri6": 6, "quad4": 4, "quad8": 8, "quad9": 9, "tet4": 4, "tet10": 10,
        "hex8": 8, "hex20": 20, "wedge6": 6, "wedge15": 15, "pyramid5": 5, "pyramid13": 13}


def _on(shape, kind, k):
    """Number of a face, edge or vertex of the shape; other entities are refused."""
    if isinstance(k, kind) and k.model is not shape.model:
        raise ValueError(f"{k!r} belongs to another model")
    i = k.index if isinstance(k, kind) else operator.index(k)
    if i not in shape._numbers()[("Face", "Edge", "Vertex").index(kind.__name__)]:
        raise ValueError(f"the shape has no {kind.__name__.lower()} {i}")
    return i


def _parts(shape, k):
    """Faces or edges named by an entity, a tag or a list of these."""
    from .api import Edge, Face
    if isinstance(k, str):
        r = shape.faces_with(k) or shape.edges_with(k)
        if not r:
            raise KeyError(f"no face or edge has the tag {k!r}")
        return r
    if isinstance(k, (Face, Edge)):
        _on(shape, type(k), k)
        return [k]
    if not isinstance(k, (list, tuple)):
        raise TypeError(f"periodic: a Face, an Edge, a tag or a list of them is needed, not {k!r}")
    r = list(dict.fromkeys(e for q in k for e in _parts(shape, q)))
    if not r or len({type(e) for e in r}) > 1:
        raise ValueError("periodic: give faces or edges, at least one and not both kinds together")
    return r


def _motion(q):
    """Rotation matrix and translation of a vector, or of (angle, axis) or (angle, axis, origin)."""
    from .arguments import direction, point, value
    if len(q) in (2, 3) and hasattr(q[1], "__len__"):
        a, axis, p = float(value(q[0], "periodic: angle")), q[1], q[2] if len(q) == 3 else (0, 0, 0)
        direction(axis, "periodic: axis")
        n, p = np.array([float(x) for x in axis]), np.array(point(p, "periodic: origin"), float)
        x, y, z = n / np.linalg.norm(n)
        K = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        R = np.eye(3) + np.sin(a) * K + (1 - np.cos(a)) * K @ K
        return R, p - R @ p
    return np.eye(3), np.array(point(q, "periodic: translation"), float)


def _twin(shape, o, q):
    """Pair the faces or edges of one entry of `periodic` by their centres and sizes."""
    if isinstance(q, str) or not hasattr(q, "__len__") or len(q) not in (2, 3):
        raise ValueError(f"periodic: (first, second) or (first, second, motion) is needed, not {q!r}")
    A, B = _parts(shape, q[0]), _parts(shape, q[1])
    if type(A[0]) is not type(B[0]) or len(A) != len(B):
        raise ValueError(f"periodic: the two sides must have the same number of faces or edges, not {len(A)} {type(A[0]).__name__.lower()}s and {len(B)} {type(B[0]).__name__.lower()}s")
    dim = 2 if hasattr(A[0], "area") else 1
    size = lambda e: e.area if dim == 2 else e.length
    centre = lambda e: np.array(shape.model._m.measured(_core.Body.of([e.index], [], []) if dim == 2 else _core.Body.of([], [e.index], []), dim)[1:4])
    a, b, wa, wb = [centre(e) for e in A], [centre(e) for e in B], [size(e) for e in A], [size(e) for e in B]
    R, t = _motion(q[2]) if len(q) == 3 and q[2] is not None else (np.eye(3), np.average(b, 0, wb) - np.average(a, 0, wa))
    tol, left, pairs = 1e-6 * float(np.linalg.norm(np.subtract(*shape.bbox))), list(range(len(B))), []
    for e, x, w in zip(A, a, wa):
        y = R @ x + t
        k = min(left, key=lambda i: np.linalg.norm(b[i] - y))
        if np.linalg.norm(b[k] - y) > tol or abs(wb[k] - w) > 1e-6 * w:
            raise ValueError(f"periodic: no {'face' if dim == 2 else 'edge'} of the second side is equal to the {'face' if dim == 2 else 'edge'} {e.index}, moved to (%.6g, %.6g, %.6g)" % tuple(y))
        left.remove(k)
        pairs.append((e.index, B[k].index))
    o.twin(*((pairs, []) if dim == 2 else ([], pairs)), [*R.ravel(), *t])


def _field(shape, field, o):
    """The sizes of `field` on a grid, for the mesher."""
    if callable(field):
        lo, hi = (np.array(x, float) for x in shape.bbox)
        n = np.full(3, 21)
        for _ in range(3):
            axes = [np.linspace(a, b if b > a else a + 1e-9 * o.size, k) for a, b, k in zip(lo, hi, n)]
            P = np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, 3)
            v = np.asarray(field(P), float)
            if v.shape != (len(P),):
                raise ValueError(f"field must return {len(P)} sizes for {len(P)} points, not an array of the shape {v.shape}")
            if not (v > 0).all():
                raise ValueError("field must be positive: it is %g at (%.6g, %.6g, %.6g)" % (v[~(v > 0)][0], *P[~(v > 0)][0]))
            want = np.clip(np.ceil(2 * (hi - lo) / v.min()).astype(int) + 1, 2, 101)
            if (want <= n).all():
                break
            n = np.maximum(want, n)
        step = np.array([x[1] - x[0] for x in axes])
        if step.max() > 1.01 * v.min():
            _warn(f"field: the grid of sizes has steps up to {step.max():.3g}, larger than the smallest size {v.min():.3g}: give a finer grid as (origin, step, values) if the size changes within a step")
        v = v.reshape(n)
    else:
        lo, step, v = field
        v = np.asarray(v, float)
        lo, step = np.broadcast_to(np.asarray(lo, float), 3), np.broadcast_to(np.asarray(step, float), 3)
        if v.ndim != 3 or min(v.shape) < 2 or not (step > 0).all() or not (v > 0).all():
            raise ValueError("field must be (origin, step, values) with positive steps and an array (nx, ny, nz) of positive sizes, at least two in each direction")
    o.set_field(list(lo), list(step), list(v.shape), v.ravel().tolist())


def _layers(q):
    """Heights, or fractions with the sum 1, of an entry of `layers`."""
    if hasattr(q, "__index__"):
        q = (q, 1.0)
    if isinstance(q, tuple) and len(q) == 2 and hasattr(q[0], "__index__"):
        n, r = operator.index(q[0]), float(value(q[1], "layers: ratio"))
        if n < 1 or not 0 < r < float("inf"):
            raise ValueError(f"layers: at least one layer and a positive ratio are needed, not {q!r}")
        h = r ** (np.arange(n) / max(1, n - 1))
        return (h / h.sum()).tolist()
    h = [float(value(x, "layers: height")) for x in q]
    if not h or not all(0 < x < float("inf") for x in h):
        raise ValueError(f"layers: positive heights are needed, not {q!r}")
    return h


def swept_parts(shape, cuts=None):
    """Divide solids into parts that can be swept, for hexahedra.

    See :doc:`/guide/08_special_meshes`.

    Parameters
    ----------
    shape : Shape
        One or several solids.
    cuts : list, optional
        Where to cut: planes ``(point, normal)`` with numbers or expressions, plane or cylindrical faces, which stand for the whole plane or cylinder, or solids, whose
        surfaces cut. By default the cuts are searched for.

    Returns
    -------
    Shape
        The parts, with common faces and the tags of the shape. Mesh it with ``element="hex"``.

    Raises
    ------
    ValueError
        If no cuts are found, with the solids that are left and the reasons, or if a cut meets nothing.
    TypeError
        If a cut is something else.

    Warns
    -----
    UserWarning
        If parts cannot be swept after the given ``cuts``.

    See Also
    --------
    structcad.api.Shape.mesh

    Notes
    -----
    Faces that continue each other are joined first (:meth:`structcad.api.Shape.unify`). Then the whole planes and cylinders of the faces are tried, and
    the one is taken that leaves the fewest faces on solids that cannot be swept, until there are none; at most three cuts one after the other may bring no gain. This finds the usual cuts of plates with bosses and pads, flanges on tubes, tees and brackets. Where they
    do not help, the planes across a swept bar or tube are tried in which the pieces of its path meet. A solid that clearly is a bent bar or tube, with all its corners in
    such planes or on its ends, is divided there at once. Where the seams of two pieces of it are at different angles, each piece gets a line along its side from the seam of the other.
    A sheet with a thickness whose ends consist of several faces, as a deformed tube, is divided between the edges of its inner and its outer faces.
    It does not find other curved cuts, as for a tube that ends on another tube: give these as solids. A cut follows its face when the parameters change.

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.mesh import swept_parts
    >>> m = sc.Model(t=0.2)
    >>> s = m.box(2, 2, m["t"]) + m.cylinder(0.5, 1, origin=(1, 1, 0))
    >>> p = swept_parts(s)
    >>> print(len(p.solids), list(p.mesh(0.2, element="hex").cells))
    2 ['hex8']
    """
    from .api import Face, Shape
    m, size = shape.model, 3 * float(np.linalg.norm(np.subtract(*shape.bbox)))
    if not len(shape.solids):
        raise ValueError("swept_parts: a solid is needed")

    def cut(s, tool, what):
        try:
            a, b = s & tool, s - tool
        except (RuntimeError, ValueError) as e:
            raise ValueError(f"swept_parts: the cut {what} failed: {e}") from None
        if not len(a.solids) or not len(b.solids):
            raise ValueError(f"swept_parts: the cut {what} does not divide the shape")
        return m._new("_halves", s, a, b)

    def behind(s, f):
        F = [g.index for g in s.faces]
        return m._new("_behind", s, F.index(f.index), len(F), size)

    def stations(s, ids):
        """Groups (edges, normal, point) in one plane across the solids, where two pieces of a swept bar or tube continue each other smoothly."""
        out, solids, number = [], s.solids, {e.index: i for i, e in enumerate(s.edges)}
        for i in ids:
            planes = []
            for e in solids[i].edges:
                if not e.smooth or len(e.faces) != 2:
                    continue
                x, t = np.array(e.midpoint), np.array(e.tangent)
                f = next((f for f in e.faces if f.type == "plane"), None)
                if e.type == "line" and f is None:                       # the seams of a round bar run along it
                    continue
                P = np.array([e.point_at(q) for q in (0.0, 0.37, 1.0)])
                if e.type == "line":
                    n = np.cross(t, f.normal)
                else:
                    n = np.cross(P[1] - P[0], P[2] - P[0])
                    if np.linalg.norm(n) < 1e-9 * np.linalg.norm(P[2] - P[0])**2:
                        continue
                n = n / np.linalg.norm(n)
                if np.abs((P - x) @ n).max() > 1e-7 * size:
                    continue
                for g in planes:
                    if abs(abs(g[0] @ n) - 1) < 1e-9 and abs((x - g[1]) @ n) < 1e-7 * size:
                        g[2].append(number[e.index])
                        g[3].append(P)
                        break
                else:
                    planes.append((n, x, [number[e.index]], [P]))
            for n, x, k, P in planes:                                       # one straight edge gives no plane
                P = np.vstack(P)
                if np.linalg.matrix_rank(P - P[0], tol=1e-6 * size) == 2:
                    out.append((k, n, x))
        return out

    def straight_through(s, at):
        """Those of the planes that are square to the path: the surfaces and the other edges leave them at right angles. The seams along a bend can lie in one plane as well."""
        if not at:
            return []
        E, out, one = [(e, *(np.array(e.point_at(q)) for q in (0.0, 1e-3, 0.999, 1.0))) for e in s.edges], [], []
        for k, n, x in at:                                                  # solids beside each other have edges in the same plane
            q = next((q for q in one if abs(abs(q[1] @ n) - 1) < 1e-9 and abs((x - q[2]) @ n) < 1e-7 * size), None)
            if q:
                q[0].extend(i for i in k if i not in q[0])
            else:
                one.append((list(k), n, x))
        for k, n, x in one:
            own, F = set(k), [f for i in k for f in E[i][0].faces]
            X = np.array([p for i in k for p in (E[i][1], E[i][4])])
            ways = [q - p for i, (_, a, b, c, d) in enumerate(E) if i not in own for p, q in ((a, b), (d, c)) if (np.linalg.norm(X - p, axis=1) < 1e-7 * size).any()]
            if all(np.linalg.norm(np.cross(w, n)) < 1e-2 * np.linalg.norm(w) for w in ways) and not any(f.type == "plane" and abs(np.dot(f.normal, n)) > 1e-6 for f in F):
                out.append((k, n, x))
        return out

    def bent(s, ids, at):
        """Are the solids bars or tubes along a path? Every corner is in a plane where two pieces meet, or on a flat end."""
        if not at:
            return False
        solids, planes = s.solids, [(n, x) for _, n, x in at]
        for i in ids:
            X = np.array([p for e in solids[i].edges for p in (e.point_at(0.0), e.point_at(1.0))])
            on = [np.abs((X - x) @ n) < 1e-7 * size for n, x in planes]
            for f in solids[i].faces if on else ():
                if f.type == "plane":
                    there = np.abs((X - np.array(f.centroid)) @ np.array(f.normal)) < 1e-7 * size
                    if not any((there & q).any() for q in on[:len(planes)]):          # the flat sides have corners where the pieces meet, the ends have none
                        on.append(there)
            if not on or not np.any(on, axis=0).all():
                return False
        return True

    def lines(s, ids):
        """Lines still to be drawn along the sides of the solids: a side with four corners has a point of a neighbour between two of them, as where the seams of two pieces are at
        different angles. Each entry: edge and its end at the point, edge along the piece and its end on the same side."""
        out, solids, number, seen = [], s.solids, {e.index: i for i, e in enumerate(s.edges)}, set()
        for f in {f.index: f for i in ids for f in solids[i].faces}.values():
            edges = f.edges
            if len(edges) < 5:
                continue
            left = [(number[e.index], *(np.array(e.point_at(q)) for q in (0.0, 1e-3, 0.999, 1.0))) for e in edges]
            loop, near = [(*left.pop(0), 0)], 1e-7 * size
            while left:                                                      # in the order of the outline: the last entry says if an edge runs backwards
                end = loop[-1][1 if loop[-1][5] else 4]
                k = next(((i, w) for i, e in enumerate(left) for w in (0, 1) if np.linalg.norm(e[4 if w else 1] - end) < near), None)
                if k is None:
                    break
                loop.append((*left.pop(k[0]), k[1]))
            if left:
                continue
            go = [((c - d), (a - b)) if w else (b - a, d - c) for _, a, b, c, d, w in loop]
            turn = [np.linalg.norm(np.cross(go[i - 1][1], go[i][0])) > 1e-2 * np.linalg.norm(go[i - 1][1]) * np.linalg.norm(go[i][0]) or go[i - 1][1] @ go[i][0] < 0 for i in range(len(loop))]
            if sum(turn) != 4:
                continue
            k = turn.index(True)
            loop, turn, sides = loop[k:] + loop[:k], turn[k:] + turn[:k], []
            for e, c in zip(loop, turn):
                if c:
                    sides.append([])
                sides[-1].append(e)
            for i in range(4):
                along = sides[(i + 1) % 4]
                if len(sides[i]) < 2 or len(along) != 1:
                    continue
                for e in sides[i][:-1]:
                    key = (e[0], along[0][0])
                    if key not in seen:
                        seen.add(key)
                        out.append((e[0], 0.0 if e[5] else 1.0, along[0][0], 1.0 if along[0][5] else 0.0))
        return out

    def aligned(s, now):
        """The solids with lines along their sides from the points of their neighbours, until all have the same; None if this does not help."""
        said = []
        for _ in range(len(s.solids) + 1):
            job = lines(s, now[2]) if now[2] else ()
            if not job:
                break
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                try:
                    s = m._new("_along", s, job, len(s.edges))
                except (ValueError, RuntimeError):
                    return None
            said += w
            now = rate(s)
        return None if now[2] else (s, now, said)

    def layers(s, i):
        """Pairs of edges (inner, outer, do they run in the same direction) inside of the two sides of a thickened sheet, the solid i; empty if it is none."""
        F, near = {f.index: f for f in s.solids[i].faces}, 1e-7 * size
        number, smooth = {e.index: k for k, e in enumerate(s.edges)}, {e.index for e in s.edges if e.smooth}
        E, at = {}, {}
        for f in F.values():
            for e in f.edges:
                E[e.index] = (np.array(e.point_at(0.0)), np.array(e.point_at(1.0)))
                at.setdefault(e.index, []).append(f.index)

        def around(f, e, back):
            """Edges of the face from e on, with the sense in which they are passed."""
            left, out = [x.index for x in F[f].edges if x.index != e], [(e, back)]
            while left:
                end = E[out[-1][0]][0 if out[-1][1] else 1]
                k = next(((x, w) for x in left for w in (False, True) if np.linalg.norm(E[x][1 if w else 0] - end) < near), None)
                if k is None:
                    break
                left.remove(k[0])
                out.append(k)
            return out if np.linalg.norm(E[out[-1][0]][0 if out[-1][1] else 1] - E[e][1 if back else 0]) < near else []
        above, below = ({f.index for f in F.values() if t in f.tags} for t in ("above", "below"))
        if not above or not below:                                          # the two largest groups of faces that go over into each other smoothly
            groups, left = [], set(F)
            while left:
                g = [left.pop()]
                for f in g:
                    for x in F[f].edges:
                        for h in at[x.index] if x.index in smooth else ():
                            if h in left:
                                left.remove(h)
                                g.append(h)
                groups.append(set(g))
            groups.sort(key=lambda g: -sum(F[f].area for f in g))
            above, below = (groups + [set(), set()])[:2]
        start = None                                                        # a face between the two sides, with one edge at each of them
        for f in set(F) - above - below:
            loop = around(f, F[f].edges[0].index, False)
            for k, (e, w) in enumerate(loop if len(loop) == 4 else ()):
                g, h = ([x for x in at[q] if x in t] for q, t in ((e, above), (loop[(k + 2) % 4][0], below)))
                if g and h:
                    start = (g[0], h[0], e, w, loop[(k + 2) % 4][0], not loop[(k + 2) % 4][1])
        if start is None or len(above) != len(below):
            return []
        todo, done, pairs = [start], set(), {}
        for f, g, e, w, x, v in todo:
            if f in done:
                continue
            done.add(f)
            a, b = around(f, e, w), around(g, x, v)
            if not a or len(a) != len(b):
                return []
            for (e, w), (x, v) in zip(a, b):
                f2, g2 = [h for h in at[e] if h in above and h != f], [h for h in at[x] if h in below and h != g]
                if len(f2) != len(g2) or len(f2) > 1:
                    return []
                if f2:
                    pairs[number[e]] = (number[x], w == v)
                    todo.append((f2[0], g2[0], e, w, x, v))
        return [(a, b, c) for a, (b, c) in sorted(pairs.items())] if done == above else []

    def cells(s, now):
        """The solids with those that are thickened sheets divided along the edges of their faces, and the warnings; None if solids are left that cannot be swept."""
        said, job = [], [q for i in now[2] for q in layers(s, i)]
        if not job:
            return None
        q = None
        with warnings.catch_warnings(record=True) as said:
            warnings.simplefilter("always")
            try:
                q = m._new("_walls", s, job, len(s.edges))
            except (ValueError, RuntimeError):
                return None
        now = rate(q)
        return None if now[2] or abs(q.volume / s.volume - 1) > 1e-6 else (q, now, said)

    s = shape.unify()
    if cuts is not None:
        for i, c in enumerate(cuts):
            if isinstance(c, Face):
                if c.type not in ("plane", "cylinder"):
                    raise ValueError(f"swept_parts: the face {c.index} is neither plane nor a cylinder; give a solid for this cut")
                c = behind(s if any(c.index == f.index for f in s.faces) else shape, c)
            if not isinstance(c, Shape) and not (isinstance(c, (tuple, list)) and len(c) == 2):
                raise TypeError(f"swept_parts: a cut is a plane (point, normal), a Face or a solid, not {c!r}")
            s = cut(s, c if isinstance(c, Shape) else m.cylinder(size, size, origin=tuple(c[0]), axis=tuple(c[1])), i)
        bad = _core.unswept(m._m, s._b)
        if bad:
            _warn("swept_parts: some parts cannot be swept: " + "; ".join(f"solid {i}: {w}" for i, w in bad.items()))
        return s

    def rate(s):
        bad = _core.unswept(m._m, s._b)
        solids = s.solids
        return sum(len(solids[i].faces) for i in bad), len(solids), bad

    def trial(best, s, make, what):
        """The better one of the best cut and this one, with the warnings of the cut: those of cuts that are not taken would only confuse."""
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            try:
                q = cut(s, make(), what)
                r = rate(q)
            except (ValueError, RuntimeError):
                return best
        return (q, r, w) if best is None or r[:2] < best[1][:2] else best

    def across(s, k):
        return m._new("_across", s, k, len(s.edges), size)

    def pieces(s, now):
        """A bent bar or tube, divided where the pieces of its path meet, and the warnings of the cuts; None if solids are left that cannot be swept."""
        said, at = [], straight_through(s, stations(s, now[2]))
        if not bent(s, now[2], at):
            return None
        while now[2]:
            cuts = []
            for k, _, _ in at:
                q = trial(None, s, lambda: across(s, k), "between two pieces of a sweep")
                if q and q[1][1] > now[1]:
                    cuts.append(q)
                    if q[1][0] < now[0]:
                        break
            if not cuts:                                                    # divided everywhere, and sides are left with points of their neighbours
                q = aligned(s, now)
                return q and (*q[:2], said + q[2])
            q = cuts[-1] if cuts[-1][1][0] < now[0] else cuts[0]
            s, now, said = q[0], q[1], said + q[2]
            at = straight_through(s, stations(s, now[2]))
        return s, now, said

    now, least, idle = rate(s), None, 0
    first = s, now
    if now[2]:
        faces = (f.type for i in now[2] for f in s.solids[i].faces)         # among splines alone the search below finds nothing
        whole = aligned(s, now) or pieces(s, now) or (None if any(t in ("plane", "cylinder") for t in faces) else cells(s, now))     # the cylinder of a face can help one piece and spoil the next
        if whole:
            for w in whole[2]:
                _warn(str(w.message))
            s, now = whole[:2]
    while now[2]:
        least = now[0] if least is None else min(least, now[0])
        best, seen = None, []
        solids = s.solids
        P = np.array([[float(x) for x in e.midpoint] for i in now[2] for e in solids[i].edges])
        for f in s.faces:
            if f.type not in ("plane", "cylinder"):
                continue
            n, c = np.array(f.normal), np.array(f.centroid)
            if f.type == "plane":
                d = (P - c) @ n
                if any(abs(abs(n @ q[0]) - 1) < 1e-9 and abs((c - q[1]) @ n) < 1e-7 * size for q in seen) or d.min() > -1e-7 * size or d.max() < 1e-7 * size:
                    continue
                seen.append((n, c))
            best = trial(best, s, lambda: behind(s, f), f"at face {f.index}")
        for k, _, _ in stations(s, now[2]) if best is None or best[1][0] >= least else ():
            best = trial(best, s, lambda: across(s, k), "between two pieces of a sweep")
        idle = 0 if best and best[1][0] < least else idle + 1              # a cut can help the next one only
        if best is None or idle > 3:
            whole = cells(*first)
            if whole:
                for w in whole[2]:
                    _warn(str(w.message))
                return whole[0]
            raise ValueError("swept_parts: no plane or cylinder of a face and no plane between two pieces of a sweep helps to divide " + "; ".join(f"solid {i}: {w}" for i, w in now[2].items()) + "; give the cuts"
                             + (", or divide the part before it is deformed: swept_parts(part).deformed(field)" if any(f.type == "nurbs" for i in now[2] for f in s.solids[i].faces) else ""))
        s, now, said = best
        for w in said:
            _warn(str(w.message))
    return s


def _rows(r):
    """Number, first height (0: the size there) and ratio of the heights of `rows`."""
    r = tuple(r) if hasattr(r, "__len__") else (r,)
    if not 1 <= len(r) <= 3:
        raise ValueError(f"rows: n, (n, first) or (n, first, ratio) is needed, not {r!r}")
    n, first, ratio = operator.index(r[0]), 0.0 if len(r) < 2 or r[1] is None else float(value(r[1], "rows: first height")), 1.0 if len(r) < 3 else float(value(r[2], "rows: ratio"))
    if n < 1 or not (first > 0 or len(r) < 2 or r[1] is None) or not (0 < ratio < float("inf")):
        raise ValueError(f"rows: at least one row, a positive first height and a positive ratio are needed, not {r!r}")
    return n, first, ratio


def _way_out(shape, said):
    """What helps where a surface crosses itself, or seems to: the reason is looked for only now, as `check` takes its time."""
    if not any(k in said for k in ("intersects itself, or is too coarse", "surface recovery failed", "folds back or has no normal")):
        return ""
    try:
        q = [d for d in shape.check() if d.kind in ("faces cross", "outline crosses itself", "crowded edge", "open shell", "open outline")]
    except (RuntimeError, ValueError):
        return ""
    if not q:
        lines, _ = shape.model._m.thin_contacts(shape._b)       # no defect of a face or an edge, and not in check()
        if lines:
            return ". The shape hangs together along a line only at (%.6g, %.6g, %.6g), where it has no thickness" % tuple(shape.model._m.edge_info(lines[0])["mid"]) + ": move one of the features there until they overlap clearly or have a gap"
        return ". check() finds no defect in the shape: smaller elements there may help, with a smaller size or with sizes={face: length}"
    return (f". The shape is not sound: check() finds {q[0].kind!r} at (%.6g, %.6g, %.6g)" % tuple(q[0].point) + (f" and {len(q) - 1} more defect{'s' * (len(q) > 2)}" if len(q) > 1 else "")
            + ". Smaller elements seldom help then: move one of the features there until they overlap clearly or have a gap")


def mesh_shape(shape, size, element="tri", order=1, angle=0.35, growth=1.35, min_size=None, sizes=None, counts=None,
               mapped=(), center=False, inner=1.25, thin="refine", verbose=0, periodic=(), straight=True, field=None, through=None, rows=None, layers=None, rounding="up", effort=1):
    r"""Mesh a shape with finite elements.

    Parameters
    ----------
    shape : Shape
        Solids, sheets or wires. Shared faces and edges get common nodes.
    size : float
        Largest wanted length of element sides, positive, in the unit of the model. Single sides come out longer: up to about 1.4 times in
        triangles, and 2.5 times in quadrilaterals and inside a solid, see ``inner``.
    element : {"tri", "tet", "quad", "hex", "wedge"} or dict, optional
        ``"tri"``, the default, and ``"tet"`` are the same setting: triangles on sheets and tetrahedra in solids. ``"quad"``
        meshes sheets with quadrilaterals; a few triangles are left only where no convex quadrilateral fits, as in a cusp. ``"hex"`` and ``"wedge"`` fill solids that can be swept from a quadrilateral
        or a triangle mesh. A dict chooses by solid, ``{number: "hex" or "tet"}`` with the place in ``shape.solids``; solids that are not named get tetrahedra. Where
        these meet hexahedra, pyramids stand on the common quadrilaterals.
    order : {1, 2}, optional
        1, the default, gives linear elements. 2 gives quadratic ones with mid-side nodes on the exact geometry.
    angle : float or None, optional
        Largest turning angle of the geometry within an element, in radians; 0.35 by default. None ignores the curvature.
    growth : float, optional
        Largest ratio of the sizes of neighbouring elements, 1.35 by default.
    min_size : float, optional
        Lower limit of the size that follows from ``angle``. By default a tenth of the size that applies to the face, or a twentieth of
        the square root of its area if that is smaller but not below ``size/40``, with a warning if elements then turn by more
        than one radian. 0 sets no limit: a rounding much smaller than ``size`` can then make millions of elements.
    sizes : dict, optional
        Smaller sizes in some places: ``{key: size}``, where the key is a Face, an Edge, a Vertex, or a tag of faces or edges.
        The smallest size that applies is used.
    counts : dict, optional
        Number of elements on some edges: ``{edge: n}``. With quadrilaterals the numbers on the other edges are chosen so that no triangle is needed; if all
        are given and their sum around a face is odd, one is left, with a warning.
    mapped : list of Face, optional
        Faces with four edges and without holes that get a structured grid.
    center : bool, optional
        If True, quadratic quadrilaterals have a node at the centre (``quad9`` instead of ``quad8``). False by default.
    inner : float, optional
        Largest size of tetrahedra inside solids, as a multiple of ``size``; at least 1, and 1.25 by default. 1 keeps the size of the
        surface everywhere, with about 1.7 times more elements.
    thin : {"refine", "sweep", None}, optional
        What to do in solids with tetrahedra where a wall is thinner than half of the elements on it. ``"refine"``, the default, makes
        the elements there at most twice as large as the thickness, but not smaller than a tenth of ``size``. ``"sweep"`` fills
        such a solid with wedges through the thickness if it can be swept, and refines it otherwise. None leaves the size as it is.
        A warning says what was done.
    verbose : int, optional
        1 prints the progress of the tetrahedral mesher. 0 by default.
    periodic : list of tuple, optional
        Pairs of opposite faces that get equal meshes, for unit cells and sectors: ``(first, second)`` or ``(first, second, motion)``. `first` and
        `second` are a Face, a tag, or a list of faces; for sheets also edges. The motion takes the first to the second. It is a vector, or
        ``(angle, axis)`` or ``(angle, axis, origin)`` for a rotation; by default the translation between the centres. :attr:`FEMesh.periodic`
        gives the pairs of nodes.
    straight : bool, optional
        What to do with quadratic tetrahedra that remain inverted, as in a gap that ends in a cusp. True, the default, puts the mid-side nodes of these few elements in the
        middle of the straight sides, off the exact surface. A warning gives their number, the largest distance from the surface and its place.
        False keeps all nodes on the surface, and the elements inverted.

    field : callable or tuple, optional
        Largest size as a function of the place. A callable gets points of the shape (n, 3) and returns n positive sizes. It is evaluated once on a regular grid over the box of the shape, with
        steps of half of the smallest value found, at most 100 in each direction, and is linear between them; a warning says if this is too coarse. A tuple ``(origin, step, values)``
        gives the grid itself: the first point, the three steps, and an array (nx, ny, nz) with at least two values in each direction. It applies together with the other sizes, the smallest counts.
    through : int, optional
        Layers of tetrahedra over the thickness of walls, with ``thin="refine"``: the elements on a wall are at most the thickness over this number, but not smaller
        than ``min_size`` or, without it, a hundredth of ``size``, and every way along sides of elements from one face of the wall to the other has at least this
        number of sides. Next to the rim of a wall, within about its thickness, there can be fewer from 3 layers on. The number of elements grows with the third power
        of it. By default walls get elements of at most twice the thickness, mostly in one layer.
    rows : dict, optional
        Rows of elements along edges, for instance around a hole: ``{key: n}``, ``{key: (n, first)}`` or ``{key: (n, first, ratio)}``, with the number of rows, the
        height of the first one and the ratio of the heights of a row and the one before, 1 by default. Without ``first`` the height is the element size on the edge. The key is an Edge, a Face or a tag; a face
        stands for all its edges. The rows are made in every face next to the edge, except the sides of swept solids. They hold for all types of elements; triangle meshes get divided quadrilaterals.
    layers : int, tuple, list or dict, optional
        Layers of hexahedra or wedges between the two ends of swept solids. ``n`` gives equal layers, ``(n, ratio)`` layers whose heights grow by a constant factor, up to ``ratio`` times from the first
        to the last, and a list the heights, for instance of plies: they add up to the thickness, or to 1 if they are fractions of it. The first layer is at the lower end in z; in y, or then in x, if the solid
        lies level. For several solids ``{number: ...}`` with the place in ``shape.solids``; solids beside each other share the layers.
    rounding : {"up", "nearest"}, optional
        How the number of elements on an edge follows from its length over the size. ``"up"``, the default, takes the next larger number, except for 15 % that a side may be too long: an edge of 20 gets two elements
        at the size 15, and thin-walled models get about 10 % more than :math:`A/h^2` quadrilaterals. ``"nearest"`` gives this edge one element; sides are then up to 1.5 times as long as ``size``. Where the size on an edge
        follows from ``angle`` or from a thin wall the number is not reduced. Neighbours have common nodes in both cases, so opposite sides of a regular grid take the larger number. The inside of
        free meshes of triangles and tetrahedra follows ``size`` itself: their number changes little, and small solids can get more.
    effort : {1, 2}, optional
        2 tries more connections of quadrilaterals, for a larger smallest height (:meth:`FEMesh.heights`) and better corners, and keeps them on faces where the smallest height does not get less. It takes several
        times as long. With 1, the default, only elements with a corner below 45 or above 135 degrees get other connections after the smoothing. It has no effect on other elements.

    Returns
    -------
    FEMesh
        Mesh.

    Raises
    ------
    ValueError
        If an option is not valid, if ``"quad"`` is asked for a solid, if ``"hex"`` or ``"wedge"`` is asked and no solid can be swept, if
        a mapped face does not have four edges, if ``counts`` cannot be kept, or if a key is not a part of the shape.
        If the motion of a ``periodic`` pair does not take the faces and all their edges to each other.
        If ``rows`` do not fit: they cross each other or another edge, or the edge on which they end is too short.
        If ``layers`` do not add up to the thickness, belong to a solid that cannot be swept, or differ in solids beside each other.
    TypeError
        If ``sizes`` or ``counts`` is not a dict, or has a key of another kind.
    KeyError
        If no face or edge has a tag given in ``sizes``.
    RuntimeError
        If the mesh cannot be made. If the surface seems to cross itself, the message says what `check` finds in the shape, and what helps.

    Warns
    -----
    UserWarning
        If quadratic elements remain inverted, if given numbers of elements leave a triangle between quadrilaterals, or if ``"wedge"`` is asked and some of the solids cannot be swept.
        If the default ``min_size`` leaves curved faces coarse, or if a large mesh has several times more elements than the size alone needs; both name the faces.

    See Also
    --------
    FEMesh
    structcad.api.Shape.mesh : The same as a method.

    Notes
    -----
    *Edges* are divided first. The size along an edge is the smallest of the given sizes and of :math:`\theta/k`, with the
    angle :math:`\theta` and the curvature :math:`k` of the edge and of the faces next to it, limited by the growth rate. This limit also holds across a
    face, from edge to edge: the outer circle of a narrow ring beside a small fillet is divided nearly as finely as the inner one. All
    faces and solids that share an edge use its nodes.

    *Contacts.* Two edges of a face that touch, or that meet at a tiny angle, get nodes opposite to each other near that place. Otherwise the straight sides of the
    elements would cross at any size. Where a solid touches itself in a point, such as a hollow ball tangent to a wall, both faces get this point as a node. The shape is
    not changed, so the angles between the surfaces stay: elements that reach into such a gap are as flat as the gap, and quadratic ones have no
    positive Jacobian at the point itself.

    The elements are not stretched, so a rounding of the radius :math:`r` and the length :math:`l` takes about :math:`l/(\theta^2 r)` of them,
    which has no limit as :math:`r` gets small. This is the reason for the limit ``min_size``. A blade with a trailing edge of the radius 0.1 and the size 10
    and the length 300 has 334 000 nodes without a limit and 18 000 with the default.

    *Faces* are triangulated in their chart, with the metric of the surface, by a constrained Delaunay triangulation [1]_ [2]_,
    and then improved by splitting, collapsing and flipping edges and by smoothing. 

    *Quadrilaterals.* The triangulation then only gives the sizes. A field of crosses, parallel to the borders and as smooth as possible between them, is computed on
    it. Points are placed one after the other from the borders inwards, at the distance of the local size along the crosses, as in [7]_. Most triangles between them have a right
    angle and are joined in pairs. Two triangles that are left are moved towards each other through the quadrilaterals between them and joined. This removes all
    of them if the number of sides around the face is even, so the numbers of elements on the edges are adjusted for that. At last elements are exchanged where too many or too few meet
    at a node, and the nodes are moved to the least sum of :math:`((a^2 + b^2) / 2A)^2` over the corners, with the lengths :math:`a, b` of the two sides and the area :math:`A` of their
    parallelogram. This is the condition number of the corner [8]_ and is 1 for a square. A face with four corners gets a regular grid if the numbers on opposite sides are equal
    or nearly so, and the grid has good elements of the right size.

    A plane ring between two closed lines that run nearly parallel gets rows of elements, and so does a strip with four corners whose sides consist of several edges, as where ribs end on it. The numbers of
    elements along the two sides are made equal, with at most a quarter more on the shorter one, if the lines across are then nearly at right angles to both. A grid that leans is compared with the free mesh and used only if
    the smallest and the mean sine at the corners are at least as large.

    The time for quadrilaterals of plane faces grows with the number of elements. A plane face whose nodes on the borders are those of an earlier one after a rigid motion, to :math:`10^{-10}` of its size, gets a copy of that mesh,
    as the copies of :meth:`~structcad.api.Shape.repeat`. Mirrored and curved faces are meshed on their own.

    *Rows.* The nodes of a row lie on lines at right angles to the edge at the given heights, exactly for plane faces. At a corner below 135 degrees the rows end on the next edge, which is divided at these heights;
    at a re-entrant corner they go around it. The first height belongs to the parameters of the mesh and moves with it like all nodes, see :class:`FEMesh`.

    Several faces are triangulated at the same time, with the same result for any number of threads. The environment variable
    ``OMP_NUM_THREADS`` sets the number; without it, at most 4 are used.

    *Solids* are filled with tetrahedra by inserting points into a Delaunay tetrahedralisation, with exact orientation
    predicates in the sense of [3]_. The given surface mesh is recovered by flips and by additional points, which are removed
    from the surface again [4]_. The inside is refined, and improved by smoothing and by local reconnection [5]_ [6]_.

    The size :math:`h` of tetrahedra at a distance :math:`d` from a surface node with the size :math:`h_0` is
    :math:`\min(h_0 + (g - 1)\,d,\ c\,s)`, with ``growth`` :math:`g`, ``inner`` :math:`c` and ``size`` :math:`s`. In two elastic problems with
    closed solutions, :math:`c = 1.25` gives 1 to 10 % less error for the same number of unknowns than Gmsh's Delaunay mesher, with
    fewer elements at the same size. With :math:`c = 1` the error for each unknown is still 2 to 9 % smaller, as the stress in these
    problems is smooth, but there are about 1.7 times more elements (``verification/gmsh/elastic.py``).

    *Sheets, edges and vertices inside a solid* are kept by its mesh: the triangles of a sheet are faces of the tetrahedra on both
    sides, with common nodes. Join them first with :meth:`structcad.api.Shape.fragment`. What sticks out of a solid without being
    joined to it is meshed separately, with a warning. ``fragment`` drops points; add these with
    :meth:`structcad.api.Model.collect`.

    *Thin walls.* From the middle of every surface triangle a line goes straight into the solid, up to the opposite face. Where
    it is shorter than half of the element, and the two faces are nearly parallel, the wall is thin. A tetrahedron of the size
    :math:`h` in a wall of the thickness :math:`t` has a dihedral angle of about :math:`\arctan(t/h)`, whatever its shape, so only
    a smaller size or other elements help. :attr:`FEMesh.report` gives the smallest angle that was reached; below 5 degrees there is
    a warning.

    A solid can be *swept* if a target face is joined by side faces with four edges to one source face, or to several that have the
    same outline together, such as a plate with the outline of a load on it. The mesh of the source is carried through layers
    to the target. A sheet inside may have four edges and run from the source to the target. In a stack of solids the target of one is the
    source of the next. If ``"wedge"`` is asked, solids that
    cannot be swept get tetrahedra, with a warning, as long as there is one that can.

    *Pyramids.* In a solid with tetrahedra beside one with hexahedra, a pyramid stands on every quadrilateral of the common faces, and the tetrahedra fill the space between them. Its height is less than half of its sides
    and leaves room for the pyramids on other faces at the same edge. The shape functions contain :math:`xy/(1-z)` [9]_ and are linear or quadratic on all sides,
    equal to those of the neighbours, so fields with constant strain are exact.

    *Periodic pairs.* The edges of both faces get the same number of elements. The nodes of one edge and the triangles of one face are then carried by the
    motion to the others, also from pair to pair, so an edge of a cube is equal to its three partners. The nodes keep their fraction of the edge and their
    place in the face when the parameters change. The pairs therefore stay equal if the faces do, and so do the derivatives of their positions.

    *Nodes inside a face* move in it where the tetrahedra beside them have angles below 25 degrees and get better by it: beside sharp edges and in thin walls.
    An edge at which the faces enclose the angle :math:`\alpha` has one element with this angle on each of its segments in every mesh. Nodes on edges, on faces between two solids, on
    periodic faces and in structured meshes stay, and so do all with ``thin=None``.

    *Quadratic tetrahedra* get their mid-side nodes on the exact surface, which can flatten elements that were good with straight sides. With the bend
    :math:`b_{ij}` from the middle of the side :math:`ij` to its node, the derivatives of the mapping at the barycentric point :math:`L` are the edges of the
    tetrahedron with the corners :math:`x_i + 4 \sum_j L_j b_{ij}`. Elements with an angle below 18 degrees in one of these, at the ten nodes and the centre, are
    improved by exchanging edges and faces, moving inner nodes and adding some. The nodes and triangles on the surface stay as they are. Triangles that touch a curved
    side of their face with a narrow corner are improved in the same way before. Where two sides of a triangle have one tangent, as at the end of a fillet, the angle there is
    zero for every shape; such a corner is left out, and the element keeps its straight angles. Triangles that bent sides close elsewhere get smaller elements before the tetrahedra are made.

    *Quadratic elements* that are much larger than the thickness of a curved wall can turn inside out. If any element is
    inverted, the mesh is made again, at most four times, and the best mesh is returned: with smaller elements around the inverted ones
    if they are few, and with 0.7 times the angle if they are many or if this did not help. Where the angle
    changes nothing, as at the tip of a needle, the size is reduced by 5 % as well. The same is done, at most three times, for elements whose
    smallest Jacobian is below 2 % of the largest although they are good with straight sides, as long as their number is halved.
    No mesh is made again for elements at a point where edges or faces meet at the angle zero.
    What is still inverted then lies where two surfaces meet at an angle near zero: the height of the arc over a side is larger than the gap, whatever the size.
    These elements get straight sides (``straight``), which have positive Jacobians, as the linear mesh is valid. The derivatives of these nodes are the means of those of
    the ends.

    References
    ----------
    .. [1] A. Bowyer, "Computing Dirichlet tessellations", *The Computer Journal* 24(2), 162-166, 1981.
       doi:10.1093/comjnl/24.2.162
    .. [2] D. F. Watson, "Computing the n-dimensional Delaunay tessellation with application to Voronoi polytopes", *The
       Computer Journal* 24(2), 167-172, 1981. doi:10.1093/comjnl/24.2.167
    .. [3] J. R. Shewchuk, "Adaptive precision floating-point arithmetic and fast robust geometric predicates", *Discrete &
       Computational Geometry* 18(3), 305-363, 1997. doi:10.1007/PL00009321
    .. [4] P. L. George, H. Borouchaki and E. Saltel, "'Ultimate' robustness in meshing an arbitrary polyhedron",
       *International Journal for Numerical Methods in Engineering* 58(7), 1061-1089, 2003. doi:10.1002/nme.808
    .. [5] L. A. Freitag and C. Ollivier-Gooch, "Tetrahedral mesh improvement using swapping and smoothing", *International
       Journal for Numerical Methods in Engineering* 40(21), 3979-4002, 1997.
    .. [6] B. M. Klingner and J. R. Shewchuk, "Aggressive tetrahedral mesh improvement", *Proceedings of the 16th
       International Meshing Roundtable*, 3-23, Springer. doi:10.1007/978-3-540-75103-8_1
    .. [7] J.-F. Remacle, F. Henrotte, T. Carrier-Baudouin, E. Bechet, E. Marchandise, C. Geuzaine and T. Mouton, "A frontal Delaunay quad mesh generator
       using the L-infinity norm", *International Journal for Numerical Methods in Engineering* 94(5), 494-512, 2013. doi:10.1002/nme.4458
    .. [8] P. M. Knupp, "Algebraic mesh quality metrics", *SIAM Journal on Scientific Computing* 23(1), 193-218, 2001. doi:10.1137/S1064827500371499
    .. [9] G. Bedrosian, "Shape functions and integration formulas for three-dimensional finite element analysis", *International Journal for Numerical Methods in Engineering*
       35(1), 95-108, 1992. doi:10.1002/nme.1620350106

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model()
    >>> mesh = m.box(2, 1, 1).mesh(0.5, element="hex")
    >>> print(list(mesh.cells), round(mesh.measure(), 9))
    ['hex8'] 2.0
    """
    if not (shape.solids or shape.faces or shape.edges or shape.vertices):
        raise ValueError("mesh: the shape is empty; a cut may have taken everything away, or the parts of a common volume do not meet")
    from .api import Edge, Face, Vertex
    mixed = element if hasattr(element, "items") else {}
    if mixed:
        bad = [i for i in mixed if not hasattr(i, "__index__") or not 0 <= operator.index(i) < len(shape.solids)]
        if bad or set(mixed.values()) - {"hex", "tet"} or "hex" not in mixed.values():
            raise ValueError(f"element: {{number of a solid: 'hex' or 'tet'}} is needed, with one 'hex' at least and numbers below {len(shape.solids)}, not {element!r}")
        element = "hex"
    el = {"tri": "tri", "tet": "tri", "quad": "quad", "hex": "hex", "wedge": "wedge"}.get(element)
    if el is None:
        raise ValueError(f"unknown element {element!r}: use 'tri', 'quad', 'tet', 'wedge' or 'hex', and order=2 for quadratic ones")
    if order not in (1, 2):
        raise ValueError("order must be 1 or 2")
    order = int(order)
    if shape.dim == 3 and el == "quad":
        raise ValueError("quadrilateral meshes of solids: use element='hex' on sweepable solids")
    for what, x, low in (("size", size, 0), ("angle", 0.0 if angle is None else angle, 0), ("growth", growth, 1), ("inner", inner, 1), ("min_size", 0.0 if min_size is None else min_size, 0)):
        plain(value)(x, f"mesh(): {what}")
        if not (x > 0 if what == "size" else x >= low):
            raise ValueError(f"mesh(): {what} is not valid: {x}; it must be {'positive' if what == 'size' else 'at least %d' % low}")
    for what, d in (("sizes", sizes), ("counts", counts)):
        if d and not hasattr(d, "items"):
            raise TypeError(f"{what} must be a dict")
    o = _core.MeshOpts()
    o.size, o.order, o.growth, o.inner, o.min_size, o.verbose = float(size), order, growth, inner, -1.0 if min_size is None else min_size, verbose
    o.angle = 0.0 if angle is None else float(angle)
    if rounding not in ("up", "nearest"):
        raise ValueError(f'rounding must be "up" or "nearest", not {rounding!r}')
    o.nearest = rounding == "nearest"
    if effort not in (1, 2):
        raise ValueError(f"effort must be 1 or 2, not {effort!r}")
    o.effort = int(effort)
    if thin not in ("refine", "sweep", None):
        raise ValueError(f'thin must be "refine", "sweep" or None, not {thin!r}')
    o.thin = {None: 0, "refine": 1, "sweep": 2}[thin]
    if through is not None:
        if operator.index(through) < 1 or o.thin != 1:
            raise ValueError(f'through must be at least 1, not {through}, and needs thin="refine"')
        o.through = operator.index(through)
    if field is not None:
        _field(shape, field, o)
    o.tets = {i for i in range(len(shape.solids)) if mixed.get(i, "tet") == "tet"} if mixed else set()
    o.quads, o.sweep, o.centre = el in ("quad", "hex"), el in ("hex", "wedge"), center
    fs, es, vs = {}, {}, {}
    for k, h in (sizes or {}).items():
        if not h > 0:
            raise ValueError(f"the size at {k!r} must be positive, not {h}")
        if isinstance(k, str):
            F, E = shape.faces_with(k), shape.edges_with(k)
            if not F and not E:
                raise KeyError(f"no face or edge has the tag {k!r}")
            fs.update({f.index: h for f in F})
            es.update({e.index: h for e in E})
        else:
            if type(k) not in (Face, Edge, Vertex):
                raise TypeError(f"sizes belong to a Face, an Edge, a Vertex or a tag, not to {k!r}")
            {Face: fs, Edge: es, Vertex: vs}[type(k)][_on(shape, type(k), k)] = float(h)
    o.fsize, o.esize, o.vsize = fs, es, vs
    o.ecount = {_on(shape, Edge, k): operator.index(n) for k, n in (counts or {}).items()}
    for e, n in o.ecount.items():
        if n < 1:
            raise ValueError(f"counts: an edge needs at least one element, not {n}")
    for k, r in (rows or {}).items():
        n, first, ratio = _rows(r)
        E = k.edges if isinstance(k, Face) and _on(shape, Face, k) >= 0 else [k] if isinstance(k, Edge) else [e for p in _parts(shape, k) for e in (p.edges if isinstance(p, Face) else [p])] if isinstance(k, str) else None
        if E is None:
            raise TypeError(f"rows belong to an Edge, a Face or a tag, not to {k!r}")
        for e in E:
            o.set_rows(_on(shape, Edge, e), n, first, ratio)
    o.mapped = [_on(shape, Face, k) for k in mapped]
    if layers is not None:
        o.layers = {operator.index(i): _layers(q) for i, q in (layers.items() if hasattr(layers, "items") else [(i, layers) for i in range(len(shape.solids))])}
    o.equal = getattr(shape, "_equal", [])
    for q in periodic:
        _twin(shape, o, q)
    try:
        M = FEMesh(shape, _core.make_mesh(shape.model._m, shape._b, o), el)
    except RuntimeError as e:
        more = _way_out(shape, str(e))
        if not more:
            raise
        raise RuntimeError(str(e) + more) from None
    for note in M._m.notes:
        _warn(note)
    for e, n in o.ecount.items():
        if len(M._e[e]) != n:
            raise ValueError(f"counts: {n} elements were asked for the edge at (%.6g, %.6g, %.6g), but the structured grid next to it needs the same number"
                             " on opposite edges" % tuple(Edge(shape.model, e).midpoint) + f", here {len(M._e[e])}")
    if el == "wedge" and M._v:
        left = [i for i, s in enumerate(M._v) if any(M._name(3, a).startswith("tet") for a in s)]
        if len(left) == len(M._v):
            raise ValueError("wedges need a solid that can be swept: " + "; ".join(f"solid {i} cannot, because {w}" for i, w in M._m.unswept.items()) + " (use element='tet')")
        if left:
            _warn(f"the solids {left} cannot be swept and are filled with tetrahedra: " + "; ".join(f"{i}: {w}" for i, w in M._m.unswept.items()))
    if el in ("hex", "wedge") and M._turned0:
        _warn(f"{M._turned0} swept elements have a corner without a positive volume: the two ends of a solid or its layers are too different; divide the solid (swept_parts) or change the size")
    for i in range(len(M._v)):
        a, x = M._m.smallest_dihedral(i)
        if a < 5:
            _warn("solid %d has flat tetrahedra: the smallest dihedral angle is %.2g degrees, at (%.6g, %.6g, %.6g); parts that meet at a small angle"
                          " or a wall much thinner than the elements cause this" % (i, a, *x))
    if order == 1:
        return M
    # curved elements much larger than the wall thickness can turn inside out: smaller elements where the geometry is curved
    best, bad = M, M.n_inverted
    o.near, o.tries = M._m.near, 3                          # there is a mesh already: no long search for a better one
    idle, same, fix, around = 0, len(M.nodes), straight and not periodic, True

    def finer(M, X):
        """Smaller elements for the next mesh: around a few bad ones, whose corners are X, or everywhere for many."""
        if not len(X) or len(X) > 0.02 * sum(map(len, M.solid_cells.values())):
            o.angle *= 0.7
            return
        d = np.linalg.norm(X - np.roll(X, 1, axis=1), axis=2)
        o.spots = o.spots + [(*x, 0.6 * h, r) for x, h, r in zip(X.mean(1).tolist(), d.mean(1).tolist(), d.max(1).tolist())]
    for _ in range(4 if angle else 0):
        if not bad:
            break
        few = idle and not around and bad < 1e-3 * sum(map(len, best.solid_cells.values()))
        if fix and (few or len(best._m.touch) and not best._inverted_elsewhere()):      # a cusp: smaller elements do not help
            break
        P = (M if around else best)._bad_cells()
        if fix and len(P):                                 # where edges or faces meet at the angle zero no size helps either: the sides there become straight
            P = P[~(M if around else best)._hopeless(P)]
            if not len(P):
                break
        if around:
            finer(M, P)
        else:
            o.angle *= 0.7
        o.tries = 1 if around else 3                       # there is another way than these places
        try:
            M = FEMesh(shape, _core.make_mesh(shape.model._m, shape._b, o), el)
        except RuntimeError:                               # keep what we have; the same places would fail again
            if not around:
                break
            around, o.spots = False, []
            continue
        if len(M.nodes) == same:                           # the angle has no influence here, as at the tip of a needle: other places of the nodes
            o.size *= 0.95
        same = len(M.nodes)
        k = M.n_inverted
        if o.spots and k > bad / 2:                        # they do not help
            around, o.spots = False, []
        idle = 0 if k < bad / 2 else idle + 1
        if k < bad:
            best, bad = M, k
        if idle == 2 or len(M.nodes) > 4 * len(best.nodes) and k:       # not a matter of size
            break
    note = ""

    def straighten(M, bad):
        r = bad and fix and M._straighten()
        if not r:
            return M, bad, ""
        M = FEMesh(shape, M._m, el)
        now = M.n_inverted
        return M, now, (f"{bad - now} quadratic elements were inverted in narrow gaps and got straight sides: {r[0]} mid-side nodes are up to {r[1]:.2g} off the surface, most at "
                        "(%.6g, %.6g, %.6g); straight=False keeps them on it" % tuple(r[2]))
    best, bad, note = straighten(best, bad)
    flat = 0 if bad or not angle or len(best._m.touch) else best._collapsed()

    def low(M):                                             # smallest dihedral angle, as far as it matters
        return min([10.] + [M._m.smallest_dihedral(i)[0] for i, v in enumerate(M._v) if v])
    o.tries = 3
    spots = o.spots                                         # first smaller elements around these places, if that has not failed yet, then everywhere
    for _ in range(4):                                      # the same for elements that are nearly inverted
        if not flat:
            break
        if around:
            finer(best, best._bad_cells(0.02))
            around = len(o.spots) > len(spots)
        else:
            o.angle *= 0.7
        try:
            M = FEMesh(shape, _core.make_mesh(shape.model._m, shape._b, o), el)
        except RuntimeError:
            M = None
        k = flat
        if M is not None and (note or not M.n_inverted):    # sides are not made straight for the sake of flat elements
            M, k, said = straighten(M, M.n_inverted)
            k = k or M._collapsed()
            if not M.n_inverted and k <= flat / 2 and low(M) >= low(best):
                best, flat, note, spots = M, k, said, o.spots
                continue
        if not around or k == flat:                         # not a matter of size
            break
        around, o.spots = False, spots
    if note:
        _warn(note)
    if bad:
        why = []
        if len(best._m.touch):
            why.append("the shape touches itself at " + ", ".join("(%.6g, %.6g, %.6g)" % tuple(best.nodes[i]) for i in best._m.touch[:4]) + ", where no size helps")
        if not why or best._inverted_elsewhere():
            why.append("the element size is too large for the thickness and curvature of the part")
        _warn(f"{bad} quadratic elements are inverted: " + ", and elsewhere ".join(why))
    thin = best._thin()
    if thin:
        _warn("%d quadratic elements are nearly flat: the Jacobian falls to %.2g of its largest value in the element, worst at (%.6g, %.6g, %.6g); smaller elements, or a larger angle between the faces there, help" % (thin[0], thin[1], *thin[2]))
    return best


class FEMesh:
    """Finite element mesh that follows the design parameters.

    Meshes are made by :meth:`structcad.api.Shape.mesh`.

    See :doc:`/guide/08_meshing`.

    Parameters
    ----------
    shape : Shape
        Meshed shape.
    mesh : _core.Mesh
        Mesh in the kernel.
    element : str
        Kind of element.

    Attributes
    ----------
    shape : Shape
        Meshed shape.
    model : Model
        Its model.
    nodes : numpy.ndarray
        Coordinates at the parameter values ``p``, shape (n_nodes, 3).
    p : numpy.ndarray
        Parameter values for which the mesh was made.
    names : list of str
        Names of the parameters, in the order of all derivatives.

    See Also
    --------
    mesh_shape : Options of the mesher.

    Notes
    -----
    Every node belongs to a vertex, an edge, a face or a solid, and moves with it when the parameters change.

    - Nodes at vertices and on edges keep their fraction of the parameter range, so they follow the exact geometry.
    - Nodes inside a face keep their place relative to the boundary of the face. The displacement of the boundary in the chart
      of the surface is continued into the face by a discrete harmonic map: every inner node moves by the weighted mean
      of its neighbours, with the cotangent weights of the initial mesh [1]_. The node is then evaluated on the exact surface.
    - Nodes inside a solid move by the harmonic continuation of the displacement of its boundary, computed with linear
      tetrahedra on the initial mesh.

    The weights stay those of the initial mesh. The motion is therefore a differentiable function of the parameters as long as
    the topology does not change. Elements are not checked for inversion after large changes, see :attr:`n_inverted`.

    The type names give the kind and the number of nodes: ``line2``, ``line3``, ``tri3``, ``tri6``, ``quad4``, ``quad8``,
    ``quad9``, ``tet4``, ``tet10``, ``hex8``, ``hex20``, ``wedge6``, ``wedge15``, ``pyramid5`` and ``pyramid13``. The nodes of an element are numbered as in
    VTK and Abaqus.

    References
    ----------
    .. [1] U. Pinkall and K. Polthier, "Computing discrete minimal surfaces and their conjugates", *Experimental Mathematics*
       2(1), 15-36, 1993. doi:10.1080/10586458.1993.10504266

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model(a=2.0)
    >>> mesh = m.rect(m["a"], 1).mesh(0.5)
    >>> X = mesh.morph(a=3.0)
    >>> print(round(mesh.measure(), 9), round(mesh.measure(X), 9))
    2.0 3.0
    """

    _sets = None                                                       # named sets of a mesh without a shape

    def __init__(self, shape, mesh, element):
        self.shape, self.model, self._m, self.element = shape, shape.model, mesh, element
        self.nodes = mesh.nodes
        self.p = np.array(self.model._m.param_values)
        self.names = list(self.model._m.param_names)
        self._ranges = None, {}                                         # _jacobian_range, with the nodes that it holds for
        self._moved = {}                                                # parameters of the arrays that morph() returned, while they exist
        self._e, self._t, self._q = mesh.edge_cells(), mesh.tri_cells(), mesh.quad_cells()
        n = shape._b.n_solids
        self._v = [[a for a in (mesh.tet_cells(i), mesh.wedge_cells(i), mesh.hex_cells(i), mesh.pyramid_cells(i)) if len(a)] for i in range(n)]

    @property
    def report(self):
        """What the mesher did, solid by solid.

        Returns
        -------
        dict
            ``"solids"``: for each solid a dict with the number of ``"elements"`` of each type, the ``"smallest_dihedral"`` angle of its
            tetrahedra in degrees and the place ``"at"`` where it is (None without tetrahedra), and ``"not_swept"``, the reason why a
            solid was not swept although ``element`` asked for it, else None. ``"notes"``: list of remarks, for example on thin walls.

        See Also
        --------
        quality : Measures of all elements, also for moved nodes.

        Notes
        -----
        The angle is computed from the corners of the final elements, after all changes. No tetrahedron of the mesh has a smaller one.

        Examples
        --------
        >>> import structcad as sc
        >>> r = sc.Model().box(2, 1, 1).mesh(0.3).report
        >>> r["solids"][0]["smallest_dihedral"] > 20, r["notes"]
        (True, [])
        """
        out = []
        for i, v in enumerate(self._v):
            a, x = self._m.smallest_dihedral(i)
            tet = any(self._name(3, c).startswith("tet") for c in v)
            out.append({"elements": {self._name(3, c): len(c) for c in v}, "smallest_dihedral": a if tet else None, "at": x if tet else None,
                        "not_swept": self._m.unswept.get(i)})
        return {"solids": out, "notes": list(self._m.notes)}

    @property
    def n_inverted(self):
        """Number of inverted elements at the initial nodes.

        Returns
        -------
        int
            Number of elements whose Jacobian vanishes or changes its sign at a node or an integration point.

        See Also
        --------
        quality : The same count for other node positions, per type.
        """
        if self.surface_cells and not self.solid_cells:
            return sum(q["inverted"] for q in self.quality().values())
        return sum(int((self._jacobian_range(k)[0] <= 0).sum()) for k, c in self.cells.items() if len(c))

    def _jacobian_range(self, k):
        """Smallest and largest Jacobian of every cell of type `k`, at its nodes and integration points. Kept: the checks of a new mesh ask three times."""
        from .elements import _jac, _poly, _rule
        if self._ranges[0] is None or not np.array_equal(self._ranges[0], self.nodes):
            self._ranges = np.array(self.nodes), {}
        X, known = self._ranges
        if k not in known:
            J = _jac(k, X, self.cells[k], np.vstack([_poly(k)[1], _rule(_poly(k)[0])[0]]))
            known[k] = J.min(1), J.max(1)
        return known[k]

    def _thin(self, least=1e-3):
        """Number of quadratic tetrahedra that are not inverted, but whose smallest Jacobian is below `least` times the largest; the smallest ratio and its place. None without any."""
        from .elements import _jac, _poly, _rule
        c = self.solid_cells.get("tet10")
        if c is None or not len(c):
            return None
        J = _jac("tet10", np.array(self.nodes), c, np.vstack([_poly("tet10")[1], _rule("tet")[0]]))
        q = J.min(1) / J.max(1)
        i = np.flatnonzero((q > 0) & (q < least))
        return (len(i), q[i].min(), np.array(self.nodes)[c[i[q[i].argmin()], :4]].mean(0)) if len(i) else None

    def _collapsed(self, least=0.02):
        """Number of quadratic tetrahedra whose Jacobian nearly vanishes somewhere, although they are good with straight sides: smaller elements help. Not in a cusp, where none do."""
        P = self._bad_cells(least)
        N = np.stack([np.cross(P[:, j] - P[:, i], P[:, k] - P[:, i]) for i, j, k in ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1))], 1)
        N /= np.maximum(np.linalg.norm(N, axis=2), 1e-300)[:, :, None]
        return int((np.abs(np.einsum("eix,ejx->eij", N, N) - np.eye(4)).max((1, 2), initial=0) < 0.985).sum())      # dihedral angles from 10 to 170 degrees

    def _hopeless(self, P):
        """Whether elements with the corners P lie where no size helps: at a place, or nearer to it than their own length, in which the solid touches itself, two of its edges leave
        a vertex with one tangent, or two faces meet at the angle zero."""
        from .api import Edge
        X, own, size = np.array(self.nodes), self._m.owners, np.linalg.norm(P - np.roll(P, 1, axis=1), axis=2).max(1, initial=0)
        r = np.zeros(len(P), bool)
        if not len(P):
            return r
        lo, hi = (P.min(1) - size[:, None]).min(0), (P.max(1) + size[:, None]).max(0)
        near = np.flatnonzero((own[:, 0] < 2) & ((X >= lo) & (X <= hi)).all(1))
        near = near[(np.linalg.norm(X[near][:, None] - P.mean(1)[None], axis=2) < 2 * size).any(1)]
        verts, lines = set(near[own[near, 0] == 0].tolist()), set(own[near[own[near, 0] == 1], 1].tolist())
        at, zero = {}, set(self._m.touch)
        for e, c in self._e.items():                        # the directions of the edges that leave these vertices
            for v, t in ((c[0, 0], 0.), (c[-1, 1], 1.)) if len(c) and verts.intersection((int(c[0, 0]), int(c[-1, 1]))) else ():
                if int(v) in verts:
                    d = np.array(Edge(self.shape.model, e).tangent_at(t), float) * (1 - 2 * t)
                    at.setdefault(int(v), []).append(d / max(np.linalg.norm(d), 1e-300))
        zero |= {v for v, D in at.items() if any(a @ b > 0.9998 for j, a in enumerate(D) for b in D[:j])}
        sharp = [e.index for e in self.shape.edges if e.index in lines and len(e.faces) == 2 and e.angle is not None and float(e.angle) > np.pi - 0.02]
        zero |= set(near[(own[near, 0] == 1) & np.isin(own[near, 1], sharp)].tolist())
        if zero:
            Z = X[sorted(zero)]
            r = (np.linalg.norm(P[:, :, None] - Z[None, None], axis=3).min((1, 2)) <= size)
        return r

    def _straighten(self):
        """Straight sides for the inverted tet10: number of nodes, largest distance from the surface and its place, or None."""
        from .elements import _jac, _poly, _rule
        c, X = self.solid_cells.get("tet10"), np.array(self.nodes)
        if c is None:
            return None
        nodes = _poly("tet10")[1]
        pts, dim = np.vstack([nodes, _rule("tet")[0]]), self._m.owners[:, 0]
        ends = [tuple(np.flatnonzero(np.abs(nodes[:4] + nodes[:4][:, None] - 2 * p).sum(2).min(1) < 1e-9)) for p in nodes[4:]]
        done, far, at = np.zeros(len(X), bool), 0., None
        for _ in range(20):
            b = c[_jac("tet10", X, c, pts).min(1) <= 0]
            q = np.unique(np.concatenate([np.stack([b[:, 4 + k], b[:, i], b[:, j]], 1) for k, (i, j) in enumerate(ends)]), axis=0)
            q = q[(dim[q[:, 0]] < 3) & ~done[q[:, 0]]]
            q = q[np.unique(q[:, 0], return_index=True)[1]]
            if not len(q):
                break
            Y = (X[q[:, 1]] + X[q[:, 2]]) / 2
            d = np.linalg.norm(Y - X[q[:, 0]], axis=1)
            if d.max() > far:
                far, at = d.max(), X[q[d.argmax(), 0]]
            X[q[:, 0]], done[q[:, 0]] = Y, True
            self._m.straighten(q.tolist())
        return (int(done.sum()), far, at) if at is not None else None

    def _bad_cells(self, least=0.0):
        """Corners of the quadratic tetrahedra whose smallest Jacobian is at most `least` times the largest, shape (n, 4, 3); if `least` is not zero, without those that are not inverted and that no size helps."""
        c = self.solid_cells.get("tet10")
        if c is None or not len(c):
            return np.zeros((0, 4, 3))
        low, high = self._jacobian_range("tet10")
        i = np.flatnonzero(low <= least * high)
        P = np.array(self.nodes)[c[i, :4]]
        return P[(low[i] <= 0) | ~self._hopeless(P)] if least > 0 else P

    def _inverted_elsewhere(self):
        """Inverted elements farther than their own size from where the shape touches itself."""
        from .elements import _jac, _poly, _rule
        if not self.solid_cells:
            return self.n_inverted
        X, P, n = self.nodes, self.nodes[self._m.touch], 0
        for k, c in self.solid_cells.items():
            kind, nodes, _ = _poly(k)
            x = X[c[_jac(k, X, c, np.vstack([nodes, _rule(kind)[0]])).min(1) <= 0]]
            n += sum(np.linalg.norm(y[:, None] - P, axis=2).min() > np.linalg.norm(np.ptp(y, axis=0)) for y in x)
        return int(n)

    def __repr__(self):
        return f"<{'FEMesh' if self._sets is None else 'ArrayMesh'} {len(self.nodes)} nodes, " + ", ".join(f"{len(c)} {k}" for k, c in self.cells.items()) + ">"

    @staticmethod
    def _name(dim, a):
        n = a.shape[1]
        return {1: {2: "line2", 3: "line3"}, 2: {3: "tri3", 6: "tri6", 4: "quad4", 8: "quad8", 9: "quad9"},
                3: {4: "tet4", 10: "tet10", 8: "hex8", 20: "hex20", 6: "wedge6", 15: "wedge15", 5: "pyramid5", 13: "pyramid13"}}[dim][n]

    def _group(self, dim, arrays):
        d = {}
        for a in arrays:
            d.setdefault(self._name(dim, a), []).append(a)
        return {k: np.vstack(v) for k, v in d.items()}

    @property
    def cells(self):
        """Elements of the highest dimension.

        See :doc:`/guide/08_meshing`.

        Returns
        -------
        dict
            ``{type: connectivity}``, integer arrays of shape (n_elements, n_nodes_per_element) with 0-based node indices.

        See Also
        --------
        solid_cells, surface_cells, line_cells, cells_of

        Examples
        --------
        >>> import structcad as sc
        >>> mesh = sc.Model().box(2, 1, 1).mesh(1.0, element='hex')
        >>> {k: v.shape for k, v in mesh.cells.items()}
        {'hex8': (2, 8)}
        """
        return self.solid_cells or self.surface_cells or self.line_cells

    @property
    def solid_cells(self):
        """Elements of the solids.

        Returns
        -------
        dict
            ``{type: connectivity}`` as in :attr:`cells`; empty without solids.
        """
        return self._group(3, [a for s in self._v for a in s])

    @property
    def surface_cells(self):
        """Elements on all faces, also on those of solids.

        Returns
        -------
        dict
            ``{type: connectivity}`` as in :attr:`cells`.
        """
        return self._group(2, [*self._t.values(), *self._q.values()])

    @property
    def line_cells(self):
        """Elements on all edges, also on those of faces.

        Returns
        -------
        dict
            ``{type: connectivity}`` as in :attr:`cells`.
        """
        return self._group(1, self._e.values())

    def cells_of(self, entity):
        """Elements on a part of the shape, e.g. for loads.

        Parameters
        ----------
        entity : Face, Edge, Shape or str
            Part of the meshed shape: a face, an edge, a solid or a tag, as in :meth:`rows_of`.

        Returns
        -------
        dict
            ``{type: connectivity}`` as in :attr:`cells`.

        See Also
        --------
        nodes_of
        rows_of : Their numbers instead of their nodes.
        """
        from .api import Edge, Face
        if isinstance(entity, (Edge, Face)):
            i = _on(self.shape, type(entity), entity)
            if isinstance(entity, Edge):
                return self._group(1, [self._e[i]])
            return self._group(2, [d[i] for d in (self._t, self._q) if i in d])
        rows = self.rows_of(entity)
        every = {**self.line_cells, **self.surface_cells, **self.solid_cells}
        return {k: every[k][r] for k, r in rows.items()}

    @functools.cached_property
    def _places(self):
        """For edges, faces and solids: ``{number: [(type, first row, end)]}``, the rows of their elements in line_cells, surface_cells and solid_cells."""
        out = []
        for dim, blocks in ((1, self._e.items()), (2, [q for d in (self._t, self._q) for q in d.items()]), (3, [(i, c) for i, v in enumerate(self._v) for c in v])):
            end, own = {}, {}
            for i, c in blocks:
                k = self._name(dim, c)
                a = end.get(k, 0)
                end[k] = a + len(c)
                own.setdefault(i, []).append((k, a, end[k]))
            out.append(own)
        return out

    @functools.cached_property
    def _solid_numbers(self):
        """Numbers of the solids by the sorted numbers of their faces."""
        b = self.shape._b
        return {tuple(sorted(f for shell in b.shells(i) for f, _ in shell)): i for i in range(b.n_solids)}

    def _solids_of(self, entity):
        """Numbers of the solids of a shape among those of the mesh."""
        faces = lambda b, i: tuple(sorted(f for shell in b.shells(i) for f, _ in shell))
        if entity.model is not self.model:
            raise ValueError(f"{entity!r} belongs to another model")
        mine, b = self._solid_numbers, entity._b
        if not b.n_solids:
            raise ValueError(f"a solid is needed, not {entity!r}: for sheets and wires give a face, an edge or a tag")
        own = [faces(b, i) for i in range(b.n_solids)]
        for k in own:
            if k not in mine:
                raise ValueError(f"{entity!r} is no solid of the meshed shape, which has {len(mine)}: take it from mesh.shape.solids")
        return sorted({mine[k] for k in own})

    def rows_of(self, entity):
        """Which elements belong to a part of the shape, as rows of the arrays of elements.

        See :doc:`/guide/08_meshing`.

        Parameters
        ----------
        entity : Face, Edge, Shape or str
            A face or an edge of the meshed shape; one of its solids, from ``mesh.shape.solids``; or a name: ``"part:0"``, ``"part:1"``, ... for the solids by their place,
            a tag of faces, or several as in :meth:`~structcad.Shape.faces_with`, and if no face has the tag, a tag of edges.

        Returns
        -------
        dict
            ``{type: rows}``, ascending. They count in :attr:`line_cells` for an edge, in :attr:`surface_cells` for faces and in :attr:`solid_cells` for solids. In the mesh of
            a sheet the rows of a face are therefore rows of :attr:`cells`, the elements of the highest dimension.

        Raises
        ------
        KeyError
            If nothing has the tag.
        ValueError
            If the entity does not belong to the meshed shape.
        TypeError
            If it is none of these.

        See Also
        --------
        cells_of : The elements themselves.
        nodes_of
        structcad.structural.mesh_sets : All tags at once.
        structcad.io.numbering : Numbers of the elements in a file.

        Notes
        -----
        Every element belongs to one edge, one face or one solid. A result for each element, such as :meth:`sizes`, is taken apart with these rows.

        Examples
        --------
        The area of one of two joined sheets, from the elements:

        >>> import structcad as sc
        >>> m = sc.Model()
        >>> tee = m.rect(4, 2).tag("skin").fragment(m.rect(4, 1, origin=(0, 1, 0), normal=(0, -1, 0)).tag("web"))
        >>> mesh = tee.mesh(1.0, element="quad")
        >>> area = mesh.sizes()
        >>> round(float(sum(area[k][r].sum() for k, r in mesh.rows_of("web").items())), 9)
        4.0
        """
        from .api import Edge, Face, Shape
        if isinstance(entity, str):
            solids, k = self.shape._b.n_solids, entity[5:]
            if entity.startswith("part:") and k.isdecimal() and k == str(int(k)) and int(k) < solids:
                dim, own = 3, [int(k)]
            else:
                E = self.shape.faces_with(entity)
                dim, own = 2 if E else 1, [e.index for e in E or self.shape.edges_with(entity)]
                if not own:
                    raise KeyError(f"no face or edge has the tag {entity!r}" + (f"; the solids are 'part:0' to 'part:{solids - 1}'" if solids else ""))
        elif isinstance(entity, Shape):
            dim, own = 3, self._solids_of(entity)
        elif isinstance(entity, (Edge, Face)):
            dim, own = 1 if isinstance(entity, Edge) else 2, [_on(self.shape, type(entity), entity)]
        else:
            raise TypeError(f"{_asked('rows_of')}(): a Face, an Edge, a solid or a tag is needed, not {type(entity).__name__}")
        out = {}
        for i in own:
            for k, a, b in self._places[dim - 1].get(i, ()):
                out.setdefault(k, []).append(np.arange(a, b))
        return {k: np.sort(np.concatenate(r)) for k, r in out.items()}

    def normals_at(self, face, X=None, *, feet=False, **params):
        r"""Unit normals of the exact surface of a face next to points, and the distances of the points from it.

        See :doc:`/guide/08_meshing`.

        Parameters
        ----------
        face : Face
            Face of the meshed shape.
        X : array_like, optional
            Points, shape (n, 3). By default the nodes on the face, in the order of ``nodes_of(face)``.
        feet : bool, optional
            Return the nearest points of the surface as well. False by default.
        **params
            Parameter values of the surface, as in :meth:`morph`. By default those of the mesh.

        Returns
        -------
        normals : numpy.ndarray
            Shape (n, 3). They have the direction of :attr:`structcad.api.Face.normal`: for a face from ``mesh.shape.faces`` out of the solid, for a sheet that of the chart,
            which is also the direction in which the nodes of its elements run around. Zero where the surface has no normal, as at the tip of a cone.
        distances : numpy.ndarray
            Distance of every point from the surface, not negative, shape (n,).
        feet : numpy.ndarray
            Only with `feet`: the points of the surface to which the distances belong, shape (n, 3). Beyond the end of a spline surface they do not follow from the other results.

        Raises
        ------
        KeyError
            If a parameter is unknown.
        ValueError
            If the face does not belong to the meshed shape, or has no surface for these parameters.
        TypeError
            If `face` is not a face.

        See Also
        --------
        structcad.api.Shape.stations : Points along an edge with normals as expressions, which have derivatives.
        structcad.api.Shape.distances : Distances from the faces with their borders, with derivatives.

        Notes
        -----
        The point :math:`S(u, v)` of the surface with :math:`(x - S) \cdot S_u = (x - S) \cdot S_v = 0` is found by Newton's method, and the normal is that of
        :math:`S_u \times S_v` there. The surface is asked without the borders of the face. What lies beyond them depends on :attr:`structcad.api.Face.type`:

        - planes, cylinders, spheres and tori have no end, so a point beside the face can have the distance zero;
        - a cone ends at its tip. For a point beyond it the tip is the nearest point, with the normal zero;
        - a spline surface (``"nurbs"``) ends where its splines end, which is at the border of the face or farther out. For a point beyond the end the nearest point on this end counts. The distance
          is measured to it and the normal is that of the surface there, so the way from the surface to the point does not follow the normal. `feet` shows this: beyond the end, and only there,
          ``x - feet`` is not parallel to the normal.

        The surface is that of the shape for the parameters: in a mesh from :meth:`deformed` that before the deformation, so the distances of its nodes are not zero.
        A list of points that follow each other closely is the fastest, as each search begins at the last result.

        Examples
        --------
        Nodes of a cylinder of the radius 2, and a point 0.5 outside of it:

        >>> import numpy as np
        >>> import structcad as sc
        >>> m = sc.Model(r=2.0)
        >>> mesh = m.circle(m["r"]).extrude(3).mesh(0.5)
        >>> f = mesh.shape.faces[0]
        >>> n, d = mesh.normals_at(f)
        >>> x = mesh.nodes[mesh.nodes_of(f)] * (1, 1, 0)
        >>> bool(np.allclose(abs((n * x).sum(1)), 2)), bool(d.max() < 1e-12)
        (True, True)
        >>> print(mesh.normals_at(f, [(0, 2.5, 1)])[1].round(9), mesh.normals_at(f, [(0, 2.5, 1)], r=2.25)[1].round(9))
        [0.5] [0.25]
        """
        from .api import Face
        if not isinstance(face, Face):
            raise TypeError(f"normals_at(): face: a Face is needed, not {type(face).__name__}; those with a tag are mesh.shape.faces_with(tag)")
        if not isinstance(feet, (bool, np.bool_)):
            raise TypeError(f"normals_at(): feet: True or False is needed, not {feet!r}; a parameter with this name cannot be given here")
        i, p = _on(self.shape, Face, face), self._pv(params)
        if X is None:
            X = (self._m.morph(p) if params else self.nodes)[self.nodes_of(face)]
        X = np.asarray(X, float)
        if X.ndim != 2:
            raise ValueError(f"normals_at(): X: points of the shape (n, 3) are needed, not {X.shape}")
        n, d, S = self._m.normals(i, X, p)
        if not np.isfinite(d).all():
            raise ValueError(f"normals_at(): {face!r} has no surface for the parameters {', '.join(f'{k}={v:g}' for k, v in zip(self.names, p))}: it has collapsed")
        n = n if face._side > 0 else 0.0 - n
        return (n, d, S) if feet else (n, d)

    @property
    def periodic(self):
        """Pairs of nodes on opposite faces.

        Returns
        -------
        list of numpy.ndarray
            One array for each entry of the option ``periodic`` of the mesh, shape (n_pairs, 2): the nodes of the first side in ascending order and
            their partners on the second. A node on an edge of a cube is in several of them.

        See Also
        --------
        mesh_shape

        Examples
        --------
        >>> import numpy as np
        >>> import structcad as sc
        >>> m = sc.Model(L=2.0)
        >>> cell = m.box(m["L"], 1, 1) - m.sphere(0.4, center=(0, 0.5, 0.5)) - m.sphere(0.4, center=(m["L"], 0.5, 0.5))
        >>> mesh = cell.mesh(0.3, periodic=[("xmin", "xmax"), ("ymin", "ymax"), ("zmin", "zmax")])
        >>> a, b = mesh.periodic[0].T
        >>> bool(np.allclose(mesh.nodes[b] - mesh.nodes[a], (2, 0, 0), atol=1e-12))
        True
        """
        return list(self._m.same)

    def nodes_of(self, entity):
        """Nodes on a part of the shape, e.g. for supports.

        See :doc:`/guide/08_meshing`.

        Parameters
        ----------
        entity : Face, Edge, Vertex or str
            Part of the meshed shape, or a tag of faces, or several as in :meth:`~structcad.Shape.faces_with`; if no face has the tag, a tag of edges.

        Returns
        -------
        numpy.ndarray
            Sorted node indices. The nodes on the boundary of a face or an edge are included.

        Raises
        ------
        KeyError
            If no face or edge has the tag.

        See Also
        --------
        cells_of

        Examples
        --------
        >>> import structcad as sc
        >>> mesh = sc.Model().box(1, 1, 1).mesh(0.5)
        >>> n = mesh.nodes_of("zmax")
        >>> bool((mesh.nodes[n, 2] == 1).all())
        True
        """
        from .api import Vertex
        if isinstance(entity, str):
            E = self.shape.faces_with(entity) or self.shape.edges_with(entity)
            if not E:
                raise KeyError(f"no face or edge has the tag {entity!r}")
            return np.unique(np.concatenate([self.nodes_of(e) for e in E]))
        if isinstance(entity, Vertex):
            o = self._m.owners
            return np.where((o[:, 0] == 0) & (o[:, 1] == _on(self.shape, Vertex, entity)))[0]
        return np.unique(np.concatenate([c.ravel() for c in self.cells_of(entity).values()]))

    # -- derivatives of the node positions
    def _pv(self, params):
        bad = set(params) - set(self.names)
        if bad:
            raise KeyError(f"unknown parameters {sorted(bad)}: the model has {', '.join(self.names) or 'none'}")
        for k, v in params.items():
            plain(value)(v, f"the value of the parameter {k!r}")
        return [float(params.get(k, v)) for k, v in zip(self.names, self.p)]

    def _at(self, X):
        """Node coordinates given by the user, or the initial ones."""
        if X is None:
            return self.nodes
        X = np.asarray(X, float)
        if X.shape != self.nodes.shape:
            raise ValueError(f"node coordinates of the shape {self.nodes.shape} are needed, not {X.shape}")
        return X

    def morph(self, **params):
        """Move the nodes to other parameter values with the same connectivity.

        See :doc:`/guide/09_gradients`.

        Parameters
        ----------
        **params
            New values by parameter name. The others keep the values for which the mesh was made.

        Returns
        -------
        numpy.ndarray
            Node coordinates, shape (n_nodes, 3). The mesh itself is not changed.

        Raises
        ------
        KeyError
            If a parameter is unknown.

        See Also
        --------
        jacobian, vjp
        structcad.api.Shape.rebuild : Other parameter values with a new topology.

        Notes
        -----
        See the notes of :class:`FEMesh`. The nodes follow the exact shape as long as its topology stays the same, with one exception: at a fillet or a hole on a spline
        face the place on that face is followed to the third order of its motion in the chart. The derivatives are exact there, but the values differ from those of a
        rebuilt shape by the fourth power of the change: ten times less change gives ten thousand times less error. Use :meth:`Shape.rebuild` for larger steps.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(L=4.0)
        >>> mesh = m.box(m['L'], 2, 1).mesh(1.0)
        >>> float(mesh.morph(L=5.0)[:, 0].max()), float(mesh.nodes[:, 0].max())
        (5.0, 4.0)
        """
        p = self._pv(params)
        X = self._m.morph(p)
        n = self._turned(X)
        if n > self._turned0:
            _warn(f"morph: {n} elements have no positive volume for these parameters: the change is too large for this mesh, make a new one")
        k = id(X)
        self._moved[k] = (weakref.ref(X, lambda _, d=self._moved: d.pop(k, None)), p)
        return X

    @functools.cached_property
    def _turned0(self):
        return self._turned(np.asarray(self.nodes))

    def _turned(self, X):
        """Number of solid elements with a corner that is not positive, from the edges at the corners."""
        E = {"tet": ((0, 1, 2, 3),), "hex": ((0, 1, 3, 4), (1, 2, 0, 5), (2, 3, 1, 6), (3, 0, 2, 7), (4, 7, 5, 0), (5, 4, 6, 1), (6, 5, 7, 2), (7, 6, 4, 3)), "wed": ((0, 1, 2, 3), (1, 2, 0, 4), (2, 0, 1, 5), (3, 5, 4, 0), (4, 3, 5, 1), (5, 4, 3, 2)), "pyr": ((0, 1, 3, 4), (1, 2, 0, 4), (2, 3, 1, 4), (3, 0, 2, 4))}
        n = 0
        for k, c in self.solid_cells.items():
            bad = np.zeros(len(c), bool)
            for i, *q in E[k[:3]]:
                a, b, d = (X[c[:, j]] - X[c[:, i]] for j in q)
                bad |= (a[:, 0] * (b[:, 1] * d[:, 2] - b[:, 2] * d[:, 1]) + a[:, 1] * (b[:, 2] * d[:, 0] - b[:, 0] * d[:, 2]) + a[:, 2] * (b[:, 0] * d[:, 1] - b[:, 1] * d[:, 0])) <= 0
            n += int(bad.sum())
        return n

    def jacobian(self, **params):
        r"""Derivatives of the node positions with respect to all parameters.

        See :doc:`/guide/09_gradients`.

        Parameters
        ----------
        **params
            Parameter values at which to differentiate, as in :meth:`morph`. By default those of the mesh.

        Returns
        -------
        numpy.ndarray
            :math:`\partial X/\partial p`, shape (n_nodes, 3, n_params), with the parameters in the order of ``names``.

        Raises
        ------
        KeyError
            If a parameter is unknown.

        Warns
        -----
        DegenerateTopologyWarning
            If derivatives with respect to some parameters are not valid.

        See Also
        --------
        sensitivity : One parameter.
        vjp : Gradient of a function of the nodes, faster for many parameters.

        Notes
        -----
        This is the exact derivative of :meth:`morph`, not a finite difference. The derivatives of the geometry are computed by
        forward differentiation. In the faces and solids, the same harmonic problem as for the motion is solved, with the
        derivatives of the boundary nodes as data: one solution per parameter.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(a=2.0)
        >>> mesh = m.rect(m["a"], 1).mesh(0.5)
        >>> dX = mesh.jacobian()
        >>> print(round(float(abs(dX[:, 0, 0] - mesh.nodes[:, 0] / 2).max()), 9))
        0.0
        """
        self.shape._warn_degenerate()
        return self._m.jacobian(self._pv(params))

    def sensitivity(self, name, **params):
        r"""Derivatives of the node positions with respect to one parameter.

        See :doc:`/guide/09_gradients`.

        Parameters
        ----------
        name : str
            Name of the parameter.
        **params
            Parameter values at which to differentiate, as in :meth:`morph`.

        Returns
        -------
        numpy.ndarray
            :math:`\partial X/\partial p_k`, shape (n_nodes, 3).

        Raises
        ------
        KeyError
            If ``name`` or another parameter is unknown.

        See Also
        --------
        jacobian : All parameters; it is computed here as well.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(L=4.0)
        >>> mesh = m.box(m['L'], 2, 1).mesh(1.0)
        >>> bool(abs(mesh.sensitivity('L')[:, 0] - mesh.nodes[:, 0] / 4).max() < 0.2)      # nearly a uniform stretch
        True
        """
        if name not in self.names:
            raise KeyError(f"unknown parameters {[name]}: the model has {', '.join(self.names) or 'none'}")
        return self.jacobian(**params)[:, :, self.names.index(name)]

    def vjp(self, dJdX, **params):
        r"""Gradient with respect to the parameters of a function of the nodes.

        See :doc:`/guide/09_gradients`.

        Parameters
        ----------
        dJdX : array_like
            Derivatives :math:`\partial J/\partial X` of a scalar with respect to the node coordinates, shape (n_nodes, 3), e.g.
            from a finite element solver.
        **params
            Parameter values at which to differentiate, as in :meth:`morph`. They must be those at which ``dJdX`` was computed.

        Returns
        -------
        numpy.ndarray
            :math:`dJ/dp`, shape (n_params,).

        Raises
        ------
        KeyError
            If a parameter is unknown.
        ValueError
            If ``dJdX`` does not have the shape of the nodes.

        Warns
        -----
        DegenerateTopologyWarning
            If derivatives with respect to some parameters are not valid.

        See Also
        --------
        jacobian

        Notes
        -----
        The result is

        .. math::

            \frac{dJ}{dp_k} = \sum_{n,i} \frac{\partial J}{\partial X_{ni}} \frac{\partial X_{ni}}{\partial p_k} .

        The matrix :math:`\partial X/\partial p` is not formed. With the harmonic problem
        :math:`K_{ii} X_i = -K_{ib} X_b` for the inner nodes :math:`i` and the boundary nodes :math:`b`, the adjoint problem
        :math:`K_{ii}^T \lambda = \partial J/\partial X_i` moves the load to the boundary,
        :math:`\partial J/\partial X_b - K_{ib}^T \lambda`. It is solved once for each solid and each face, for any number of
        parameters. This is the reverse mode of differentiation [1]_ for the harmonic maps; the geometry is differentiated forward.

        References
        ----------
        .. [1] A. Griewank and A. Walther, *Evaluating Derivatives: Principles and Techniques of Algorithmic Differentiation*,
           2nd ed., SIAM, 2008. doi:10.1137/1.9780898717761

        Examples
        --------
        The sum of the x coordinates grows by the sum of x/a:

        >>> import numpy as np
        >>> import structcad as sc
        >>> m = sc.Model(a=2.0)
        >>> mesh = m.rect(m["a"], 1).mesh(0.5)
        >>> g = np.zeros_like(mesh.nodes)
        >>> g[:, 0] = 1
        >>> print(abs(float(mesh.vjp(g)[0] - mesh.nodes[:, 0].sum() / 2)) < 1e-9)
        True
        """
        self.shape._warn_degenerate()
        return np.array(self._m.adjoint(self._pv(params), np.asarray(dJdX, float)))

    # -- results of an analysis
    def _no_pyramids(self):
        if any(k.startswith("pyramid") for k in self.solid_cells):
            raise ValueError("fields and deformed meshes with pyramids are not supported: use one type of element for all solids")

    def _reference(self):
        """Mesh on the undeformed geometry."""
        return self

    def field(self, values, dvalues=None):
        """Nodal values as a function on the part.

        See :doc:`/deformed`.

        Parameters
        ----------
        values : array_like
            Scalars, vectors or tensors at the nodes, shape (n_nodes, ...), e.g. the displacements of an analysis.
        dvalues : array_like, optional
            Their total derivatives with respect to the parameters, shape (n_nodes, ..., n_params).

        Returns
        -------
        structcad.deformed.NodalField
            Field with values and gradients at any point, transfer to other meshes, and use in :meth:`structcad.api.Shape.deformed`.

        See Also
        --------
        nodal : Values in the order of an exported file.
        deformed

        Examples
        --------
        >>> import structcad as sc
        >>> mesh = sc.Model().box(1, 1, 1).mesh(0.5)
        >>> print(mesh.field(mesh.nodes[:, 2])([(0.1, 0.2, 0.3)]).round(9))
        [0.3]
        """
        self._no_pyramids()
        from .deformed import NodalField
        return NodalField(self, values, dvalues)

    def deformed(self, U, scale=1.0, dU=None, inner=None, steps=1):
        """Mesh with moved nodes.

        See :doc:`/deformed`.

        Parameters
        ----------
        U : array_like or NodalField
            Displacements of the nodes, shape (n_nodes, 3). Nodes without a displacement are marked with NaN if ``inner`` is given.
        scale : float, optional
            Factor of the displacements, 1 by default.
        dU : array_like, optional
            Total derivatives of ``U`` with respect to the parameters, shape (n_nodes, 3, n_params).
        inner : {None, "harmonic", "elastic"}, optional
            None, the default, takes the displacements of all nodes. Otherwise only those on the boundary of the part count, and the inner nodes
            follow by harmonic or elastic smoothing. This also repairs elements that would be turned inside out.
        steps : int, optional
            Number of steps of the smoothing, 1 by default. More steps keep the elements valid in larger deformations.

        Returns
        -------
        structcad.deformed.DeformedMesh
            Mesh with the same elements, tags and links to the geometry.

        See Also
        --------
        structcad.deformed.DeformedMesh : Theory and derivatives.
        structcad.api.Shape.deformed : Deformed geometry.

        Examples
        --------
        The top of a block moves sideways; the inner nodes follow:

        >>> import numpy as np
        >>> import structcad as sc
        >>> mesh = sc.Model().box(1, 1, 1).mesh(0.25)
        >>> d = mesh.deformed(mesh.nodes[:, [2]] * (0.5, 0, 0), inner="elastic")
        >>> print(len(d.inverted), round(d.measure(), 9))
        0 1.0
        """
        self._no_pyramids()
        from .deformed import DeformedMesh, NodalField
        if isinstance(U, NodalField):
            U, dU = U.values, U.dvalues if dU is None else dU
        return DeformedMesh(self, U, scale, dU, inner, steps)

    @property
    def numbers(self):
        """Node indices in the order of the exported files.

        Returns
        -------
        numpy.ndarray
            ``numbers[k]`` is the index in :attr:`nodes` of the node with the number ``k + 1`` in ``.inp``, ``.bdf`` and ``.msh`` files, and of the
            point ``k`` in ``.vtk`` files.

        See Also
        --------
        reorder

        Notes
        -----
        Only nodes that belong to elements are written. If all nodes do, as usual, this is 0, 1, 2 and so on.
        """
        from .io import _used
        return _used(self)[0]

    def reorder(self, values, numbers=None, first=1):
        """Put results of another program into the order of the nodes.

        Parameters
        ----------
        values : array_like
            One row per node, shape (n, ...).
        numbers : array_like of int, optional
            Node numbers of the rows, in any order. By default the rows have the order of the exported file.
        first : int, optional
            Number of the first node: 1, the default, for ``.inp``, ``.bdf`` and ``.msh``, 0 for the points of ``.vtk``.

        Returns
        -------
        numpy.ndarray
            Values for :meth:`field` or :meth:`deformed`, shape (n_nodes, ...). Nodes without a row are NaN.

        Raises
        ------
        ValueError
            If a number does not exist or is given twice, or if there are too many or too few rows without numbers.

        See Also
        --------
        numbers

        Examples
        --------
        >>> import structcad as sc
        >>> mesh = sc.Model().box(1, 1, 1).mesh(1.0)
        >>> U = mesh.reorder([[0.1, 0, 0], [0.2, 0, 0]], numbers=[3, 1])
        >>> print(U[2, 0], U[0, 0])
        0.1 0.2
        """
        n, v = self.numbers, np.asarray(values, float)
        i = np.arange(len(v)) if numbers is None else np.asarray(numbers, int) - first
        if numbers is None and len(v) != len(n):
            raise ValueError(f"{len(v)} rows for the {len(n)} nodes of the file; give their node numbers")
        if len(i) != len(v):
            raise ValueError(f"{len(i)} node numbers for {len(v)} rows")
        if len(i) and (i.min() < 0 or i.max() >= len(n)):
            raise ValueError(f"node {(i.min() if i.min() < 0 else i.max()) + first} does not exist: the file has the nodes {first} to {len(n) - 1 + first}")
        if len(np.unique(i)) != len(i):
            raise ValueError("a node number is given twice")
        r = np.full((len(self.nodes),) + v.shape[1:], np.nan)
        r[n[i]] = v
        return r

    def imperfection(self, modes, amplitude):
        r"""Displacements of geometric imperfections from buckling or vibration modes.

        Parameters
        ----------
        modes : array_like or list of array_like
            One mode, shape (n_nodes, 3), or several. More columns, for example rotations, are ignored.
        amplitude : float or list of float
            Largest displacement of each mode, usually a fraction of the thickness. The sign gives the direction.

        Returns
        -------
        numpy.ndarray
            Displacements for :meth:`deformed` or, with :meth:`field`, for :meth:`structcad.api.Shape.deformed`, shape (n_nodes, 3).

        Raises
        ------
        ValueError
            If the numbers of modes and amplitudes differ, or if a mode is zero or has the wrong shape.

        Notes
        -----
        A mode :math:`\phi_i` has no scale of its own. It is divided by its largest nodal displacement,

        .. math::

            U = \sum_i a_i \, \frac{\phi_i}{\max_n |\phi_i(X_n)|} .

        The largest displacement of a sum of modes is in general smaller than the sum of the amplitudes.

        Examples
        --------
        >>> import numpy as np
        >>> import structcad as sc
        >>> mesh = sc.Model().rect(1, 1).mesh(0.25)
        >>> x, y, z = mesh.nodes.T
        >>> U = mesh.imperfection(np.c_[0 * x, 0 * x, 7 * np.sin(np.pi * x) * np.sin(np.pi * y)], 0.01)
        >>> print(round(float(abs(U).max()), 9))
        0.01
        """
        M = [modes] if isinstance(modes, np.ndarray) and modes.ndim == 2 else list(modes)
        a = np.atleast_1d(np.asarray(amplitude, float))
        if len(M) != len(a):
            raise ValueError(f"{len(M)} modes, but {len(a)} amplitudes")
        U, i = np.zeros((len(self.nodes), 3)), self.numbers
        for k, (q, z) in enumerate(zip(M, a)):
            q = np.asarray(q, float)
            if q.ndim != 2 or len(q) != len(U) or q.shape[1] < 3:
                raise ValueError(f"mode {k} must have shape ({len(U)}, 3), not {q.shape}")
            big = np.linalg.norm(q[i, :3], axis=1).max()
            if not big > 0:
                raise ValueError(f"mode {k} has no displacements or values that are not numbers")
            U[i] += z / big * q[i, :3]
        return U

    # -- checks
    def measure(self, X=None):
        """Length, area or volume of the elements.

        See :doc:`/guide/08_meshing`.

        Parameters
        ----------
        X : numpy.ndarray, optional
            Node coordinates, e.g. from :meth:`morph`. By default the initial ones.

        Returns
        -------
        float
            Sum over the elements of the highest dimension.

        Raises
        ------
        ValueError
            If ``X`` does not have the shape of ``nodes``.

        See Also
        --------
        sizes : Element by element.
        structcad.elements.measure : The integration.

        Examples
        --------
        >>> import structcad as sc
        >>> round(sc.Model().box(4, 2, 1).mesh(1.0).measure(), 9)
        8.0
        """
        from .elements import measure
        return measure(self._at(X), self.cells)

    def sizes(self, X=None, dX=None):
        """Length, area or volume of every element, also of quadratic ones.

        See :doc:`/guide/08_meshing`.

        Parameters
        ----------
        X : numpy.ndarray, optional
            Node coordinates, e.g. from :meth:`morph`. By default the initial ones.
        dX : numpy.ndarray, optional
            Derivatives of the coordinates, shape (n_nodes, 3, n_params), from :meth:`jacobian`.

        Returns
        -------
        dict
            ``{type: sizes}`` in the order of :attr:`cells`.
        dict
            Only with `dX`: ``{type: derivatives}``, shape (n_elements, n_params).

        Raises
        ------
        ValueError
            If ``X`` or ``dX`` does not fit to ``nodes``.

        See Also
        --------
        structcad.elements.sizes : The integration, also for ``mesh.surface_cells`` of a solid.
        measure : Their sum.
        rows_of : Which of them belong to a face, a solid or a tag.

        Examples
        --------
        Three bars of the length L / 3:

        >>> import structcad as sc
        >>> m = sc.Model(L=6.0)
        >>> mesh = m.line((0, 0, 0), (m["L"], 0, 0)).mesh(2.0)
        >>> s, ds = mesh.sizes(dX=mesh.jacobian())
        >>> s["line2"].round(9).tolist(), ds["line2"][:, 0].round(9).tolist()
        ([2.0, 2.0, 2.0], [0.333333333, 0.333333333, 0.333333333])
        """
        from .elements import sizes
        return sizes(self._at(X), self.cells, dX)

    def heights(self, X=None):
        """Smallest height of every element, which sets the time step of an explicit analysis.

        See :doc:`/guide/08_meshing`.

        Parameters
        ----------
        X : numpy.ndarray, optional
            Node coordinates, e.g. from :meth:`morph`. By default the initial ones.

        Returns
        -------
        dict
            ``{type: heights}`` in the order of :attr:`cells`.

        Raises
        ------
        ValueError
            If ``X`` does not fit to ``nodes``.

        See Also
        --------
        structcad.elements.heights : The definition.
        quality : Angles and Jacobians.

        Examples
        --------
        The elements of a plate with a hole that are lower than two thirds of the size, and the middle of the lowest one:

        >>> import structcad as sc
        >>> m = sc.Model()
        >>> M = (m.rect(150, 100) - m.disk(25, (75, 50, 0))).mesh(15., element="quad")
        >>> h = M.heights()["quad4"]
        >>> low = (h < 10).nonzero()[0]
        >>> middle = M.nodes[M.cells["quad4"][h.argmin()]].mean(0)
        >>> bool(len(low) > 0 and 25 < ((middle - (75, 50, 0))**2).sum()**.5 < 60)
        True
        """
        from .elements import heights
        return heights(self._at(X), self.cells)

    def quality(self, X=None, **params):
        """Quality of the elements.

        See :doc:`/guide/08_meshing`.

        Parameters
        ----------
        X : numpy.ndarray, optional
            Node coordinates, e.g. from :meth:`morph`. By default the initial ones.
        **params
            Parameter values that belong to ``X``. They are known for an array that :meth:`morph` returned; for a copy of it or
            another array give them here. By default those of the mesh.

        Returns
        -------
        dict
            ``{type: results}``, see :func:`structcad.elements.quality`.

        Raises
        ------
        KeyError
            If a parameter is unknown.
        ValueError
            If ``X`` does not have the shape of ``nodes``, or if the nodes of a surface mesh do not lie on the faces for these parameters.

        See Also
        --------
        structcad.elements.quality : Definition of the results.

        Notes
        -----
        An element of a surface is inverted where its normal points against the exact normal of the face, so elements that are
        folded over are counted.

        Examples
        --------
        >>> import structcad as sc
        >>> q = sc.Model().box(4, 2, 1).mesh(1.0, element='hex').quality()['hex8']
        >>> q['n'], q['inverted'], round(q['min_jacobian_ratio'], 9)
        (8, 0, 1.0)
        """
        from .elements import quality
        if params:
            self._pv(params)                                            # refuses unknown names
        if self.solid_cells or not self.surface_cells:
            return quality(self._at(X), self.cells)
        if X is None:
            X, p = self.nodes, self._pv(params)
        else:
            known = self._moved.get(id(X), (lambda: None, None))
            p = known[1] if known[0]() is X and not params else self._pv(params)
            X = self._at(X)
        size, ids = np.linalg.norm(np.ptp(X, axis=0)), {}

        def normals(f, Y, given=False):
            n, away, _ = self._m.normals(f, Y, p)
            if given and away.max() > 1e-6 * size:
                raise ValueError("the nodes do not lie on the faces for the parameters of the mesh: give the values that belong to them, quality(X, name=value)")
            return n
        for d in (self._t, self._q):
            for f, c in d.items():
                ids.setdefault(self._name(2, c), []).append((f, len(c)))
        return quality(X, self.cells, {k: (normals, v) for k, v in ids.items()})

    def export(self, path, **kw):
        """Write the mesh to a file; see :func:`structcad.io.export_mesh`.

        See :doc:`/guide/07_import_export`.

        Parameters
        ----------
        path : str or path-like
            File; its extension gives the format: ``.inp``, ``.bdf``, ``.nas``, ``.vtk`` or ``.msh``.
        **kw
            Options of the writer.

        Returns
        -------
        str or path-like
            ``path``.

        See Also
        --------
        structcad.io.export_mesh

        Examples
        --------
        >>> import tempfile, os
        >>> import structcad as sc
        >>> with tempfile.TemporaryDirectory() as d:
        ...     name = sc.Model().box(4, 2, 1).mesh(1.0).export(os.path.join(d, 'a.inp'))
        ...     with open(name) as f:
        ...         text = f.read()
        >>> 'NSET=ZMAX' in text.upper()
        True
        """
        from .io import export_mesh
        return export_mesh(self, path, **kw)

    def show(self, **kw):
        """Interactive view with nodal fields and vectors, see :func:`structcad.view.show_mesh`.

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
        >>> m = sc.Model(L=4.0)
        >>> view = m.box(m['L'], 2, 1).mesh(1.0).show(param='L')      # colours: speed of the nodes
        """
        from .view import show_mesh
        return show_mesh(self, **kw)


def _asked(name):
    """The public function that the user called, for a message: the outermost one of this package, or else `name`."""
    here, f = os.path.dirname(os.path.abspath(__file__)) + os.sep, sys._getframe(2)
    while f is not None and os.path.abspath(f.f_code.co_filename).startswith(here):
        if not f.f_code.co_name.startswith(("_", "<")) and not f.f_code.co_filename.endswith("arguments.py"):
            name = f.f_code.co_name
        f = f.f_back
    return name


def _needs_shape(name):
    def get(self):
        raise ValueError(f"{_asked(name)}: this mesh was made by from_arrays() and has no shape, which is needed here")
    return property(get, doc="""Refused, as there is no shape.

        Raises
        ------
        ValueError
            Always.
        """)


class ArrayMesh(FEMesh):
    """Mesh of nodes, elements and named sets without a shape, made by :func:`from_arrays`.

    See :doc:`/guide/08_meshing`.

    Parameters
    ----------
    nodes : array_like
        Coordinates, see :func:`from_arrays`.
    cells : dict
        Elements.
    sets : dict, optional
        Named sets.

    Attributes
    ----------
    nodes : numpy.ndarray
        Coordinates, shape (n_nodes, 3).
    names : list
        Empty: there are no parameters.

    See Also
    --------
    from_arrays, FEMesh

    Notes
    -----
    What works, with the names of the sets in the place of tags: :attr:`cells` and its parts by dimension, :meth:`nodes_of`, :meth:`cells_of`, :meth:`rows_of`, :meth:`sizes`, :meth:`measure`,
    :meth:`quality`, :attr:`numbers`, :meth:`reorder`, :meth:`imperfection`, :meth:`export` to ``.inp``, ``.bdf``, ``.vtk`` and ``.msh``, :func:`structcad.io.numbering`,
    :func:`structcad.structural.mesh_sets`, and pictures with a colour for each set: :meth:`show` and :meth:`structcad.render.Scene.add`. As for every mesh, a file holds the elements of the highest dimension (``.msh``: all) and their nodes; sets keep what is left of them there.

    All else needs the shape, its surfaces or its parameters, and is refused with a ValueError that names the function: :meth:`morph`, :meth:`jacobian` and the other derivatives,
    :meth:`normals_at`, :attr:`report`, :attr:`periodic`, :meth:`field`, :meth:`deformed`, and functions of other modules such as :func:`structcad.structural.nodal_loads`.
    """

    def __init__(self, nodes, cells, sets=None):
        X = np.array(nodes, float)
        if X.ndim != 2 or X.shape[1] != 3 or not np.isfinite(X).all():
            raise ValueError(f"from_arrays(): nodes: finite coordinates of the shape (n, 3) are needed" + (f", not {X.shape}" if X.ndim != 2 or X.shape[1] != 3 else f"; the node {np.flatnonzero(~np.isfinite(X).all(1))[0]} has others"))
        self.nodes, self.names, self.p, self._ranges, self._moved, self._cells = X, [], np.zeros(0), (None, {}), {}, ({}, {}, {})
        for k, c in cells.items():
            if k not in _PER:
                raise ValueError(f"from_arrays(): cells: unknown type of element {k!r}; there are {', '.join(_PER)}")
            c = np.array(c)
            if c.ndim != 2 or c.shape[1] != _PER[k] or c.dtype.kind not in "iu":
                raise ValueError(f"from_arrays(): cells: {k!r} needs whole numbers of the shape (n, {_PER[k]}), not {c.dtype} {c.shape}")
            if c.size and not 0 <= c.min() <= c.max() < len(X):
                raise ValueError(f"from_arrays(): cells: {k!r} has the node {c.min() if c.min() < 0 else c.max()}, but the {len(X)} nodes are numbered from 0 to {len(X) - 1}")
            if len(c):
                self._cells[{"l": 0, "t": 1, "q": 1}.get(k[0], 2) if k[:3] != "tet" else 2][k] = c.astype(int)
        if not any(self._cells):
            raise ValueError("from_arrays(): cells: at least one element is needed")
        self.element, self._sets, every = "/".join(self.cells), {}, {k: c for d in self._cells for k, c in d.items()}
        for name, s in (sets or {}).items():
            if not isinstance(name, str) or not name:
                raise TypeError(f"from_arrays(): sets: the name of a set is a text that is not empty, not {name!r}")
            if s is None:
                raise TypeError(f"from_arrays(): the set {name!r} is None: numbers of nodes or a dict of elements are needed; an empty list makes an empty set")
            if not isinstance(s, dict):
                s = {"nodes": s}
            elif not set(s) & {"nodes", "elements"}:
                s = {"elements": s}
            if bad := set(s) - {"nodes", "elements", "dim"}:
                raise ValueError(f"from_arrays(): the set {name!r} has the unknown entries {', '.join(sorted(map(str, bad)))}: 'nodes' and 'elements' are possible, or types of elements alone")
            rows = {}
            for k, r in s.get("elements", {}).items():
                if k not in every:
                    raise ValueError(f"from_arrays(): the set {name!r} has elements {k!r}, but the mesh has {', '.join(every)}")
                if len(np.ravel(r)):
                    rows[k] = _numbers(r, len(every[k]), f"the set {name!r}: {k}")
            if len(dims := {i + 1 for i, d in enumerate(self._cells) for k in rows if k in d}) > 1:
                raise ValueError(f"from_arrays(): the set {name!r} has elements of several dimensions, {', '.join(rows)}: make one set for each")
            n = s.get("nodes")
            n = _numbers(n, len(X), f"the set {name!r}: nodes") if n is not None else np.unique(np.concatenate([every[k][r].ravel() for k, r in rows.items()])) if rows else np.zeros(0, int)
            self._sets[name] = {"dim": dims.pop() if dims else 0, "nodes": n, "elements": rows}

    _m, _e, _t, _q, _v, _places, shape, model = (_needs_shape(k) for k in ("_m", "_e", "_t", "_q", "_v", "_places", "shape", "model"))
    solid_cells = property(lambda self: _copied(self._cells[2]), doc=FEMesh.solid_cells.__doc__)
    surface_cells = property(lambda self: _copied(self._cells[1]), doc="""Elements of surfaces that were given; see :attr:`FEMesh.surface_cells`.

        Returns
        -------
        dict
            ``{type: connectivity}``.
        """)
    line_cells = property(lambda self: _copied(self._cells[0]), doc="""Elements of lines that were given; see :attr:`FEMesh.line_cells`.

        Returns
        -------
        dict
            ``{type: connectivity}``.
        """)

    def _set(self, name):
        if not isinstance(name, str):
            raise TypeError(f"{_asked('sets')}(): this mesh has no shape: the name of a set is needed, not {type(name).__name__}")
        if name not in self._sets:
            raise KeyError(f"no set has the name {name!r}; there are {', '.join(map(repr, self._sets)) or 'none'}")
        return self._sets[name]

    def nodes_of(self, entity):
        """Nodes of a set.

        Parameters
        ----------
        entity : str
            Name of the set.

        Returns
        -------
        numpy.ndarray
            Sorted node indices.

        Raises
        ------
        KeyError
            If there is no such set.
        """
        return self._set(entity)["nodes"].copy()

    def rows_of(self, entity):
        """Elements of a set, as rows of the arrays of elements.

        Parameters
        ----------
        entity : str
            Name of the set.

        Returns
        -------
        dict
            ``{type: rows}`` as in :meth:`FEMesh.rows_of`; empty for a set of nodes.

        Raises
        ------
        KeyError
            If there is no such set.
        """
        return {k: r.copy() for k, r in self._set(entity)["elements"].items()}

    def quality(self, X=None):
        """Quality of the elements.

        Parameters
        ----------
        X : numpy.ndarray, optional
            Node coordinates. By default the initial ones.

        Returns
        -------
        dict
            ``{type: results}``, see :func:`structcad.elements.quality`. Without the exact normals of a shape, elements of surfaces that are folded over are not counted as inverted.
        """
        from .elements import quality
        return quality(self._at(X), self.cells)

    def field(self, values, dvalues=None):
        """Refused, as a field needs the shape.

        Parameters
        ----------
        values, dvalues : array_like
            See :meth:`FEMesh.field`.

        Raises
        ------
        ValueError
            Always.
        """
        raise ValueError("field: this mesh was made by from_arrays() and has no shape, which is needed here")

    def deformed(self, U, scale=1.0, dU=None, inner=None, steps=1):
        """Refused, as a deformed mesh follows a shape. For moved nodes use ``from_arrays(mesh.nodes + U, mesh.cells)``.

        Parameters
        ----------
        U, scale, dU, inner, steps : object
            See :meth:`FEMesh.deformed`.

        Raises
        ------
        ValueError
            Always.
        """
        raise ValueError("deformed: this mesh was made by from_arrays() and has no shape, which is needed here; for moved nodes use from_arrays(mesh.nodes + U, mesh.cells, sets)")


def _copied(cells):
    """New arrays, as every other mesh gives them: who changes them does not change the mesh."""
    return {k: c.copy() for k, c in cells.items()}


def _numbers(x, n, what):
    """Sorted numbers from 0 to n - 1, each once."""
    x = np.ravel(np.asarray(x))
    if x.size and (x.dtype.kind not in "iu" or not 0 <= x.min() <= x.max() < n):
        raise ValueError(f"from_arrays(): {what}: whole numbers from 0 to {n - 1} are needed" + (f", not {x.dtype}" if x.dtype.kind not in "iu" else f", not {x.min() if x.min() < 0 else x.max()}"))
    return np.unique(x.astype(int))


def from_arrays(nodes, cells, sets=None):
    """Make a mesh of nodes, elements and named sets, without a shape.

    For meshes that come from somewhere else, such as a file of a solver or a program of your own, and have to be measured, checked or written here.

    See :doc:`/guide/08_meshing`.

    Parameters
    ----------
    nodes : array_like
        Coordinates, shape (n_nodes, 3).
    cells : dict
        ``{type: connectivity}`` with the type names of :class:`FEMesh`, node indices from 0 and the node order of VTK and Abaqus; the middle node of a ``line3`` is the last one.
        Elements of several dimensions are possible, as the faces of solids.
    sets : dict, optional
        ``{name: set}``. A set is an array of node indices; or ``{type: rows}``, the elements by their rows in `cells`, whose nodes belong to it too; or a dict with ``"nodes"`` and
        ``"elements"``, as :func:`structcad.structural.mesh_sets` gives them.

    Returns
    -------
    ArrayMesh
        The mesh; its description says what works on it and what is refused.

    Raises
    ------
    ValueError
        If an array has the wrong shape, a type of element is unknown, or a number does not exist.
    TypeError
        If the name of a set is not a text, or a set is None.

    See Also
    --------
    structcad.api.Shape.mesh : Mesh of a shape.
    structcad.mesh_in.read_triangles : Triangles of a file, to make a shape of them.

    Notes
    -----
    The arrays are copied and nothing is changed: nodes that lie at the same place stay apart. The elements are not looked at; :meth:`ArrayMesh.quality` does this.

    Examples
    --------
    >>> from structcad.mesh import from_arrays
    >>> mesh = from_arrays([(0, 0, 0), (2, 0, 0), (2, 1, 0), (0, 1, 0), (3, 0, 0)], {"quad4": [(0, 1, 2, 3)], "tri3": [(1, 4, 2)]},
    ...                    sets={"skin": {"quad4": [0]}, "support": [0, 3]})
    >>> mesh
    <ArrayMesh 5 nodes, 1 quad4, 1 tri3>
    >>> round(mesh.measure(), 9), mesh.nodes_of("skin").tolist()
    (2.5, [0, 1, 2, 3])

    The mesh of a shape as arrays, with its tags:

    >>> import structcad as sc
    >>> from structcad.structural import mesh_sets
    >>> a = sc.Model().box(2, 1, 1).mesh(1.0, element="hex")
    >>> b = from_arrays(a.nodes, {**a.solid_cells, **a.surface_cells}, {k: s for k, s in mesh_sets(a).items() if s["dim"] > 1})
    >>> b.nodes_of("zmax").tolist() == a.nodes_of("zmax").tolist()
    True
    """
    return ArrayMesh(nodes, cells, sets)


from . import arguments as _arguments  # noqa: E402

_arguments.guard(FEMesh, _arguments.FEMESH)
_arguments.guard(globals(), _arguments.MESHES)
