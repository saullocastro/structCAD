"""Results of distances, clearances and wall thicknesses, and the code behind them and behind healing.

Use the methods of :class:`structcad.api.Shape` and :class:`structcad.api.Model`: the functions here do their work, and the classes are what
they return.
"""
import numpy as np
from collections import namedtuple
from . import _core
from .iges_in import Piece, _join

PointDistances = namedtuple("PointDistances", "value foot entity gradient")
PointDistances.__doc__ = """Distances of points from a shape, the result of :meth:`structcad.api.Shape.distances`.

Attributes
----------
value : (n,) array
    Distances in the unit of the model; negative inside solids if they are signed.
foot : (n, 3) array
    Nearest points of the shape.
entity : list of Face, Edge or Vertex
    Where each foot lies.
gradient : (n, n_parameters) array or None
    Derivatives in the order of :attr:`structcad.api.Model.names`, if they were asked for.
"""
Thickness = namedtuple("Thickness", "value foot opposite facing")
Thickness.__doc__ = """Wall thickness at points, the result of :meth:`structcad.api.Shape.thickness`.

:meth:`structcad.api.Shape.min_thickness` returns the same for a single point: a number, two points and a cosine.

Attributes
----------
value : (n,) array
    Thickness in the unit of the model.
foot : (n, 3) array
    The points, moved onto the boundary.
opposite : (n, 3) array
    Where the ray leaves the solid, or where the ball touches again.
facing : (n,) array
    Cosine between the outward normal at the foot and the direction in which the other wall is met; -1 for parallel walls.
"""
Clearance = namedtuple("Clearance", "i j state distance")
Clearance.__doc__ = """Two parts that are too close, an item of the result of :meth:`structcad.api.Model.clearance`.

Attributes
----------
i, j : int
    Places of the parts in the list, i < j.
state : {"overlap", "touch", "near"}
    Common volume, common points only, or apart.
distance : Distance
    Distance of the two parts.
"""
Defect = namedtuple("Defect", "kind entities value point")
Defect.__doc__ = """One defect of a shape, an item of the result of :meth:`structcad.api.Shape.check`.

Attributes
----------
kind : str
    Name of the defect; :meth:`structcad.api.Shape.check` lists them all.
entities : list of Face, Edge and Vertex
    What is concerned.
value : float
    Size of the defect: a length, unless the list there says otherwise.
point : tuple of float
    A place ``(x, y, z)`` where it is.
"""


class Solution(namedtuple("Solution", "points entities unique")):
    """One pair of nearest points, an item of :attr:`Distance.solutions`.

    Attributes
    ----------
    points : tuple of two (3,) arrays
        Nearest points on the first and the second shape.
    entities : tuple
        The Vertex, Edge or Face on which they lie, or a solid Shape if the point is inside it.
    unique : bool
        False if the pair stands for a line or an area of solutions.
    """
    __slots__ = ()


def near(shape):
    """Search structure of a shape for distances.

    Parameters
    ----------
    shape : Shape
        Any shape.

    Returns
    -------
    _core.Near
        Pieces of the faces and edges with their bounds. It is kept with the shape, which never changes.
    """
    if getattr(shape, "_near", None) is None:
        shape._near = _core.Near(shape.model._m, shape._b)
    return shape._near


def _entity(shape, kind, i):
    from .api import Edge, Face, Shape, Vertex
    return Shape(shape.model, shape._b.solid(i)) if kind == 3 else (Vertex, Edge, Face)[kind](shape.model, i)


class Distance:
    """Smallest distance between two shapes, the result of :meth:`structcad.api.Shape.distance`.

    ``float(d)`` gives the value too.

    Parameters
    ----------
    a, b : Shape
        The two shapes.
    r : tuple
        Result of the search in the kernel.

    Attributes
    ----------
    value : float
        The distance in the unit of the model; 0 if the shapes have a common point.
    points : tuple of two (3,) arrays
        Nearest points on the first and the second shape.
    entities : tuple
        The Vertex, Edge or Face on which they lie, or a solid Shape if the point is inside it.
    bound : float
        Lower bound: no points of the shapes are closer than this. The Notes of :meth:`structcad.api.Shape.distance` say for which
        faces and edges it is a strict proof.
    steps : int
        Number of steps that the search took.

    See Also
    --------
    structcad.api.Shape.distance : Theory, and an example.
    """

    def __init__(self, a, b, r):
        self._a, self._b, self._r = a, b, r
        d, p, q = r[0][0]
        self.value, self.bound, self.steps = d, r[2], r[3]
        self.points, self.entities = self._pair(p, q)
        self._all = self._grad = None

    def _pair(self, p, q):
        return (np.array(p[2:5]), np.array(q[2:5])), (_entity(self._a, *p[:2]), _entity(self._b, *q[:2]))

    def __float__(self):
        return self.value

    def __repr__(self):
        x, y = (", ".join(f"{c:.6g}" for c in p) for p in self.points)
        return f"<Distance {self.value:.10g}: {self.entities[0]!r} at ({x}), {self.entities[1]!r} at ({y})>"

    def _search(self):
        if self._all is None:
            self._all = near(self._a).distance(near(self._b), np.inf, True)
        return self._all

    @property
    def complete(self):
        """Whether `solutions` has all pairs of nearest points.

        Returns
        -------
        bool
            False if the search was cut off because it became too long, as it can between coaxial or concentric faces.
        """
        return self._search()[4]

    @property
    def solutions(self):
        """All pairs of nearest points, computed at the first use.

        Returns
        -------
        list of Solution
            One entry for each place; a line or an area of nearest points counts as one.
        """
        r = self._search()
        seen, n = {}, np.bincount(r[1])
        for k, (g, (d, p, q)) in enumerate(zip(r[1], r[0])):
            if g not in seen:
                seen[g] = Solution(*self._pair(p, q), bool(n[g] == 1 and p[0] != 3 and q[0] != 3))
        return list(seen.values())

    def _derive(self):
        if self._grad is not None:
            return
        self._a._warn_degenerate()
        if self._b._recipe is not self._a._recipe:
            self._b._warn_degenerate()
        names = self._a.model.names
        r = self._search()
        D, V = r[5], r[6]
        top = np.abs(V).max(initial=0.0)
        g, why = D[0].copy(), {}
        if self.value == 0:
            if _touch(near(self._a), near(self._b)) == 2:
                g[:] = 0.0                                  # they stay in each other
            else:
                g[:] = 0.0
                for k in np.nonzero(V.max(0) > 1e-9 * top)[0]:
                    g[k], why[names[k]] = np.nan, "contact: the distance is 0 on one side only"
        else:
            for k in np.nonzero(np.ptp(D, axis=0) > 1e-6 * max(top, 1e-300))[0]:
                i, j = int(D[:, k].argmin()), int(D[:, k].argmax())
                g[k], why[names[k]] = np.nan, f"several nearest points: the derivative is between {D[i, k]:.6g} and {D[j, k]:.6g}, depending on the direction of the change"
        self._grad = g, why

    def rebuild(self, **params):
        """Distance of the same two shapes for other parameter values.

        Parameters
        ----------
        **params
            New values by parameter name; the others keep their values.

        Returns
        -------
        Distance
            Between both shapes rebuilt from their recipes, as by :meth:`structcad.api.Shape.rebuild`.
        """
        m = self._a.model.at(**params)
        return distance(m._replay(self._a), m._replay(self._b))

    @property
    def gradient(self):
        """Derivatives of the distance with respect to the parameters, computed at the first use.

        Returns
        -------
        (n_parameters,) array
            In the order of :attr:`structcad.api.Model.names`; NaN where no derivative exists.
        """
        self._derive()
        return self._grad[0]

    @property
    def not_differentiable(self):
        """Reasons for the NaN in `gradient`.

        Returns
        -------
        dict
            ``{parameter: reason}``; empty if all derivatives exist.
        """
        self._derive()
        return self._grad[1]


def _touch(a, b):
    """0 apart, 1 in contact, 2 overlapping; contact within 1e-9 of the size."""
    return a.contact(b, 1e-9 * max(a.size, b.size))[0]


def same_model(a, b):
    """Refuse shapes of different models.

    Parameters
    ----------
    a, b : Shape
        The two shapes.

    Raises
    ------
    ValueError
        If they do not belong to the same model.
    """
    if a.model is not b.model:
        raise ValueError("the shapes belong to different models: build or rebuild() them in one model")


def distance(a, b):
    """Smallest distance between two shapes.

    Parameters
    ----------
    a, b : Shape
        The two shapes.

    Returns
    -------
    Distance

    See Also
    --------
    structcad.api.Shape.distance : The method that calls this, with the options, the theory and examples.
    """
    same_model(a, b)
    return Distance(a, b, near(a).distance(near(b), np.inf, False))


def interferes(a, b, touching=False):
    """True if two shapes have material in common.

    Parameters
    ----------
    a, b : Shape
        The two shapes.
    touching : bool, default False
        Count contact as well.

    Returns
    -------
    bool

    See Also
    --------
    structcad.api.Shape.interferes : The method that calls this, with the options, the theory and examples.
    """
    same_model(a, b)
    r = _touch(near(a), near(b))
    return r == 2 or (r == 1 and (touching or not (a.solids or b.solids)))


def distances(s, points, signed=None, gradient=False):
    """Distances of many points from a shape.

    Parameters
    ----------
    s : Shape
        The shape.
    points : (n, 3) array
        Coordinates.
    signed : bool, default: True for solids
        Negative inside the solids.
    gradient : bool, default False
        Also the derivatives.

    Returns
    -------
    PointDistances

    Raises
    ------
    ValueError
        If signed distances of a shape without solids are asked for.

    See Also
    --------
    structcad.api.Shape.distances : The method that calls this, with the options, the theory and examples.
    """
    if signed is None:
        signed = bool(s.solids)
    if signed and not s.solids:
        raise ValueError("signed distances need a solid")
    if gradient:
        s._warn_degenerate()
    d, y, e, g = near(s).points(np.asarray(points, float), signed, gradient)
    return PointDistances(d[:, 0], y, [_entity(s, *q) for q in e.tolist()], g)


def clearance(parts, minimum):
    """Pairs of parts that are closer than a given distance.

    Parameters
    ----------
    parts : list of Shape
        The parts.
    minimum : float
        Smallest distance allowed, not negative.

    Returns
    -------
    list of Clearance

    Raises
    ------
    ValueError
        If the minimum is negative.

    See Also
    --------
    structcad.api.Model.clearance : The method that calls this, with the options, the theory and examples.
    """
    if not minimum >= 0:
        raise ValueError("the smallest clearance must not be negative")
    for p in parts[1:]:
        same_model(parts[0], p)
    box = np.array([np.concatenate(p.bbox) for p in parts]).reshape(-1, 6)
    out = []
    sizes = np.linalg.norm(box[:, 3:] - box[:, :3], axis=1)
    for i in range(len(parts)):
        o = box[i + 1:]
        gap = np.linalg.norm(np.maximum(0, np.maximum(box[i, :3] - o[:, 3:], o[:, :3] - box[i, 3:])), axis=1)
        size = np.maximum(sizes[i], sizes[i + 1:])                  # of the larger part, so that the order does not matter
        for j in (np.nonzero(gap <= minimum + 1e-9 * size)[0] + i + 1).tolist():
            a, b = near(parts[i]), near(parts[j])
            most = max(minimum, 1e-9 * max(a.size, b.size))
            r = a.distance(b, max(most, 1e-8 * (max(sizes[i], sizes[j]) + np.abs(box[[i, j]]).max())), False)          # below its tolerance the search would end before it begins
            if r[0] and r[0][0][0] <= most:
                d = Distance(parts[i], parts[j], r)
                k = _touch(a, b) if d.value <= 1e-9 * max(a.size, b.size) else 0      # rounding can leave a rest between faces that lie on each other
                out.append(Clearance(i, j, ("near", "touch", "overlap")[k], d))
    return out


def thickness(s, points, measure="ray"):
    """Wall thickness of a solid at points of its boundary.

    Parameters
    ----------
    s : Shape
        The solid.
    points : (n, 3) array
        Points on the boundary, or next to it.
    measure : {"ray", "ball"}, default "ray"
        What is measured.

    Returns
    -------
    Thickness

    Raises
    ------
    ValueError
        If the measure is unknown or the shape has no solid.

    See Also
    --------
    structcad.api.Shape.thickness : The method that calls this, with the options, the theory and examples.
    """
    if measure not in ("ray", "ball"):
        raise ValueError("measure must be 'ray' or 'ball'")
    if not s.solids:
        raise ValueError("wall thickness needs a solid; for sheets it is not defined")
    t, y = near(s).thickness(np.asarray(points, float), measure == "ball")
    return Thickness(t[:, 0], y[:, 3:], y[:, :3], t[:, 1])


def min_thickness(s, mesh, measure="ray", facing=-0.5):
    """Smallest wall thickness at the centres of the surface elements of a mesh.

    Parameters
    ----------
    s : Shape
        The solid.
    mesh : FEMesh or float
        Mesh of the solid, or an element size.
    measure : {"ray", "ball"}, default "ray"
        What is measured.
    facing : float, default -0.5
        Largest cosine at which a wall counts.

    Returns
    -------
    Thickness

    Raises
    ------
    ValueError
        If no wall faces any of the points.

    See Also
    --------
    structcad.api.Shape.min_thickness : The method that calls this, with the options, the theory and examples.
    """
    if isinstance(mesh, (int, float)):
        mesh = s.mesh(mesh, element="tri", thin=None)
    x = np.concatenate([mesh.nodes[np.asarray(c)[:, :3 if k.startswith("tri") else 4]].mean(1) for k, c in mesh.surface_cells.items()])
    t = thickness(s, x, measure)
    ok = np.nonzero(t.facing <= facing)[0]
    if not len(ok):
        raise ValueError(f"at none of the {len(x)} points another wall faces the point (facing <= {facing})")
    i = ok[t.value[ok].argmin()]
    return Thickness(*(q[i] for q in t))


# ---------------------------------------------------------------- healing
def check(s, tol=None, kept=None):
    """List the defects of a shape.

    Parameters
    ----------
    s : Shape
        The shape.
    tol : float, default 1e-6 of the size
        Lengths below it are tiny, gaps above it are defects.
    kept : Shape, optional
        A sound shape that `s` was made from: the faces of both are only compared with the others.

    Returns
    -------
    list of Defect

    See Also
    --------
    structcad.api.Shape.check : The method that calls this, with the options, the theory and examples.
    """
    from .api import Edge, Face, Vertex
    size = float(np.linalg.norm(s.bbox[1] - s.bbox[0])) if tol is None else 0.0
    r = _core.defects(s.model._m, s._b, 1e-6 * size if tol is None else float(tol), set() if kept is None else {f.index for f in kept.faces})
    return [Defect(k, [Face(s.model, i) for i in f] + [Edge(s.model, i) for i in e] + [Vertex(s.model, i) for i in v], d, x) for k, f, e, v, d, x in r]


def heal(m, b, tol):
    """Sew the faces of a body.

    Parameters
    ----------
    m : _core.Model
        Model in the kernel.
    b : _core.Body
        Body with the faces.
    tol : float or None
        Largest gap that is closed; None: chosen from the result.

    Returns
    -------
    body : _core.Body
        Solids where the faces close, sheets elsewhere.
    changes : list of str
        What was joined, removed and closed.
    tol : float
        The tolerance that was used (length).

    Raises
    ------
    ValueError
        If the outline of a face has a gap larger than the tolerance.

    See Also
    --------
    structcad.api.Shape.heal : The method that calls this, with the theory and an example.
    """
    faces, edges, _ = m.entities(b)
    if not faces:
        return b, [], tol or 0.0
    P = np.concatenate([_core.edge_points(m, e, [0.0, 0.25, 0.5, 0.75, 1.0]) for e in edges])
    size = np.linalg.norm(np.ptp(P, axis=0))

    def curve(e):
        def at(t):
            return _core.edge_points(m, e, np.asarray(t, float))
        at.edge = e
        return at
    C = {e: curve(e) for e in edges}
    F = [{"loops": [[Piece(C[e], 1.0, 0.0) if rev else Piece(C[e], 0.0, 1.0) for e, rev in l] for l in m.face_info(f)["loops"]]} for f in faces]
    best = None                                             # the smallest tolerance that leaves the fewest open edges
    for t in ([tol] if tol else [q * size for q in (1e-7, 1e-6, 1e-5, 1e-4)]):
        J = _join(F, t)
        if best is None or (len(J[4]), J[3]) < (len(best[4]), best[3]):
            best, used_tol = J, t
        if J[3] == 0 and not J[4]:
            break
    V, E, use, _, gaps, _ = best
    if gaps:
        g, x = max(gaps, key=lambda q: q[0])
        raise ValueError(f"heal: an outline has a gap of {g:.1e} at ({', '.join(f'{y:.4g}' for y in x)}), more than the tolerance; a larger tol may help")
    # each group of vertices keeps one of them, with its expressions
    keep = {}
    for p, i, j, _ in E:
        for k, f in ((i, p.t0), (j, p.t1)):
            if f in (0.0, 1.0):
                v = m.edge_info(p.c.edge)["verts"][int(f)]
                keep[k] = min(keep.get(k, v), v)
    changes, spread = [], {}
    for p, i, j, _ in E:
        for k, x in zip((i, j), p.c((p.t0, p.t1))):
            spread.setdefault(k, []).append(x)
    move = max((float(np.linalg.norm(np.ptp(q, axis=0))) for q in spread.values()), default=0.0)
    n_pieces, n_used = sum(len(l) for f in F for l in f["loops"]), sum(len(l) for f in use for l in f)
    if len(E) < len(edges):
        changes.append(f"{len(edges)} edges became {len(E)}: edges and vertices up to {max(move, 0):.2g} apart were joined")
    elif move > 0:
        changes.append(f"vertices up to {move:.2g} apart were joined")
    if n_used < n_pieces:
        changes.append(f"{n_pieces - n_used} edges of outlines shorter than about {4 * used_tol:.2g} disappeared")
    parts = [(p.c.edge, p.t0, p.t1, keep[i], keep[j]) if p.t0 < p.t1 else (p.c.edge, p.t1, p.t0, keep[j], keep[i]) for p, i, j, _ in E]
    up = [p.t0 < p.t1 for p, _, _, _ in E]
    loops = [[[(e, same == up[e]) for e, same in l] for l in f] for f in use]

    def flat(f):                                            # a face that lost its area: its outline goes along every edge and back
        n = {}
        for l in f:
            for e, w in l:
                n[e] = n.get(e, 0) + (1 if w else -1)
        return not any(n.values())
    new = dict(zip(faces, _core.resew(m, faces, parts, [[] if flat(f) else f for f in loops], used_tol)))

    if n := sum(f < 0 for f in new.values()):
        changes.append(f"{n} faces without area disappeared")

    def used(ids, sign):
        n = {}
        for f in ids:
            for l in m.face_info(f)["loops"]:
                for e, rev in l:
                    n.setdefault(e, []).append((f, rev ^ (sign.get(f, 1) < 0)))
        return n
    solids, sheets = [], [new[f] for f in b.free_faces if new[f] >= 0]
    for i in range(b.n_solids):                             # sound shells keep their sides, the faces of others are put together again
        S = [[(new[f], s) for f, s in sh if new[f] >= 0] for sh in b.shells(i)]
        S = [sh for sh in S if sh]
        if S and all(len(q) == 2 and q[0][1] != q[1][1] for sh in S for q in used([f for f, _ in sh], dict(sh)).values()) and all((_core.shell_volume(m, sh) < 0) == (k > 0) for k, sh in enumerate(S)):
            solids.append(S)
        else:
            changes.append(f"solid {i} was open or inside out: its faces were put together again")
            sheets += [f for sh in S for f, _ in sh]
    sheets = list(dict.fromkeys(sheets))
    at, seen, closed, rest = used(sheets, {}), set(), [], []
    near_ = {f: [] for f in sheets}
    for q in at.values():
        for f, _ in q:
            near_[f] += [g for g, _ in q if g != f]
    for f0 in sheets:
        if f0 in seen:
            continue
        part = [f0]
        seen.add(f0)
        for f in part:
            for g in near_[f]:
                if g not in seen:
                    seen.add(g)
                    part.append(g)
        mine = set(part)
        (closed if all(len(q) == 2 for q in at.values() if q[0][0] in mine) else rest).append(part)
    out = _core.body(solids, [], [], [])
    if closed:
        try:                                                # together: a closed shell inside another one is its cavity
            q = m.solid([f for p in closed for f in p])
            out = out.merged(q)
            changes.append(f"{len(closed)} closed shells became {q.n_solids} solid{'s' if q.n_solids > 1 else ''}")
        except RuntimeError:
            rest += closed
    return out.merged(_core.body([], [f for p in rest for f in p], list(b.free_edges), list(b.free_verts))), changes, used_tol
