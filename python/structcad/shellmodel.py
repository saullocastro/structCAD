"""Shell models for finite elements from thin-walled solids: joined sheets, elements with thickness and offset, links, and their derivatives.

The sheets are found in the kernel (``src/midsurface.cpp``, ``src/plates.inl``); this module joins them, checks the result against the
solid, and makes the mesh.
"""
import numpy as _np
from . import _core
from .api import Model, Shape, _val
from .arguments import warn as _warn
from .structural import _common_sheet

__all__ = ["shell_model", "ShellModel", "ShellMesh"]

_JOINTS = ("offset", "links", "strip")


def shell_model(solid, max_thickness=None, joints="offset", gap=0.0, thick="warn"):
    r"""Shell model of a thin-walled part: joined sheets that know the thickness, the offset and the solid of every wall.

    See :doc:`/structural`.

    Parameters
    ----------
    solid : Shape
        One or more solids made of walls. Solids can share faces or touch.
    max_thickness : float, optional
        Largest thickness of a wall. By default a wall must be thinner than about its width, see :func:`structcad.structural.midsurface`.
    joints : {"offset", "links", "strip"}, optional
        How walls are connected whose middles lie at different heights, as at a pad, the foot of a stiffener or a lap joint.
        ``"offset"``, the default: all walls of a plate lie on one surface and share their nodes; the elements have an offset. ``"links"``: every wall keeps its
        own middle, and the mesh has rigid links. ``"strip"``: as links, but a step inside one solid gets a strip of shell elements across it.
    gap : float, optional
        Faces of different solids that are at most this far apart count as touching, for instance across a layer of adhesive. The unit is that of the model.
    thick : {"warn", "refuse", "ignore"}, optional
        What to do if a part of the solid is not thin. Its place is in ``ShellModel.thick`` in any case.

    Returns
    -------
    ShellModel
        Sheets, walls and checks; :meth:`ShellModel.mesh` makes the elements.

    Raises
    ------
    ValueError
        If the shape has no solid, if an option is not valid, if no walls are found, if the end of a wall is not understood, or if a part is thick and
        `thick` is ``"refuse"``. The message names the face or the place.

    Warns
    -----
    UserWarning
        If a part of the solid is not thin, if a sheet ends inside of the solid, if a hole, notch or hollow does not cut a wall straight through, or if the volume of the shell model differs from that of the solid by more than the joints explain.

    See Also
    --------
    structcad.structural.midsurface : The sheets alone, each at the middle of its wall.

    Notes
    -----
    *Plates.* Walls form a plate if they share a face, if a step leads from one to the other, or if they belong to different solids and lie on
    each other. With ``joints="offset"`` a plate gets the middle surface of its largest wall. The thickness :math:`t` and the offset :math:`e` of an element are measured
    along the normal of that surface: with the sides at the heights :math:`z_0 < z_1`, :math:`t = z_1 - z_0` and :math:`e = (z_0 + z_1)/2`. The sides are cut
    exactly, so both have exact derivatives. Webs end at the surface of the plate.

    *Which connection.* Offsets are recommended. In the overlap of two solids the elements of both have the same nodes and different offsets, which is
    the kinematics of a perfect bond; no constraint equations are needed. The nodes are at the surface of the plate and not at the middle of a pad; moments
    and boundary conditions refer to that surface. Links keep every wall at its middle; they suit programs without offsets, and joints whose
    flexibility is modelled apart. A strip works in any program, but it bends: it has the thickness of the thinner wall and makes the step too soft.

    *Oblique ends.* Where a hole or an end cuts a wall obliquely, the sheet ends in the middle of the cut and keeps the full thickness up to there. This is wrong in a
    band beside the border. A warning names the place: of any cut whose band is wider than 5 % of the thickness (about 6 degrees from square, also a rounded or chamfered end), and in other words
    if it is wider than half the thickness (flatter than 45 degrees), as notches and hollows are.

    *Volume.* The integral of the thickness counts the material between the sheet of a plate and its side twice where a web of the thickness :math:`w` enters it:
    :math:`w h` for each unit of length, :math:`h` being the height of that side above the sheet. The corner of two walls that both end there has no error. Fillets are missing with
    their whole section. ``ShellModel.joint_volume`` is the sum of the first part; it is an estimate where three walls cross or a web meets sheets at two heights.

    Examples
    --------
    A plate with a pad:

    >>> import structcad as sc
    >>> from structcad.shellmodel import shell_model
    >>> m = sc.Model(t=0.1, d=0.06)
    >>> s = m.box(6, 4, m["t"]) + m.box(2, 2, m["t"] + m["d"], origin=(2, 1, 0))
    >>> shell = shell_model(s)
    >>> print(len(shell.shape.faces), abs(shell.volume - s.volume) < 1e-12)
    2 True
    >>> mesh = shell.mesh(0.5)
    >>> print(sorted(set(mesh.offset["quad4"].ravel().round(9).tolist())))
    [0.0, 0.03]
    """
    if max_thickness is not None and not max_thickness > 0:
        raise ValueError(f"max_thickness must be positive, here {max_thickness}")
    if joints not in _JOINTS:
        raise ValueError(f"joints must be 'offset', 'links' or 'strip', not {joints!r}")
    if thick not in ("warn", "refuse", "ignore"):
        raise ValueError(f"thick must be 'warn', 'refuse' or 'ignore', not {thick!r}")
    if not gap >= 0:
        raise ValueError(f"gap must not be negative, here {gap}")
    r = ShellModel(solid, max_thickness, joints, gap)
    r._judge(thick)
    return r


def _st_shell_(self, s, limit, joints, gap):
    if s.dim != 3:
        raise ValueError(f"shell_model needs a solid, here the shape has dimension {s.dim}")
    m = self._m
    d = _core.plates(m, m.unify(s._b), 0.0 if limit is None else float(_val(limit)), joints == "offset", float(gap), joints == "strip")
    b = [_common_sheet(self, w[1], w[2], w[3]) for w in d["walls"]] + [_core.Body.of([i], [], []) for i in d.get("strips", [])]
    self._plates = d
    return b[0] if len(b) == 1 else m.boolean_many(b[0], b[1:], 3)


Model._st_shell_ = _st_shell_


def _layers(f):
    """Walls that lie on a face of the sheets: (surface, side, side, solid, wall)."""
    r = {}
    for t in f.tags:
        if t.startswith("wall:"):
            w = tuple(int(i) for i in t.split(":")[1:])
            r.setdefault((w[3], w[4]), w)
    return [r[k] for k in sorted(r)]


def _between(m, w, x, dx=None):
    """Thickness, middle and normal of the wall w at the points x of its sheet, derivatives if dx is given, and curvatures."""
    r, d, g = _core.wall_reach(m, *w[:3], x, dx, True)
    s = _np.where(r[:, 1] >= r[:, 0], 1.0, -1.0)
    return s * (r[:, 1] - r[:, 0]), r.mean(1), s[:, None] * (d[:, 1] - d[:, 0]), d.mean(1), g, r


class ShellModel:
    """Sheets of a thin-walled part with the walls that they stand for. Made by :func:`shell_model`.

    Parameters
    ----------
    solid : Shape
        The part.
    limit : float or None
        Largest thickness of a wall.
    joints : str
        Kind of connection, see :func:`shell_model`.
    gap : float
        Distance up to which solids touch.

    Attributes
    ----------
    solid : Shape
        The part.
    shape : Shape
        The sheets, divided where they meet or where the thickness changes.
    joints : str
        Kind of connection.
    walls : list of dict
        For each face of a sheet and each wall on it: ``face`` (index), ``solid`` (index in ``solid.solids``), ``wall`` (number), ``thickness`` and ``offset`` (smallest and
        largest value; the offset is along the normal of the surface), ``area``, ``volume`` and ``strip`` (True for a strip across a step).
    volume : float
        Integral of the thickness over all walls, with the curvature of the sheets.
    joint_volume : float
        Volume that the joints count twice, see the notes of :func:`shell_model`.
    thick : list of dict
        Parts of the solid that no wall represents: ``solid``, ``faces`` (indices of its faces), ``box`` (smallest and largest corner), and ``distance`` (how far they
        lie outside of the walls).

    See Also
    --------
    shell_model

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.shellmodel import shell_model
    >>> m = sc.Model(t=0.1)
    >>> shell = shell_model(m.box(4, 3, m["t"]))
    >>> print(shell)
    1 face, 1 wall of 1 solid, thickness 0.1, volume 1.2 (solid 1.2)
    """

    def __init__(self, solid, limit, joints, gap):
        self.solid, self.joints = solid, joints
        self._options = dict(max_thickness=limit, joints=joints, gap=gap)
        self.shape = solid.model._new("_st_shell", solid, limit, joints, gap)
        self._plates, solid.model._plates = solid.model._plates, None
        m = self._m = solid.model._m
        self._n = len(self._plates["walls"])
        self.walls = []
        for f in self.shape.faces:
            x, tri, _ = m.facets(f.index)
            a = _np.linalg.norm(_np.cross(x[tri[:, 1]] - x[tri[:, 0]], x[tri[:, 2]] - x[tri[:, 0]]), axis=1) / 2
            a *= f.area / a.sum()
            for w in _layers(f):
                t, e, _, _, g, r = _between(m, w, x)
                v = t + g[:, 3] * abs(r[:, 1]**2 - r[:, 0]**2) / 2 * _np.sign(e) + g[:, 4] * abs(r[:, 1]**3 - r[:, 0]**3) / 3
                self.walls.append(dict(face=f.index, solid=w[3], wall=w[4], thickness=(t.min(), t.max()), offset=(e.min(), e.max()), area=f.area, volume=float(v[tri].mean(1) @ a),
                                       strip=w[4] >= self._n))
        self.volume = sum(w["volume"] for w in self.walls)
        self.joint_volume = self._joints()
        self.thick = self._thick()
        self._inside = self._holes()
        cut = self._cut()                                               # flatter than 45 degrees, or an edge between the sides; and the widest band of the others
        self._notch = [p for p, q in cut if q > .501]
        self._skew = max(((p, q) for p, q in cut if q <= .501), key=lambda c: c[1], default=None)

    def _joints(self):
        """Material of webs between the sheet of a plate and its side."""
        m, faces, V = self._m, {f.index: f for f in self.shape.faces}, 0.0
        on, seam = {}, set()
        for f in faces.values():
            use = [i for loop in f._i["loops"] for i, _ in loop]
            seam.update((f.index, i) for i in use if use.count(i) > 1)
            for e in f.edges:
                on.setdefault(e.index, (e, []))[1].append(f)
        for e, fs in on.values():
            if len(fs) < 2:
                continue
            x = _core.edge_motion(m, e.index, [.1, .5, .9])[0]
            along = (x[2] - x[0]) / _np.linalg.norm(x[2] - x[0])
            side = []
            for f in fs:
                n = _core.chart_directions(m, f.index, x)[:, 1]
                c = m.facets(f.index)
                c = c[0][c[1]].mean(1)
                c = c[_np.argmin(_np.linalg.norm(c - x[1], axis=1))] - x[1]
                c = c - along * (along @ c)
                side.append((n[1], c, [_between(m, w, x) for w in _layers(f)]))
                if (f.index, e.index) in seam:                         # the sheet lies on both sides of an edge inside of it
                    side.append((n[1], -c, side[-1][2]))
            # two sides that go on into each other are the plate; the others enter it, half of each on either side
            base = next(((p, q) for i, p in enumerate(side) for q in side[:i] if abs(p[0] @ q[0]) > .85 and p[1] @ q[1] < 0), None)
            for n, c, W in side if base else ():
                if abs(n @ base[0][0]) > .85:
                    continue
                deep = 0.0
                for k, _, U in base:
                    z = [u[5][1] * _np.sign(u[4][1, :3] @ c) for u in U]
                    deep += max(max(q) for q in z) / 2
                V += deep * sum(w[0][1] for w in W) / _np.sqrt(1 - (n @ base[0][0])**2) * e.length
        return V

    def _holes(self):
        """Points on free borders of the sheets that lie inside of a solid: the sheet ends there, but the wall goes on."""
        m, n, at = self._m, {}, []
        for f in self.shape.faces:
            for loop in f._i["loops"]:
                for i, _ in loop:
                    n[i] = n.get(i, 0) + 1
        x = [m.edge_point(i, s) for i, k in n.items() if k == 1 for s in (.31, .5)]
        steps = {s for *_, s in self._plates["steps"]} if self.joints != "offset" else ()
        if not x:
            return at
        size = _np.linalg.norm(_np.ptp(_np.array(x), axis=0))
        free = _np.ones(len(x), bool)
        for s in steps:                                                 # there the sheets end at different heights
            free &= _np.abs(_core.surface_distance(m, s, _np.array(x))) > 1e-7 * size
        at = [p for p, ok in zip(x, free) if ok and m.classify(self.solid._b, p) == 1]
        if self.joints == "offset" or not at:
            return at
        # a web that goes on to the farther of two sheets ends a little beyond the nearer one
        t, near = {}, _np.zeros(len(at), int)
        for w in self.walls:
            t[w["face"]] = max(t.get(w["face"], 0), w["thickness"][1])
        for f in self.shape.faces:
            near += _np.abs(_np.asarray(Shape(f.model, _core.Body.of([f.index], [], [])).distances(_np.array(at))[0])) < t[f.index] / 2
        return [p for p, k in zip(at, near) if k < 2]

    def _cut(self):
        """Points where a side of a wall ends but its sheet goes on, with the width of the band in thicknesses, and edges between the sides, away from other sheets."""
        m, out = self._m, []
        b = m.unify(self.solid._b)
        flat = lambda faces, edges: Shape(self.shape.model, _core.Body.of(faces, edges, []))  # noqa: E731
        sheets = [(f, _layers(f), m.facets(f.index)[0], max(w["thickness"][1] for w in self.walls if w["face"] == f.index),
                   max(max(map(abs, w["offset"])) for w in self.walls if w["face"] == f.index)) for f in self.shape.faces]
        for k, solid in enumerate(Shape(self.solid.model, b).solids):
            x = _np.array([m.edge_point(e.index, s) for e in solid.edges for s in (.21, .5, .77)])
            for f, W, c, t, e in sheets:
                near = x[((x > c.min(0) - t - e) & (x < c.max(0) + t + e)).all(1)]
                for w in W:
                    if w[3] != k or not len(near):
                        continue
                    y = near[_np.abs(_core.surface_distance(m, w[0], near)) < (t / 2 + e) * (1 + 1e-6)]
                    if not len(y):
                        continue
                    foot = _np.asarray(flat([f.index], []).distances(y).foot)
                    *_, g, r = _between(m, w, foot)
                    h = ((y - foot) * g[:, :3]).sum(1)
                    band = _np.abs(flat([], [i.index for i in f.edges]).distances(foot).value) / t
                    ok = ((_np.linalg.norm(y - foot - h[:, None] * g[:, :3], axis=1) < 1e-6 * t) & (h > r.min(1) - 1e-6 * t) & (h < r.max(1) + 1e-6 * t)
                          & (band > .05))
                    deep = _np.abs(r - h[:, None]).min(1)[ok] > 1e-6 * t                  # an edge between the sides: a drilling or a hollow
                    y, N, band = y[ok], (_np.where(deep, 0, -_np.sign(h[ok] - r[ok].mean(1))))[:, None] * g[ok, :3], band[ok]          # normals into the wall
                    keep = ~deep | (band > .501)                         # an edge half way through the wall next to its end belongs to the end
                    y, N, band = y[keep], N[keep], band[keep]
                    for g, _, _, u, v in sheets:                        # inside of a joint
                        if g.index != f.index and len(y):
                            ok = _np.abs(flat([g.index], []).distances(y).value) > u / 2 + v + 1e-3 * t
                            y, N, band = y[ok], N[ok], band[ok]
                    for p, n, q in zip(y, N, band):                              # just below the side: a fillet adds material and is full there, a notch is empty
                        if not n.any():
                            out.append((p, q))
                            continue
                        u = _np.cross(n, _np.eye(3)[_np.argmin(_np.abs(n))])
                        u /= _np.linalg.norm(u)
                        ring = [p + 1e-3 * t * n + .05 * t * (_np.cos(q) * u + _np.sin(q) * _np.cross(n, u)) for q in _np.arange(8) * _np.pi / 4]
                        if any(m.classify(self.solid._b, z) == -1 for z in ring):
                            out.append((p, q))
        return out

    def _thick(self):
        """Faces of the solids that lie farther from all walls than these are thick."""
        m, out = self._m, []
        b = m.unify(self.solid._b)
        sheets = [(f, _layers(f)) for f in self.shape.faces]
        box = {f.index: (lambda x: (x.min(0), x.max(0)))(m.facets(f.index)[0]) for f, _ in sheets}
        for k in range(b.n_solids):
            x, fs = _core.face_samples(m, b, k)
            fs = _np.array(fs)
            far = _np.full(len(x), _np.inf)
            for f, W in sheets:
                W = [w for w in W if w[3] == k]
                if not W:
                    continue
                q = _np.concatenate([_between(m, w, m.facets(f.index)[0][:1])[5][0] for w in W])
                reach = [d for d in self.walls if d["face"] == f.index and d["solid"] == k]
                t = max(d["thickness"][1] for d in reach)
                h = max(abs(q).max(), max(max(abs(o) for o in d["offset"]) + d["thickness"][1] / 2 for d in reach))
                lo, hi = box[f.index]
                near = _np.flatnonzero(((x > lo - 3 * h) & (x < hi + 3 * h)).all(1) & (far > 0))
                if len(near):
                    d = _np.abs(_np.asarray(Shape(f.model, _core.Body.of([f.index], [], [])).distances(x[near])[0]))
                    far[near] = _np.minimum(far[near], _np.where(d <= h + t, 0, d - h))
            bad = far > 0
            if not bad.any():
                continue
            ids, edges = sorted(set(fs[bad].tolist())), {}
            up = {i: i for i in ids}

            def root(i):
                while up[i] != i:
                    i = up[i]
                return i
            for i in ids:
                for e in _face(self.solid.model, i).edges:
                    if e.index in edges:
                        up[root(i)] = root(edges[e.index])
                    edges[e.index] = i
            parts = []
            for g in sorted({root(i) for i in ids}):
                own = [i for i in ids if root(i) == g]
                p = [m.facets(i)[0] if bad[fs == i].all() else x[bad & (fs == i)] for i in own]
                p, d = _np.concatenate(p), far[bad & _np.isin(fs, own)]
                parts.append([own, p.min(0), p.max(0), float(min(d.max(), _np.linalg.norm(_np.ptp(x, axis=0))))])
            i = 0
            while i < len(parts):                                       # opposite faces of one block
                a = parts[i]
                j = next((j for j in range(i + 1, len(parts)) if (parts[j][1] - a[2] < max(a[3], parts[j][3])).all() and (a[1] - parts[j][2] < max(a[3], parts[j][3])).all()), None)
                if j is None:
                    i += 1
                    continue
                b_ = parts.pop(j)
                parts[i], i = [a[0] + b_[0], _np.minimum(a[1], b_[1]), _np.maximum(a[2], b_[2]), max(a[3], b_[3])], 0
            out += [dict(solid=k, faces=sorted(q[0]), box=(q[1], q[2]), distance=q[3]) for q in parts]
        return out

    def _judge(self, thick):
        if self.thick and thick != "ignore":
            s = "; ".join("solid {} between ({:.4g}, {:.4g}, {:.4g}) and ({:.4g}, {:.4g}, {:.4g})".format(q["solid"], *q["box"][0], *q["box"][1]) for q in self.thick[:5])
            s = f"shell_model: {len(self.thick)} part{'s' if len(self.thick) > 1 else ''} of the body not thin and not in the shell model: {s}"
            if thick == "refuse":
                raise ValueError(s)
            _warn(s)
        if self._inside and not self.thick:
            _warn("shell_model: the sheets end inside of the solid near ({:.4g}, {:.4g}, {:.4g}), so a part of a wall is missing: it is as narrow as thick, or not understood; max_thickness can help".format(*self._inside[0]))
        if self._skew:
            _warn("shell_model: an end or a hole that is not square to its wall, or has rounded or chamfered edges, near ({:.4g}, {:.4g}, {:.4g}); the shell keeps the full thickness up to the middle of the cut, which is wrong in a band of up to {:.2g} times the thickness there".format(*self._skew[0], self._skew[1]))
        if self._notch:
            _warn("shell_model: a hole, notch or hollow in a wall that does not cut it straight through, near ({:.4g}, {:.4g}, {:.4g}); the shell keeps the full thickness there".format(*self._notch[0]))
        V = self.solid.volume
        d = self.volume - V
        e = self.joint_volume + sum(w["volume"] for w in self.walls if w["strip"])
        if not self.thick and abs(d - e) > .02 * V:
            _warn(f"shell_model: the walls have the volume {self.volume:.6g} and the solid {V:.6g}; joints explain {e:.3g} of the difference; fillets, or parts that are not understood, are the rest")

    def __repr__(self):
        t = [w["thickness"] for w in self.walls]
        a, b, n, k = min(q[0] for q in t), max(q[1] for q in t), len(self.shape.faces), len({w["wall"] for w in self.walls})
        s = len({w["solid"] for w in self.walls})
        return (f"{n} face{'s' * (n > 1)}, {k} wall{'s' * (k > 1)} of {s} solid{'s' * (s > 1)}, thickness {a:.4g}" + (f" to {b:.4g}" if b > a * (1 + 1e-9) else "")
                + f", volume {self.volume:.6g} (solid {self.solid.volume:.6g})" + (f", {len(self.thick)} not thin" if self.thick else ""))

    def rebuild(self, **params):
        """The shell model of the part with other parameter values.

        Parameters
        ----------
        **params : float
            New values of parameters.

        Returns
        -------
        ShellModel
            Model of the rebuilt solid, with the same options.

        See Also
        --------
        structcad.api.Shape.rebuild

        Examples
        --------
        >>> import structcad as sc
        >>> from structcad.shellmodel import shell_model
        >>> m = sc.Model(t=0.1)
        >>> print(shell_model(m.box(4, 3, m["t"])).rebuild(t=0.2))
        1 face, 1 wall of 1 solid, thickness 0.2, volume 2.4 (solid 2.4)
        """
        return ShellModel(self.solid.rebuild(**params), **{"limit" if k == "max_thickness" else k: v for k, v in self._options.items()})

    def mesh(self, size, element="quad", **kw):
        """Shell elements with thickness, offset and solid.

        Parameters
        ----------
        size : float
            Size of the elements.
        element : str, optional
            ``"quad"``, the default, or ``"tri"``.
        **kw
            Other options of :meth:`structcad.api.Shape.mesh`, for instance ``order``.

        Returns
        -------
        ShellMesh
            The mesh; walls that meet have equal nodes.

        Raises
        ------
        ValueError
            If `element` is another one: there are no mixed models of shells and solids.

        See Also
        --------
        structcad.api.Shape.mesh

        Examples
        --------
        >>> import structcad as sc
        >>> from structcad.shellmodel import shell_model
        >>> m = sc.Model(t=0.1)
        >>> mesh = shell_model(m.box(4, 3, m["t"])).mesh(1.0)
        >>> print(mesh.cells["quad4"].shape, mesh.thickness["quad4"].shape)
        (12, 4) (12, 4)
        """
        if element not in ("quad", "tri"):
            raise ValueError(f"ShellModel.mesh: element must be 'quad' or 'tri', not {element!r}: there are no mixed models of shells and solids")
        self.shape._equal = self._borders()
        return ShellMesh(self, self.shape.mesh(size, element=element, **kw))

    def _borders(self):
        """Groups of edges on the two sides of a step without a common edge: with equal numbers of elements their nodes lie opposite to each other, and the links are exact."""
        d, m, out = self._plates, self._m, []
        if self.joints == "offset" or not d["steps"]:
            return out
        size, t = _np.linalg.norm(_np.subtract(*self.shape.bbox)), max(w[6] for w in d["walls"])
        E = [(e.index, e.length, _np.array([m.edge_point(e.index, f) for f in (0, .25, .5, .75, 1)])) for e in self.shape.edges]
        for s in {s for *_, s in d["steps"]}:
            on = [q for q in E if _np.abs(_core.surface_distance(m, s, q[2])).max() < 1e-7 * size]
            for i, a in enumerate(on):
                for b in on[:i]:
                    if abs(a[1] - b[1]) < .25 * a[1] and min(_np.linalg.norm(a[2] - b[2][::k], axis=1).max() for k in (1, -1)) < 4 * t:
                        out.append([a[0], b[0]])
        return out


def _face(model, i):
    from .api import Face
    return Face(model, i)


class ShellMesh:
    r"""Shell elements of a :class:`ShellModel`, with the properties of their walls and exact derivatives.

    Parameters
    ----------
    shell : ShellModel
        The sheets.
    mesh : structcad.mesh.FEMesh
        Mesh of the sheets.

    Attributes
    ----------
    fe : structcad.mesh.FEMesh
        Mesh of the sheets, each face once.
    nodes : numpy.ndarray
        Coordinates (n_nodes, 3).
    cells : dict
        ``{type: (n, k)}`` node numbers. Where two solids lie on each other on one sheet, the element is there once for each.
    thickness, offset : dict
        ``{type: (n, k)}`` at the nodes of the elements. The offset is the distance of the middle of the wall from the nodes, along the normal that follows
        from the order of the nodes by the right-hand rule.
    d_thickness, d_offset : dict
        Their derivatives ``{type: (n, k, n_params)}``, at the moving nodes.
    solid, wall, face : dict
        ``{type: (n,)}``: index of the solid, number of the wall and index of the face of the sheets.
    links : list of tuple
        Rigid links ``(node, masters, weights)`` for ``joints="links"`` and ``"strip"``: the node follows the point :math:`\sum_k w_k x_k` of the masters and turns with it.

    See Also
    --------
    ShellModel.mesh

    Notes
    -----
    A link stands for :math:`u = \sum_k w_k (u_k + \theta_k \times (x - \sum_j w_j x_j))` and :math:`\theta = \sum_k w_k \theta_k`. The weights stay fixed when the
    parameters change, as the places of the nodes in their faces do.

    Examples
    --------
    Two plates with an overlap, as two solids:

    >>> import structcad as sc
    >>> from structcad.shellmodel import shell_model
    >>> m = sc.Model(t=0.1)
    >>> s = m.collect([m.box(5, 3, m["t"]), m.box(5, 3, m["t"], origin=(4, 0, m["t"]))])
    >>> mesh = shell_model(s).mesh(1.0)
    >>> print(len(mesh.cells["quad4"]), len(mesh.fe.surface_cells["quad4"]), round(mesh.volume, 9))
    30 27 3.0
    """

    def __init__(self, shell, mesh):
        self.shell, self.fe, self.nodes = shell, mesh, mesh.nodes
        m, dX = shell._m, mesh.jacobian()
        out = {}
        for f in shell.shape.faces:
            W = _layers(f)
            for d in (mesh._t, mesh._q):
                if f.index not in d:
                    continue
                c = d[f.index]
                corners = 3 if c.shape[1] in (3, 6) else 4
                x = self.nodes[c[:, :corners]]
                n = _np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]) if corners == 3 else _np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 1])
                u, back = _np.unique(c, return_inverse=True)
                back = back.reshape(c.shape)
                for w in W:
                    t, e, dt, de, g, _ = _between(m, w, self.nodes[u], dX[u])
                    s = _np.sign(_np.einsum("ij,ij->i", n, g[back[:, 0], :3]))[:, None]
                    out.setdefault(mesh._name(2, c), []).append((c, t[back], s * e[back], dt[back], s[..., None] * de[back], *[_np.full(len(c), i) for i in (w[3], w[4], f.index)]))
        names = ("cells", "thickness", "offset", "d_thickness", "d_offset", "solid", "wall", "face")
        for i, k in enumerate(names):
            setattr(self, k, {q: _np.concatenate([r[i] for r in v]) for q, v in out.items()})
        self.links = [] if shell.joints == "offset" else self._links()
        self._whole()

    def _whole(self):
        """Warn if parts of a solid, or solids that touch, are not connected in the mesh."""
        up = {}

        def root(i):
            while up.setdefault(i, i) != i:
                i = up[i]
            return i
        faces, sides = {}, {}
        for k, c in self.cells.items():
            n = 3 if k.startswith("tri") else 4
            for i in range(n):                                          # elements with a common side hang together
                e = _np.sort(c[:, [i, (i + 1) % n]], 1)
                for f in _np.unique(self.face[k]):
                    faces.setdefault(int(f), set()).update(map(tuple, e[self.face[k] == f].tolist()))
        for f, E in faces.items():
            for e in E:
                if e in sides:
                    up[root(f)] = root(sides[e])
                sides[e] = f
        at = {}
        for f, E in faces.items():
            for e in E:
                for i in e:
                    at.setdefault(i, f)
        for i, M, _ in self.links:
            for n in M:
                if n in at and i in at:
                    up[root(at[i])] = root(at[n])
        parts = len({root(f) for f in faces})
        solids = {w["solid"] for w in self.shell.walls}
        near = {i: i for i in solids}
        for a, b in self.shell._plates["touch"]:
            if a in near and b in near:
                x, y = near[a], near[b]
                near = {k: y if v == x else v for k, v in near.items()}
        if parts > len(set(near.values())):
            _warn(f"the shell mesh has {parts} parts that are not connected, but the solids form {len(set(near.values()))}; look at the joints"
                  + ("" if self.shell.joints == "offset" else ", or use joints='offset'"))

    def __repr__(self):
        return f"ShellMesh: {len(self.nodes)} nodes, " + ", ".join(f"{len(c)} {k}" for k, c in self.cells.items()) + (f", {len(self.links)} links" if self.links else "")

    @property
    def names(self):
        """Names of the parameters, in the order of all derivatives.

        Returns
        -------
        list of str
            The names.
        """
        return self.fe.names

    @property
    def volume(self):
        """Volume of the elements.

        Returns
        -------
        float
            Sum of area times mean thickness of the flat elements between the corner nodes.
        """
        V = 0.0
        for k, c in self.cells.items():
            n = 3 if k in ("tri3", "tri6") else 4
            x = self.nodes[c[:, :n]]
            t = self.thickness[k]
            for a, b, d in ((0, 1, 2),) if n == 3 else ((0, 1, 2), (0, 2, 3)):
                V += (_np.linalg.norm(_np.cross(x[:, b] - x[:, a], x[:, d] - x[:, a]), axis=1) / 2) @ t[:, (a, b, d)].mean(1)
        return float(V)

    def jacobian(self):
        """Derivatives of the nodes.

        Returns
        -------
        numpy.ndarray
            Array (n_nodes, 3, n_params).

        See Also
        --------
        structcad.mesh.FEMesh.jacobian
        """
        return self.fe.jacobian()

    def _links(self):
        """Nodes on the borders of steps and in the contacts, tied to the wall with the larger area."""
        m, X, d = self.shell._m, self.nodes, self.shell._plates
        cells = {}
        for k, c in self.cells.items():
            n = 3 if k.startswith("tri") else 4
            for w in _np.unique(self.wall[k]):
                cells.setdefault(int(w), []).append(c[self.wall[k] == w][:, :n])
        every = {}
        for k, c in self.cells.items():
            for w in _np.unique(self.wall[k]):
                every.setdefault(int(w), set()).update(c[self.wall[k] == w].ravel().tolist())
        area = {}
        for w in self.shell.walls:
            area[w["wall"]] = area.get(w["wall"], 0) + w["area"]
        size = _np.linalg.norm(_np.ptp(X, axis=0))
        out, tied = [], set()
        strips = self.shell.joints == "strip"
        pairs = [(a, b, None) for a, b in d["contacts"]] + [(a, b, s) for a, b, s in {(min(q[0], q[1]), max(q[0], q[1]), q[2]) for q in d["steps"]}]
        pairs.sort(key=lambda p: (-max(area.get(p[0], 0), area.get(p[1], 0)), p[0], p[1], p[2] or -1))
        for a, b, s in pairs:
            if a not in cells or b not in cells or strips and s is not None and d["walls"][a][0] == d["walls"][b][0]:
                continue
            if area[a] < area[b]:
                a, b = b, a
            slave = _np.array(sorted(every[b] - every[a] - tied))
            tri = _np.concatenate([_np.concatenate([c[:, (0, 1, 2)], c[:, (0, 2, 3)]]) if c.shape[1] == 4 else c for c in cells[a]])
            if s is not None and len(slave):                            # only the border of the step
                on = lambda i: _np.abs(_core.surface_distance(m, s, X[i])) < 1e-7 * size
                slave = slave[on(slave)]
                e = _np.unique(_np.sort(tri[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), 1), axis=0)
                tri = e[on(e[:, 0]) & on(e[:, 1])]
            if not len(slave) or not len(tri):
                continue
            t = max(d["walls"][a][6], d["walls"][b][6])
            for i in slave:
                w, k = _foot(X[i], X[tri])
                r = X[i] - w @ X[tri[k]]
                lateral = _tangential(X[tri[k]], r)
                if tri.shape[1] == 2 and w.max() == 1 and (tri == tri[k][w.argmax()]).sum() > 1:      # opposite to a node between two sides of a curved border
                    lateral = 0
                if lateral < 1e-5 * size and _np.linalg.norm(r) < 4 * t:
                    keep = w > 1e-12
                    out.append((int(i), tri[k][keep], w[keep] / w[keep].sum()))
                    tied.add(int(i))
        return out

    def link_equations(self):
        """Rigid links as linear equations between degrees of freedom.

        Returns
        -------
        list of list of tuple
            One list for each equation, with terms ``(node, dof, coefficient)`` whose sum is zero; the degrees of freedom are 0 to 5 for
            the displacements and rotations about x, y and z. The first term is the node that follows.

        Examples
        --------
        >>> import structcad as sc
        >>> from structcad.shellmodel import shell_model
        >>> m = sc.Model(t=0.1)
        >>> s = m.collect([m.box(5, 3, m["t"]), m.box(5, 3, m["t"], origin=(4, 0, m["t"]))])
        >>> mesh = shell_model(s, joints="links").mesh(1.0)
        >>> print(len(mesh.links), len(mesh.link_equations()))
        8 48
        """
        eq = []
        for i, M, w in self.links:
            r = self.nodes[i] - w @ self.nodes[M]
            for d in range(3):
                j, k = (d + 1) % 3, (d + 2) % 3                        # (theta x r)_d = theta_j r_k - theta_k r_j
                q = [(i, d, 1.0)] + [(int(n), d, -v) for n, v in zip(M, w)]
                q += [(int(n), 3 + j, -v * r[k]) for n, v in zip(M, w) if r[k]] + [(int(n), 3 + k, v * r[j]) for n, v in zip(M, w) if r[j]]
                eq.append(q)
            for d in range(3, 6):
                eq.append([(i, d, 1.0)] + [(int(n), d, -v) for n, v in zip(M, w)])
        return eq

    def export(self, path, material=(1.0, 0.3, 1.0)):
        """Write the elements with thickness, offset and links.

        Parameters
        ----------
        path : str or path-like
            File; its extension gives the format: ``.inp``, ``.bdf``, ``.nas``, ``.vtk`` or ``.msh``.
        material : tuple of float, optional
            Young's modulus, Poisson's ratio and density, for ``.inp``, ``.bdf`` and ``.nas``. The default is a placeholder.

        Returns
        -------
        str or path-like
            ``path``.

        Raises
        ------
        ValueError
            If the format is not known, has no such element, or cannot hold the links.

        See Also
        --------
        structcad.io.export_mesh

        Notes
        -----
        Nastran elements get the thickness at every corner and the mean offset as ZOFFS. Abaqus elements are put into one shell section for each pair of thickness
        and offset; where these vary, the mean of the element is written. Abaqus gives the offset as a fraction of the thickness from the middle of the shell to
        the nodes, so its sign is the opposite. In both, links are written as equations (``MPC``, ``*EQUATION``). The files ``.vtk`` and ``.msh`` get the values
        as data of the elements; they cannot hold links, and a mesh with links is refused.

        Examples
        --------
        >>> import os, tempfile, structcad as sc
        >>> from structcad.shellmodel import shell_model
        >>> m = sc.Model(t=0.1)
        >>> file = os.path.join(tempfile.mkdtemp(), "plate.bdf")
        >>> path = shell_model(m.box(4, 3, m["t"])).mesh(1.0).export(file)
        >>> print(open(path).read().count("CQUAD4"))
        12
        """
        from .shellfiles import write
        return write(self, path, material)


def _foot(x, P):
    """Weights of the nearest point of triangles or segments P (n, k, 3) to x, and which one it is."""
    a = P[:, 0]
    if P.shape[1] == 2:
        d = P[:, 1] - a
        s = _np.clip(_np.einsum("ij,ij->i", x - a, d) / _np.einsum("ij,ij->i", d, d), 0, 1)
        k = int(_np.argmin(_np.linalg.norm(a + s[:, None] * d - x, axis=1)))
        return _np.array([1 - s[k], s[k]]), k
    u, v, w = P[:, 1] - a, P[:, 2] - a, x - a
    A, B, C, D, E = (_np.einsum("ij,ij->i", p, q) for p, q in ((u, u), (u, v), (v, v), (u, w), (v, w)))
    q = A * C - B * B
    s, t = (C * D - B * E) / q, (A * E - B * D) / q
    W = _np.stack([1 - s - t, s, t], 1)
    out = _np.maximum(-W.min(1), 0)                                     # inside a triangle, or beside it
    h = _np.linalg.norm(_np.einsum("ij,ijk->ik", _np.clip(W, 0, None) / _np.clip(W, 0, None).sum(1)[:, None], P) - x, axis=1)
    k = int(_np.lexsort((h, out > 1e-9))[0])
    W = _np.clip(W[k], 0, None)
    return W / W.sum(), k


def _tangential(P, r):
    """Length of the part of r that lies along the triangle or segment P."""
    q, _ = _np.linalg.qr((P[1:] - P[0]).T)
    return float(_np.linalg.norm(q.T @ r))


from . import arguments as _arguments  # noqa: E402

_arguments.guard(globals(), _arguments.PARTS)
