"""Assemblies as products: parts list, constraints between parts, mass, interference, positions for exploded views.

The methods of :class:`Product` belong to :class:`structcad.io.Assembly`. A constraint relates a plane, an axis or a point of one part to one of another part.
All constraints are solved together, and the positions have derivatives with respect to the parameters of the model.
"""
import math
import re
import numpy as np
from . import _core
from .arguments import warn as _warn
from ._core import Expr
from .api import Edge, Face, Shape, Vertex, _many, _unit, _val, _vsub
from .features import Hole, Round, circle, rounds

__all__ = ["Product", "Item", "Constraint", "Solution", "Clash"]
_H = 1e-30                                                             # step of the derivatives in the imaginary direction


class Item:
    """Row of a parts list, made by :meth:`Product.bill`.

    Parameters
    ----------
    number : int
        Number in the parts list, from 1.
    name : str
        Name of the first use of the part, or what the names of all uses have in common: "bolt" for "bolt1" and "bolt2".
    parts : tuple of int
        Numbers of the uses in :meth:`structcad.io.Assembly.placed`.
    shape : Shape
        The part.
    material : str
        Name of the material, or "".
    density : float or None
        Mass per volume.

    Attributes
    ----------
    count : int
        How often the part is used.
    volume : float
        Volume of one piece.
    mass : float or None
        Mass of one piece, None without a density.

    See Also
    --------
    Product.bill
    """

    def __init__(self, number, name, parts, shape, material, density):
        self.number, self.name, self.parts, self.shape, self.material, self.count = number, name, tuple(parts), shape, material, len(parts)
        self.volume = shape.volume
        self.mass = None if density is None else self.volume * _val(density)

    def __repr__(self):
        return f"<Item {self.number}: {self.count} x {self.name}{', ' + self.material if self.material else ''}{f', mass {self.mass:.6g}' if self.mass is not None else ''}>"


class Constraint:
    """Relation between two parts of an assembly, made by :meth:`Product.mate` and the methods like it.

    Parameters
    ----------
    kind : str
        "mate", "align", "coaxial", "distance" or "angle".
    a, b : tuple
        For both parts what the constraint takes from them: part, kind of the feature, point and direction.
    value : float or Expr
        Distance or angle.
    sense : int
        1 or -1 if the directions agree or are opposite, 0 if the nearer one is taken.
    refs : tuple
        The features as they were given, to find them again after a rebuild.
    text : str
        Description with the names of the parts.

    See Also
    --------
    Product.solve
    """

    def __init__(self, kind, a, b, value, sense, refs, text):
        self.kind, self.value, self.text, self._a, self._b, self._sense, self._refs = kind, value, text, a, b, sense, refs

    def __repr__(self):
        return f"<Constraint {self.text}>"

    def _rows(self, x, s, L):
        """Residuals for the 13 numbers (point and direction of a and of b, value); lengths are divided by L."""
        o, d, q, e, v = x[:3], x[3:6], x[6:9], x[9:12], x[12]
        k = self._a[0] + self._b[0]
        w = q - o
        across = lambda y, z: y - (y @ z) * z
        if self.kind == "angle":
            return np.array([d @ e - np.cos(v)])
        if self.kind == "coaxial":
            return np.concatenate([e - s * d, across(w, d) / L])
        if k == "planeplane":
            return np.array([*(e - s * d), (w @ d - v) / L])
        if k == "pointpoint":
            return w / L if v == 0 else np.array([(np.sqrt(w @ w) - v) / L])
        if k in ("planepoint", "pointplane"):                                            # the point lies on the side of the normal
            return np.array([(w @ d if k[2] == "a" else -(w @ e)) - v]) / L
        if k in ("planeaxis", "axisplane"):
            return np.array([d @ e, ((w @ d if k[0] == "p" else -(w @ e)) - v) / L])
        r = across(w, d if k[0] == "a" else e)                                           # an axis with a point or a parallel axis
        r = r / L if v == 0 else np.array([(np.sqrt(r @ r) - v) / L])
        return np.concatenate([e - s * d, r]) if k == "axisaxis" else r


class Solution:
    """Result of :meth:`Product.solve`.

    Parameters
    ----------
    free : dict
        ``{name: n}``: number of independent motions that a part still has, 0 to 6. Parts that move only together count each for itself.
    freedom : int
        Number of independent motions of the whole assembly.
    redundant : list of Constraint
        Constraints that add nothing to those before them; the positions fulfil all of them.
    residual : float
        Largest error of a constraint: of directions, and of lengths divided by the size of the assembly.
    not_differentiable : dict
        ``{parameter: reason}`` for parameters with which the constraints would contradict each other.

    See Also
    --------
    Product.solve, Product.motion
    """

    def __init__(self, free, freedom, redundant, residual, not_differentiable):
        self.free, self.freedom, self.redundant, self.residual, self.not_differentiable = free, freedom, redundant, residual, not_differentiable

    def __repr__(self):
        return f"<Solution: {self.freedom} free motions{', ' + str(len(self.redundant)) + ' redundant constraints' if self.redundant else ''}>"


class Clash:
    """Two parts that overlap, touch or are too close, found by :meth:`Product.interference`.

    Parameters
    ----------
    names : tuple of str
        Names of the parts, the attributes `a` and `b`.
    parts : tuple of int
        Their numbers in :meth:`structcad.io.Assembly.placed`.
    c : structcad.near.Clearance
        What the kernel found.
    volume : float
        Common volume of solids that overlap, else 0.
    rate : numpy.ndarray
        Its derivatives.
    lost : numpy.ndarray
        Parameters for which the placements have no derivatives.

    Attributes
    ----------
    a, b : str
        Names of the parts.
    state : str
        "overlap", "touch" or "near".
    distance : float
        Smallest distance; 0 if they touch or overlap.
    points : tuple of two (3,) arrays
        Nearest points, in the coordinates of the assembly.
    volume_gradient : numpy.ndarray
        Derivatives of the volume.

    See Also
    --------
    Product.interference
    """

    def __init__(self, names, parts, c, volume, rate, lost):
        (self.a, self.b), self.parts, self.state = names, parts, c.state
        self.distance, self.points, self.volume, self.volume_gradient, self._d, self._lost = c.distance.value, c.distance.points, volume, rate, c.distance, lost

    @property
    def gradient(self):
        """Derivatives of the distance.

        Returns
        -------
        (n_parameters,) array
            With the motion of the parts; NaN where no derivative exists.
        """
        g = np.array(self._d.gradient)
        g[self._lost] = np.nan
        return g

    def __repr__(self):
        return f"<Clash {self.a} - {self.b}: {self.state}{f', volume {self.volume:.6g}' if self.state == 'overlap' else f', distance {self.distance:.6g}' if self.state == 'near' else ''}>"


def _turned(M, x, shift=True):
    """Expressions of a point or direction after a placement."""
    if np.array_equal(M, np.eye(4)):
        return tuple(x)
    return tuple(sum((x[j] * float(M[i, j]) for j in range(3)), float(M[i, 3]) if shift else 0.0) for i in range(3))


def _feature(shape, ref):
    """What a constraint takes from a part: ("plane" | "axis" | "point", point, direction) as expressions, and a description."""
    if isinstance(ref, str) or callable(ref):
        f = shape.faces_with(ref) if isinstance(ref, str) else [f for f in shape.faces if ref(f)]
        if not f and callable(ref):
            f = [e for e in shape.edges if ref(e)]
        what = f"tag {ref!r}" if isinstance(ref, str) else "the rule"
        if not f:
            raise ValueError(f"{what} selects no face or edge")
        if len(f) > 1:                                                                   # both halves of a cylinder are one feature
            r = [r for r in rounds(shape) if f[0] in r.faces] if isinstance(f[0], Face) else []
            if not r or any(g not in r[0].faces for g in f):
                raise ValueError(f"{what} selects {len(f)} faces or edges of different surfaces")
        k, o, d, _ = _feature(shape, f[0])
        return k, o, d, what
    if isinstance(ref, (Vertex, Edge, Face)):
        if ref.model is not shape.model or ref.index not in shape._ent()[(Face, Edge, Vertex).index(type(ref))]:
            raise ValueError(f"{ref!r} does not belong to the part")
        what = f"{type(ref).__name__.lower()} {ref.index}"
        if isinstance(ref, Vertex):
            return "point", ref.expr, (0.0, 0.0, 1.0), what
        if isinstance(ref, Edge):
            if ref.type == "line":
                a, b = ref.expr_at(0.0), ref.expr_at(1.0)
                return "axis", a, _unit(_vsub(b, a)), what
            c, _, n = circle(ref)
            return "axis", c, _unit(n), what
        kind, o, _, _, z, *_ = _core.surface_def(shape.model._m, ref.index)
        if kind == "nurbs":
            raise ValueError(f"{what} is a free-form surface: a constraint needs a plane, a round surface, an edge or a point")
        if kind == "plane":
            f = next(f for f in shape.faces if f == ref)                                 # with the side of the material
            return "plane", o, z if np.dot([_val(c) for c in z], f.normal) > 0 else tuple(-c for c in z), what
        return "point" if kind == "sphere" else "axis", o, z, what
    if isinstance(ref, Hole):
        return "axis", ref._entry, tuple(ref.main._data[1]) if np.dot(ref.main.axis, ref.axis) > 0 else tuple(-c for c in ref.main._data[1]), repr(ref)[1:-1]
    if isinstance(ref, Round):
        return "axis", ref._data[0], ref._data[1], repr(ref)[1:-1]
    if _many(ref) and len(ref) == 3 and not any(_many(c) for c in ref):
        return "point", tuple(ref), (0.0, 0.0, 1.0), "point"
    if _many(ref) and len(ref) == 2 and all(_many(c) and len(c) == 3 for c in ref):
        return "free", tuple(ref[0]), _unit(ref[1]), "line or plane"
    raise ValueError(f"{ref!r}: a constraint needs a Face, Edge, Vertex, Hole, tag, rule, point, or (point, direction)")


def _skew(w):
    """Matrices of w x, for vectors in the first axis of w (3, n): shape (3, 3, n)."""
    z = np.zeros_like(w[0])
    return np.array([[z, -w[2], w[1]], [w[2], z, -w[0]], [-w[1], w[0], z]])


def _turn(w):
    """Rotation by the vector w."""
    a = np.linalg.norm(w)
    if a == 0:
        return np.eye(3)
    K = _skew(w / a)
    return np.eye(3) + math.sin(a) * K + (1 - math.cos(a)) * K @ K


class Product:
    """Methods of :class:`structcad.io.Assembly` for parts lists, constraints, mass, interference and exploded views.

    See :doc:`/placing_parts`.

    See Also
    --------
    structcad.io.Assembly

    Notes
    -----
    A constraint is written with ``(part, feature)`` for both parts. The part is its name or number in the assembly; ``"frame/bolt"`` is a part of the subassembly "frame",
    which moves as a whole. The feature is a Face, Edge, Vertex or :class:`structcad.features.Hole` of the part before it is placed, a tag, a rule such as ``lambda f: f.type == "plane"``,
    a point (three numbers), or ``(point, direction)`` for an axis or a plane, in the coordinates of the part. Faces of cylinders, cones and tori, straight edges and circles stand for
    their axis, a sphere for its centre. The normal of a plane face points out of the material.
    """

    # -- parts
    def _which(self, name):
        """Number of the part that moves, placement within it, shape."""
        if isinstance(name, (int, np.integer)):
            if not 0 <= name < len(self.parts):
                raise ValueError(f"part {name}: the numbers go from 0 to {len(self.parts) - 1}")
            q, _, _ = self.parts[name]
            if not isinstance(q, Shape):
                raise ValueError(f"part {name} is an assembly: name a part of it, for example {self.parts[name][1] + '/' + q.placed()[0][1]!r}")
            return int(name), np.eye(4), q
        hits = []
        for i, (q, n, _) in enumerate(self.parts):
            hits += [(i, T, s) for s, k, T in ([(q, n, np.eye(4))] if isinstance(q, Shape) else [(s, f"{n}/{k}", T) for s, k, T in q.placed()]) if k == name]
        if len(hits) != 1:
            raise ValueError(f"part {name!r}: {'no' if not hits else 'more than one'} part has this name{'' if not hits else '; use its number, from 0 to ' + str(len(self.parts) - 1)}")
        return hits[0]

    def _model(self, needed=True):
        """The model of the parts, None if they belong to several."""
        m = {id(s.model): s.model for s, _, _ in self.placed()}
        if len(m) > 1 and needed:
            raise ValueError("the parts belong to different models: build or import them in one model")
        return next(iter(m.values())) if len(m) == 1 else None

    def bill(self, materials=None):
        """Parts list: every different part once, with the number of its uses.

        Parameters
        ----------
        materials : dict, optional
            ``{name: (material, density)}`` or ``{name: density}`` by name of a row or of a part.

        Returns
        -------
        list of Item
            In the order of the first use. Parts of subassemblies count as parts of this assembly.

        Raises
        ------
        ValueError
            If a name in `materials` is not in the list.

        See Also
        --------
        mass, structcad.drawing.Drawing.parts_list

        Notes
        -----
        Uses are equal if the same Shape was added; two shapes built with equal sizes are two rows. A material that was given to the part, or read with it from a STEP file, is used if `materials` has none.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> bolt = m.cylinder(3, 10)
        >>> a = sc.Assembly("frame").add(m.box(40, 20, 5), "plate").add(bolt, "bolt1").add(bolt, "bolt2", at=(20, 0, 0))
        >>> a.bill({"plate": ("steel", 7.85e-6)})
        [<Item 1: 1 x plate, steel, mass 0.0314>, <Item 2: 2 x bolt>]
        """
        groups, given, used = {}, dict(materials or {}), set()
        for i, (s, n, _) in enumerate(self.placed()):
            groups.setdefault(id(s), (s, []))[1].append((i, n))
        rows = []
        for s, uses in groups.values():
            names = [n.rsplit("/", 1)[-1] for _, n in uses]
            stems = {re.sub(r"[\s_.-]*\d+$", "", n) for n in names}
            name = names[0] if len(set(names)) == 1 or len(stems) > 1 or not min(stems) else stems.pop()
            key = next((k for k in (name, *names, *(n for _, n in uses)) if k in given), None)
            used |= {name, *names, *(n for _, n in uses)}
            mat = given[key] if key is not None else (s.info.get("material", ""), None)
            mat = mat if isinstance(mat, tuple) else ("", mat)
            rows.append(Item(len(rows) + 1, name, [i for i, _ in uses], s, str(mat[0]), mat[1]))
            rows[-1]._density = mat[1]
        if set(given) - used:
            raise ValueError(f"bill: no part has the name {', '.join(map(repr, sorted(set(given) - used)))}")
        return rows

    def mass(self, materials=None):
        r"""Mass, centre of mass and inertia of the parts and of the whole, with derivatives.

        Parameters
        ----------
        materials : dict or float
            Densities as in :meth:`bill`, or one number for all parts.

        Returns
        -------
        dict
            ``{number of the part: properties}`` for the parts of :meth:`structcad.io.Assembly.placed`, and ``"total"``. The properties are ``mass``, ``center`` (3,) and ``inertia`` (3, 3)
            about the centre of mass in the directions of the assembly. If all parts belong to one model also ``d_mass``, ``d_center`` and ``d_inertia`` with one more axis at the end for the parameters.

        Raises
        ------
        ValueError
            If a part has no density or no volume.

        See Also
        --------
        structcad.structural.mass_properties : The same for one shape.

        Notes
        -----
        The derivatives contain the change of the parts and their motion, see :meth:`solve`. The integrals of each different part are computed once.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(h=2.0)
        >>> a = sc.Assembly().add(m.box(1, 1, m["h"]), "leg").add(m.box(1, 1, 1), "top").mate(("leg", "zmax"), ("top", "zmin"))
        >>> _ = a.solve()
        >>> q = a.mass(1.0)["total"]
        >>> print(round(q["mass"], 9), q["center"][2], q["d_center"][2])
        3.0 1.5 [0.5]
        """
        from .structural import _forward
        rows = self.bill() if materials is None or not isinstance(materials, dict) else self.bill(materials)
        m = self._model(False)
        n = len(m.names) if m is not None else 0
        ix = np.array([[0, 3, 4], [3, 1, 5], [4, 5, 2]])
        what, placed, rates = {}, self.placed(), self._rates()
        for r in rows:
            density = r._density if isinstance(materials, (dict, type(None))) else materials
            if density is None:
                raise ValueError(f"mass: part {r.name!r} has no density")
            if not r.volume > 0:
                raise ValueError(f"mass: part {r.name!r} has no volume; use structcad.structural.mass_properties for sheets")
            if not _val(density) > 0:
                raise ValueError(f"mass: the density of {r.name!r} must be positive, here {_val(density):.6g}")
            r.shape._warn_degenerate()
            v, d = r.shape._props(3, tuple(np.mean(r.shape.bbox, axis=0)))
            v, d = np.array(v), np.array(d) if n else np.zeros((10, 0))
            near = np.mean(r.shape.bbox, axis=0)
            g = _core.expr_rates(m._m, [density])[1][0] if n and isinstance(density, Expr) else np.zeros(n)
            for i in r.parts:
                what[i] = v, d, near, _val(density), g
        total, dtotal, out = np.zeros(10), np.zeros((10, n)), {}
        c0 = np.mean(self.bbox, axis=0)

        def tensor(v):                                                                   # from the sums of mass, first and second moments about c0
            c = v[1:4] / v[0]
            S = v[4:][ix] - v[0] * np.outer(c, c)
            return dict(mass=v[0], center=c + c0, inertia=np.trace(S) * np.eye(3) - S)
        flat = lambda S: np.array([S[0, 0], S[1, 1], S[2, 2], S[0, 1], S[0, 2], S[1, 2]])
        for i, (s, _, M) in enumerate(placed):
            v, d, near, rho, g = what[i]
            R, V, c = M[:3, :3], v[0], v[1:4]
            C = v[4:][ix] - V * np.outer(c - near, c - near)                             # about the centroid, in the coordinates of the part
            x = R @ c + M[:3, 3] - c0
            sums = lambda V, x, S: np.concatenate([[V], V * x, flat(S + V * np.outer(x, x))])
            q = rho * sums(V, x, R @ C @ R.T)
            dq = np.empty((10, n))
            for k in range(n):                                                           # change of the part, then its motion
                e = c - near
                dC = d[4:, k][ix] - d[0, k] * np.outer(e, e) - V * (np.outer(d[1:4, k], e) + np.outer(e, d[1:4, k]))
                w, t = rates[i][:3, k], rates[i][3:, k]
                S, W = R @ C @ R.T, _skew(w)
                dx = R @ d[1:4, k] + np.cross(w, x + c0) + t
                dS = R @ dC @ R.T + W @ S - S @ W
                dq[:, k] = g[k] * q / rho + rho * np.concatenate([[d[0, k]], d[0, k] * x + V * dx, flat(dS + d[0, k] * np.outer(x, x) + V * (np.outer(dx, x) + np.outer(x, dx)))])
            total, dtotal = total + q, dtotal + dq
            out[i] = _forward(tensor, [q], [dq])
        out["total"] = _forward(tensor, [total], [dtotal])
        if m is None:
            out = {k: {a: b for a, b in p.items() if a[:2] != "d_"} for k, p in out.items()}
        return out

    # -- constraints
    def fix(self, *names):
        """Keep parts where they are.

        Parameters
        ----------
        *names : str or int
            Parts. Without any call of this method the first part of the assembly is fixed.

        Returns
        -------
        Assembly
            This assembly, so that calls can be chained.
        """
        self._fixed |= {self._top(n) for n in names}
        return self

    def _top(self, name):
        """Number of a part or subassembly."""
        k = [i for i, p in enumerate(self.parts) if name in (i, p[1])]
        if len(k) != 1:
            raise ValueError(f"part {name!r}: {'no' if not k else 'more than one'} part has this name; the numbers go from 0 to {len(self.parts) - 1}")
        return k[0]

    def _constrain(self, kind, a, b, value=0.0, sense=0, needs=None):
        ends = []
        for r in (a, b):
            if not (_many(r) and len(r) == 2 and isinstance(r[0], (str, int, np.integer))):
                raise ValueError(f"{kind}: {r!r} must be (part, feature)")
            i, T, s = self._which(r[0])
            try:
                k, o, d, what = _feature(s, r[1])
            except ValueError as e:
                raise ValueError(f"{kind}, part {r[0]!r}: {e}") from None
            if k == "free":
                k = needs or "axis"
            if needs and k != needs:
                raise ValueError(f"{kind}, part {r[0]!r}: {what} is {dict(plane='a plane', axis='an axis', point='a point')[k]}, but {dict(plane='a plane', axis='an axis')[needs]} is needed")
            ends.append((k, i, _turned(T, o), _turned(T, d, False), s.model, f"{r[0]} ({what})"))
        if ends[0][1] == ends[1][1]:
            raise ValueError(f"{kind}: both features belong to the part {self.parts[ends[0][1]][1]!r}, which moves as a whole")
        if not np.isfinite(_val(value)):
            raise ValueError(f"{kind}: the value is not a number")
        c = Constraint(kind, ends[0], ends[1], value, sense, (a, b), f"{kind} {ends[0][5]} - {ends[1][5]}" + (f" {_val(value):.6g}" if kind in ("distance", "angle") or _val(value) else ""))
        self.constraints.append(c)
        self._motion = None
        return self

    def mate(self, a, b, gap=0.0):
        """Two plane faces look at each other.

        See :doc:`/placing_parts`.

        Parameters
        ----------
        a, b : tuple
            ``(part, feature)``, see :class:`Product`; both are planes.
        gap : float or Expr, default 0
            Distance between them, positive if there is space between the parts.

        Returns
        -------
        Assembly
            This assembly, so that calls can be chained. :meth:`solve` moves the parts.

        See Also
        --------
        align : The faces look in the same direction.

        Examples
        --------
        >>> import structcad as sc
        >>> b = sc.Model().box(3, 2, 1)
        >>> a = sc.Assembly('two').add(b, 'low').add(b, 'high', at=(0, 0, 5))
        >>> _ = a.mate(('low', 'zmax'), ('high', 'zmin'))
        >>> a.solve().free
        {'low': 0, 'high': 3}
        """
        return self._constrain("mate", a, b, gap, -1, "plane")

    def align(self, a, b, offset=0.0):
        """Two plane faces look in the same direction.

        See :doc:`/placing_parts`.

        Parameters
        ----------
        a, b : tuple
            ``(part, feature)``, see :class:`Product`; both are planes.
        offset : float or Expr, default 0
            Distance of the second plane from the first in the direction of the normal; 0 if they are flush.

        Returns
        -------
        Assembly
            This assembly, so that calls can be chained. :meth:`solve` moves the parts.

        See Also
        --------
        mate : The faces look at each other.

        Examples
        --------
        >>> import structcad as sc
        >>> b = sc.Model().box(3, 2, 1)
        >>> a = sc.Assembly('two').add(b, 'one').add(b, 'other', at=(0, 5, 0))
        >>> _ = a.align(('one', 'zmax'), ('other', 'zmax'), 0.5)
        >>> a.solve().free
        {'one': 0, 'other': 3}
        """
        return self._constrain("align", a, b, offset, 1, "plane")

    def coaxial(self, a, b, opposite=None):
        """Two axes lie on one line.

        Parameters
        ----------
        a, b : tuple
            ``(part, feature)``, see :class:`Product`; both have an axis.
        opposite : bool, optional
            Direction of the second axis relative to the first. Default: whatever is nearer to the present position.

        Returns
        -------
        Assembly
            This assembly, so that calls can be chained. :meth:`solve` moves the parts.
        """
        return self._constrain("coaxial", a, b, 0.0, 0 if opposite is None else -1 if opposite else 1, "axis")

    def distance(self, a, b, value):
        """Distance between points, axes and planes.

        Parameters
        ----------
        a, b : tuple
            ``(part, feature)``, see :class:`Product`.
        value : float or Expr
            The distance. From a plane it is measured along its normal and may be negative, otherwise it is positive.

        Returns
        -------
        Assembly
            This assembly, so that calls can be chained. :meth:`solve` moves the parts.

        Raises
        ------
        ValueError
            If the value is negative where it has no sign.

        Notes
        -----
        Two planes or two axes become parallel too, and an axis becomes parallel to a plane.
        """
        self._constrain("distance", a, b, value)
        c = self.constraints[-1]
        if "plane" not in (c._a[0], c._b[0]) and _val(value) < 0:
            self.constraints.pop()
            raise ValueError(f"{c.text}: this distance cannot be negative")
        return self

    def angle(self, a, b, value):
        """Angle between two directions.

        Parameters
        ----------
        a, b : tuple
            ``(part, feature)``, see :class:`Product`: axes, or planes for their normals out of the material.
        value : float or Expr
            Angle in radians, between 0 and pi.

        Returns
        -------
        Assembly
            This assembly, so that calls can be chained. :meth:`solve` moves the parts.

        Raises
        ------
        ValueError
            If a feature is a point, or if the angle is 0, pi or outside.

        Notes
        -----
        For parallel directions use :meth:`mate`, :meth:`align` or :meth:`distance`: near 0 and pi the angle does not change smoothly with the position.
        """
        if not 1e-4 <= _val(value) <= math.pi - 1e-4:
            raise ValueError(f"angle {_val(value):.6g}: it must be larger than 0 and smaller than pi; use mate(), align() or distance() for parallel directions")
        self._constrain("angle", a, b, value)
        c = self.constraints[-1]
        if "point" in (c._a[0], c._b[0]):
            self.constraints.pop()
            raise ValueError(f"{c.text}: a point has no direction")
        return self

    def _moving(self):
        fixed = self._fixed or {0}
        return [i for i in range(len(self.parts)) if i not in fixed]

    def solve(self):
        r"""Move the parts so that all constraints hold.

        Returns
        -------
        Solution
            Free motions and redundant constraints. The placements in `parts` are the new ones.

        Raises
        ------
        ValueError
            If the constraints contradict each other; the message names those that do not hold in the best position. The parts stay where they were.

        Warns
        -----
        UserWarning
            If constraints that depend on parameters hold only for the present values.

        See Also
        --------
        motion, fix, rebuild

        Notes
        -----
        Each moving part has six unknowns, a small rotation and a displacement :math:`q`. The constraints :math:`r(q, p) = 0` are solved by Newton steps
        :math:`\delta q = -J^+ r`, with the pseudoinverse of :math:`J = \partial r / \partial q`: of all steps that fulfil the linear equations it is the shortest, so parts that are not fully constrained
        move as little as needed and redundant constraints do no harm. A step that does not reduce :math:`|r|` is damped [1]_. If the search ends at a position where the constraints do not hold, it is repeated from other
        rotations of the parts, always the same ones.

        The derivatives with respect to a parameter follow from the implicit function theorem, :math:`dq/dp = -J^+ \partial r / \partial p`, where :math:`\partial r / \partial p` contains the
        change of the faces, edges and values. If :math:`J\,dq/dp + \partial r / \partial p` is not zero, the constraints contradict each other as soon as the parameter changes, as with two pins of fixed distance in two holes
        whose distance is a parameter. Then there is no derivative, and ``Solution.not_differentiable`` tells so. In the directions in which a part is free, the derivative is that of the position given to
        :meth:`structcad.io.Assembly.add`, in general zero.

        The work grows with the cube of the number of moving parts.

        References
        ----------
        .. [1] J. Nocedal, S. J. Wright, Numerical Optimization, 2nd edition, Springer, 2006, chapter 10.

        Examples
        --------
        >>> import structcad as sc
        >>> from structcad.features import holes
        >>> m = sc.Model(t=8.0)
        >>> plate = m.box(60, 40, m["t"]).hole(5, (20, 20, m["t"]))
        >>> pin = m.cylinder(5, 30)
        >>> a = sc.Assembly().add(plate, "plate").add(pin, "pin", at=(100, 0, 50))
        >>> _ = a.coaxial(("plate", holes(plate)[0]), ("pin", ((0, 0, 0), (0, 0, 1)))).align(("plate", "zmax"), ("pin", "end"))
        >>> s = a.solve()
        >>> s.free["pin"], a.parts[1][2][:3, 3].round(9).tolist()
        (1, [20.0, 20.0, -22.0])
        >>> a.motion("pin")[3:, 0].round(9).tolist()
        [0.0, 0.0, 1.0]
        """
        if not self.parts:
            raise ValueError("the assembly is empty")
        move, C = self._moving(), self.constraints
        n = 6 * len(move)
        at = {k: 6 * i for i, k in enumerate(move)}
        lo, hi = self.bbox
        L = float(np.linalg.norm(hi - lo)) or 1.0
        size = {}                                                                        # centre and radius of every part in its own coordinates
        for i in move:
            q = self.parts[i][0]
            a, b = q.bbox
            size[i] = (np.asarray(a) + b) / 2
        pts = [[np.array([_val(z) for z in x]) for e in (c._a, c._b) for x in (e[2], e[3])] for c in C]
        vals = [_val(c.value) for c in C]

        def world(P, k):
            Ra, Rb = P[C[k]._a[1]], P[C[k]._b[1]]
            o, d, q, e = pts[k]
            return np.concatenate([Ra[:3, :3] @ o + Ra[:3, 3], Ra[:3, :3] @ d, Rb[:3, :3] @ q + Rb[:3, 3], Rb[:3, :3] @ e, [vals[k]]])

        def rows(P, S, want=True):
            """Residuals, their derivatives with respect to the motions, and for every constraint its part of both and the derivatives by its 13 numbers."""
            r, J, D, start = [], [], [], [0]
            for k, c in enumerate(C):
                x = world(P, k)
                f = c._rows(x, S[k], L)
                r.append(f)
                start.append(start[-1] + len(f))
                if not want:
                    continue
                G = np.stack([np.imag(c._rows(x + 1j * _H * u, S[k], L)) / _H for u in np.eye(13)], 1)
                D.append(G)
                Q = np.zeros((len(f), n))
                for j, e in ((0, c._a), (6, c._b)):
                    if e[1] in at:
                        z = P[e[1]][:3, :3] @ size[e[1]] + P[e[1]][:3, 3]                # rotation about the middle of the part, as length at the distance L
                        g, h = G[:, j:j + 3], G[:, j + 3:j + 6]
                        Q[:, at[e[1]]:at[e[1]] + 3] = (np.cross(x[j:j + 3] - z, g) + np.cross(x[j + 3:j + 6], h))
                        Q[:, at[e[1]] + 3:at[e[1]] + 6] = g * L
                J.append(Q)
            cat = lambda a, m: np.concatenate(a) if a else np.zeros(m)
            return cat(r, 0), cat(J, (0, n)), D, start

        def moved(P, q):
            P = list(P)
            for i, j in at.items():
                R = _turn(q[j:j + 3])
                z = P[i][:3, :3] @ size[i] + P[i][:3, 3]
                M = np.eye(4)
                M[:3, :3] = R @ P[i][:3, :3]
                M[:3, 3] = z + L * q[j + 3:j + 6] - M[:3, :3] @ size[i]
                P[i] = M
            return P

        def senses(P):
            out = []
            for k, c in enumerate(C):
                x = world(P, k)
                out.append(c._sense or (1 if x[3:6] @ x[9:12] >= 0 else -1))
            return out

        def search(P):
            S = senses(P)
            r, J, *_ = rows(P, S)
            e, damp = np.linalg.norm(r), 0.0
            for _ in range(100):
                if e < 1e-13 * max(1, len(r)):
                    break
                U, s, V = np.linalg.svd(J, full_matrices=False)
                s = np.where(s > 1e-9 * max(s.max(initial=0), 1e-300), s, 0)
                while True:
                    with np.errstate(divide="ignore", invalid="ignore"):
                        f = np.where(s > 0, s / (s * s + damp), 0.0)
                    q = -V.T @ (f * (U.T @ r))
                    big = np.abs(q).max(initial=0)
                    q = q * min(1.0, 1.0 / big) if big > 0 else q
                    T = moved(P, q)
                    e1 = np.linalg.norm(rows(T, S, False)[0])
                    if e1 < e * (1 - 1e-12) or damp > 1e6:
                        break
                    damp = max(10 * damp, 1e-6)
                if not e1 < e:
                    break
                slow = e1 > 0.999 * e and e1 > 1e-9
                P, e, damp = T, e1, damp / 10 if damp > 1e-9 else 0.0
                if slow:                                                                 # a minimum in which the constraints do not hold
                    break
                r, J, *_ = rows(P, S)
            return e, P, S
        P0 = [M for _, _, M in self.parts]
        best = search(P0)
        seed = np.random.default_rng(1)
        for _ in range(24):
            if best[0] < 1e-9:
                break
            q = np.zeros(n)
            for j in at.values():
                w = seed.normal(size=3)
                q[j:j + 3] = w / np.linalg.norm(w) * seed.uniform(0.3, math.pi)
            other = search(moved(P0, q))
            if other[0] < 0.5 * best[0]:
                best = other
        e, P, S = best
        r, J, D, start = rows(P, S)
        if not e < 1e-9:
            bad = [c.text for k, c in enumerate(C) if np.abs(r[start[k]:start[k + 1]]).max() > 1e-7]
            raise ValueError(f"the constraints contradict each other, or are too far from the present position. Not fulfilled: {'; '.join(bad[:6])}{' ..' if len(bad) > 6 else ''}")
        self.parts = [(q, name, np.array(M)) for (q, name, _), M in zip(self.parts, P)]
        # rank of the equations, and which of them repeat others
        scale = np.linalg.norm(J, axis=0).max(initial=0) or 1.0
        rank = lambda A: int((np.linalg.svd(A, compute_uv=False) > 1e-8 * scale).sum()) if A.size else 0
        B, twice = np.zeros((0, n)), []
        for k, c in enumerate(C):
            A = J[start[k]:start[k + 1]]
            A = A - A @ B.T @ B
            U, s, V = np.linalg.svd(A, full_matrices=False)
            new = V[s > 1e-8 * scale]
            if not len(new):
                twice.append(c)
            B = np.concatenate([B, new])
        Z = np.eye(n) - B.T @ B                                                          # projection on the free motions
        free = {name: 0 if i not in at else rank(Z[at[i]:at[i] + 6] * scale) for i, (_, name, _) in enumerate(self.parts)}
        # derivatives
        m, why = self._model(False), {}
        if m is not None and m.names:
            N = len(m.names)
            base = [self._own_rates(i) for i in range(len(self.parts))]
            q0 = np.zeros((n, N))
            for i, j in at.items():
                z = P[i][:3, :3] @ size[i] + P[i][:3, 3]
                q0[j:j + 3] = base[i][:3]
                q0[j + 3:j + 6] = (np.cross(base[i][:3], z, axis=0) + base[i][3:]) / L
            dr = np.zeros((len(r), N))
            for k, c in enumerate(C):
                x, dx = world(P, k), np.zeros((13, N))
                for j, e in ((0, c._a), (6, c._b)):
                    R = P[e[1]][:3, :3]
                    g = _core.expr_rates(m._m, [z if isinstance(z, Expr) else Expr(float(z)) for z in (*e[2], *e[3])])[1]
                    dx[j:j + 3], dx[j + 3:j + 6] = R @ g[:3], R @ g[3:]
                    if e[1] not in at:                                                   # fixed parts move as given
                        dx[j:j + 3] += np.cross(base[e[1]][:3], x[j:j + 3], axis=0) + base[e[1]][3:]
                        dx[j + 3:j + 6] += np.cross(base[e[1]][:3], x[j + 3:j + 6], axis=0)
                if isinstance(c.value, Expr):
                    dx[12] = _core.expr_rates(m._m, [c.value])[1][0]
                dr[start[k]:start[k + 1]] = D[k] @ dx
            dr += J @ q0
            U, s, V = np.linalg.svd(J, full_matrices=False)
            f = np.where(s > 1e-8 * scale, 1 / np.maximum(s, 1e-300), 0)
            dq = -V.T @ (f[:, None] * (U.T @ dr))
            left = np.abs(J @ dq + dr).max(0, initial=0)
            for k in np.nonzero(left > 1e-7 * (np.abs(dr).max(0, initial=0) + 1e-6 * scale))[0]:
                b = next(c for i, c in enumerate(C) if np.abs((J @ dq + dr)[start[i]:start[i + 1], k]).max() > 0.5 * left[k])
                why[m.names[k]] = f"the constraints hold only for the present value; when it changes, {b.text} contradicts the others"
                dq[:, k] = np.nan
            dq += q0
            motion = []
            for i in range(len(self.parts)):
                if i in at:
                    j, z = at[i], P[i][:3, :3] @ size[i] + P[i][:3, 3]
                    motion.append(np.concatenate([dq[j:j + 3], L * dq[j + 3:j + 6] - np.cross(dq[j:j + 3], z, axis=0)]))
                else:
                    motion.append(base[i])
            if why:
                _warn("solve: no derivatives with respect to " + "; ".join(f"{k}: {v}" for k, v in why.items()))
        elif m is None and any(isinstance(z, Expr) and not z.is_constant for c in C for z in (*c._a[2], *c._a[3], *c._b[2], *c._b[3], c.value)):
            motion = "the parts belong to different models, so that the positions have no derivatives: build them in one model"
        else:
            motion = [np.zeros((6, 0 if m is None else len(m.names))) for _ in self.parts]
        self._motion = motion
        self.solution = Solution(free, n - len(B), twice, float(np.abs(r).max(initial=0)), why)
        return self.solution

    def _own_rates(self, i):
        """Derivatives of the placement given to add(): angular velocity and velocity of the origin of the assembly as if it belonged to the part."""
        m = self._model(False)
        N = len(m.names) if m is not None else 0
        at, angle, axis = self._given[i]
        if N == 0 or not any(isinstance(z, Expr) and not z.is_constant for z in (*at, angle, *axis)):
            return np.zeros((6, N))
        E = [z if isinstance(z, Expr) else Expr(float(z)) for z in (*at, angle, *_unit(axis))]
        v, g = _core.expr_rates(m._m, E)
        a, z, dz = v[3], np.array(v[4:7]), g[4:7]
        w = z[:, None] * g[3] + math.sin(a) * dz + (1 - math.cos(a)) * np.cross(z, dz, axis=0)
        return np.concatenate([w, g[:3] - np.cross(w, np.array(v[:3]), axis=0)])

    def _rates(self):
        """Derivatives of all placements of placed(), shape (6, n_parameters) each."""
        m = self._model(False)
        N = len(m.names) if m is not None else 0
        if self.constraints and self._motion is None:
            raise ValueError("the constraints were changed: call solve() first")
        if isinstance(self._motion, str):
            raise ValueError(self._motion)
        out = []
        for i, (q, _, M) in enumerate(self.parts):
            g = self._motion[i] if self._motion is not None and self.constraints else self._own_rates(i)
            if isinstance(q, Shape):
                out.append(g)
            else:                                                                        # motion of a part within a subassembly, then with it
                R = M[:3, :3]
                for h in q._rates():
                    h = h if h.shape[1] == N else np.zeros((6, N))
                    w = R @ h[:3]
                    out.append(np.concatenate([g[:3] + w, g[3:] + R @ h[3:] - np.cross(w, M[:3, 3], axis=0)]))
        return out

    def motion(self, part):
        """Derivatives of the placement of a part with respect to the parameters.

        Parameters
        ----------
        part : str or int
            Name or number of the part.

        Returns
        -------
        (6, n_parameters) array
            Angular velocity, and velocity of the point that is at the origin of the assembly: a point x of the part moves with ``v + cross(w, x)``. The columns have the order of
            :attr:`structcad.api.Model.names`; NaN where no derivative exists.

        Raises
        ------
        ValueError
            If the constraints were changed after :meth:`solve`, or if the parts belong to different models.

        See Also
        --------
        solve, placed_shapes

        Notes
        -----
        A part of a subassembly moves with it. The change of the part's own dimensions is not contained: a point x of the part that moves itself with dx/dp has the total velocity
        ``v + cross(w, x) + R dx/dp`` with the rotation R of the placement.
        """
        self._model()
        names = [n for _, n, _ in self.placed()]
        if isinstance(part, str) and part not in names:
            i = self._top(part)
            return self._motion[i] if self.constraints and self._motion is not None else self._own_rates(i)
        k = [i for i, n in enumerate(names) if part in (i, n)]
        if len(k) != 1:
            raise ValueError(f"part {part!r}: {'no' if not k else 'more than one'} part has this name")
        return self._rates()[k[0]]

    def _placed_shape(self, k, rates, strict=True):
        s, name, M = self.placed()[k]
        m, g = s.model, rates[k]
        w = np.array([M[2, 1] - M[1, 2], M[0, 2] - M[2, 0], M[1, 0] - M[0, 1]]) / 2
        a = math.atan2(np.linalg.norm(w), (np.trace(M[:3, :3]) - 1) / 2)
        if a > 1e-14:
            if np.linalg.norm(w) < 1e-7:                                                 # half a turn: the axis from the symmetric part
                B = (M[:3, :3] + np.eye(3)) / 2
                w = B[:, np.argmax(np.diag(B))]
            s = s.rotate(a, tuple((w / np.linalg.norm(w)).tolist()))
        lost = np.isnan(g).any(0)
        if strict and lost.any():
            raise ValueError(f"part {name!r}: its position has no derivative with respect to {', '.join(n for n, b in zip(m.names, lost) if b)}")
        t = M[:3, 3]
        if len(m.names) and np.abs(np.where(lost, 0, g)).max(initial=0) > 0:             # expressions with the present value and the derivatives of the motion
            g = np.where(lost, 0.0, g)
            d = [m[n] - _val(m[n]) for n in m.names]
            lin = lambda c: sum((d[k] * float(c[k]) for k in np.nonzero(c)[0]), 0.0)
            z = lin(g[0]), lin(g[1]), lin(g[2])
            v = [lin(c) for c in g[3:] + np.cross(g[:3], t, axis=0)]                     # velocity of the origin of the part
            for c, e in zip(z, ((1, 0, 0), (0, 1, 0), (0, 0, 1))):
                if isinstance(c, Expr):
                    s = s.rotate(c, e)
            s = s.translate(*(float(a) + b for a, b in zip(t, v)))
        elif t.any():
            s = s.translate(*t.tolist())
        return Shape(m, s._b)                                                            # no recipe: its derivatives are right only at the present values

    def placed_shapes(self):
        """The parts as shapes in the coordinates of the assembly.

        Returns
        -------
        list of Shape
            In the order of :meth:`structcad.io.Assembly.placed`. Their derivatives contain the motion of the parts.

        Raises
        ------
        ValueError
            If the constraints were changed after :meth:`solve`, or if a position has no derivative.

        See Also
        --------
        structcad.api.Model.collect, structcad.api.Model.fragment

        Notes
        -----
        The shapes can be measured, joined and meshed like others, for example with common nodes in the contact faces. They cannot be rebuilt: call :meth:`rebuild` and this method again.
        """
        r = self._rates()
        return [self._placed_shape(k, r) for k in range(len(r))]

    def interference(self):
        """Parts that overlap.

        Returns
        -------
        list of Clash
            The pairs with a common volume, the largest at the beginning. An empty list: nothing overlaps. Parts that only touch are not in it.

        Raises
        ------
        ValueError
            If the parts belong to different models.

        See Also
        --------
        contacts : Parts that touch.
        clearance : All pairs closer than a given distance.

        Notes
        -----
        Boxes sort out most pairs, and equal pairs are computed once: the same two shapes, moved by :meth:`~structcad.api.Shape.translate`, :meth:`~structcad.api.Shape.rotate` or the assembly, that lie to each other in the same way. The derivatives contain the change of the parts and their motion. Contact is recognised within 1e-9 of the size, so that a
        press fit is an overlap and a pin in a hole of the same diameter touches it.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=5.0)
        >>> a = sc.Assembly().add(m.box(20, 20, 10) - m.cylinder(5, 10, origin=(10, 10, 0)), "ring").add(m.cylinder(m["r"], 30), "pin", at=(10, 10, -5))
        >>> a.interference(), a.contacts()
        ([], [<Clash ring - pin: touch>])
        >>> a.rebuild(r=5.1).interference()
        [<Clash ring - pin: overlap, volume 31.7301>]
        """
        return [c for c in self._near(0.0) if c.state == "overlap"]

    def contacts(self):
        """Parts that touch without a common volume.

        Returns
        -------
        list of Clash
            The pairs at the distance 0, in the order of the parts.

        See Also
        --------
        interference : Parts that overlap; the notes there hold here too.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> sc.Assembly().add(m.box(2, 2, 1), "lower").add(m.box(2, 2, 1), "upper", at=(0, 0, 1)).contacts()
        [<Clash lower - upper: touch>]
        """
        return [c for c in self._near(0.0) if c.state == "touch"]

    def clearance(self, minimum):
        """All pairs of parts closer than a given distance: overlaps, contacts and small gaps.

        Parameters
        ----------
        minimum : float
            Pairs closer than this are listed.

        Returns
        -------
        list of Clash
            Overlaps first, the largest common volume at the beginning, then by distance.

        Raises
        ------
        ValueError
            If the parts belong to different models, or the minimum is negative.

        See Also
        --------
        interference, contacts
        structcad.api.Model.clearance : For shapes that are in place already; the method is explained in :meth:`structcad.api.Shape.distance`.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model()
        >>> sc.Assembly().add(m.box(2, 2, 1), "lower").add(m.box(2, 2, 1), "upper", at=(0, 0, 1.5)).clearance(1.0)
        [<Clash lower - upper: near, distance 0.5>]
        """
        return self._near(minimum)

    def _near(self, minimum):
        from .near import clearance
        if not minimum >= 0:
            raise ValueError("the smallest clearance must not be negative")
        m = self._model()
        placed, rates = self.placed(), self._rates()
        box = []
        for s, _, M in placed:
            lo, hi = np.asarray(s.bbox)
            c, h = M[:3, :3] @ (lo + hi) / 2 + M[:3, 3], np.abs(M[:3, :3]) @ (hi - lo) / 2
            box.append([c - h, c + h])
        box = np.array(box).reshape(-1, 2, 3)
        tol = minimum + 1e-9 * np.ptp(box, axis=(0, 1)).max(initial=0)
        shapes, out, seen = {}, [], {}
        poses = [_pose(s, M, g) for (s, _, M), g in zip(placed, rates)]
        for i in range(len(placed)):
            o = box[i + 1:]
            gap = np.linalg.norm(np.maximum(0, np.maximum(box[i, 0] - o[:, 1], o[:, 0] - box[i, 1])), axis=1)
            for j in (np.nonzero(gap <= tol)[0] + i + 1).tolist():
                for k in (i, j):
                    if k not in shapes:
                        shapes[k] = self._placed_shape(k, rates, False)
                known = seen.setdefault((id(poses[i][0]), id(poses[j][0])), [])      # the same two parts, as they lie to each other and as they move: bolts and nuts around a flange
                rel = _relative(poses[i], poses[j])
                old = next((q for q in known if _alike(q[0], rel, tol)), None)
                again = old and _moved_clash(old, poses[i], shapes[i], shapes[j])
                if again is not None and old:
                    out += [Clash((placed[i][1], placed[j][1]), (i, j), c, v, np.array(g), lost) for c, v, g, lost in again]
                    continue
                found = []
                known.append((rel, poses[i], (shapes[i], shapes[j]), found))
                for c in clearance([shapes[i], shapes[j]], minimum):
                    v, g = 0.0, np.zeros(len(m.names))
                    if c.state == "overlap" and shapes[i].solids and shapes[j].solids:
                        q, dq = shapes[i].common(shapes[j])._props(3)
                        v, g = float(q[0]), np.array(dq[0])
                    lost = np.isnan(rates[i]).any(0) | np.isnan(rates[j]).any(0)
                    g[lost] = np.nan
                    found.append((c, v, g, lost))
                    out.append(Clash((placed[i][1], placed[j][1]), (i, j), c, v, g, lost))
        return sorted(out, key=lambda c: (c.state != "overlap", -c.volume, c.distance, c.parts))

    def rebuild(self, **params):
        """The assembly for other parameter values.

        Parameters
        ----------
        **params
            New values by parameter name; the others keep their values.

        Returns
        -------
        Assembly
            New assembly with the rebuilt parts, placed by the same constraints.

        Raises
        ------
        KeyError
            If a parameter is unknown.
        ValueError
            If the parts belong to different models, if the constraints cannot be fulfilled, or if a face of a constraint does not exist any more.

        See Also
        --------
        structcad.api.Shape.rebuild

        Notes
        -----
        A Face, Edge or Vertex of a constraint is found again as in :meth:`structcad.api.Shape.rebuild`: by its surface, or by its number if the rebuilt part has the same number of faces. Tags and rules are applied again. The search begins at the
        present positions; motions that the constraints leave free are not part of the model.
        """
        new = self._model().at(**params)
        return self._again(new, {})

    def _again(self, new, seen):
        if id(self) in seen:
            return seen[id(self)]
        from .io import Assembly
        a = Assembly(self.name)
        seen[id(self)] = a
        for (q, n, M), g in zip(self.parts, self._given):
            p = new._replay(q) if isinstance(q, Shape) else q._again(new, seen)
            if any(isinstance(z, Expr) and not z.is_constant for z in (*g[0], g[1], *g[2])):
                a.add(p, n, *new._tr(g))
            else:
                a.add(p, n, placement=M)
        a._fixed = set(self._fixed)
        for c in self.constraints:
            refs = []
            for name, f in c._refs:
                _, _, old = self._which(name)
                refs.append((name, _found(f, old, a._which(name)[2], new)))
            k = c._sense if c.kind != "coaxial" else None if c._sense == 0 else c._sense < 0
            getattr(a, c.kind)(*refs, *(() if c.kind == "coaxial" and k is None else (k,) if c.kind == "coaxial" else (new._tr(c.value),)))
        if self.constraints:
            a.solve()
        return a

    def exploded(self, gap=None, directions=None):
        """Assembly with the parts moved apart so that all can be seen.

        Parameters
        ----------
        gap : float, optional
            Space between neighbours. Default: 1/10 of the largest dimension of the assembly.
        directions : dict, optional
            ``{name: (x, y, z)}``: direction in which a part is moved, instead of the one found.

        Returns
        -------
        Assembly
            New assembly with the same shapes. Its attribute `trails` has a line for every part that was moved by more than about half its size: arrays (2, 3) from the middle of the part in the assembly to its new place;
            :class:`structcad.drawing.Drawing` draws them as thin lines.

        Raises
        ------
        ValueError
            If a name is unknown or a direction is zero.

        Notes
        -----
        A part is moved along the axis or normal of a constraint with a part that is nearer to the fixed one, away from it; it goes along with that part. Without a constraint the direction is the axis in which the part is
        farthest from the middle of the assembly, measured in half sizes. The distance is the smallest with which the box of the part is free of all boxes placed before, plus the gap. Subassemblies are moved as a whole.
        """
        from .io import Assembly
        n = len(self.parts)
        if not n:
            raise ValueError("the assembly is empty")
        box = []
        for q, _, M in self.parts:
            lo, hi = np.asarray(q.bbox)
            c, h = M[:3, :3] @ (lo + hi) / 2 + M[:3, 3], np.abs(M[:3, :3]) @ (hi - lo) / 2
            box.append((c, h))
        lo, hi = min(c - h for c, h in [box[0]]), max(c + h for c, h in [box[0]])
        for c, h in box:
            lo, hi = np.minimum(lo, c - h), np.maximum(hi, c + h)
        gap = 0.1 * float((hi - lo).max()) if gap is None else float(gap)
        given = {}
        for k, d in (directions or {}).items():
            d = np.array([_val(x) for x in d])
            if not np.linalg.norm(d) > 0:
                raise ValueError(f"exploded: the direction of {k!r} is zero")
            given[self._top(k)] = d / np.linalg.norm(d)
        # parts in the order of their distance from the fixed ones along the constraints
        fixed = sorted(self._fixed or {0})
        parent, order = {i: None for i in fixed}, list(fixed)
        for i in order:
            for c in self.constraints:
                for e, f in ((c._a, c._b), (c._b, c._a)):
                    if e[1] == i and f[1] not in parent:
                        d = self.parts[i][2][:3, :3] @ [_val(z) for z in e[3]]
                        links = [k for k in self.constraints if {k._a[1], k._b[1]} == {i, f[1]}]
                        if e[0] != "plane":                                              # along the axis, away from the other part
                            s = d @ (box[f[1]][0] - box[i][0])
                            mates = [self.parts[i][2][:3, :3] @ [_val(z) for z in (k._a if k._a[1] == i else k._b)[3]] for k in links if k.kind == "mate"]
                            s = next((d @ z for z in mates if abs(d @ z) > 0.5), s)
                            d = d if s >= 0 else -d
                        parent[f[1]] = i, d
                        order.append(f[1])
        mid = (lo + hi) / 2
        rest = [i for i in range(n) if i not in parent]
        out = {i: (box[i][0] - mid) / np.maximum((hi - lo) / 2, 1e-300) for i in rest}
        rest.sort(key=lambda i: np.abs(out[i]).max())
        shift, done = {i: np.zeros(3) for i in fixed}, list(fixed)
        for i in order[len(fixed):] + rest:
            if i in parent:
                j, d = parent[i]
                s = shift[j]
            else:
                k = int(np.abs(out[i]).argmax())
                d, s = np.eye(3)[k] * (1 if out[i][k] >= 0 else -1), np.zeros(3)
            d = given.get(i, d)
            taken = []                                                                   # intervals of the distance in which the boxes would meet
            for j in done:
                w, h = box[j][0] + shift[j] - box[i][0] - s, box[j][1] + box[i][1] + gap * (1 - 1e-9)
                with np.errstate(divide="ignore", invalid="ignore"):
                    a, b = np.where(d != 0, (w - np.sign(d) * h) / d, np.where(np.abs(w) < h, -np.inf, np.inf)), np.where(d != 0, (w + np.sign(d) * h) / d, np.where(np.abs(w) < h, np.inf, -np.inf))
                if a.max() < b.min():
                    taken.append((a.max(), b.min()))
            t = 0.0
            for a, b in sorted(taken):
                if a < t < b or a <= t < b:
                    t = b
            shift[i] = s + t * d
            done.append(i)
        r = Assembly(f"{self.name} exploded")
        for i, (q, name, M) in enumerate(self.parts):
            T = np.array(M)
            T[:3, 3] += shift[i]
            r.add(q, name, placement=T)
            if np.abs(shift[i]) @ np.abs(shift[i]) > 1.2 * box[i][1] @ np.abs(shift[i]):         # it reaches out of the part, so that it is seen
                r.trails.append(np.array([box[i][0], box[i][0] + shift[i]]))
        return r


def _pose(s, M, g):
    """The shape from which a part was only moved, its place (4, 4), and the derivatives (6, n) of the place: angular velocity, and velocity at the origin."""
    T, g = np.array(M, float), np.array(g, float)
    while s._recipe and s._recipe[0] in ("_translate", "_rotate") and not s._recipe[2]:
        op, a, _ = s._recipe
        m = s.model
        if op == "_translate":
            t, d = np.array([_val(c) for c in a[1]]), np.array([_slope(m, c) for c in a[1]])
            R, w = np.eye(3), np.zeros_like(d)
        else:
            if any(isinstance(c, Expr) for c in (*a[2], *a[3])):                           # an axis that moves
                break
            z, o = (np.array([_val(c) for c in v], float) for v in a[2:4])
            z, x = z / np.linalg.norm(z), _val(a[1])
            K = np.array([[0, -z[2], z[1]], [z[2], 0, -z[0]], [-z[1], z[0], 0]])
            R = np.eye(3) + math.sin(x) * K + (1 - math.cos(x)) * K @ K
            t, w = o - R @ o, np.outer(z, _slope(m, a[1]))
            d = -np.cross(w, o, axis=0)
        # motion of the step, seen in the assembly: first the step, then the place found so far
        w = T[:3, :3] @ w
        d = T[:3, :3] @ d - np.cross(w, T[:3, 3], axis=0)
        g = g + np.concatenate([w, d])
        S = np.eye(4)
        S[:3, :3], S[:3, 3] = R, t
        T, s = T @ S, a[0]
    return s, T, g


def _slope(m, x):
    return np.asarray(_core.expr_rates(m._m, [x])[1]).reshape(-1) if isinstance(x, Expr) else np.zeros(len(m.names))


def _relative(p, q):
    """Place of the second part as seen from the first one, and its derivatives."""
    (_, A, g), (_, B, h) = p, q
    R, d = A[:3, :3].T, h - g
    return R @ B[:3, :3], R @ (B[:3, 3] - A[:3, 3]), R @ d[:3], R @ (d[3:] + np.cross(d[:3], A[:3, 3], axis=0))


def _alike(a, b, tol):
    same = lambda x, y, t: np.allclose(x, y, rtol=1e-9, atol=t, equal_nan=True)
    return same(a[0], b[0], 1e-11) and same(a[1], b[1], .01 * tol) and same(a[2], b[2], 1e-9) and same(a[3], b[3], 1e-9)


def _moved_clash(old, pose, a, b):
    """What was found for an equal pair, for the shapes a and b: the entities by their places in the lists. None if these do not agree."""
    from .near import Clearance, Distance
    _, first, was, found = old
    T = pose[1] @ np.linalg.inv(first[1])
    lists = [[s._ent() for s in q] for q in (was, (a, b))]
    if any(len(x) != len(y) for u, v in zip(*lists) for x, y in zip(u, v)):
        return None
    out = []
    for c, v, g, lost in found:
        d, p, q = c.distance._r[0][0]
        ends = []
        for k, f in enumerate((p, q)):
            n = 2 - f[0]                                                                   # kinds: vertex, edge, face, solid
            e = f[1] if f[0] == 3 else lists[1][k][n][list(lists[0][k][n]).index(f[1])]
            ends.append((f[0], e, *(T[:3, :3] @ f[2:5] + T[:3, 3]).tolist(), *f[5:]))
        out.append((Clearance(c.i, c.j, c.state, Distance(a, b, ([(d, *ends)],) + tuple(c.distance._r[1:]))), v, g, lost))
    return out


def _found(f, old, shape, new):
    """The feature of a constraint on the rebuilt part."""
    if isinstance(f, str) or callable(f):
        return f if isinstance(f, str) else new._tr(f)                  # a rule may use the parameters
    if isinstance(f, (Hole, Round)):
        f = (f.main if isinstance(f, Hole) else f).faces[0]
    if isinstance(f, (Face, Edge, Vertex)):
        kind = type(f)
        k = (Face, Edge, Vertex).index(kind)
        was, now = old._ent()[k], shape._ent()[k]
        to = [] if kind is Vertex else new._m.counterparts(old.model._m, kind is Face, f.index, shape._b)
        if len(to) != 1 and len(was) == len(now):
            to = [now[list(was).index(f.index)]]
        if not to:
            raise ValueError(f"rebuild: the {kind.__name__.lower()} {f.index} of a constraint has no counterpart in the new part; select it with a tag or a rule")
        return kind(new, to[0])
    return new._tr(f)
