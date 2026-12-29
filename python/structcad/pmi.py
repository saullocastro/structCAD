"""Product and manufacturing information on the model: dimensions, tolerances, datums, notes and materials that belong to faces.

A :class:`Pmi` holds the information of one shape. ``shape.export("part.step", pmi=p)`` writes it to a STEP file in the application protocol AP242, and
:meth:`structcad.api.Model.read_step` returns it in ``shape.info["pmi"]``. The entities are those of the recommended practice of the CAx Interoperability Forum [1]_.

References
----------
.. [1] CAx-IF Recommended Practices: Representation and Presentation of Product Manufacturing Information (PMI) (AP242), version 4.1, 20 June 2024.
"""
import math
import re
from functools import cached_property
import numpy as np
from . import _core
from .api import Edge, Face, Shape, Vertex, _cross, _dot, _val, _vsub, acos, atan2, sqrt
from .assembly import _feature, _found
from .drawing import _tolerance_row
from .features import Hole, Round, rounds
from .step_in import _PREFIX, Ref

__all__ = ["Pmi", "PmiItem"]
_SIZES = ("diameter", "radius", "spherical diameter", "spherical radius", "toroidal minor diameter", "toroidal minor radius", "cone angle")
_MOD = dict(M="MAXIMUM_MATERIAL_REQUIREMENT", L="LEAST_MATERIAL_REQUIREMENT", F="FREE_STATE", R="RECIPROCITY_REQUIREMENT")
_ENTITY = {"line_profile": "LINE_PROFILE_TOLERANCE", "surface_profile": "SURFACE_PROFILE_TOLERANCE", "circular_runout": "CIRCULAR_RUNOUT_TOLERANCE", "total_runout": "TOTAL_RUNOUT_TOLERANCE"}
_KIND = {n: k for k in ("straightness", "flatness", "roundness", "cylindricity", "line_profile", "surface_profile", "parallelism", "perpendicularity", "angularity", "position", "concentricity",
                        "coaxiality", "symmetry", "circular_runout", "total_runout") for n in [_ENTITY.get(k, k.upper() + "_TOLERANCE")]}


class PmiItem:
    """One dimension, tolerance, datum or note, made by the methods of :class:`Pmi` or read from a file.

    Parameters
    ----------
    kind : str
        "diameter", "distance", "angle" and the like for dimensions, the name of a geometric tolerance such as "position", "datum" or "note".
    features : list of list of Face
        The faces: two features for a distance or an angle, one for others, none if the item belongs to the whole part.
    value : float or Expr, optional
        Dimension in the unit of the model or in radians, or width of a tolerance zone.
    tol : tuple of float, optional
        Upper and lower deviation of a dimension.
    fit : str
        Tolerance class of a dimension, for example "H7", or "".
    basic : bool
        The dimension is theoretically exact.
    reference : bool
        The dimension is for information only.
    datums : tuple of str
        Datums of a geometric tolerance in their order: "A", "A(M)" with a material requirement, "A-B" for a common datum.
    diameter : bool
        The tolerance zone is a cylinder or circle.
    modifier : str
        "M", "L", "R" or "F" for a geometric tolerance, or "".
    text : str
        Letter of a datum, text of a note, name of a dimension.

    See Also
    --------
    Pmi
    """

    def __init__(self, kind, features=(), value=None, tol=None, fit="", basic=False, reference=False, datums=(), diameter=False, modifier="", text=""):
        self.kind, self.features, self.value, self.tol, self.fit, self.basic, self.reference = kind, [list(f) for f in features], value, tol, fit, basic, reference
        self.datums, self.diameter, self.modifier, self.text = tuple(datums), diameter, modifier, text

    def __repr__(self):
        v = "" if self.value is None else f" {_val(self.value):.6g}"
        t = f" {self.fit}" if self.fit else f" {self.tol[0]:+.6g} {self.tol[1]:+.6g}" if self.tol else ""
        more = (" basic" if self.basic else "") + (" reference" if self.reference else "") + (f"({self.modifier})" if self.modifier else "")
        return f"<PmiItem {self.kind}{v}{t}{more}{' ' + ' '.join(self.datums) if self.datums else ''}{' ' + repr(self.text) if self.text else ''}, {' and '.join(str(len(f)) for f in self.features) or 'no'} faces>"

    @property
    def measured(self):
        """Dimension measured on the faces.

        Returns
        -------
        Expr or None
            The value that the model has now, None if the item is no dimension or its faces do not define one.
        """
        try:
            if self.kind in _SIZES:
                return _size(self.features[0], self.kind)[1]
            if self.kind in ("distance", "angle"):
                return _between(self.kind, *self.features)
        except (ValueError, IndexError):
            pass
        return None


class Pmi:
    """Dimensions, tolerances, datums, notes and the material of a shape.

    See :doc:`/step_annotations`.

    Parameters
    ----------
    shape : Shape
        Solids or sheets.

    Attributes
    ----------
    shape : Shape
        The shape.
    items : list of PmiItem
        Everything that was added, in this order.
    materials : list of tuple
        ``(name, density, description)``; the density in kg/m³ or None.

    See Also
    --------
    structcad.io.write_step, structcad.drawing.Drawing

    Notes
    -----
    A feature is a Face, a list of faces, a :class:`structcad.features.Hole`, a tag, or a rule such as ``lambda f: f.type == "plane"``. Both halves of a cylinder become one feature if one of them is given.
    Every dimension is measured on the model; it cannot be typed. :meth:`rebuild` measures it again for other parameters.

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.features import holes
    >>> from structcad.pmi import Pmi
    >>> m = sc.Model(d=10.0)
    >>> part = m.box(60, 40, 10).hole(m["d"] / 2, (20, 20, 10))
    >>> p = Pmi(part).datum("zmin", "A")
    >>> hole = holes(part)[0]
    >>> _ = p.size(hole, tol="H7").tolerance(hole, "position", 0.1, ["A"], diameter=True).distance("zmin", "zmax", tol=0.2)
    >>> p.items[1:]
    [<PmiItem diameter 10 H7, 2 faces>, <PmiItem position 0.1 A, 2 faces>, <PmiItem distance 10 +0.2 -0.2, 1 and 1 faces>]
    >>> part.export("part.step", pmi=p)                     # doctest: +SKIP
    """

    def __init__(self, shape):
        if not isinstance(shape, Shape) or not shape.faces:
            raise ValueError("Pmi needs a shape with faces; for an assembly give one for each part")
        self.shape, self.items, self.materials, self._of = shape, [], [], []             # _of: selections, to find them again

    def __repr__(self):
        return f"<Pmi: {len(self.items)} items{', ' + self.materials[0][0] if self.materials else ''}>"

    @cached_property
    def _own(self):
        return {f.index: f for f in self.shape.faces}

    @cached_property
    def _rounds(self):
        return rounds(self.shape)

    def _faces(self, sel):
        """The faces of a feature."""
        own = self._own
        if isinstance(sel, (Hole, Round)):
            sel = sel.main.faces if isinstance(sel, Hole) else sel.faces
        if isinstance(sel, (Edge, Vertex)) or isinstance(sel, (tuple, list)) and sel and isinstance(sel[0], (Edge, Vertex, int, float)):
            raise ValueError(f"PMI: annotations belong to faces, not to edges or points such as {sel!r}: give a face beside it, for example one of edge.faces")
        one = isinstance(sel, Face)
        f = self.shape.faces_with(sel) if isinstance(sel, str) else [q for q in own.values() if sel(q)] if callable(sel) else [sel] if one else list(sel)
        if not f:
            raise ValueError(f"PMI: {'tag ' + repr(sel) if isinstance(sel, str) else 'the rule or list'} selects no face")
        for q in f:
            if not isinstance(q, Face) or q.model is not self.shape.model or q.index not in own:
                raise ValueError(f"PMI: {q!r} is not a face of the shape")
        if one and f[0].type not in ("plane", "nurbs"):
            f = next((r.faces for r in self._rounds if f[0] in r.faces), f)
        return [own[q.index] for q in f]

    def _add(self, item, *sel):
        self.items.append(item)
        self._of.append(sel)
        return self

    def _tolerance(self, tol, value, angle=False):
        """(deviations, class) of the argument tol."""
        if tol is None:
            return None, ""
        if isinstance(tol, str):
            if angle or not re.fullmatch(r"[A-Za-z]{1,2}\d{1,2}", tol):
                raise ValueError(f"tolerance {tol!r}: give a number, a pair (upper, lower)" + ("" if angle else " or a fit such as 'H7'"))
            return None, tol
        up, lo = (float(tol[0]), float(tol[1])) if isinstance(tol, (tuple, list)) else (float(tol), -float(tol))
        if not up > lo:
            raise ValueError(f"tolerance {tol!r}: the upper deviation must be larger than the lower one")
        return (up, lo), ""

    def size(self, feature, tol=None, radius=False, basic=False, reference=False):
        """Diameter or radius of a cylinder, sphere or torus, or angle of a cone.

        Parameters
        ----------
        feature : Face, Hole, list, str or callable
            The round face, see :class:`Pmi`.
        tol : float, tuple or str, optional
            Deviation, ``(upper, lower)``, or a tolerance class such as ``"H7"``.
        radius : bool, default False
            Give the radius instead of the diameter.
        basic : bool, default False
            Theoretically exact dimension, as for the place of a position tolerance.
        reference : bool, default False
            For information only.

        Returns
        -------
        Pmi
            This object, so that calls can be chained.

        Raises
        ------
        ValueError
            If the feature is not one round surface, or the tolerance is not valid.
        """
        f = self._faces(feature)
        kind, v = _size(f, None, radius)
        t, c = self._tolerance(tol, v, kind == "cone angle")
        return self._add(PmiItem(kind, [f], v, t, c, basic, reference), feature)

    def distance(self, a, b, tol=None, basic=False, reference=False):
        """Distance between two parallel features: planes, axes of round faces, centres of spheres.

        Parameters
        ----------
        a, b : Face, Hole, list, str or callable
            The features, see :class:`Pmi`.
        tol : float or tuple, optional
            Deviation or ``(upper, lower)``.
        basic, reference : bool, default False
            See :meth:`size`.

        Returns
        -------
        Pmi
            This object, so that calls can be chained.

        Raises
        ------
        ValueError
            If the features are not parallel.
        """
        f = self._faces(a), self._faces(b)
        v = _between("distance", *f)
        t, c = self._tolerance(tol, v)
        if c:
            raise ValueError(f"tolerance {tol!r}: a tolerance class belongs to a size, not to a distance")
        return self._add(PmiItem("distance", f, v, t, "", basic, reference), a, b)

    def angle(self, a, b, tol=None, basic=False, reference=False):
        """Angle between two planes or axes.

        Parameters
        ----------
        a, b : Face, Hole, list, str or callable
            The features, see :class:`Pmi`.
        tol : float or tuple, optional
            Deviation or ``(upper, lower)`` in radians.
        basic, reference : bool, default False
            See :meth:`size`.

        Returns
        -------
        Pmi
            This object, so that calls can be chained.

        Raises
        ------
        ValueError
            If the directions are parallel.

        Notes
        -----
        Between planes it is the angle in the material, if they meet at a convex edge: a right angle for neighbouring faces of a box, :math:`\\pi` minus the angle between the outward normals. Between an axis and a plane, or
        two axes, it is the acute angle.
        """
        f = self._faces(a), self._faces(b)
        v = _between("angle", *f)
        t, _ = self._tolerance(tol, v, True)
        return self._add(PmiItem("angle", f, v, t, "", basic, reference), a, b)

    def datum(self, feature, letter):
        """Name a feature as datum.

        Parameters
        ----------
        feature : Face, Hole, list, str or callable
            The feature, see :class:`Pmi`; several faces are one common datum.
        letter : str
            One or two capital letters.

        Returns
        -------
        Pmi
            This object, so that calls can be chained.

        Raises
        ------
        ValueError
            If the letter is in use or is no capital letter.
        """
        if not re.fullmatch(r"[A-Z]{1,2}", letter):
            raise ValueError(f"datum {letter!r}: use one or two capital letters; datum targets such as A1 are not available")
        if any(i.kind == "datum" and i.text == letter for i in self.items):
            raise ValueError(f"datum {letter!r} is defined already")
        return self._add(PmiItem("datum", [self._faces(feature)], text=letter), feature)

    def tolerance(self, feature, kind, value, datums=(), diameter=False, modifier=""):
        """Geometric tolerance.

        Parameters
        ----------
        feature : Face, Hole, list, str, callable or None
            The feature, see :class:`Pmi`. None: all surfaces of the part.
        kind : str
            "straightness", "flatness", "roundness", "cylindricity", "line_profile", "surface_profile", "parallelism", "perpendicularity", "angularity", "position", "concentricity", "symmetry",
            "circular_runout" or "total_runout".
        value : float
            Width of the zone in the unit of the model.
        datums : sequence of str
            Datums in their order: ``"A"``, ``"A(M)"`` with maximum material requirement, ``"A-B"`` for a common datum.
        diameter : bool, default False
            The zone is a cylinder or circle.
        modifier : str, optional
            "M" (maximum material), "L" (least material), "R" (reciprocity) or "F" (free state).

        Returns
        -------
        Pmi
            This object, so that calls can be chained.

        Raises
        ------
        ValueError
            If a datum is missing, superfluous or not defined, or another argument is not valid.
        """
        if isinstance(value, (tuple, list)):
            raise ValueError(f"{kind}: one value is needed, not {value!r}; composite tolerances are not available")
        _tolerance_row(kind, float(value), datums, diameter, modifier or None)
        if modifier and modifier not in _MOD:
            raise ValueError(f"modifier {modifier!r}: use {', '.join(_MOD)}")
        known = {i.text for i in self.items if i.kind == "datum"}
        for d in datums:
            for l in re.sub(r"\(.\)", "", d).split("-"):
                if l not in known:
                    raise ValueError(f"{kind}: datum {l!r} is not defined: call datum() first")
        return self._add(PmiItem(kind, [] if feature is None else [self._faces(feature)], float(value), datums=datums, diameter=diameter, modifier=modifier), feature)

    def note(self, text, feature=None):
        """Text for the part or a feature, such as a surface texture or a treatment.

        Parameters
        ----------
        text : str
            The text.
        feature : Face, Hole, list, str, callable or None
            The feature, see :class:`Pmi`. None: the whole part.

        Returns
        -------
        Pmi
            This object, so that calls can be chained.

        Raises
        ------
        ValueError
            If the text is empty.
        """
        if not str(text).strip():
            raise ValueError("a note needs a text")
        return self._add(PmiItem("note", [] if feature is None else [self._faces(feature)], text=str(text)), feature)

    def material(self, name, density=None, description=""):
        """Material of the part.

        Parameters
        ----------
        name : str
            Name, for example ``"S355"``. :meth:`structcad.assembly.Product.bill` uses it.
        density : float, optional
            Density in kg/m³.
        description : str
            More text, for example the standard.

        Returns
        -------
        Pmi
            This object, so that calls can be chained.

        Raises
        ------
        ValueError
            If the density is not positive.
        """
        if density is not None and not density > 0:
            raise ValueError(f"the density of {name!r} must be positive, here {density:.6g}")
        self.materials = [(str(name), None if density is None else float(density), str(description))]
        self.shape.info["material"] = str(name)
        return self

    def rebuild(self, **params):
        """The same information on the shape with other parameters.

        Parameters
        ----------
        **params
            New values by parameter name; the others keep their values.

        Returns
        -------
        Pmi
            For the rebuilt shape, its attribute `shape`. Dimensions are measured again.

        Raises
        ------
        ValueError
            If a face does not exist any more.

        See Also
        --------
        structcad.api.Shape.rebuild
        """
        new = self.shape.model.at(**params)
        p = Pmi(new._replay(self.shape))

        def again(sel):
            if sel is None or isinstance(sel, str) or callable(sel):
                return sel
            return [_found(f, self.shape, p.shape, new) for f in (self._faces(sel))]
        for i, sel in zip(self.items, self._of):
            s = [again(q) for q in sel]
            t = i.fit or i.tol
            if i.kind in _SIZES:
                p.size(s[0], t, i.kind.endswith("radius"), i.basic, i.reference)
            elif i.kind in ("distance", "angle"):
                getattr(p, i.kind)(*s, t, i.basic, i.reference)
            elif i.kind == "datum":
                p.datum(s[0], i.text)
            elif i.kind == "note":
                p.note(i.text, s[0])
            else:
                p.tolerance(s[0], i.kind, i.value, i.datums, i.diameter, i.modifier)
        for q in self.materials:
            p.material(*q)
        return p


def _one(faces):
    """The faces as one plane, axis or centre."""
    s = Shape(faces[0].model, _core.Body.of([f.index for f in faces], [], []))
    k, o, d, _ = _feature(s, faces[0])
    X, z = np.array([_val(c) for c in o]), np.array([_val(c) for c in d])
    if k == "plane":
        z = np.array(faces[0].normal)                                                    # with the side of the material, which the loose faces have lost
        if np.dot([_val(c) for c in d], z) < 0:
            d = tuple(-c for c in d)
    size = np.linalg.norm(np.subtract(*s.bbox)) + np.linalg.norm(X)
    for f in faces[1:]:
        k1, o1, d1, _ = _feature(s, f)
        r = np.array([_val(c) for c in o1]) - X
        z1 = np.array([_val(c) for c in d1])
        off = np.linalg.norm(r) if k == "point" else abs(r @ z) if k == "plane" else np.linalg.norm(np.cross(r, z))
        if k1 != k or off > 1e-7 * size or k != "point" and np.linalg.norm(np.cross(z, z1)) > 1e-7:
            raise ValueError(f"PMI: faces {faces[0].index} and {f.index} do not have the same plane, axis or centre")
    return k, o, d


def _size(faces, kind=None, radius=False):
    """(kind, value) of the size of a round feature. kind: only this one; in a file a hole with a conical bottom can be one feature."""
    if kind is not None:
        types = dict(diameter="cylinder", radius="cylinder", cone="cone", spherical="sphere", toroidal="torus")
        faces = [f for f in faces if f.type == types[kind.split()[0]]]
        if not faces:
            raise ValueError(f"PMI: no face has a {kind}")
    f = faces[0]
    _one(faces)
    t, _, _, _, _, a, b = _core.surface_def(f.model._m, f.index)
    r = next((r for r in rounds(Shape(f.model, _core.Body.of([q.index for q in faces], [], []))) if f in r.faces), None) if t in ("cone", "apex") else None
    if r is not None and r.kind == "cylinder":
        v, name = r.radius, "diameter"
    elif t in ("cone", "apex"):
        h = a if t == "apex" else atan2(b if _val(b) > 0 else -b, 1.0)
        v, name = 2 * h, "cone angle"
    elif t == "sphere":
        v, name = a, "spherical diameter"
    elif t == "torus":
        v, name = b, "toroidal minor diameter"
    else:
        raise ValueError(f"PMI: face {f.index} is a {f.type}: a size needs a cylinder, cone, sphere or torus")
    if name == "cone angle":
        if radius:
            raise ValueError(f"PMI: face {f.index} is a cone, which has no radius")
        return name, v
    radius = radius or kind is not None and kind.endswith("radius")
    return (name.replace("diameter", "radius"), v) if radius else (name, 2 * v)


def _between(kind, a, b):
    """Distance or angle between two features."""
    (ka, o, d), (kb, q, e) = _one(a), _one(b)
    c = _dot(d, e)
    cross = _cross(d, e)
    parallel = _val(_dot(cross, cross)) < 1e-18
    if kind == "angle":
        if "point" in (ka, kb):
            raise ValueError("PMI: a sphere has no direction")
        if parallel:
            raise ValueError("PMI: the features are parallel, there is no angle between them")
        if ka == kb == "plane":
            return math.pi - acos(c)
        v = acos(c if _val(c) >= 0 else -c)
        return v if ka == kb else math.pi / 2 - v
    w = _vsub(q, o)
    if ka == kb == "point":
        return sqrt(_dot(w, w))
    mixed = "plane" in (ka, kb) and "axis" in (ka, kb)
    if "point" not in (ka, kb) and not (abs(_val(c)) < 1e-9 if mixed else parallel):
        raise ValueError(f"PMI: a distance needs parallel features, but these form an angle of {math.degrees(_val(_between('angle', a, b))):.6g} degrees")
    if "plane" in (ka, kb):
        h = _dot(w, d if ka == "plane" else e)
        return h if _val(h) >= 0 else -h
    z = d if ka == "axis" else e
    h = _dot(w, z)
    w = tuple(x - h * y for x, y in zip(w, z))
    if _val(_dot(w, w)) == 0:
        raise ValueError("PMI: the axes are the same, there is no distance between them")
    return sqrt(_dot(w, w))


# -------------------------------------------------------------------------------- writing
def write(s, p, pds, pd, rep, ctx, units, ent):
    """Add the entities of a Pmi to a STEP file.

    Parameters
    ----------
    s : structcad._core.StepText
        Text of the file.
    p : Pmi
        What to write.
    pds, pd, rep, ctx : str
        Pointers to the shape of the product, the product definition, the representation with the faces, and its context.
    units : list of str
        Pointers to the units of length and angle.
    ent : dict
        Pointers to the faces by number.
    """
    num, text, count = _core.step_number, _core.step_string, [0]
    aspects, letters, systems = {}, {}, {}

    def named(q, name):
        count[0] += 1
        s.add(f"ID_ATTRIBUTE('{text(name)} {count[0]}',{q})", True)
        return q

    def aspect(faces, kind="SHAPE_ASPECT", key=None):
        """The one aspect of a set of faces."""
        k = (key, *sorted(f.index for f in faces))
        if k not in aspects:
            group = len(k) > 2 and kind == "SHAPE_ASPECT"
            q = named(s.add(f"{'COMPOSITE_GROUP_' if group else ''}{kind}('','{'multiple elements' if group else ''}',{pds},.T.)", True), kind.lower().replace("_", " "))
            if len(k) == 2:
                s.add(f"GEOMETRIC_ITEM_SPECIFIC_USAGE('','',{q},{rep},{ent[k[1]]})")
            else:                                                                        # a feature of several faces consists of the aspects of these faces
                for f in faces:
                    s.add(f"SHAPE_ASPECT_RELATIONSHIP('',$,{q},{aspect([f])})", True)
            aspects[k] = q
        return aspects[k]
    length = lambda v: s.add(f"LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({num(v)}),{units[0]})", True)
    for i in sorted(p.items, key=lambda i: i.kind != "datum"):                           # datums first: tolerances point to them
        v = None if i.value is None else _val(i.value)
        if i.kind == "datum":
            q = aspect(i.features[0], "DATUM_FEATURE", i.text)
            letters[i.text] = s.add(f"DATUM('','',{pds},.F.,'{i.text}')", True)
            s.add(f"SHAPE_ASPECT_RELATIONSHIP('',$,{q},{letters[i.text]})")
        elif i.kind == "note":
            d = s.add(f"PROPERTY_DEFINITION('note','',{aspect(i.features[0]) if i.features else pds})", True)
            t = s.add(f"DESCRIPTIVE_REPRESENTATION_ITEM('note','{text(i.text)}')", True)
            s.add(f"PROPERTY_DEFINITION_REPRESENTATION({d},{s.add(f'''REPRESENTATION('note',({t}),{ctx})''', True)})")
        elif i.kind in _SIZES or i.kind in ("distance", "angle"):
            A = [aspect(f) for f in i.features]
            angle = "angle" in i.kind
            if i.kind == "distance":
                d = f"DIMENSIONAL_LOCATION('linear distance','',{A[0]},{A[1]})"
            elif i.kind == "angle":
                d = f"ANGULAR_LOCATION('','',{A[0]},{A[1]},.{'EQUAL' if abs(v - math.pi / 2) < 1e-9 else 'SMALL' if v < math.pi / 2 else 'LARGE'}.)"
            else:
                d = f"ANGULAR_SIZE({A[0]},'',.SMALL.)" if angle else f"DIMENSIONAL_SIZE({A[0]},'{i.kind}')"
            d = named(s.add(d, True), "dimension")
            name = "PLANE_ANGLE" if angle else "LENGTH"
            q = [s.add(f"({name}_MEASURE_WITH_UNIT() MEASURE_REPRESENTATION_ITEM() MEASURE_WITH_UNIT({'POSITIVE_' if not angle else ''}{name}_MEASURE({num(v)}),{units[angle]}) REPRESENTATION_ITEM('nominal value'))", True)]
            q += [s.add(f"DESCRIPTIVE_REPRESENTATION_ITEM('dimensional note','{w}')", True) for w, on in (("theoretical", i.basic), ("auxiliary", i.reference)) if on]
            s.add(f"DIMENSIONAL_CHARACTERISTIC_REPRESENTATION({d},{s.add(f'''SHAPE_DIMENSION_REPRESENTATION('',({','.join(q)}),{ctx})''', True)})")
            if i.fit:
                k = re.match(r"([A-Za-z]+)(\d+)", i.fit)
                s.add(f"PLUS_MINUS_TOLERANCE({s.add(f'''LIMITS_AND_FITS('{k[1]}','{'hole' if k[1].isupper() else 'shaft'}','{k[2]}','')''', True)},{d})")
            elif i.tol:
                up, lo = (s.add(f"{name}_MEASURE_WITH_UNIT({name}_MEASURE({num(x)}),{units[angle]})", True) for x in i.tol)
                s.add(f"PLUS_MINUS_TOLERANCE({s.add(f'TOLERANCE_VALUE({lo},{up})', True)},{d})")
        else:
            on = aspect(i.features[0]) if i.features else pds
            args = f"('','',{length(v)},{on})"
            parts = {_ENTITY.get(i.kind, i.kind.upper() + "_TOLERANCE"): "()"}
            if i.datums:
                if i.datums not in systems:
                    refs = []
                    for t in i.datums:
                        one = [(letters[re.sub(r"\(.\)", "", l)], f"(SIMPLE_DATUM_REFERENCE_MODIFIER(.{_MOD[l[-2]]}.))" if l.endswith(")") else "$") for l in t.split("-")]
                        if len(one) == 1:
                            refs.append(s.add(f"DATUM_REFERENCE_COMPARTMENT('',$,{pds},.F.,{one[0][0]},{one[0][1]})", True))
                        else:
                            e = ",".join(s.add(f"DATUM_REFERENCE_ELEMENT('',$,{pds},.F.,{l},{k})", True) for l, k in one)
                            refs.append(s.add(f"DATUM_REFERENCE_COMPARTMENT('',$,{pds},.F.,COMMON_DATUM_LIST(({e})),$)", True))
                    systems[i.datums] = named(s.add(f"DATUM_SYSTEM('',$,{pds},.F.,({','.join(refs)}))", True), "datum system")
                parts["GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE"] = f"(({systems[i.datums]}))"
            if i.modifier:
                parts["GEOMETRIC_TOLERANCE_WITH_MODIFIERS"] = f"((.{_MOD[i.modifier]}.))"
            if len(parts) == 1:
                q = s.add(next(iter(parts)) + args, True)
            else:
                parts["GEOMETRIC_TOLERANCE"] = args
                q = s.add("(" + " ".join(k + parts[k] for k in sorted(parts)) + ")", True)
            if i.diameter:
                s.add(f"TOLERANCE_ZONE('','',{pds},.F.,({q}),{s.add('''TOLERANCE_ZONE_FORM('cylindrical or circular')''')})", True)
    for name, rho, more in p.materials:
        prop = lambda what, item: s.add(f"PROPERTY_DEFINITION_REPRESENTATION({s.add(f'''PROPERTY_DEFINITION('material property','{what}',{pd})''', True)},{s.add(f'''REPRESENTATION('{what}',({item}),{ctx})''', True)})")
        prop("material name", s.add(f"DESCRIPTIVE_REPRESENTATION_ITEM('{text(name)}','{text(more)}')", True))
        if rho is not None:
            kg, metre = s.add("(MASS_UNIT() NAMED_UNIT(*) SI_UNIT(.KILO.,.GRAM.))"), s.add("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.))")
            u = s.add(f"DERIVED_UNIT(({s.add(f'DERIVED_UNIT_ELEMENT({kg},1.)')},{s.add(f'DERIVED_UNIT_ELEMENT({metre},-3.)')}))")
            prop("density", s.add(f"MEASURE_REPRESENTATION_ITEM('density measure',POSITIVE_RATIO_MEASURE({num(rho)}),{u})", True))


def write_properties(s, shape, pds, ctx, unit):
    """Add volume, surface area and centroid as validation properties to a STEP file.

    Parameters
    ----------
    s : structcad._core.StepText
        Text of the file.
    shape : Shape
        What is measured.
    pds, ctx, unit : str
        Pointers to the shape of the product, the context and the unit of length.
    """
    num = _core.step_number

    def prop(what, item):
        s.add(f"PROPERTY_DEFINITION_REPRESENTATION({s.add(f'''PROPERTY_DEFINITION('geometric validation property','{what}',{pds})''', True)},{s.add(f'''REPRESENTATION('{what}',({item}),{ctx})''', True)})")
    v = shape._props()[0]                                                                # of the solids, or of the sheets if there are none
    if shape.solids:
        u = s.add(f"DERIVED_UNIT(({s.add(f'DERIVED_UNIT_ELEMENT({unit},3.)')}))")
        prop("volume", s.add(f"MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE({num(float(v[0]))}),{u})", True))
    u = s.add(f"DERIVED_UNIT(({s.add(f'DERIVED_UNIT_ELEMENT({unit},2.)')}))")
    prop("surface area", s.add(f"MEASURE_REPRESENTATION_ITEM('surface area measure',AREA_MEASURE({num(shape.area)}),{u})", True))
    prop("centroid", s.add(f"CARTESIAN_POINT('centre point',({','.join(num(float(x)) for x in v[1:4])}))", True))


# -------------------------------------------------------------------------------- reading
class Found:
    """What a file says about dimensions, tolerances, materials and validation properties; made by the reader before the faces exist.

    Parameters
    ----------
    f : structcad.step_in.Step
        The reader with the entities of the file.

    Attributes
    ----------
    marks : dict
        ``{entity of a face: tags}``. The tags ``"pmi=N"`` stand for the features and make it possible to find the faces after the import.
    items : list of PmiItem
        With numbers of features in place of faces.
    materials : list of tuple
        ``(name, density, description)``.
    properties : dict
        ``{product shape: {"volume" | "surface area" | "centroid": value}}`` in the unit of the file.
    notes : list of str
        What was skipped.
    """

    def __init__(self, f):
        self.f, self.marks, self.items, self.materials, self.properties, self.notes = f, {}, [], [], {}, []
        self._number, self._on = {}, {}                                                  # numbers of the features; {aspect: faces}
        self._properties()
        if f.find("DIMENSIONAL_CHARACTERISTIC_REPRESENTATION", "DATUM", "GEOMETRIC_TOLERANCE", *_KIND, "DIMENSIONAL_SIZE", "DIMENSIONAL_LOCATION") or any(d["PROPERTY_DEFINITION"][0] == "note" for _, d in f.find("PROPERTY_DEFINITION") if d["PROPERTY_DEFINITION"]):
            self._links()
            self._read()

    def _links(self):
        f = self.f
        for _, d in f.find("GEOMETRIC_ITEM_SPECIFIC_USAGE", "ITEM_IDENTIFIED_REPRESENTATION_USAGE"):
            a = next(iter(d.values()))
            self._on.setdefault(a[2], []).extend(q for q in _refs(a[4:]) if "ADVANCED_FACE" in f.D.get(q, {}) or "FACE_SURFACE" in f.D.get(q, {}))
        self._below = {}
        for _, d in f.find("SHAPE_ASPECT_RELATIONSHIP"):
            a = d["SHAPE_ASPECT_RELATIONSHIP"]
            self._below.setdefault(a[2], []).append(a[3])

    def _faces(self, aspect, seen=()):
        """Faces of an aspect, or of those of which it consists."""
        out = list(self._on.get(aspect, []))
        if not out and aspect not in seen:
            for q in self._below.get(aspect, []):
                out += self._faces(q, (*seen, aspect))
        return list(dict.fromkeys(out))

    def _feature(self, aspect):
        """Number of the feature of an aspect; None for the whole part, -1 if it has no faces."""
        if any("PRODUCT_DEFINITION_SHAPE" in n for n in self.f.D.get(aspect, {})):
            return None
        q = tuple(self._faces(aspect))
        if not q:
            return -1
        if q not in self._number:
            self._number[q] = n = len(self._number)
            for e in q:
                self.marks.setdefault(e, []).append(f"pmi={n}")
        return self._number[q]

    def _measure(self, r):
        """Value of an entity with a unit, in the unit of the result."""
        d = self.f.e(r)
        a = d.get("MEASURE_WITH_UNIT") or next(a for a in d.values() if len(a) >= 2 and any(isinstance(x, tuple) or isinstance(x, float) for x in a))
        k = next(i for i, x in enumerate(a) if isinstance(x, tuple) or isinstance(x, (int, float)) and not isinstance(x, Ref))
        v = a[k][1][0] if isinstance(a[k], tuple) else a[k]
        kind, factor = self.f.measure(a[k + 1]) if isinstance(a[k + 1], Ref) else (None, 1.0)
        return float(v) * factor * (self.f.unit if kind == "length" else 1.0)

    def _derived(self, r):
        """Factor of a derived unit of length and mass, to millimetres and kilograms, and the exponents of both."""
        k, d, power = 1.0, self.f.e(r), [0.0, 0.0]
        for e in _refs(next(iter(d.values()))):
            u, n = next(iter(self.f.e(e).values()))[:2]
            q = self.f.D.get(u, {})
            if "MASS_UNIT" in q:
                k *= (_PREFIX[q["SI_UNIT"][-2]] * 1e-3 if "SI_UNIT" in q else 1.0) ** float(n)
            else:
                k *= self.f.measure(u)[1] ** float(n)
            power["MASS_UNIT" in q] += float(n)
        return k, tuple(power)

    def _values(self, prop):
        """Items of the representations of properties {property: [entity]}."""
        out = {}
        for _, d in self.f.find("PROPERTY_DEFINITION_REPRESENTATION"):
            a = d["PROPERTY_DEFINITION_REPRESENTATION"]
            if a[0] in prop:
                out.setdefault(a[0], []).extend(_refs([self.f.rep_args(a[1])[1]]))
        return out

    def _properties(self):
        f = self.f
        props = {k: d["PROPERTY_DEFINITION"] for k, d in f.find("PROPERTY_DEFINITION") if d["PROPERTY_DEFINITION"]}
        val = {k for k, a in props.items() if str(a[0]).startswith("geometric validation property")}
        mat = {k for k, a in props.items() if a[0] == "material property"}
        if not val and not mat:
            return
        values = self._values(val | mat)
        for k in val:
            for r in values.get(k, []):
                for n, a in f.e(r).items():
                    what = str(a[0]).lower() if a and isinstance(a[0], str) else ""
                    try:
                        if n == "CARTESIAN_POINT" and what == "centre point":             # others belong to curves and annotations
                            v = "centroid", [float(x) for x in a[1]]
                        elif n == "MEASURE_REPRESENTATION_ITEM" and len(a) > 2 and what in ("volume measure", "surface area measure", "wetted area measure", "volume", "surface area"):
                            v = "volume" if "volume" in what else "surface area", float(a[1][1][0] if isinstance(a[1], tuple) else a[1]) * self._derived(a[2])[0]
                        else:
                            continue
                    except (ValueError, TypeError, IndexError, KeyError):
                        continue
                    self.properties.setdefault(props[k][2], {})[v[0]] = v[1]
        name, rho = {}, {}
        for k in mat:
            for r in values.get(k, []):
                for n, a in f.e(r).items():
                    if n == "DESCRIPTIVE_REPRESENTATION_ITEM" and "density" not in str(props[k][1]):
                        name[props[k][2]] = str(a[0] or ""), str(a[1] or "")
                    elif n == "MEASURE_REPRESENTATION_ITEM" and "density" in str(a[0]):
                        u, power = self._derived(a[2])
                        if power == (-3, 1):
                            rho[props[k][2]] = float(a[1][1][0] if isinstance(a[1], tuple) else a[1]) * u * 1e9                    # kg/mm3 to kg/m3
                        else:
                            self.notes.append(f"STEP: a density was skipped: its unit is mass^{power[1]:g} length^{power[0]:g}")
        self.materials = list(dict.fromkeys((*[(n, rho.get(k), more) for k, (n, more) in name.items()],)))

    def _read(self):
        f, D = self.f, self.f.D
        dim = {}
        for n, d in f.find("DIMENSIONAL_CHARACTERISTIC_REPRESENTATION"):
            a = d["DIMENSIONAL_CHARACTERISTIC_REPRESENTATION"]
            dim.setdefault(a[0], []).extend(_refs([f.rep_args(a[1])[1]]))
        tol = {d["PLUS_MINUS_TOLERANCE"][1]: d["PLUS_MINUS_TOLERANCE"][0] for _, d in f.find("PLUS_MINUS_TOLERANCE")}
        for r, items in dim.items():
            d = D.get(r, {})
            loc = next((d[n] for n in ("DIMENSIONAL_LOCATION", "ANGULAR_LOCATION", "DIRECTED_DIMENSIONAL_LOCATION", "DIMENSIONAL_LOCATION_WITH_PATH", "SHAPE_ASPECT_RELATIONSHIP") if d.get(n) and len(d[n]) >= 4), None)
            size = next((d[n] for n in ("DIMENSIONAL_SIZE", "ANGULAR_SIZE", "DIMENSIONAL_SIZE_WITH_PATH") if d.get(n)), None)
            if d.get("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE"):                             # it is its own feature
                size = [r, d["DIMENSIONAL_SIZE_WITH_DATUM_FEATURE"][-1]]
            angle = any("ANGULAR" in n for n in d)
            if loc is None and size is None:
                self.notes.append(f"PMI: a dimension of type {next(iter(d), '?')} was skipped")
                continue
            i = PmiItem("angle" if loc and angle else "distance" if loc else "cone angle" if angle else str(size[1]))
            i.features = [self._feature(q) for q in (loc[2:4] if loc else size[:1])]
            if i.kind == "distance" and loc[0] not in ("linear distance", ""):
                i.text = str(loc[0])
            lim = {}
            for q in items:
                e = D.get(q, {})
                name = str(next((e[n][0] for n in ("REPRESENTATION_ITEM", "MEASURE_REPRESENTATION_ITEM", "DESCRIPTIVE_REPRESENTATION_ITEM") if e.get(n)), ""))
                if any("MEASURE" in n for n in e):
                    lim[name if name in ("upper limit", "lower limit") else "nominal value"] = self._measure(q)
                elif "DESCRIPTIVE_REPRESENTATION_ITEM" in e:
                    w = str(e["DESCRIPTIVE_REPRESENTATION_ITEM"][1])
                    i.basic, i.reference = i.basic or w == "theoretical", i.reference or w == "auxiliary"
            i.value = lim.get("nominal value")
            if "upper limit" in lim and "lower limit" in lim:
                i.value = i.value if i.value is not None else (lim["upper limit"] + lim["lower limit"]) / 2
                i.tol = lim["upper limit"] - i.value, lim["lower limit"] - i.value
            if r in tol:
                e = D.get(tol[r], {})
                if "TOLERANCE_VALUE" in e:
                    lo, up = (self._measure(q) for q in e["TOLERANCE_VALUE"][:2])
                    i.tol = up, lo
                elif "LIMITS_AND_FITS" in e:
                    i.fit = "".join(str(x) for x in (e["LIMITS_AND_FITS"][0], e["LIMITS_AND_FITS"][2]))
            self.items.append(i)
        bare = sum(r not in dim for r, _ in f.find("DIMENSIONAL_SIZE", "DIMENSIONAL_LOCATION", "ANGULAR_SIZE", "ANGULAR_LOCATION"))
        if bare:
            self.notes.append(f"PMI: {bare} dimensions without a value were skipped")
        letter = {}
        for r, d in f.find("DATUM"):
            letter[r] = str(next(a for a in (d["DATUM"], d.get("SHAPE_ASPECT")) if a)[-1])
        done = set()
        for r in self._below:
            for q in self._below[r]:
                if q in letter and q not in done and any("DATUM_FEATURE" in n for n in D.get(r, {})):
                    done.add(q)
                    self.items.append(PmiItem("datum", text=letter[q]))
                    self.items[-1].features = [self._feature(r)]
        round_zone = {q for _, d in f.find("TOLERANCE_ZONE") for q in _refs(d["TOLERANCE_ZONE"][4:5]) if d["TOLERANCE_ZONE"][5:] and any(w in str(next(iter(D.get(d["TOLERANCE_ZONE"][5], {"": [""]}).values()))[0]) for w in ("circular", "cylinder", "within a circle"))}
        word = {v: k for k, v in _MOD.items()}
        seen = set()
        for r, d in f.find("GEOMETRIC_TOLERANCE", *_KIND):
            kind = next((k for n, k in _KIND.items() if n in d), None)
            if kind is None or r in seen:
                continue
            seen.add(r)
            a = d.get("GEOMETRIC_TOLERANCE") or next(d[n] for n in d if n in _KIND)
            i = PmiItem("concentricity" if kind == "coaxiality" else kind, value=self._measure(a[2]) if a[2] is not None else None, diameter=r in round_zone)
            i.features = [self._feature(a[3])]
            for m in (d.get("GEOMETRIC_TOLERANCE_WITH_MODIFIERS") or [[]])[0]:
                if str(m).strip(".") in word:
                    i.modifier = word[str(m).strip(".")]
                else:
                    self.notes.append(f"PMI: the modifier {m} of a {kind} tolerance was skipped")
            refs = []
            for q in _refs(d.get("GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE") or a[4:]):
                refs += self._datums(q, letter, word)
            i.datums = tuple(t for _, t in sorted(refs, key=lambda x: x[0]))
            self.items.append(i)
        for k, items in self._values({k for k, d in f.find("PROPERTY_DEFINITION") if d["PROPERTY_DEFINITION"] and d["PROPERTY_DEFINITION"][0] == "note"}).items():
            for q in items:
                a = D.get(q, {}).get("DESCRIPTIVE_REPRESENTATION_ITEM")
                if a:
                    self.items.append(PmiItem("note", text=str(a[1])))
                    self.items[-1].features = [self._feature(D[k]["PROPERTY_DEFINITION"][2])]

    def _datums(self, q, letter, word):
        """Texts of the datums of a datum system, or of one reference of an older file, with their order."""
        d = self.f.D.get(q, {})
        if "DATUM_SYSTEM" in d:
            return [(k, self._compartment(c, letter, word)) for k, c in enumerate(_refs(d["DATUM_SYSTEM"][4:]))]
        if "DATUM_REFERENCE" in d:
            return [(int(d["DATUM_REFERENCE"][0]), letter.get(d["DATUM_REFERENCE"][1], "?"))]
        return []

    def _compartment(self, c, letter, word):
        a = next(iter(self.f.D.get(c, {"": [None] * 6}).values()))
        mods = "".join(f"({word[w]})" for w in _words(a[5:]) if w in word)
        base = [q for q in _refs(a[4:5])]
        return "-".join(letter[q] if q in letter else self._compartment(q, letter, word) for q in base) + mods

    def expected(self, f):
        """Volume, area and centroid of everything that is read, from the properties of the parts and their placements.

        Parameters
        ----------
        f : structcad.step_in.Step
            The reader after reading.

        Returns
        -------
        dict
            Values in the unit of the result; without those that a part does not have.
        """
        of = {}
        for _, d in f.find("SHAPE_DEFINITION_REPRESENTATION"):
            pds, rep = d["SHAPE_DEFINITION_REPRESENTATION"][:2]
            if pds in self.properties:
                for q in f.same.get(rep, [rep]):
                    of[q] = self.properties[pds]
        total = dict(volume=0.0, area=0.0, first=np.zeros(3), weight=0.0)
        missing = set()

        def add(rep, T):
            p = of.get(rep)
            kids = [c for q in f.same.get(rep, [rep]) for c in f.children.get(q, [])]
            shapes = any(any("AXIS2" not in n for n in f.D.get(i, {})) for q in f.same.get(rep, [rep]) for i in f.rep_args(q)[1])
            if shapes:
                p = p or {}
                k, L = f.unit, f.context(rep)[0]                                         # areas and volumes are in mm, points in the unit of the file
                missing.update(n for n in ("volume", "surface area", "centroid") if n not in p)
                v, a = p.get("volume", 0.0) * k ** 3, p.get("surface area", 0.0) * k ** 2
                w = v if v else a
                total["volume"] += v
                total["area"] += a
                total["weight"] += w
                if "centroid" in p:
                    total["first"] += w * (T[:3, :3] @ (np.array(p["centroid"]) * L) + T[:3, 3])
                if not v:
                    total["sheets"] = True
            for c, M, _ in kids:
                add(c, T @ M)
        for r in f.roots:
            add(r, np.eye(4))
        out = {}
        if "volume" not in missing:
            out["volume"] = total["volume"]
        if "surface area" not in missing:
            out["area"] = total["area"]
        if "centroid" not in missing and total["weight"] > 0 and not (total.get("sheets") and total["volume"]):
            out["centroid"] = total["first"] / total["weight"]
        return out

    def attach(self, shape, f):
        """Put the information on the imported shape.

        Parameters
        ----------
        shape : Shape
            Result of the import.
        f : structcad.step_in.Step
            The reader.

        Returns
        -------
        list of str
            Warnings.
        """
        said = list(dict.fromkeys(self.notes))
        if self.items or self.materials:
            p = Pmi(shape)
            by = {}
            for q in shape.faces:
                for t in q.tags:
                    if t.startswith("pmi="):
                        by.setdefault(int(t[4:]), []).append(q)
            for i in self.items:
                n = i.features
                i.features = [by.get(k, []) for k in n if k is not None]
                if any(k is not None and not by.get(k) for k in n):
                    said.append(f"PMI: a {i.kind.replace('_', ' ')} belongs to something else than faces; it was read without its features")
                p.items.append(i)
                p._of.append(tuple(i.features) or (None,))
            p.materials = self.materials
            shape.info["pmi"] = p
            if len(self.materials) == 1:
                shape.info["material"] = self.materials[0][0]
        want = self.expected(f) if self.properties else {}
        if want:
            v = shape._props()[0]                                                        # once for the volume and the centroid
            here = {"volume": float(v[0])} if "volume" in want else {}
            if "area" in want:
                here["area"] = shape.area
                if shape.solids and shape._b.free_faces and abs(here["area"] - want["area"]) > 1e-4 * want["area"]:        # some programs do not count the sheets beside the solids
                    here["area"] = min(here["area"], sum(q.area for q in shape.solids), key=lambda a: abs(a - want["area"]))
            if "centroid" in want:
                here["centroid"] = v[1:4].copy()
            size = float(np.linalg.norm(np.subtract(*shape.bbox)))
            error = {k: float(np.linalg.norm(np.subtract(here[k], want[k])) / (size if k == "centroid" else max(abs(want[k]), 1e-300))) for k in here if k == "centroid" or want[k]}
            shape.info["validation"] = dict(file=want, here=here, error=error)
            bad = [k for k, e in error.items() if e > 1e-4]
            if bad:
                said.append("STEP: the shape differs from what the file states: " + ", ".join(f"{k} {np.array2string(np.asarray(here[k]), precision=8)} instead of {np.array2string(np.asarray(want[k]), precision=8)}" for k in bad))
        return said


def _refs(a):
    for q in a if isinstance(a, (list, tuple)) else [a]:
        if isinstance(q, Ref):
            yield q
        elif isinstance(q, (list, tuple)):
            yield from _refs(q)


def _words(a):
    for q in a:
        if isinstance(q, (list, tuple)):
            yield from _words(q)
        elif isinstance(q, str):
            yield q.strip(".")
