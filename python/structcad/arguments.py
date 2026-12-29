"""Checks of the arguments of the public functions of :mod:`structcad.api`, with messages that name the function and the argument.

The kernel works with what it gets: a zero direction gives nan, a negative length a solid that is inside out. So every argument is looked at in the call,
before anything is computed. The table at the end says what each of them must be. Numbers, points and directions are always checked. The items of lists are only
checked if the function failed, as a list can be long and the kernel refuses its bad items itself, but with fewer words.

What is plainly good is recognised by ``good_arguments`` in src/arguments.cpp, in a fraction of a microsecond; only the rest gets here.
"""
import functools
import inspect
import math
import operator
import os
import sys
import types
import warnings
from ._core import Expr, good_arguments


def _kind(x):
    return "None" if x is None else type(x).__name__


def warn(message, category=UserWarning):
    """A warning that points to the line of the user: the first one outside this package, however many functions of it lie between."""
    here, n, f = os.path.dirname(os.path.abspath(__file__)) + os.sep, 1, sys._getframe(1)
    while f.f_back is not None and os.path.abspath(f.f_code.co_filename).startswith(here):
        f, n = f.f_back, n + 1
    warnings.warn(message, category, stacklevel=n + 1)


def value(x, what):
    """The current value of a finite number or expression."""
    t = type(x)
    if t is Expr:
        v = x.value
        if not -math.inf < v < math.inf:
            raise ValueError(f"{what} is not finite: the expression has no value at the current parameters (e.g. the square root of a negative number)")
        return v
    if t is not float and t is not int:
        if isinstance(x, (str, bytes, bool)) or not hasattr(x, "__float__") or getattr(x, "ndim", 0):
            raise TypeError(f"{what}: a number or an expression is needed, not {_kind(x)}")
        x = float(x)
    if not -math.inf < x < math.inf:
        raise ValueError(f"{what} is not finite: {x}")
    return x


def plain(check):
    """A number that does not follow the parameters, such as a tolerance: an expression would be taken by value in silence."""
    def f(x, what):
        if type(x) is Expr:
            raise TypeError(f"{what} has to be a plain number, not an expression, as it does not follow the parameters: use float() of the expression for the value it has now")
        check(x, what)
    return f


def positive(x, what):
    if (type(x) is float or type(x) is int) and not 0 < x < math.inf:
        raise ValueError(f"{what} must be positive, not {x}" if x <= 0 else f"{what} is not finite: a positive number is needed, not {x}")
    if not value(x, what) > 0:
        raise ValueError(f"{what} must be positive, not {value(x, what):.6g}")


def lengths(x, what):
    """A length, or a dictionary of them for sets of edges."""
    for w in x.values() if isinstance(x, dict) else (x,):
        positive(w, what)


def factor(x, what):
    if value(x, what) == 0:
        raise ValueError(f"{what}: a scale factor is zero, the shape would lose a dimension")
    positive(x, what)


def not_negative(x, what):
    if value(x, what) < 0:
        raise ValueError(f"{what} must not be negative, here {value(x, what):.6g}")


def not_zero(x, what):
    if value(x, what) == 0:
        raise ValueError(f"{what} must not be zero")


def _items(x, what, name):
    if isinstance(x, (str, bytes, dict)) or not hasattr(x, "__iter__") and not hasattr(x, "__getitem__") or getattr(x, "ndim", 1) == 0:
        raise TypeError(f"{what}: {name} needed, not {_kind(x)}")
    return x if hasattr(x, "__len__") and hasattr(x, "__getitem__") else tuple(x)


def point(x, what, name="a point"):
    p = _items(x, what, f"{name} with three coordinates is")
    if len(p) != 3:
        raise ValueError(f"{what}: {name} needs three coordinates, not {len(p)}")
    a, b, c = p
    if type(a) is type(b) is type(c) is float and -math.inf < a + b + c < math.inf:      # by far the most frequent case
        return a, b, c
    return tuple(value(q, f"{what}, coordinate {'xyz'[k]}") for k, q in enumerate(p))


def direction(x, what):
    a, b, c = point(x, what, "a direction")
    n = a * a + b * b + c * c
    if not 0 < n < math.inf:
        raise ValueError(f"{what}: a direction must not be zero" if not (a or b or c) else f"{what}: the direction is too {'long' if n else 'short'} for its length to be computed: {(a, b, c)}")


def move(x, what):
    """A direction with a length, or the length along z."""
    (direction if hasattr(x, "__len__") or hasattr(x, "__iter__") else not_zero)(x, what)


def plane(x, what):
    p = _items(x, what, "a plane, (point, normal), is")
    if len(p) != 2:
        raise ValueError(f"{what}: a plane is a pair (point, normal), not {len(p)} items")
    point(p[0], f"{what}, point")
    direction(p[1], f"{what}, normal")


def point_or_axis(x, what):
    """A point, or an axis as a pair (point, direction)."""
    p = _items(x, what, "a point, or an axis as a pair (point, direction), is")
    if len(p) == 2:
        point(p[0], f"{what}, point of the axis")
        direction(p[1], f"{what}, direction of the axis")
    else:
        point(p, what)


def length_or_point(x, what):
    (point if hasattr(x, "__len__") or hasattr(x, "__iter__") else value)(x, what)


def _station_or_place(x, what):
    if not hasattr(x, "binormal"):                                          # a structcad.stations.Station
        length_or_point(x, what)


def parting(x, what):
    """The neutral plane of a draft, or a parting surface."""
    from .api import Shape
    if isinstance(x, str) or callable(x) or isinstance(x, Shape):
        return
    plane(x, what)


def whole(least):
    def check(x, what):
        try:
            n = operator.index(x)
        except TypeError:
            raise TypeError(f"{what} must be a whole number, not {x if isinstance(x, float) else _kind(x)}") from None
        if n < least:
            raise ValueError(f"{what} must be at least {least}, not {n}")
    return check


def place(x, what):
    """A shape or a point."""
    from .api import Shape
    (content if isinstance(x, Shape) else point)(x, what)


def name(x, what):
    if not isinstance(x, str):
        raise TypeError(f"{what} must be a string, not {_kind(x)}")


def tag(x, what):
    name(x, what)
    if not x:
        raise ValueError(f"{what} must not be empty")


def path(x, what):
    """open(7) would read the file with the number 7."""
    if not isinstance(x, (str, os.PathLike)):
        raise TypeError(f"{what}: the name of a file is needed, not {_kind(x)}")


def flag(x, what):
    """True or False: a text such as "no" would count as true."""
    if type(x) is not bool and type(x).__name__ not in ("bool", "bool_") and not (type(x) is int and x in (0, 1)):
        raise TypeError(f"{what} must be True or False, not {x!r}" if isinstance(x, (str, int, float)) else f"{what} must be True or False, not {_kind(x)}")


def together(n, check, words):
    """Exactly n numbers, none of them ignored."""
    def f(x, what):
        q = _items(x, what, f"{words} are")
        if len(q) != n:
            raise ValueError(f"{what}: {words} are needed, not {len(q)} values")
        for i, y in enumerate(q):
            check(y, f"{what}, item {i}")
    return f


def array(last=None, finite=True):
    """Numbers that do not follow the parameters, as an array; last: length of the last axis; finite: False where nan has a meaning."""
    def f(x, what):
        import numpy as np
        if not isinstance(x, np.ndarray) or x.dtype.kind not in "fiu":
            if isinstance(x, (str, bytes, dict)) or not hasattr(x, "__iter__") and not hasattr(x, "__array__"):
                raise TypeError(f"{what}: an array of numbers is needed, not {_kind(x)}")
            no_expressions(x, what)
            try:
                x = np.asarray(x, float)
            except (TypeError, ValueError):
                raise TypeError(f"{what}: an array of numbers is needed; the rows must have the same length and hold only numbers") from None
        if last is not None and x.size and x.shape[-1] != last:
            raise ValueError(f"{what}: rows of {last} numbers are needed, not an array of the shape {x.shape}")
        if finite and not np.isfinite(x).all():
            raise ValueError(f"{what}: not all numbers are finite, e.g. at {tuple(int(i) for i in np.argwhere(~np.isfinite(x))[0])}")
    return f


def no_expressions(x, what):
    for q in x:
        if type(q) is Expr:
            raise TypeError(f"{what}: plain numbers are needed, not expressions: they would not follow the parameters. Use float() for the values they have now")
        if isinstance(q, (list, tuple)) or getattr(getattr(q, "dtype", None), "kind", "") == "O":
            no_expressions(q, what)


def either(*checks):
    """The first check for a list of values, the other one for a single one."""
    return lambda x, what: checks[not hasattr(x, "__len__") or isinstance(x, str) or getattr(x, "ndim", 1) == 0](x, what)


def shape(needs=None):
    """A shape; needs: "wire" or "faces" that it must have, or "content" of any kind."""
    def check(x, what):
        from .api import Shape
        if not isinstance(x, Shape):
            raise TypeError(f"{what}: a shape is needed, the function needs shapes, not {_kind(x)}")
        b = x._b
        if needs and not (b.n_solids or b.free_faces or b.free_edges or b.free_verts):
            raise ValueError(f"{what}: the shape is empty")
        if needs == "wire" and (b.n_solids or b.free_faces or not b.free_edges):
            raise ValueError(f"{what}: curves are needed, not {'a solid' if b.n_solids else 'faces' if b.free_faces else 'points'}")
        if needs == "faces" and not (b.free_faces and not b.n_solids):
            raise ValueError(f"{what}: faces are needed, not {'a solid' if b.n_solids else 'curves' if b.free_edges else 'points'}")
    return check


class several:
    """A list of at least n items; the items themselves are looked at after a failure."""

    def __init__(self, item, least=0, what="items"):
        self.item, self.least, self.what = item, least, what

    def __call__(self, x, what):
        if isinstance(x, (str, bytes)) or not hasattr(x, "__iter__") and not hasattr(x, "__getitem__") or getattr(x, "ndim", 1) == 0:
            raise TypeError(f"{what}: a list of {self.what} is needed, not {_kind(x)}")
        if hasattr(x, "__len__") and len(x) < self.least:
            raise ValueError(f"{what}: at least {('no', 'one', 'two', 'three', 'four')[self.least]} {self.what} {'is' if self.least == 1 else 'are'} needed, not {len(x)}")

    def items(self, x, what):
        for i, q in enumerate(x if hasattr(x, "__len__") else ()):       # what came from an iterator is gone
            self.item(q, f"{what}, item {i}")
            if isinstance(self.item, several):
                self.item.items(q, f"{what}, item {i}")


def optional(check):
    def f(x, what):
        if x is not None:
            check(x, what)
    return f


angle = plain(positive)


def section(x, what):
    """Shapes, or the radius of a bar, or the two radii of a tube."""
    from .api import Shape
    many = hasattr(x, "__len__") and not isinstance(x, str)
    if isinstance(x, Shape) or many and (len(x) == 0 or any(isinstance(q, Shape) for q in x)):
        either(several(content, 1, "sections"), content)(x, what)
    elif many:
        together(2, positive, "the radii (outer, inner) of a tube")(x, what)
    elif isinstance(x, str) or x is None:
        content(x, what)
    else:
        positive(x, what)


number, some, content, wire, faces = value, shape(), shape("content"), shape("wire"), shape("faces")
points = functools.partial(several, point, what="points")
numbers = several(number, what="numbers")
grid = several(several(point, 2, "points"), 2, "rows of points")
frame = dict(normal=direction, xdir=direction)
turned = dict(origin=point, axis=direction, xdir=direction)
named = lambda x, what: None if isinstance(x, str) else direction(x, what)      # a view has a name or a direction
degrees = either(together(2, whole(1), "two degrees"), whole(1))
blend = either(lambda x, what: _blend(x, what), positive)                           # radii for rules or points are checked where they are taken apart

# argument: check. An argument whose default is None may be None. "*" stands for all the items of *args.
MODEL = dict(
    param=dict(name=tag, value=number), gradient={}, sensitivity={}, read_step=dict(path=path, units=tag), read_iges=dict(path=path, units=tag), read_stl=dict(path=path), read_obj=dict(path=path), read_gltf=dict(path=path, units=tag), point=dict(p=point), line=dict(a=point, b=point), polyline=dict(points=points(2), closed=flag), polygon=dict(points=points(3)),
    circle=dict(center=point, radius=positive, diameter=positive, **frame), slot=dict(length=positive, width=positive, center=point, **frame), disk=dict(center=point, radius=positive, diameter=positive, **frame), ellipse=dict(center=point, a=positive, b=positive, **frame),
    arc=dict(center=point, radius=positive, start=number, end=number, **frame), ellipse_arc=dict(center=point, a=positive, b=positive, start=number, end=number, polar=flag, **frame),
    arc3=dict(a=point, b=point, c=point), spline=dict(points=points(2), tangents=several(lambda x, what: None, 0, "tangents"), closed=flag), bspline=dict(control=points(2), degree=whole(1), knots=numbers, weights=numbers),
    parabola=dict(vertex=point, focal=positive, start=number, end=number, axis=direction, normal=direction),
    hyperbola=dict(center=point, a=positive, b=positive, start=number, end=number, axis=direction, normal=direction),
    helix=dict(radius=positive, diameter=positive, pitch=number, turns=positive, height=number, end_radius=positive, left=flag, **turned),
    approximate=dict(points=points(2), tol=plain(positive), degree=whole(1)), surface_through=dict(points=grid, degree=degrees),
    approximate_surface=dict(points=grid, tol=plain(positive), degree=degrees), nurbs_face=dict(control=several(points(), 0, "rows of points"), degree=degrees, knots=several(lambda x, what: None, 2, "lists of knots")),
    wire={"*": wire}, face={"outer": wire, "*": wire}, coons={"*": wire}, gordon=dict(us=several(wire, 1, "curves"), vs=several(wire, 1, "curves")),
    fill=dict(boundary=wire, support=some, points=points(), continuity=either(lambda x, what: None, whole(0))), rect=dict(a=positive, b=positive, origin=point, center=point, **frame), box=dict(a=positive, b=positive, c=positive, origin=point, center=point),
    involute_spline=dict(size=tag, center=point, teeth=whole(1), module=positive, diameter=positive, internal=flag, allowance=not_negative, **frame),
    polyhedron=dict(points=points(0), faces=several(several(whole(0), 3, "numbers of points"), 4, "faces")), wedge=dict(a=number, b=number, c=number, top=either(together(4, number, "the four limits (xmin, xmax, ymin, ymax)"), not_negative), origin=point),
    cylinder=dict(radius=positive, height=not_zero, diameter=positive, center=point, **turned), cone=dict(r1=not_negative, r2=not_negative, diameters=together(2, not_negative, "two diameters"), height=not_zero, **turned), sphere=dict(radius=positive, diameter=positive, center=point),
    torus=dict(R=positive, r=positive, center=point, axis=direction, xdir=direction), extrude=dict(shape=content, vector=move),
    revolve=dict(shape=content, angle=not_zero, axis=direction, origin=point), loft=dict(sections=several(content, 2, "sections"), ruled=flag, solid=flag, closed=flag, tangents=several(lambda x, what: None, 0, "tangents")),
    sweep=dict(section=section, path=wire, guide=wire, bend=positive, at=numbers, contact=flag), fuse={"*": some},
    fragment={"*": some}, cells=dict(shapes=several(some, 0, "shapes"), materials=lambda x, what: _materials(x, what)), from_triangles=dict(nodes=array(3), triangles=array(3), join=plain(positive), angle=angle, rest_tol=plain(positive), recognize=flag), collect={"*": some}, clearance=dict(parts=several(content, 1, "shapes"), minimum=plain(not_negative)))
SHAPE = dict(
    stations=dict(n=either(lambda x, what: None, whole(1)), start=length_or_point, end=length_or_point, spacing=positive, normal=direction, up=direction, face=lambda x, what: _on(x, what)),
    repeat=dict(n=whole(1), step=direction, name=lambda x, what: tag(x, what) if isinstance(x, str) or not hasattr(x, "__iter__") else None), orient=dict(direction=direction, away=point_or_axis, towards=point_or_axis, whole=flag),
    fill_hole=dict(continuity=whole(0), points=points()), free_form=dict(control=lambda x, what: _control(x, what), moves=lambda x, what: _moves(x, what)),
    fuse={"*": some, "into": whole(0), "seams": flag}, cut={"*": some, "seams": flag}, common={"*": some}, fragment={"*": some}, offset_wire=dict(distance=number, normal=direction, whole=flag), fillet_corners=dict(radius=positive),
    chamfer_corners=dict(length=positive, length2=positive), fillet=dict(radius=blend, between=several(point, 2, "points"), chain_angle=angle), chamfer=dict(length=lengths, length2=positive, angle=positive, chain_angle=angle),
    between=dict(start=_station_or_place, end=_station_or_place),
    trim=dict(start=either(lambda x, what: None, lambda x, what: _end(x, what)), end=either(lambda x, what: None, lambda x, what: _end(x, what))),
    extend=dict(natural=flag, start=either(lambda x, what: None, lambda x, what: _end(x, what)), end=either(lambda x, what: None, lambda x, what: _end(x, what))),
    draft=dict(angle=number, neutral_plane=parting, direction=direction, other=number), section=dict(plane=plane),
    project=dict(direction=named, up=direction, perspective=positive, origin=point, seams=flag), offset=dict(distance=lambda x, what: _walls(x, what, number)),
    shell=dict(thickness=lambda x, what: _walls(x, what, positive), outward=flag), thicken=dict(thickness=positive, normal=direction), translate=dict(x=either(point, number), y=number, z=number),
    rotate=dict(angle=number, axis=direction, origin=point), mirror=dict(normal=direction, origin=point), scale=dict(factor=either(together(3, factor, "three factors"), factor), origin=point),
    sheet={}, extrude=dict(vector=move), until=dict(other=content, through=flag), extrude_to=dict(direction=direction, of=content),
    hole=dict(radius=positive, diameter=positive, origin=point, axis=direction, depth=positive, counterbore=together(2, positive, "a radius and a depth"), countersink=together(2, positive, "a radius and an angle"), tip=positive, tag=tag), rib=dict(profile=content, thickness=number, direction=direction),
    flange=dict(length=positive, radius=positive, angle=not_zero, inside=flag, trim=either(together(2, not_negative, "two lengths"), not_negative), relief=together(2, positive, "a width and a depth"), gap=positive, thickness=positive),
    joggle=dict(depth=direction, length=positive, radius=positive, origin=point, axis=direction), unfold=dict(neutral=not_negative, thickness=positive),
    keyway=dict(length=positive, at=point, width=positive, depth=positive, direction=direction), ring_groove=dict(at=point, size=tag, width=positive, depth=positive),
    oring_groove=dict(ring=name, at=point, clearance=positive), undercut=dict(form=name, size=tag), center_hole=dict(size=name, origin=point, axis=direction),
    bolt_circle=dict(count=whole(1), radius=positive, size=lambda x, what: None if isinstance(x, str) else positive(x, what), center=point, axis=direction, start=number),
    fillet_weld=dict(leg=positive, throat=positive, length=positive, pitch=positive, at=point), weld_line=dict(leg=positive, throat=positive, length=positive, pitch=positive, at=point),
    butt_weld=dict(angle=positive, gap=not_negative, root=not_negative, towards=direction),
    thread=dict(size=tag, length=positive, start=point, pitch=positive, profile=together(3, positive, "a depth, an angle and a width"), left=flag, runout=not_negative, chamfer=positive, real=flag),
    groove=dict(profile=content, width=positive, depth=direction), tag=dict(name=tag), tag_edges=dict(name=tag), faces_with=dict(tag=name), edges_with=dict(tag=name), contains=dict(point=point), fit=dict(target=lambda x, what: _target(x, what), parameters=several(tag, 0, "names of parameters"), max_iterations=whole(1), size=plain(positive), partners=flag), distance=dict(other=place),
    interferes=dict(other=place, touching=flag), distances=dict(points=array(3), signed=flag, gradient=flag), thickness=dict(points=array(3)), measure=dict(dim=whole(0)), min_thickness=dict(mesh=lambda x, what: (mesh if not hasattr(x, '__float__') else plain(positive))(x, what), facing=plain(number)), heal=dict(tol=plain(positive), small=plain(not_negative)), check=dict(tol=plain(positive)),
    defeature=dict(size=plain(positive)), dimension=dict(value=number), deformed=dict(scale=number, tol=plain(positive)), control_points=dict(counts=several(lambda x, what: None if isinstance(x, (int, float)) else whole(0)(x, what), 0, "numbers"), degree=either(several(whole(1), 3, "degrees"), whole(1)), size=together(3, positive, "three sizes"), origin=point, xdir=direction, normal=direction),
    tessellate=dict(deflection=plain(positive), angle=plain(positive)))


def mesh(x, what):
    if not (hasattr(x, "nodes") and hasattr(x, "cells")):
        raise TypeError(f"{what}: a mesh is needed, the result of shape.mesh(), not {_kind(x)}")


def part(x, what):
    from .api import Shape
    from .io import Assembly
    if not isinstance(x, (Shape, Assembly)):
        raise TypeError(f"{what}: a shape or an assembly is needed, not {_kind(x)}")


def _blend(x, what):
    """Radii at points, or a dictionary: numbers; the kernel says where one is not positive."""
    for w in x.values() if isinstance(x, dict) else x:
        value(w, what)


def _target(x, what):
    if isinstance(x, (list, tuple)):
        array(3, False)(x, what)                                         # fit() names the point that is not finite


def _control(x, what):
    if isinstance(x, (str, bytes, dict)) or not (hasattr(x, "points") or hasattr(x, "__iter__")):
        raise TypeError(f"{what}: control points are needed, the result of control_points(), not {_kind(x)}")


def _moves(x, what):
    if isinstance(x, (str, bytes)) or x is not None and not hasattr(x, "__iter__"):
        raise TypeError(f"{what}: a dictionary {{(i, j, k): (dx, dy, dz)}} or an array is needed, not {_kind(x)}")


def _materials(x, what):
    if not isinstance(x, dict):
        raise TypeError(f"{what}: a dictionary {{name: (inside, outside)}} is needed, not {_kind(x)}")


def load(items):
    """A function of the points, or `items` numbers."""
    def f(x, what):
        if callable(x) or getattr(x, "ndim", 0) > 1:
            return
        (value if items == 1 else point)(x, what, *([] if items == 1 else ["a force"]))
    return f


def displacements(x, what):
    """An array, or a field of FEMesh.field()."""
    from .deformed import NodalField
    if not isinstance(x, NodalField):
        array(3, False)(x, what)


FEMESH = dict(deformed=dict(U=displacements, scale=plain(number), steps=whole(1)), imperfection=dict(amplitude=either(several(plain(number), 1, "amplitudes"), plain(number)), modes=array()), field=dict(values=array(None, False)), reorder=dict(values=array(), first=whole(0)), measure=dict(X=array(3)), normals_at=dict(X=array(3)), sizes=dict(X=array(3), dX=array()),
              quality=dict(X=array(3)), vjp=dict(dJdX=array(3)), sensitivity=dict(name=name))
ASSEMBLY = dict(add=dict(part=part, name=tag, at=point, angle=number, axis=point), clearance=dict(minimum=plain(not_negative)), exploded=dict(gap=plain(not_negative)), project=dict(direction=named, up=direction, perspective=positive, origin=point, seams=flag),
                align=dict(offset=number), angle=dict(value=number), distance=dict(value=number), mate=dict(gap=number))
_planes = several(plane, 0, "planes (point, normal)")
STRUCTURAL = dict(rib_spar_grid=dict(wing=content, ribs=_planes, spars=_planes), thin_walled_properties=dict(points=several(lambda x, what: None, 2, "points"), walls=several(lambda x, what: _wall(x, what), 1, "walls (point, point, thickness)")),
                  mass_properties=dict(shape=some), material_directions=dict(mesh=mesh, angle=plain(number)), mesh_sets=dict(mesh=mesh), midsurface=dict(solid=content, max_thickness=plain(positive)), wall_thickness=dict(mesh=mesh),
                  nodal_loads=dict(mesh=mesh, pressure=load(1), force=load(3), lumped=flag, derivatives=flag), section_properties=dict(shape=content, nu=plain(number), size=plain(positive), tol=plain(positive), warping=flag, normal=direction),
                  stiffened_panel=dict(model=lambda x, what: _model(x, what), length=positive, width=positive, skin=positive, stiffeners=either(numbers, whole(1)), runout=numbers))
PARTS = dict(shell_model=dict(solid=content, max_thickness=plain(positive), gap=plain(not_negative)))
def mapping(x, what):
    if not isinstance(x, dict):
        raise TypeError(f"{what}: a dictionary is needed, not {_kind(x)}")


MESHES = dict(swept_parts=dict(shape=content), from_arrays=dict(nodes=array(3), cells=mapping, sets=mapping))


def _wall(x, what):
    if len(_items(x, what, "two numbers of points and a thickness are")) != 3:
        raise ValueError(f"{what}: a wall is (point, point, thickness), not {len(x)} items")


def _model(x, what):
    from .api import Model
    if not isinstance(x, Model):
        raise TypeError(f"{what}: a model is needed, not {_kind(x)}")


def _end(x, what):
    """An end of trim() or extend(): a length or a shape."""
    from .api import Shape
    if not isinstance(x, Shape):
        not_negative(x, what)


def _on(x, what):
    """A face, or a shape with faces."""
    from .api import Face
    if isinstance(x, Face):
        return
    content(x, what)
    if not x.dim > 1:
        raise ValueError(f"{what}: a sheet or a face is needed, not {'curves' if x.dim else 'points'}")


def _walls(x, what, check):
    """One value for all faces, or a dictionary of values."""
    if isinstance(x, dict):
        for k, v in x.items():
            check(v, f"{what} for {k!r}")
    else:
        check(x, what)


_QUICK = {value: "n", positive: "p", factor: "p", not_negative: "o", not_zero: "z", point: "P", direction: "D", move: "M", some: "S", content: "C", parting: "N", named: "V", None: "."}


def _code(check, free):
    """Three letters for good_arguments(); "-" stands for what only Python can check."""
    if isinstance(check, several) and check.item is point:
        return f"L{'?' if free else '-'}{check.least}".encode()
    return f"{_QUICK.get(check, '-')}{'?' if free else '-'}0".encode()


# words of drawings and of other programs, and what they are here
_WORDS = dict(centre="center", position="origin", at="origin", point="origin", location="origin", pos="origin", d="diameter", dia="diameter", r="radius", h="height", length="height", direction="axis", normal="axis",
              axis="direction", center="origin", origin="center", amount="vector", distance="vector", openings="open", faces="open", tolerance="tol", through="depth")


def _no_argument(function, name, have):
    """Message for an unknown argument, with the one that is probably meant."""
    import difflib  # for messages only
    near = [_WORDS[name]] if _WORDS.get(name) in have else difflib.get_close_matches(name, have, 1, 0.7)
    return f"{function}() has no argument {name!r}" + (f": use {near[0]!r}. It has " if near else "; it has ") + ", ".join(have)


def no_attribute(self, name, words={}):
    """The AttributeError for a name that an object does not have: `words` says what to use instead, else the nearest name that exists. Private names, which programs only try, cost nothing."""
    what = type(self).__name__
    if name[:1] != "_":
        if name in words:
            return AttributeError(f"{what} has no {name!r}: use {words[name]}")
        import difflib  # for messages only
        have = [k for k in dir(type(self)) if k[0] != "_"]
        if near := difflib.get_close_matches(name.lower(), have, 1, 0.6):
            return AttributeError(f"{what} has no {name!r}: the nearest name is {near[0]!r}")
    return AttributeError(f"{what!r} object has no attribute {name!r}", name=name, obj=self)


def _checked(f, table, method=True):
    sig = inspect.signature(f)
    names = list(sig.parameters)[method:]
    star = next((k for k, p in sig.parameters.items() if p.kind is p.VAR_POSITIONAL), None)
    unknown = set(table) - set(names) - {"*"}
    assert not unknown, f"{f.__name__} has no argument {unknown}"
    free = {k for k, p in sig.parameters.items() if p.default is None}
    label = {k: f"{f.__name__}(): {k}" for k in names}
    place = [(k, table.get(k), k in free, label[k]) for k in names if k != star and sig.parameters[k].kind is not inspect.Parameter.KEYWORD_ONLY]
    rest = table.get("*")

    asks = method and f.__qualname__.startswith("Shape.") and f.__name__ in ("contains", "project", "distances", "thickness")                        # these do not go through Model._new, which looks for the wrong model

    others = next((k for k, p in sig.parameters.items() if p.kind is p.VAR_KEYWORD), None)
    if others:
        names.remove(others)
    codes = b"".join(_code(check, may) for _, check, may, _ in place) + (_code(rest, False) if star else b"-" * 3)
    named_codes = {k: _code(table.get(k), k in free) for k in names if k != star}

    @functools.wraps(f)
    def call(self, *args, **kw):
        if star and len(args) == len(place) + 1 and isinstance(args[-1], (list, tuple, types.GeneratorType)):      # one list instead of the items
            args = (*args[:-1], *args[-1])
        if good_arguments(codes, named_codes, args, kw):
            if asks:
                self.model._own((args, kw))
            return f(self, *args, **kw) if method else f(*args, **kw)
        for (_, check, may, what), x in zip(place, args):
            if check is not None and not (may and x is None):
                check(x, what)
        for k, x in kw.items():
            if k not in label or k == others:
                if others:                                              # the function looks at them itself
                    continue
                raise TypeError(_no_argument(f.__name__, k, [q for q in names if q != star]))
            check = table.get(k)
            if check is not None and not (x is None and k in free):
                check(x, label[k])
        if rest is not None:
            for i, x in enumerate(args[len(place):]):
                rest(x, f"{f.__name__}(): argument {len(place) + i + 1}")
        if asks:
            self.model._own((args, kw))
        try:
            return f(self, *args, **kw) if method else f(*args, **kw)
        except (TypeError, ValueError, IndexError, AttributeError):
            for (k, check, _, what), x in (*zip(place, args), *(((k, table.get(k), 0, label.get(k)), x) for k, x in kw.items())):
                if isinstance(check, several) and x is not None:
                    check.items(x, what)
            raise
    return call if method else functools.wraps(f)(lambda *args, **kw: call(None, *args, **kw))


def guard(where, table):
    """The same checks for the methods of another class, or for functions: `where` is the class or the names of the module."""
    for k, t in table.items():
        if isinstance(where, dict):
            where[k] = _checked(where[k], t, False)
        else:
            setattr(where, k, _checked(getattr(where, k), t))


def install(model, shape_class):
    """Put the checks around the methods of both classes."""
    for cls, table in ((model, MODEL), (shape_class, SHAPE)):
        for k, t in table.items():
            if k in vars(cls):
                setattr(cls, k, _checked(vars(cls)[k], t))
    for op, k in (("__add__", "fuse"), ("__sub__", "cut"), ("__and__", "common"), ("__or__", "fragment")):
        setattr(shape_class, op, getattr(shape_class, k))
