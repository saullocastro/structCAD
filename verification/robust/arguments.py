"""Wrong and unusual arguments for every public function: python arguments.py [words of the names] [--all]

`CASES` has one good call for every public method and function; a function without a case is reported. Every argument is then changed. What must come back:
- wrong type, size, sign, shape or name, nan, a shape of another model: ValueError, TypeError or KeyError with a message that is not one of Python itself;
- numpy scalars and arrays: the result of plain numbers; directions of twice the length: the same result, where the length has no meaning;
- an `Expr` in the place of a number: the same value and the derivative of a difference, or a refusal. A lost derivative is a fault;
- an unknown keyword: TypeError.
What is left is printed. `KNOWN` holds the answers that are right although they look wrong, each with its reason."""
import inspect
import math
import os
import re
import sys
import tempfile
import warnings

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
try:
    import structcad as sc
except ImportError:                                                 # the source folder, with the kernel built in place
    sys.path.insert(0, os.path.join(here, "..", "..", "python"))
    import structcad as sc
from structcad import mesh as mesh_module, shellmodel, structural  # noqa: E402
from structcad.api import Expr, Model, Shape  # noqa: E402

PYTHON = re.compile(r"object (is|has|cannot|does|of type)|not subscriptable|unsupported operand|incompatible (function|constructor)|unpack|out of (range|bounds)|positional argument|has no attribute|could not (convert|be broadcast)|"
                    r"must be real number|not iterable|invalid literal|operands could|Unable to cast|inhomogeneous|setting an array|only .*(size-1|length-1|0-dimensional)|ufunc|not callable|truth value|__\w+__|bad operand|std::|vector::|map::")


def blend_box(m):
    return m.box(30, 20, 10)


top = lambda e: e.midpoint[2] > 9.99                                      # noqa: E731
upper = lambda f: f.centroid[2] > 9.99                                    # noqa: E731
U = lambda m: m.polyline([(0, 0, 0), (30, 0, 0), (30, 20, 0)])            # noqa: E731
grid = [[(10*i, 10*j, float((i - 1)*(j - 1))) for j in range(4)] for i in range(4)]
tmp = tempfile.mkdtemp()


def HOLED(m):
    return SOLID(m) - m.cylinder(3, 10, origin=(10, 10, 0)).tag("bore")


def open_box(m):
    s = m.box(30, 20, 10).sheet(lambda f: f.centroid[2] < 9.99)
    for e in s.edges:
        if e.midpoint[2] > 9.99:
            e.tag("rim")
    return s


def files():
    m = sc.Model()
    b = m.box(3, 2, 1)
    for e in ("step", "igs", "stl", "obj", "glb"):
        b.export(f"{tmp}/a.{e}")
    return tmp


def asm(m):
    return sc.Assembly("a").add(HOLED(m), "base").add(m.box(9, 9, 5) - m.cylinder(3, 5, origin=(4, 4, 0)).tag("bore"), "top", (0, 0, 10))


def tet(m):
    return m.box(30, 20, 10).mesh(8.)


def one(f):
    return np.random.default_rng(0).random(f)


SOLID, SHEET, WIRE = (lambda m: m.box(30, 20, 10)), (lambda m: m.rect(30, 20)), U
TEE, ENDS = (lambda m: m.collect(m.box(30, 20, 4), m.box(30, 3, 12, origin=(0, 8, 4)))), (lambda m: m.collect(m.box(20, 10, 4), m.box(20, 10, 4, origin=(21, 0, 0))))
STEP = lambda m: m.cylinder(10, 20) + m.cylinder(14, 8, origin=(0, 0, -8))
# name: (object of the model, positional arguments, keywords); callables with the one argument m are made for each model
A = lambda *a, **k: (a, k)                                                # noqa: E731
L = lambda f: ("make", f)                                                 # noqa: E731
sheet = L(lambda m: m.rect(4, 3))
MODEL = dict(
    approximate=[A([(i, math.sin(i), 0.) for i in range(9)], tol=.01)], approximate_surface=[A(grid, tol=.5)], arc=[A(5., 0., 1.5, center=(1., 2., 3.), normal=(0., 0., 1.), xdir=(1., 0., 0.))],
    arc3=[A((5., 0., 0.), (3., 4., 0.), (0., 5., 0.))], at=[A(p=2.)], box=[A(3., 2., 1., origin=(1., 1., 1.)), A(3., 2., 1., center=(1., 1., 1.))], bspline=[A([(0, 0, 0), (1, 1, 0), (2, 1, 0), (3, 0, 0)], degree=3)],
    cells=[A([L(lambda m: m.box(4, 4, 4)), L(lambda m: m.box(2, 2, 2))], {"a": (0, 1), "b": (1, ())})], circle=[A(5., (1., 0., 0.), (0., 0., 1.), (1., 0., 0.)), A(diameter=5.)],
    clearance=[A([L(lambda m: m.box(1, 1, 1)), L(lambda m: m.box(1, 1, 1, origin=(3, 0, 0)))], 5.)], collect=[A(L(SOLID), L(SHEET))], cone=[A(5., 3., 8., (0., 0., 1.), (0., 0., 1.), (1., 0., 0.)), A(height=8., diameters=(5., 3.))],
    coons=[A(*[L(lambda m, a=a, b=b: m.line(a, b)) for a, b in (((0, 0, 0), (4, 0, 0)), ((4, 0, 0), (4, 3, 1)), ((4, 3, 1), (0, 3, 0)), ((0, 3, 0), (0, 0, 0)))])],
    cylinder=[A(5., 8., (0., 0., 1.), (0., 0., 1.), (1., 0., 0.)), A(diameter=5., height=3., center=(0., 0., 1.))], disk=[A(5., (1., 0., 0.), (0., 0., 1.), (1., 0., 0.)), A(diameter=5.)],
    ellipse=[A(5., 3., (1., 0., 0.), (0., 0., 1.), (1., 0., 0.))], ellipse_arc=[A(5., 3., 0., 1.5, (1., 0., 0.), (0., 0., 1.), (1., 0., 0.), polar=False)], extrude=[A(L(SHEET), (0., 0., 5.))],
    face=[A(L(lambda m: m.circle(5)), L(lambda m: m.circle(2)))], fill=[A(L(lambda m: m.polyline([(0, 0, 0), (4, 0, 1), (4, 4, 0), (0, 4, 1)], closed=True)), points=[(2., 2., .7)])], fragment=[A(L(SOLID), L(lambda m: m.box(5, 5, 20)))],
    from_triangles=[A([(0., 0., 0.), (1., 0., 0.), (0., 1., 0.), (0., 0., 1.)], [(0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2)], tol=1e-4, angle=.7)], fuse=[A(L(SOLID), L(lambda m: m.box(5, 5, 20)))],
    gordon=[A([L(lambda m, y=y: m.spline([(0, y, 0), (2, y, 1), (4, y, 0)])) for y in (0, 3)], [L(lambda m, x=x: m.line((x, 0, 0), (x, 3, 0))) for x in (0, 4)])],
    helix=[A(5., 2., turns=3., origin=(0., 0., 1.), axis=(0., 0., 1.), xdir=(1., 0., 0.)), A(radius=5., pitch=2., height=5., end_radius=3.)], hyperbola=[A(3., 2., -1., 1., (1., 0., 0.), (1., 0., 0.), (0., 0., 1.))],
    line=[A((0., 0., 0.), (3., 4., 0.))], loft=[A([L(lambda m: m.rect(4, 3)), L(lambda m: m.rect(2, 2, origin=(0, 0, 5)))], ruled=True)], nurbs_face=[A([[(0., 0., 0.), (0., 4., 0.)], [(4., 0., 0.), (4., 4., 1.)]], degree=1)],
    parabola=[A(2., -3., 3., (1., 0., 0.), (1., 0., 0.), (0., 0., 1.))], param=[A("new", 5.)], point=[A((1., 2., 3.))], polygon=[A([(0., 0., 0.), (4., 0., 0.), (0., 3., 0.)])],
    polyhedron=[A([(0., 0., 0.), (1., 0., 0.), (0., 1., 0.), (0., 0., 1.)], [(0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2)])], polyline=[A([(0., 0., 0.), (4., 0., 0.), (0., 3., 0.)], closed=False)],
    read_step=[A(L(lambda m: files() + "/a.step"), "mm")], read_iges=[A(L(lambda m: files() + "/a.igs"), "mm")], read_stl=[A(L(lambda m: files() + "/a.stl"))], read_obj=[A(L(lambda m: files() + "/a.obj"))], read_gltf=[A(L(lambda m: files() + "/a.glb"), "mm", "y")],
    rect=[A(4., 3., (1., 0., 0.), (0., 0., 1.), (1., 0., 0.)), A(4., 3., center=(1., 0., 0.))], revolve=[A(L(lambda m: m.rect(4, 3, origin=(2, 0, 0))), 1.5, (0., 1., 0.), (0., 0., 0.))], sphere=[A(5., (1., 0., 0.)), A(diameter=5.)],
    slot=[A(9., 3., (1., 0., 0.), (0., 0., 1.), (1., 0., 0.))], involute_spline=[A("W30x2x14", (1., 0., 0.), (0., 0., 1.), (1., 0., 0.)), A(teeth=8, module=2., diameter=19., internal=True, allowance=.05)], spline=[A([(0., 0., 0.), (2., 1., 0.), (4., 0., 0.)], closed=False, tangents=((1., 1., 0.), (1., -1., 0.)))], surface_through=[A(grid, 3)],
    sweep=[A(L(lambda m: m.disk(1)), L(lambda m: m.line((0, 0, 0), (0, 0, 9))), frame="minimal", twist=.5, scale=1.2), A(L(lambda m: m.disk(1)), L(lambda m: m.polyline([(0, 0, 0), (0, 0, 9), (9, 0, 9)])), corners="round", bend=2.)],
    torus=[A(5., 2., (1., 0., 0.), (0., 0., 1.), (1., 0., 0.))], wedge=[A(4., 3., 2., (1., 2., .5, 1.5), (0., 0., 1.))], wire=[A(L(lambda m: m.line((0, 0, 0), (1, 0, 0))), L(lambda m: m.line((1, 0, 0), (1, 1, 0))))])
SHAPE = dict(
    chamfer=[A(1., top), A(1., "zmax", length2=2., on="zmax"), A(1., "zmax", angle=.6, on="zmax", min_angle=.3)], common=[A(L(lambda m: m.box(5, 5, 20)))], contains=[A((1., 1., 1.))], control_points=[A((3, 3, 3), degree=2, origin=(0., 0., 0.), size=(30., 20., 10.))],
    cut=[A(L(lambda m: m.box(5, 5, 20)))], check=[A(1e-7)], dimension=[A(12., "zmax", "zmin")], distance=[A(L(lambda m: m.box(5, 5, 5, origin=(40, 0, 0))))], distances=[A([(1., 1., 20.), (2., 2., 30.)], signed=True, gradient=True)],
    draft=[A(.1, "xmax", ((0., 0., 0.), (0., 0., 1.)), (0., 0., 1.))], export=[A(L(lambda m: tmp + "/b.step"))], faces_with=[A("zmax")], fillet=[A(1., top), A((1., 2.), top, between=((0., 0., 10.), (30., 0., 10.))), A({"zmax": 1.}), A(1., "zmax", min_angle=.3, chain_angle=1e-3)],
    fragment=[A(L(lambda m: m.box(5, 5, 20)))], fuse=[A(L(lambda m: m.box(5, 5, 20)))], heal=[A(1e-6, small=1e-4)], hole=[A(3., (10., 10., 10.), (0., 0., -1.), 5., tip=2.), A(diameter=3., origin=(10., 10., 10.), counterbore=(6., 2.)), A(3., (10., 10., 10.), countersink=(5., 1.5))],
    interferes=[A(L(lambda m: m.box(5, 5, 20)), touching=False)], measure=[A(2)], mesh=[A(8., order=2, element="tet", growth=1.4, inner=1.2, min_size=1., angle=.5), A(6., element="hex")],
    mirror=[A((0., 0., 1.), (0., 0., 1.))], offset=[A(1., "sharp"), A({"zmax": 1., None: .5})], project=[A((0., 0., 1.), (0., 1., 0.), origin=(0., 0., 0.))], rebuild=[A(p=2.)], rotate=[A(.5, (0., 0., 1.), (1., 0., 0.))], scale=[A(2., (1., 0., 0.)), A((1., 2., 3.))],
    section=[A(((0., 0., 5.), (0., 0., 1.)))], sheet=[A("zmax")], shell=[A(1., "zmax", outward=False)], tag=[A("new"), A("new", upper)], tessellate=[A(.1, .3)], thickness=[A([(5., 5., 0.)], "ray")], min_thickness=[A(L(tet), "ray", -.5)],
    translate=[A(1., 2., 3.), A((1., 2., 3.))], unify=[], show=[A(units='mm')], deformed=[A(L(lambda m: (lambda M: M.field(np.zeros(M.nodes.shape)))(tet(m))), 1.)], crossings=[], degenerate_parameters=[],
    **{"TEE.fillet_weld": [A(lambda e: abs(e.tangent[0]) > .9, 2.), A(None, throat=1.5, length=6., pitch=10., at=(14., 8., 4.))],
       "ENDS.butt_weld": [A(lambda e: e.midpoint == (20, 5, 4), "V", angle=1., gap=1.5, root=1.), A(lambda e: e.midpoint == (20, 5, 4), "HV", towards=(1., 0., 0.))],
       "SHEET.weld_line": [A(lambda e: abs(e.tangent[0]) > .9, 3.), A(lambda e: abs(e.tangent[0]) > .9, throat=3., length=5., pitch=9., at=(14., 0., 0.))],
       "STEP.undercut": [A(lambda e: e.concave, "E", "0.4x0.2")], "STEP.center_hole": [A("B2.5", (0., 0., 20.), (0., 0., -1.))],
       "STEP.oring_groove": [A(lambda f: f.type == "cylinder" and f.centroid[2] > 0, "AS568-207", (10., 0., 10.), clearance=.1), A(lambda f: f.type == "plane" and f.centroid[2] > 19, "AS568-010", (0., 0., 20.), pressure="outside", medium="gas")]},
    **{"ROD.thread": [A("side", "M10", 9., (0., 0., 0.), chamfer=.5), A("side", length=9., start=(0., 0., 0.), pitch=1.5, profile=(.8, 1., .3), left=True, runout=1., real=True)], "ROD.keyway": [A("side", 9., (0., 0., 10.), width=3., depth=2., direction=(1., 0., 0.))],
       "ROD.ring_groove": [A("side", (0., 0., 10.), "DIN 471"), A("side", (0., 0., 10.), width=2., depth=1.)], "SOLID.bolt_circle": [A(3, 6., 3., (15., 10., 10.), (0., 0., -1.), .2, depth=5.), A(3, 6., "M3", (15., 10., 10.))],
       "SHEET.flange": [A(None, 9., 2., 1.2, measure="flat", gap=.5), A(lambda e: e.midpoint[0] > 29, 9., 2., inside=True, trim=(2., 3.), relief=(1., 2.))], "SHEET.joggle": [A((0., 0., 2.), 8., 2., (10., 0., 0.), (1., 0., 0.))], "SHEET.unfold": [A(.4, 1.)],
       "HOLED.defeature": [A("bore"), A(size=11.)], "SHEET.extrude_to": [A("zmin", (0., 0., 1.), L(lambda m: m.box(50, 50, 5, origin=(-5, -5, 20))))], "LEG.until": [A(L(lambda m: m.box(50, 50, 5, origin=(-5, -5, 20))), through=False)],
       "PLAIN.fit": [A([(0., 0., 1.2), (.5, .5, 1.2), (.2, .7, 1.2)], ["p"], max_iterations=5)], "OPEN.fill_hole": [A("rim", 0)], "SHEET.outline": [A()],
       "SOLID.free_form": [A(L(lambda m: SOLID(m).control_points((2, 2, 2), origin=(0, 0, 0), size=(30, 20, 10))), L(lambda m: {(0, 0, 0): (0., 0., -1.)}))], "SHEET.thicken": [A(2., "mid")], "SHEET.extrude": [A((0., 0., 5.))], "SHEET.revolve": [A(1.5, (0., 1., 0.), (0., 0., 0.))], "WIRE.offset_wire": [A(2., "round", (0., 0., 1.))], "WIRE.fillet_corners": [A(2.)], "WIRE.chamfer_corners": [A(2., length2=3.)],
       "WIRE.trim": [A(2., 3.)], "WIRE.extend": [A(2., 3., natural=False)], "SOLID.groove": [A(L(lambda m: m.line((-1, 10, 10), (31, 10, 10))), 4., (0., 0., -3.))],
       "CORNER.rib": [A(L(lambda m: m.line((2, 10, 15), (15, 10, 2))), 2., (-1., 0., -1.))]})
MESH = dict(cells_of=[], nodes_of=[], deformed=[A(L(lambda m: .01*one(tet(m).nodes.shape)), scale=2.)], export=[A(L(lambda m: tmp + "/c.inp"))], field=[A(L(lambda m: one(len(tet(m).nodes))))], imperfection=[A(L(lambda m: one(tet(m).nodes.shape)), .5)], jacobian=[A(p=1.)], measure=[A(L(lambda m: tet(m).nodes))],
            morph=[A(p=1.)], reorder=[A(L(lambda m: one(len(tet(m).nodes))))], quality=[A(L(lambda m: tet(m).nodes))], sensitivity=[A("p")], show=[], vjp=[A(L(lambda m: one(tet(m).nodes.shape)))])
ASSEMBLY = dict(add=[A(L(SOLID), "new", (1., 2., 3.), .5, (0., 0., 1.))], align=[A(("base", "xmin"), ("top", "xmin"), 1.)], angle=[A(("base", "xmin"), ("top", "xmin"), .5)], bill=[], clearance=[A(3.)], coaxial=[A(('base', 'bore'), ('top', 'bore'))], contacts=[], distance=[A(("base", "xmin"), ("top", "xmin"), 3.)], exploded=[A(2.)],
                export=[A(L(lambda m: tmp + "/d.step"))], fix=[A("base")], interference=[], mass=[], motion=[A('top')], mate=[A(("base", "zmax"), ("top", "zmin"), 1.)], placed=[], placed_shapes=[], project=[A((0., 0., 1.), (0., 1., 0.))], rebuild=[A(p=2.)], show=[], solve=[])
PLATE = L(lambda m: m.box(40, 30, 2))
FUNCTIONS = {structural: dict(mass_properties=[A(L(SOLID), 2.)], material_directions=[A(L(lambda m: m.rect(4, 3).mesh(1., element="quad")), (1., 0., 0.), .1)], mesh_sets=[A(L(tet))], midsurface=[A(PLATE, 3.)], nodal_loads=[A(L(tet), "zmax", force=(0., 0., 1.)), A(L(tet), "zmax", pressure=2.)],
                              rib_spar_grid=[A(L(lambda m: m.box(100, 300, 12, origin=(0, 0, -6))), ribs=[((0., 100., 0.), (0., 1., 0.))], spars=[((30., 0., 0.), (1., 0., 0.))])], section_properties=[A(sheet, nu=.3)], stiffened_panel=[A(L(lambda m: m), 100., 60., 2., 3, "blade", h=10., tw=2.)], thin_walled_properties=[A([(0., 0.), (10., 0.), (10., 20.)], [(0, 1, .5), (1, 2, .5)])], wall_thickness=[A(L(lambda m: structural.midsurface(m.box(40, 30, 2)).mesh(9.)))]),
             shellmodel: dict(shell_model=[A(PLATE, 3., "offset")]), mesh_module: dict(swept_parts=[A(L(SOLID))])}
_same = "tags, names and tests of files change nothing that is compared"
KNOWN = {**{k: _same for k in (("Assembly.add", "name", "unknown"), ("Shape.tag", "name", "unknown"), ("Shape.tag#1", "name", "unknown"), ("Model.param", "name", "unknown"))},
         **{(f, "height", "negative"): "the other way along the axis" for f in ("Model.cone", "Model.cone#1", "Model.cylinder", "Model.cylinder#1", "Model.helix#1")},
         **{("Model.helix" + i, "pitch", w): "left-handed, or a circle" for i in ("", "#1") for w in ("negative", "zero")},
         **{("Model.cone", r, "zero"): "a tip" for r in ("r1", "r2")},
         **{(f, a, "zero"): "nothing is moved or loaded, or no limit" for f, a in (("FEMesh.deformed", "scale"), ("FEMesh.imperfection", "amplitude"), ("nodal_loads#1", "pressure"), ("Shape.heal", "small"), ("Shape.mesh", "min_size"),
                                                                                ("Assembly.clearance", "minimum"), ("Model.clearance", "minimum"), ("shell_model", "gap"))},
         **{(f, a, "negative"): "against the direction" for f, a in (("FEMesh.deformed", "scale"), ("FEMesh.imperfection", "amplitude"), ("nodal_loads#1", "pressure"))},
         **{("Model.involute_spline#1", "teeth", t): "a number of teeth is a whole number" for t in ("float32", "float64")},
         **{(f, a, "zero"): "no clearance, no gap or no root face" for f, a in (("Model.involute_spline#1", "allowance"), ("Shape.butt_weld", "gap"), ("Shape.butt_weld", "root"))},
         ("Shape.center_hole", "origin", "Expr"): "off the face there is no such hole: a warning says that the topology is accidental, as for the countersink of a hole",
         **{("Shape.bolt_circle" + i, "count", t): "a number of holes is a whole number" for i in ("", "#1") for t in ("float32", "float64")}, ("Shape.bolt_circle#1", "size", "a number"): "the diameter instead of the name",
         ("Shape.flange#1", "trim", "a number"): "the same at both ends", ("Shape.flange", "angle", "float32"): "1.2 has other digits as float32", ("Shape.thread#1", "runout", "zero"): "the groove ends at once", ("Shape.unfold", "neutral", "zero"): "a flat sheet has no bends",
         ("Model.sweep", "section", "a number"): "the radius of a bar", **{(f, a, "a number"): "documented: a length along z, or one value for all" for f, a in (("Model.extrude", "vector"), ("Shape.extrude", "vector"), ("Model.wedge", "top"), ("Shape.offset#1", "distance"), ("Shape.scale#1", "factor"),
                                                                                                 ("Shape.translate#1", "x"), ("Shape.min_thickness", "mesh"))},
         **{(f, "X", "None"): "the nodes of the mesh" for f in ("FEMesh.measure", "FEMesh.quality")},
         **{("Shape.faces_with", "tag", w): "documented: an empty list" for w in ("unknown", "empty")},
         **{(f, a, "Expr"): "followed: the result has derivatives of its own, see the tests of these functions" for f, names in (
             ("Assembly.add", "angle at axis"), ("Assembly.align", "offset"), ("Assembly.angle", "value"), ("Assembly.distance", "value"), ("Assembly.mate", "gap"), ("Assembly.project", "direction up"), ("Shape.project", "direction up origin"),
             ("Shape.control_points", "origin size"), ("mass_properties", "density"), ("nodal_loads", "force"), ("nodal_loads#1", "pressure"), ("stiffened_panel", "length width skin h tw")) for a in names.split()},
         **{(f, a, "list"): "documented: one value for each mode, body or place" for f, a in (("FEMesh.imperfection", "amplitude"), ("mass_properties", "density"), ("stiffened_panel", "stiffeners"))},
         **{(f, "p", w): "a parameter that this part does not use, or that may be zero" for f in ("Assembly.rebuild", "FEMesh.jacobian", "FEMesh.morph", "Model.at", "Shape.rebuild") for w in ("negative", "zero")},
         **{("Shape.deformed", "scale", w): "the field is zero" for w in ("zero", "negative")}, ("Shape.deformed", "field", "other model"): "checked by the positions of the nodes", ("Shape.free_form", "moves", "None"): "nothing moves", **{("Shape.free_form", a, "other model"): "plain numbers" for a in ("control", "moves")},
         **{("Shape.show", "units", w): "any text beside the numbers" for w in ("a number", "empty", "unknown")}, ("Shape.fit", "target", "one"): "one point is enough for one parameter",
         **{("rib_spar_grid", a, "empty"): "the default" for a in ("ribs", "spars")}, ("thin_walled_properties", "points", "Expr"): "the same values, with derivatives beside them", ("thin_walled_properties", "points", "too short"): "they have two coordinates",
         ("thin_walled_properties", "walls", "one"): "a section of one wall",
         ("Shape.contains", "point", "Expr"): "an answer yes or no", ("Shape.min_thickness", "mesh", "other model"): "the numbers of a mesh are enough", ("section_properties", "shape", "other model"): "any shape",
         ("Model.sweep", "scale", "float32"): "1.2 has other digits as float32", ("material_directions", "angle", "float32"): "0.1 has other digits as float32", ("Model.nurbs_face", "degree", "0-d array"): "1 as an array is a list without length",
         ("Model.fill", "points", "empty"): "the default", ("Model.from_triangles", "triangles", "one"): "an open sheet", ("Shape.distances", "points", "one"): "one point is a list", ("Model.spline", "tangents", "None inside"): "documented: free at this end",
         ("Shape.hole#2", "origin", "Expr"): "the cone starts at the face only for this value; a DegenerateTopologyWarning says so"}


def make(x, m):
    if isinstance(x, tuple) and len(x) == 2 and x[0] == "make":
        return x[1](m)
    if isinstance(x, (list, tuple)):
        return type(x)(make(q, m) for q in x)
    if isinstance(x, dict):
        return {k: make(v, m) for k, v in x.items()}
    return x


def value(r):
    """Numbers that describe a result, and derivatives if it is a shape."""
    if isinstance(r, Shape):
        d = r.dim
        v, dv = r._props(d)
        return v.ravel(), dv
    if isinstance(r, sc.mesh.FEMesh):
        return np.concatenate([[len(r.nodes)], np.sort(r.nodes.ravel())]), None
    if hasattr(r, "value") and hasattr(r, "gradient"):
        g = r.gradient
        return np.atleast_1d(np.asarray(r.value, float)), None if g is None else np.atleast_2d(g)
    if isinstance(r, (float, int, np.ndarray)):
        return np.atleast_1d(np.asarray(r, float)).ravel(), None
    if isinstance(r, dict):
        q = [v for v in r.values() if isinstance(v, (int, float, np.ndarray)) and np.asarray(v).dtype != object]
        return np.concatenate([np.ravel(np.asarray(v, float)) for v in q]) if q else np.zeros(0), None
    if isinstance(r, sc.Assembly):
        if r.constraints:
            r.solve()
        return np.concatenate([value(s)[0] for s in r.placed_shapes()]) if r.parts else np.zeros(0), None
    return np.array([len(repr(r))]) if r is not None else np.zeros(0), None


def number(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def vector(x):
    return isinstance(x, tuple) and len(x) in (2, 3, 4) and all(number(q) for q in x)


def points(x):
    return isinstance(x, list) and len(x) > 1 and all(vector(q) for q in x)


DIRECTION = ("axis", "normal", "xdir", "direction", "up", "along")
WHOLE = ("continuity", "max_iterations", "degree", "order", "dim", "stiffeners")                          # 3.0 is refused, with a message
FREE = ("start", "end", "angle", "twist", "offset", "gap", "value", "nu", "x", "y", "z", "facing", "distance", "tol", "deflection")            # may be negative


def changes(name, x):
    """(what, new value, expectation): bad, same."""
    if number(x):
        out = [("text", "abc", "bad"), ("nan", math.nan, "bad"), ("inf", math.inf, "bad"), ("list", [x], "bad"), ("complex", 1j, "bad"), ("float64", np.float64(x), "same"), ("0-d array", np.array(x), "same"), ("Expr", "Expr", "same")]
        if name in WHOLE:
            out = [q for q in out if q[0] not in ("float64", "Expr")] + [("half", x + .5, "bad")]
            return out + [("int64", np.int64(x), "same"), ("negative", -1 - x, "bad")]
        out += [("float32", np.float32(x), "same")] if np.float32(x) == x else []
        return out + ([] if name in FREE else [("negative", -x, "bad"), ("zero", 0.*x, "bad")]) + [("int64", np.int64(x), "same")] * (x == int(x))
    if vector(x):
        out = [("text", "abc", "bad"), ("too short", x[:-1], "bad"), ("too long", (*x, 1.), "bad"), ("nan", (math.nan, *x[1:]), "bad"), ("text inside", ("a", *x[1:]), "bad"), ("a number", 5., "bad"), ("array", np.array(x), "same"), ("list", list(x), "same"), ("Expr", "Expr", "same")]
        return out + ([("zero", tuple(0.*q for q in x), "bad"), ("twice", tuple(2*q for q in x), "same")] if name in DIRECTION else [])
    if points(x):
        return [("text", "abc", "bad"), ("one", x[:1], "bad"), ("too short", [q[:2] for q in x], "bad"), ("nan", [(math.nan, *x[0][1:]), *x[1:]], "bad"), ("empty", [], "bad"), ("array", np.array(x), "same"), ("Expr", "Expr", "same")]
    if callable(x):
        return [("selects none", lambda e: False, "bad"), ("missing tag", "nosuch", "bad"), ("a number", 7, "bad"), ("empty", [], "bad"), ("wrong rule", lambda e: e.nosuch, "any")]
    if isinstance(x, str):
        return [("unknown", "nosuch", "bad"), ("a number", 7, "bad"), ("empty", "", "bad")]
    if isinstance(x, tuple) and x and x[0] == "make" or isinstance(x, Shape):
        return [("None", None, "bad"), ("a number", 7, "bad"), ("text", "abc", "bad"), ("other model", "other", "bad"), ("list of numbers", [1, 2], "bad")]
    if isinstance(x, bool):
        return [("text", "no", "bad")]
    if isinstance(x, (list, tuple)):
        return [("empty", type(x)(), "bad"), ("a number", 7, "bad"), ("None inside", type(x)([*x[:-1], None]), "bad")]
    return [("a number", 7, "bad")] if isinstance(x, dict) else []


def express(x, p):
    """The same numbers as expressions of p = 1."""
    return tuple(express(q, p) for q in x) if isinstance(x, tuple) else [express(q, p) for q in x] if isinstance(x, list) else x*p if number(x) else x


def base(kind, m):
    return m if kind == "MODEL" else TEE(m) if kind == "TEE" else ENDS(m) if kind == "ENDS" else STEP(m) if kind == "STEP" else HOLED(m) if kind == "HOLED" else m.cylinder(5, 20) if kind == "ROD" else m.box(1, 1, m["p"]) if kind == "PLAIN" else open_box(m) if kind == "OPEN" else SHEET(m).extrude((0, 0, 30)) if kind == "LEG" else WIRE(m) if kind == "WIRE" else SHEET(m) if kind == "SHEET" else m.box(30, 20, 2) + m.box(2, 20, 30) if kind == "CORNER" else tet(m) if kind == "MESH" else asm(m) if kind == "ASSEMBLY" else SOLID(m)


def targets():
    for kind, cls, cases in (("MODEL", Model, MODEL), ("SHAPE", Shape, SHAPE), ("MESH", sc.mesh.FEMesh, MESH), ("ASSEMBLY", sc.Assembly, ASSEMBLY)):
        known = {k.split(".")[-1] for k in cases}
        for n, f in inspect.getmembers(cls, inspect.isfunction):
            if n[0] != "_" and n not in known:
                print("no case for", cls.__name__, n)
        for k, calls in cases.items():
            if not calls and [q for q in inspect.signature(getattr(cls, k.split(".")[-1])).parameters.values() if q.name not in ("self", "kw")]:
                print("no call for", cls.__name__, k.split(".")[-1])
            kk, n = (kind, k) if "." not in k else k.split(".")
            for i, (a, kw) in enumerate(calls):
                yield f"{cls.__name__}.{n}" + (f"#{i}" if i else ""), inspect.signature(getattr(cls, n)), True, lambda m, a, kw, n=n, kk=kk: getattr(base(kk, m), n)(*a, **kw), a, kw
    for mod, cases in FUNCTIONS.items():
        for n, f in inspect.getmembers(mod, inspect.isfunction):
            if n[0] != "_" and f.__module__ == mod.__name__ and n not in cases and mod is not mesh_module:
                print("no case for", mod.__name__, n)
        for n, calls in cases.items():
            for i, (a, kw) in enumerate(calls):
                yield n + (f"#{i}" if i else ""), inspect.signature(getattr(mod, n)), False, lambda m, a, kw, f=getattr(mod, n): f(*a, **kw), a, kw


def run(call, a, kw, p=1.):
    m = sc.Model(p=p)
    return call(m, make(list(a), m), make(kw, m))


def judge(label, sig, method, call, a, kw):
    """Yields (label, argument, change, what came back)."""
    try:
        good, _ = value(run(call, a, kw))
    except Exception as e:
        yield label, "", "good call", f"{type(e).__name__}: {str(e)[:300]}"
        return
    names = [q for q in sig.parameters if q != "self"]
    slots = [(names[min(i, len(names) - 1)], i, x) for i, x in enumerate(a)] + [(k, k, x) for k, x in kw.items()]
    sets = [(n, w, v, e, s) for n, s, x in slots for w, v, e in changes(n, x)] + [("", "unknown keyword", 1, "bad", "colour_of_it")]
    for name, what, new, expect, slot in sets:
        x = a[slot] if isinstance(slot, int) else kw.get(slot)

        def attempt(p=1., bare=False):
            m = sc.Model(p=p)
            aa, kk = make(list(a), m), make(kw, m)
            q = new
            if isinstance(q, str) and q == "Expr":
                q = express(x, p if bare else m["p"])
            elif isinstance(q, str) and q == "other":
                q = make(x, sc.Model())
                if isinstance(q, (str, float, np.ndarray)) or isinstance(q, Model):
                    return "skip"
            else:
                q = make(q, m)
            if isinstance(slot, int):
                aa[slot] = q
            else:
                kk[slot] = q
            return call(m, aa, kk)
        try:
            r = attempt()
        except (ValueError, TypeError, KeyError, FileNotFoundError) as e:
            if expect == "same" and what != "Expr":
                yield label, name, what, f"REFUSED {type(e).__name__}: {str(e)[:200]}"
            elif PYTHON.search(str(e)) and what != "unknown keyword":
                yield label, name, what, f"UNCLEAR {type(e).__name__}: {str(e)[:200]}"
            continue
        except Exception as e:
            if expect != "any":
                yield label, name, what, f"WRONG KIND {type(e).__name__}: {str(e)[:200]}"
            continue
        if isinstance(r, str) and r == "skip" or expect == "any":
            continue
        try:
            v, dv = value(r)
        except Exception as e:
            yield label, name, what, f"BROKEN RESULT {type(e).__name__}: {str(e)[:160]}"
            continue
        if expect == "bad":
            same = v.shape == good.shape and np.allclose(v, good, 1e-12, 1e-12)
            yield label, name, what, "IGNORED" if same else "ACCEPTED " + np.array2string(v[:3], precision=4)
            continue
        if v.shape != good.shape or not np.allclose(v, good, 1e-9, 1e-9*max(1, np.abs(good).max(initial=0))):
            yield label, name, what, f"DIFFERENT {v[:4]} instead of {good[:4]}"
        elif what == "Expr" and dv is None:
            yield label, name, what, "BY VALUE"
        elif what == "Expr":
            h = 1e-5
            try:
                fd = (value(attempt(1 + h, True))[0] - value(attempt(1 - h, True))[0])/(2*h)
            except Exception as e:
                yield label, name, what, f"no difference: {type(e).__name__}: {str(e)[:100]}"
                continue
            d = np.asarray(dv).reshape(len(v), -1)[:, 0]
            if not np.allclose(d, fd, 1e-5, 1e-5*max(1e-3, np.abs(good).max(initial=0))):
                yield label, name, what, f"DERIVATIVE {d[:4]} instead of {fd[:4]}"


if __name__ == "__main__":
    words = [x for x in sys.argv[1:] if x[0] != "-"]
    part = next((x[2:].split("/") for x in sys.argv[1:] if x.startswith("--") and "/" in x), None)
    n = bad = 0
    warnings.simplefilter("ignore")
    for i, t in enumerate(targets()):
        if words and not any(w in t[0] for w in words) or part and i % int(part[1]) != int(part[0]) - 1:
            continue
        n += 1
        for q in judge(*t):
            if (q[0], q[1], q[2]) in KNOWN or q[2] == "other model" and q[3] == "IGNORED" and not q[0].startswith(("Model.", "Shape.")) and not PYTHON.search(q[3]):
                continue
            bad += 1
            print(" | ".join(q), flush=True)
    print(n, "calls,", bad, "answers to look at")
    sys.exit(bad > 0)
