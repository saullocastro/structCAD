"""Check the docstrings of structCAD (levels 1 and 2 of the documentation) and run their examples.

Usage: ``python doc/check_docs.py``. The exit code is 1 if something is missing or an example fails. It needs only structCAD.

Every public class, method, property and function must have a numpydoc docstring with a one-line summary, all parameters
with their types, the returned values, the exceptions raised in its own code and, for the operations listed in THEORY,
Notes. Sections must be known and in the order of numpydoc, and cited references must exist. The API pages must list every member of
the classes of structcad.api once.
"""
import ast
import doctest
import importlib
import inspect
import os
import re
import sys
import textwrap

try:
    import structcad
except ImportError:
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
    import structcad

MODULES = ["api", "mesh", "elements", "io", "near", "step_in", "iges_in", "iges_out", "gltf", "view", "viewfile", "structural", "shellmodel", "tess", "drawing", "deformed", "freeform", "fit", "splines", "mesh_in", "render", "reshape", "assembly", "features", "paper", "pmi", "tolerance", "stations"]
SECTIONS = ["Parameters", "Attributes", "Returns", "Raises", "Warns", "See Also", "Notes", "References", "Examples"]
# operations that implement theory: they need Notes
THEORY = {"render.Scene", "assembly.Product", "assembly.Product.solve", "assembly.Product.motion", "assembly.Product.mass", "features.holes", "features.chamfers", "pmi.Pmi", "tolerance.fit",
          "api.Edge.point_at", "api.Edge.length", "api.Expr", "api.Model", "api.Model.approximate", "api.Model.approximate_surface", "api.Model.arc",
          "api.Model.arc3", "api.Model.bspline", "api.Model.circle", "api.Model.clearance", "api.Model.cone", "api.Model.coons",
          "api.Model.cylinder", "api.Model.ellipse", "api.Model.extrude", "api.Model.fill", "api.Model.fragment", "api.Model.from_triangles", "api.Model.fuse",
          "api.Model.gordon", "api.Model.helix", "api.Model.hyperbola", "api.Model.loft", "api.Model.nurbs_face", "api.Model.parabola",
          "api.Model.polyhedron", "api.Model.read_iges", "api.Model.read_step", "api.Model.read_stl", "api.Model.revolve", "api.Model.sphere", "api.Model.spline",
          "api.Model.surface_through", "api.Model.sweep", "api.Model.torus", "api.Model.wedge", "api.Model.wire", "api.Shape.bbox",
          "api.Shape.chamfer", "api.Shape.chamfer_corners", "api.Shape.check", "api.Shape.common", "api.Shape.contains", "api.Shape.cut",
          "api.Shape.crossings", "api.Shape.defeature", "api.Shape.degenerate_parameters", "api.Shape.dimension", "api.Shape.distance", "api.Shape.distances", "api.Shape.draft", "api.Shape.extend",
          "api.Shape.extrude_to", "api.Shape.fill_hole", "api.Shape.fillet", "api.Shape.fillet_corners", "api.Shape.fit", "api.Shape.free_form", "api.Shape.fragment", "api.Shape.fuse",
          "api.Shape.groove", "api.Shape.heal", "api.Shape.hole", "api.Shape.inertia", "api.Shape.interferes", "api.Shape.measure",
          "api.Shape.min_thickness", "api.Shape.mirror", "api.Shape.offset", "api.Shape.offset_wire", "api.Shape.rebuild", "api.Shape.rib",
          "api.Shape.rotate", "api.Shape.scale", "api.Shape.shell", "api.Shape.thicken", "api.Shape.thickness", "api.Shape.trim", "api.Shape.unify",
          "api.Shape.until", "api.Vertex.expr", "mesh.FEMesh", "mesh.FEMesh.jacobian", "mesh.FEMesh.morph", "mesh.FEMesh.vjp", "mesh.mesh_shape",
          "freeform.ControlPoints", "freeform.ControlPoints.matrix", "freeform.ControlField.rate", "fit.Fit.std", "fit.Fit.derivative", "elements.measure", "elements.quality", "io.write_step", "io.write_stl", "step_in.Step.read", "step_in.offset_surface",
          "iges_in.Iges.conic", "iges_in.Iges.matrix", "iges_in.gap", "iges_in.nearest", "iges_in.point", "iges_in.sew", "iges_out.write_iges",
          "tess.tessellate", "gltf.write_gltf", "gltf.write_obj", "gltf.write_vrml", "view.show", "view.show_mesh", "viewfile.exact_values", "viewfile.write_scene",
          "api.Shape.stations", "api.Shape.repeat", "api.Shape.orient", "stations.Stations", "api.Shape.section", "api.Shape.project", "drawing.Curve.gradient_at", "drawing.Drawing",
          "structural.section_properties", "structural.thin_walled_properties", "structural.midsurface", "structural.wall_thickness", "structural.stiffened_panel",
          "splines.SplineFace", "splines.SplineFace.trimmed_quadrature", "splines.Quadrature.derivative", "splines.edge_quadrature",
          "shellmodel.shell_model", "shellmodel.ShellMesh", "structural.rib_spar_grid", "structural.nodal_loads", "structural.material_directions", "structural.mass_properties"}


def public_objects():
    """Yield (name, object, owner): the public classes and functions of the modules, and the public members of the classes."""
    for short in MODULES:
        mod = importlib.import_module("structcad." + short)
        names = getattr(mod, "__all__", None) or [n for n, o in vars(mod).items() if not n.startswith("_") and callable(o) and getattr(o, "__module__", "") == mod.__name__]
        for n in names:
            o = getattr(mod, n)
            yield f"{short}.{n}", o, None
            if inspect.isclass(o):
                for k, q in vars(o).items():
                    if not k.startswith("_") and (callable(q) or isinstance(q, (property, staticmethod, classmethod))):
                        yield f"{short}.{n}.{k}", q, o


def sections(doc):
    """(summary, {section: lines}, order of the sections) of a docstring."""
    lines, out, name, order = inspect.cleandoc(doc).split("\n"), {None: []}, None, []
    i = 0
    while i < len(lines):
        if i + 1 < len(lines) and lines[i].strip() and re.fullmatch(r"-{3,}", lines[i + 1].strip()):
            name = lines[i].strip()
            order.append(name)
            out[name] = []
            i += 2
        else:
            out[name].append(lines[i])
            i += 1
    return out[None], out, order


def documented(lines):
    """{parameter: type} of a Parameters section."""
    r = {}
    for l in lines:
        if l and not l[0].isspace():
            names, _, kind = l.partition(" : ")
            for n in names.split(","):
                r[n.strip()] = kind.strip()
    return r


def signature(o):
    """Names of the parameters without self, with their stars; None if Python does not know them."""
    f = o.__init__ if inspect.isclass(o) else o
    if inspect.isclass(o) and "__init__" not in vars(o) and not any("__init__" in vars(b) for b in o.__mro__[1:-1] if b.__module__.startswith("structcad.")):
        return []
    try:
        p = list(inspect.signature(f).parameters.values())
    except (TypeError, ValueError):
        return None
    if p and p[0].name == "self":
        p = p[1:]
    return [{p_.VAR_POSITIONAL: "*", p_.VAR_KEYWORD: "**"}.get(p_.kind, "") + p_.name for p_ in p]


def body(o):
    """(returns a value, names of the exceptions raised) of the code of a function, without the functions defined in it."""
    f = o.fget if isinstance(o, property) else o
    try:
        tree = ast.parse(textwrap.dedent(inspect.getsource(f)))
    except (TypeError, OSError, SyntaxError):
        return None, set()
    if not isinstance(tree.body[0], ast.FunctionDef):
        return None, set()
    value, raised, todo = False, set(), list(tree.body[0].body)
    while todo:
        n = todo.pop()
        if isinstance(n, (ast.FunctionDef, ast.Lambda)):
            continue
        if isinstance(n, ast.Return) and n.value is not None:
            value = True
        if isinstance(n, ast.Raise) and isinstance(n.exc, ast.Call) and isinstance(n.exc.func, ast.Name):
            raised.add(n.exc.func.id)
        todo.extend(ast.iter_child_nodes(n))
    return value, raised


def check(name, o, owner=None):
    """List of the faults in the docstring of one object."""
    doc = o.__doc__
    if not doc or not doc.strip():
        return ["no docstring"]
    head, sec, order = sections(doc)
    bad = []
    text = [l for l in head if l.strip()]
    if text and re.fullmatch(r"\w+\(.*\)", text[0].strip()):                # signature line of functions of the kernel
        text = text[1:]
        rest = head[1:]
        while rest and not rest[0].strip():
            rest = rest[1:]
        head = rest
    if not text or not text[0].rstrip().endswith("."):
        bad.append("the summary is not one line that ends with a period")
    elif len(head) > 1 and head[1].strip():
        bad.append("no empty line after the summary")
    bad += [f"unknown section {s!r}" for s in order if s not in SECTIONS]
    known = [SECTIONS.index(s) for s in order if s in SECTIONS]
    if known != sorted(set(known)):
        bad.append("sections repeated or out of order")
    bad += [f"section {s} is empty" for s in order if not any(l.strip() for l in sec[s])]
    prop = isinstance(o, property)
    warning = inspect.isclass(o) and issubclass(o, Warning)
    pars = documented(sec.get("Parameters", []))
    if not prop and not warning:
        want = signature(o)
        if want is not None and list(pars) != want:
            bad.append(f"parameters {list(pars)}, but the signature has {want}")
        bad += [f"no type for the parameter {k!r}" for k, t in pars.items() if not t and not k.startswith("*")]
    if not inspect.isclass(o):
        value, raised = body(o)
        if value is None:
            value = True                                                    # lambda or kernel function
        if value != ("Returns" in sec):
            bad.append("Returns is missing" if value else "Returns, but nothing is returned")
        have = set(documented(sec.get("Raises", [])))
        bad += [f"{e} is raised but not documented" for e in sorted(raised - have)]
    if name in THEORY and "Notes" not in sec:
        bad.append("Notes are missing")
    cited = set(re.findall(r"\[(\d+)\]_", doc))
    listed = set(re.findall(r"^\.\. \[(\d+)\]", "\n".join(sec.get("References", [])), re.M))
    if cited != listed:
        bad.append(f"cited references {sorted(cited)}, listed {sorted(listed)}")
    return bad


def check_all():
    """(number of objects, list of faults) for the package."""
    n, bad, names = 0, [], set()
    for name, o, owner in public_objects():
        n += 1
        names.add(name)
        bad += [f"{name}: {b}" for b in check(name, o, owner)]
    bad += [f"{k}: listed in THEORY but does not exist" for k in sorted(THEORY - names)]
    for short in [""] + ["." + s for s in MODULES]:
        if not importlib.import_module("structcad" + short).__doc__:
            bad.append(f"structcad{short}: no docstring")
    return n, bad


def check_pages():
    """Members of Model, Shape, Face, Edge and Vertex that the API pages, which are grouped by topic, forget, repeat or invent."""
    folder, listed = os.path.join(os.path.dirname(os.path.abspath(__file__)), "source", "api"), []
    for f in sorted(os.listdir(folder)):
        with open(os.path.join(folder, f), encoding="utf-8") as t:
            listed += re.findall(r"^\.\. auto(?:method|attribute|property):: ((?:Model|Shape|Face|Edge|Vertex)\.\w+)", t.read(), re.M)
    want = {n[4:] for n, _, owner in public_objects() if n.startswith("api.") and n.count(".") == 2 and not n.startswith("api.Expr")}
    return [f"{n}: missing in doc/source/api" for n in sorted(want - set(listed))] + [f"{n}: in doc/source/api, but it does not exist" for n in sorted(set(listed) - want)] \
        + [f"{n}: more than once in doc/source/api" for n in sorted({n for n in listed if listed.count(n) > 1})]


class Numbers(doctest.OutputChecker):
    """Compares the numbers of an output as numbers, to 1e-12: the last digit and the sign of a zero depend on the system."""

    number = re.compile(r"(?<![\w.])[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?(?![\w.])")

    def check_output(self, want, got, optionflags):
        if super().check_output(want, got, optionflags):
            return True
        a, b = ([float(x) for x in self.number.findall(t)] for t in (want, got))
        text = [" ".join(self.number.sub("#", t).split()) for t in (want, got)]
        return len(a) == len(b) and all(abs(x - y) <= 1e-12 * max(1, abs(x)) for x, y in zip(a, b)) and super().check_output(text[0], text[1], optionflags)


def run_examples(verbose=False):
    """(number of examples, number of failures); every docstring starts with an empty namespace."""
    parser, runner = doctest.DocTestParser(), doctest.DocTestRunner(checker=Numbers(), verbose=verbose)
    docs = [(m, importlib.import_module("structcad." + m).__doc__) for m in MODULES] + [(name, o.__doc__) for name, o, _ in public_objects()]
    for name, doc in docs:
        t = parser.get_doctest(inspect.cleandoc(doc or ""), {}, name, None, 0)
        if t.examples:
            runner.run(t)
    r = runner.summarize(verbose=False)
    return r.attempted, r.failed


if __name__ == "__main__":
    n, bad = check_all()
    bad += check_pages()
    print("\n".join(bad))
    print(f"structcad {structcad.__version__}: {n} public objects, {len(bad)} faults")
    ran, failed = run_examples()
    print(f"{ran} examples, {failed} failed")
    sys.exit(bool(bad or failed))
