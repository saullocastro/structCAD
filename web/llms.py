"""Write llms-full.txt: the whole public API of structCAD as plain text for language models, from the docstrings.

    python web/llms.py            # writes web/llms-full.txt
    python web/llms.py --check    # exit code 1 if the file is not up to date

It holds the signatures with the summary, parameters, results, errors and examples; theory (Notes, References) is left to the documentation.
The short guide llms.txt is written by hand; tests/test_web.py runs all of its examples."""
import importlib
import inspect
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc"))
import check_docs  # noqa: E402  (finds structcad, installed or in this repository)

# what scripts of models need, in the order of use; readers of files and other internals stay out
MODULES = [("api", "Parameters, geometry and operations; all names are also in `structcad` itself"), ("mesh", "Finite element meshes and their derivatives"), ("elements", "Quality and measures of elements"), ("near", "Results of distance, clearance and checks"),
           ("io", "Assemblies and files"), ("view", "Views"), ("viewfile", "Files for the web viewer"), ("structural", "Sections, mid-surfaces, panels, loads and masses"), ("assembly", "Constraints, mass, parts lists and interference; `Assembly` has the methods of `Product`"), ("drawing", "Hidden lines and drawings"),
           ("features", "Holes and chamfers found on a shape"), ("tolerance", "Fits and general tolerances"), ("pmi", "Dimensions and tolerances on faces, for STEP files"), ("tess", "Triangles for display"),
           ("fit", "Parameters from measured points"), ("freeform", "Free-form deformation"), ("deformed", "Deformed shapes"), ("splines", "Spline patches and quadrature")]
SECTIONS = ("Parameters", "Returns", "Raises", "Examples")


def shorten(doc):
    """Summary, sections of SECTIONS and nothing else. Parameters keep one line each if they are short."""
    head, sec, _ = check_docs.sections(doc)
    while head and re.fullmatch(r"\w+\(.*\)|\s*", head[0].strip()):          # signature of a function of the kernel
        head = head[1:]
    out = ["\n".join(head).strip()]
    for s in SECTIONS:
        if s in sec:
            l = [q for q in sec[s] if q.strip()]
            out.append(f"{s}:\n" + "\n".join("  " + q for q in l))
    return "\n".join(out)


def signature(o):
    f = o.__init__ if inspect.isclass(o) else o
    try:
        p = [q for q in inspect.signature(f).parameters.values() if q.name != "self"]
    except (TypeError, ValueError):
        return "(...)"
    return "(" + ", ".join(str(q.replace(annotation=inspect.Parameter.empty)) for q in p) + ")"


def full():
    names = {}
    for name, o, owner in check_docs.public_objects():
        names.setdefault(name.split(".")[0], []).append((name, o, owner))
    out = ["# structCAD: complete API", "", "Generated from the docstrings by web/llms.py. Read llms.txt first: it has the conventions and complete examples.", ""]
    for m, title in MODULES:
        out += [f"## structcad.{m}: {title}", ""]
        for name, o, owner in names[m]:
            short = name.split(".", 1)[1]
            if owner is not None:
                own = o.__func__ if isinstance(o, (staticmethod, classmethod)) else o
                out.append(f"### {short}" + ("" if isinstance(o, property) else signature(own)) + (" [attribute]" if isinstance(o, property) else ""))
                out.append(shorten(own.__doc__))
            else:
                out.append(f"### {short}{signature(o)}" + (" [class]" if inspect.isclass(o) else ""))
                out.append(shorten(o.__doc__))
            out.append("")
    return re.sub(r" at 0x[0-9a-f]+", "", re.sub(r":(?:meth|func|class|attr|mod|doc|math):`~?([^`]*)`", r"`\1`", "\n".join(out))).rstrip() + "\n"


if __name__ == "__main__":
    path, t = os.path.join(HERE, "llms-full.txt"), full()
    if "--check" in sys.argv:
        with open(path, encoding="utf-8") as f:
            ok = f.read() == t
        print("llms-full.txt is up to date" if ok else "llms-full.txt is old: run python web/llms.py")
        sys.exit(not ok)
    with open(path, "w", encoding="utf-8") as f:
        f.write(t)
    print(f"{path}: {len(t) / 1e3:.0f} kB")
