"""The session of the web application: runs scripts, reads files and measures, in the browser. The application calls :func:`answer` through worker.js.

The same code runs in plain Python, where the tests of tests/test_web.py use it."""
import ast
import contextlib
import io
import json
import sys
import traceback
import warnings
import structcad as sc
from structcad import api, view, viewfile

NAME = "<script>"
PRINTED = 100000                                            # characters of the output that are kept
_shown, _scenes = [], []                                    # results of the last script: (title, view), and what is under each picked number
_overrides, _declared = {}, {}
_copying = []                                               # not empty while rebuild() copies the parameters into a new model
_param, _at, _show, _show_mesh = api.Model.param, api.Model.at, view.show, view.show_mesh


class _Text(io.StringIO):
    """Output of a script, cut off at a length."""

    def write(self, t):
        if self.tell() < PRINTED:
            super().write(t[:PRINTED - self.tell()])
        return len(t)


def _parameter(self, name, value):
    """Model.param with the values of the sliders in the place of those in the script."""
    if not _copying:
        _declared.setdefault(name, float(value))
        value = _overrides.get(name, value)
    return _param(self, name, value)


def _copy(self, **params):
    _copying.append(1)
    try:
        return _at(self, **params)
    finally:
        _copying.pop()


def _keep(f):
    def show(thing, *a, **kw):
        v = f(thing, *a, **kw)
        v._thing = thing
        _shown.append(v)
        return v
    show.__doc__ = f.__doc__
    return show


view.show, view.show_mesh = _keep(_show), _keep(_show_mesh)


def _result(v):
    """The view of the value of the last line."""
    if isinstance(v, view.View):
        return v
    if isinstance(v, (api.Shape, sc.Assembly)) or hasattr(v, "show") and hasattr(v, "cells"):
        return v.show()
    return None


def run(source, values=None):
    """Run a script and return its results.

    Parameters
    ----------
    source : str
        Python source. The value of the last line, or everything it shows with ``.show()``, is the result.
    values : dict, optional
        Values of parameters that replace those in the script.

    Returns
    -------
    dict
        ``printed``, ``error`` (or None), ``results`` (titles) and ``values`` (parameters as the script gives them).
    """
    before = _shown[:]
    _shown.clear()
    _declared.clear()
    _overrides.clear()
    _overrides.update({str(k): float(v) for k, v in (values or {}).items()})
    api.Model.param, api.Model.at = _parameter, _copy
    out, error, missing = _Text(), None, None
    space = {"__name__": "__main__", "__builtins__": __builtins__}
    try:
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out), warnings.catch_warnings():
            warnings.simplefilter("always")
            warnings.showwarning = lambda m, c, f, l, *a: print(f"{c.__name__}: {m}" + (f" (line {l})" if f == NAME else ""))
            tree = ast.parse(source, NAME)
            last = ast.Expression(tree.body.pop().value) if tree.body and isinstance(tree.body[-1], ast.Expr) else None
            exec(compile(tree, NAME, "exec"), space)
            v = eval(compile(last, NAME, "eval"), space) if last else None
            if not _shown:
                r = _result(v)
                if r is None and v is not None:
                    print(repr(v))
                if r is not None and r not in _shown:
                    _shown.append(r)
    except ImportError as e:
        missing = (getattr(e, "name", "") or "").split(".")[0]
        error = _error(e)
    except BaseException as e:                              # also exit() and KeyboardInterrupt
        error = _error(e)
    finally:
        api.Model.param, api.Model.at = _param, _at
    results = [v.data.get("name") or f"result {i + 1}" for i, v in enumerate(_shown)]
    if error or not results:                                # the page goes on showing the results from before
        _shown[:] = before
    return dict(printed=out.getvalue(), error=error, missing=missing, values=dict(_declared), results=results)


def _error(e):
    """The error with the lines of the script, without those of the package."""
    if isinstance(e, SyntaxError):
        return "".join(traceback.format_exception_only(type(e), e))
    lines = [f"  line {q.lineno}" + (f", in {q.name}" if q.name != "<module>" else "") for q in traceback.extract_tb(e.__traceback__) if q.filename == NAME]
    return "\n".join([*lines, "".join(traceback.format_exception_only(type(e), e)).strip()])


def read(path, kind, name=""):
    """Read a STEP or IGES file; the result is like that of a script."""
    before = _shown[:]
    _shown.clear()
    try:
        with warnings.catch_warnings(record=True) as notes:
            warnings.simplefilter("always")
            m = sc.Model()
            s = m.read_step(path) if kind == "step" else m.read_iges(path)
            s.show(name=name, units="mm")
        return dict(printed="\n".join(str(w.message) for w in notes)[:PRINTED], error=None, results=[name])
    except Exception as e:
        _shown[:] = before
        t = str(e)                                          # what the parser says about numbers and lists of Python is no help here
        return dict(printed="", error=t if t.startswith(("STEP", "IGES", "import", "not a")) else f"the file is damaged, or has something that is not supported ({type(e).__name__}: {t[:200]})", results=[])


def scene(number=0):
    """File with one of the results, for the viewer."""
    v = _shown[number]
    thing = v._thing
    parts = thing.placed() if isinstance(thing, sc.Assembly) else [(getattr(thing, "shape", thing), "", None)]
    _scenes[:] = [parts, v.data]
    return viewfile.write_scene(v.data, compress=False)


def _pick(q):
    parts, data = _scenes
    s, _, M = parts[int(q["part"])]
    if q.get("point"):
        return None, q["point"], M
    e, f = int(q["entity"]), data["faces"]
    from structcad import _core
    i = data["info"][e]["index"]
    return s, api.Shape(s.model, _core.Body.of([i], [], []) if e < f else _core.Body.of([], [i], [])), M


def measure(a, b):
    """Exact smallest distance of two picked faces, edges or points: rows for the viewer. Parts of an assembly must have the same placement."""
    import numpy as np
    s, x, M = _pick(a)
    t, y, N = _pick(b)
    if s is None and t is None:
        return []
    if s is None:
        s, x, M, t, y, N = t, y, N, s, x, M
    if M is not None:                                       # back into the coordinates of the part
        if t is None:
            y = (np.linalg.inv(M) @ [*y, 1.0])[:3].tolist()
        elif np.abs(M - N).max() > 0:
            return []
    if t is not None and t.model is not s.model:
        return []
    d = x.distance(tuple(y) if t is None else y)
    return [["Smallest distance", d.value, "length"]]


def answer(call, args, path=None):
    """Entry for worker.js: a JSON text, and a scene or None."""
    args = json.loads(args)
    if call == "run":
        r = run(args["source"], args.get("values"))
    elif call == "read":
        r = read(path, args["kind"], args.get("name", ""))
    elif call == "scene":
        return json.dumps({}), scene(int(args["number"]))
    elif call == "measure":
        return json.dumps(measure(args["a"], args["b"])), None
    elif call == "about":
        return json.dumps(dict(structcad=sc.__version__, python=sys.version.split()[0])), None
    else:
        raise ValueError(f"unknown request {call!r}")
    return json.dumps(r), scene(0) if r["results"] and not r["error"] else None
