"""Run a notebook with the present interpreter and store its outputs; needs no Jupyter.

    python execute.py name.ipynb ...
"""
import ast
import contextlib
import io
import json
import sys


def run(path):
    nb, scope = json.load(open(path)), {"__name__": "__main__"}
    for n, c in enumerate((c for c in nb["cells"] if c["cell_type"] == "code"), 1):
        tree, out = ast.parse("".join(c["source"])), io.StringIO()
        last = ast.Expression(tree.body.pop().value) if tree.body and isinstance(tree.body[-1], ast.Expr) else None
        with contextlib.redirect_stdout(out):
            exec(compile(tree, path, "exec"), scope)
            value = eval(compile(last, path, "eval"), scope) if last else None
        c["execution_count"], c["outputs"] = n, []
        if out.getvalue():
            c["outputs"].append(dict(output_type="stream", name="stdout", text=out.getvalue().splitlines(True)))
        if value is not None:
            c["outputs"].append(dict(output_type="execute_result", execution_count=n, metadata={}, data={"text/plain": repr(value).splitlines(True)}))
    json.dump(nb, open(path, "w"), indent=1)


for p in sys.argv[1:]:
    run(p)
