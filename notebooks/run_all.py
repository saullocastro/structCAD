"""Execute the notebooks of this folder and store their outputs.

    python run_all.py [part of a name ...] [--check] [--jobs=N]

Needs nbclient, ipykernel, matplotlib, Pillow and, for ex_stiffened_panel and show_wing_box, structfea.
Every notebook runs in a fresh kernel, with the structCAD of this repository. The exit code is 1 if a cell fails, if a value differs
from its known value by more than the tolerance written in the notebook (its function `compare` raises an error), if a notebook compares
nothing, or if it takes longer than LIMIT seconds. With --check nothing is written. N notebooks run side by side, 1 by default.
"""
import os
import re
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
import nbformat
from nbclient import NotebookClient
from nbclient.exceptions import CellExecutionError, CellTimeoutError

here = os.path.dirname(os.path.abspath(__file__))
LIMIT = 120                                                # seconds per notebook


class Client(NotebookClient):
    def create_kernel_manager(self):
        km = super().create_kernel_manager()
        self.sockets = tempfile.TemporaryDirectory()       # local sockets in a private folder: no open ports on a shared computer
        km.transport, km.ip = "ipc", os.path.join(self.sockets.name, "k")
        return km


def run(path, write):
    nb = nbformat.read(path, as_version=4)
    t0 = time.perf_counter()
    try:
        Client(nb, timeout=LIMIT, startup_timeout=30, kernel_name="python3", resources={"metadata": {"path": here}}).execute()
    except (CellExecutionError, CellTimeoutError) as e:
        return time.perf_counter() - t0, 0, re.sub(r"\x1b\[[0-9;]*m", "", str(e))
    t = time.perf_counter() - t0
    calls = sum(len(re.findall(r"^\s*(?:compare\(|assert )", c.source, re.M)) for c in nb.cells if c.cell_type == "code" and "def compare" not in c.source)
    for c in nb.cells:
        c.metadata.pop("execution", None)                  # times of execution: a new diff at every run
        for o in list(c.get("outputs", [])[1:]):           # printed text arrives in pieces that depend on the timing: join them
            i = c.outputs.index(o)
            if o.output_type == "stream" and c.outputs[i - 1].get("name") == o.name:
                c.outputs[i - 1].text += o.text
                del c.outputs[i]
    if write:
        for c in nb.cells:                                     # no warnings of other packages with paths of this computer
            if "outputs" in c:
                c.outputs = [o for o in c.outputs if not (o.get("name") == "stderr" and os.path.expanduser("~") in o.text)]
        nbformat.write(nb, path)
    return t, calls, "" if calls and t < LIMIT else "compares nothing" if t < LIMIT else f"took more than {LIMIT} s"


if __name__ == "__main__":
    names = [a for a in sys.argv[1:] if not a.startswith("--")]
    os.environ["PYTHONPATH"] = os.pathsep.join([os.path.join(here, "..", "python"), os.environ.get("PYTHONPATH", "")])
    os.environ.update({"PYTHONWARNINGS": "default", "OMP_NUM_THREADS": "1"})
    todo = [f for f in sorted(os.listdir(here)) if f.endswith(".ipynb") and (not names or any(n in f for n in names))]
    jobs = max([int(a[7:]) for a in sys.argv[1:] if a.startswith("--jobs=")], default=1)
    bad = 0
    pool = ThreadPoolExecutor(jobs)                        # the kernels are processes of their own
    for f, (t, calls, error) in zip(todo, pool.map(lambda f: run(os.path.join(here, f), "--check" not in sys.argv), todo)):
        bad += bool(error)
        print(f"{'FAILED' if error else 'ok':<7}{f:<32}{t:6.1f} s {calls:4d} comparisons in the source" + ("\n" + error if error else ""), flush=True)
    sys.exit(1 if bad or not todo else 0)
