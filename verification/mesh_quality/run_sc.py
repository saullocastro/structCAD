"""python run_sc.py OUT.json [part/parts] [--step] [--once]: meshes of all solids and their worst elements.

--step writes the files for run_gmsh.py, --once makes each mesh only once: the times are then less certain."""
import json
import os
import sys
import time
import warnings
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, os.path.join(here, "..", "..", "python")]
from measures import summary
from solids import cases

part, parts = map(int, (sys.argv[2] if len(sys.argv) > 2 and "/" in sys.argv[2] else "1/1").split("/"))
R = {}
os.makedirs(os.path.join(here, "out"), exist_ok=True)
for name, make, opts in cases()[part - 1::parts]:
    s = make()
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        t = []
        for _ in range(1 if "--once" in sys.argv else 2):
            t0 = time.process_time()
            M = s.mesh(**opts)
            t.append(time.process_time() - t0)
    R[name] = dict(summary(M.nodes, M.cells["tet10"]), time=min(t), exact=s.volume, warned=sorted({str(w.message)[:60] for w in W}), **{"mesh": opts})
    if "--step" in sys.argv:
        s.export(os.path.join(here, "out", name.replace(" ", "_").replace(":", "_") + ".step"))
json.dump(R, open(sys.argv[1], "w"), indent=1)
