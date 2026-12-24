"""structCAD side of the comparison with OpenCASCADE: writes out/<name>.step and the lengths of the lines of every view. run_sc.py [part/parts]"""
import json
import os
import sys
import time
import warnings
import numpy as np
from shapes import VIEWS, here, sc, shapes  # noqa: F401
from structcad import _core

warnings.simplefilter("ignore")
part, parts = map(int, (sys.argv[1] if len(sys.argv) > 1 else "1/1").split("/"))
os.makedirs(os.path.join(here, "out"), exist_ok=True)
out = {}
for j, (name, f) in enumerate(shapes()):
    if j % parts != part - 1:
        continue
    s = f()
    s.export(os.path.join(here, "out", name + ".step"))
    r = out[name] = {"size": float(np.linalg.norm(np.subtract(*s.bbox)))}
    for v, (d, up) in VIEWS.items():
        t = time.perf_counter()
        D = _core.Drawn([(s.model._m, s._b, np.eye(4).tolist())], d, up, (0, 0, 0), None, 1e-4, True)
        L = {"time": time.perf_counter() - t, "lines": []}
        for i, p in enumerate(D.pieces()):
            x = D.points(i, np.linspace(0, 1, 401))[:, :2]
            k = "vhc"[p[4]] + "sgno"[p[3]]                  # visible, hidden, covered; sharp, smooth, seam, outline
            L[k] = L.get(k, 0) + float(np.linalg.norm(np.diff(x, axis=0), axis=1).sum())
            if p[4] == 0:
                L["lines"].append(x[::4].tolist())
        r[v] = L
json.dump(out, open(os.path.join(here, "out", f"sc{part}.json"), "w"))
