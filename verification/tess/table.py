"""Time, number of triangles and deflection of the display triangulation, next to the values of occt.py. table.py deflection/size angle [part of a name ...]"""
import re
import sys
import time
import numpy as np
from check import examine
from tess_shapes import SHAPES
from structcad import _core
rel, angle, want = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3:]
for k, f in SHAPES.items():
    if want and not any(w in k for w in want):
        continue
    best = 1e9
    for _ in range(3):
        s = f()
        d = rel * float(np.linalg.norm(np.subtract(*s.bbox)))
        try:
            t = time.perf_counter()
            _core.tessellate(s.model._m, s._b, d, angle)
            best = min(best, time.perf_counter() - t)
        except Exception as e:
            print(k, type(e).__name__, e)
            break
        if len(s.faces) > 1000:
            break
    else:
        pass
    if best < 1e9:
        r = examine(s, d, angle)
        print(f"{re.sub('[^a-z0-9]+', '_', k):22s} {1e3 * best:8.2f} ms {r['n']:7d}  bound {r['bound']:.3f} measured {r['dev']:.3f} open {r['open']} folded {r['fold']} same {r['same']}", flush=True)
