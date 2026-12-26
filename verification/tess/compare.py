"""structCAD against the values of occt.py for the same STEP files. compare.py deflection/size angle occt.json: every shape where OCCT is faster or has fewer triangles."""
import json
import os
import sys
import time
import warnings
from tess_shapes import here, sc
from structcad import _core
warnings.simplefilter("ignore")
rel, angle = float(sys.argv[1]), float(sys.argv[2])
n = slow = more = 0
sums = [0.] * 4
for l in open(sys.argv[3]):
    q = json.loads(l)
    s = sc.Model().read_step(f"{here}/../import/out/{q['name']}.step")
    if s.dim < 2:
        continue
    t = []
    for _ in range(5):
        a = time.perf_counter()
        T = _core.tessellate(s.model._m, s._b, rel * q["size"], angle)
        t.append(1e3 * (time.perf_counter() - a))
    k = len(T.triangles)
    n, slow, more = n + 1, slow + (min(t) > q["ms"]), more + (k > q["n"])
    sums = [a + b for a, b in zip(sums, (min(t), q["ms"], k, q["n"]))]
    if min(t) > q["ms"] or k > q["n"]:
        print(f"{q['name']:28s} {min(t):8.2f} ms, OCCT {q['ms']:8.2f}   {k:6d} triangles, OCCT {q['n']:6d}, its deflection {q['dev']:.2f}")
print(f"{n} shapes: slower {slow}, more triangles {more}; sums {sums[0]:.0f} ms, OCCT {sums[1]:.0f}; {sums[2]:.0f} triangles, OCCT {sums[3]:.0f}; "
      f"OCCT beyond the deflection: {sum(json.loads(l)['dev'] > 1.02 for l in open(sys.argv[3]))}")
