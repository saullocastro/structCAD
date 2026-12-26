"""Display triangulation of many shapes, examined with check.py: the files of ../import/out, the Booleans of ../occt/cases.py, random domes.
many.py import|cases|domes [part k of n, as k/n] [part of a name ...]"""
import glob
import math
import os
import sys
import time
import warnings
import numpy as np
from check import examine, volume
from tess_shapes import dome, here, sc
sys.path.insert(0, os.path.join(here, "..", "occt"))
from cases import cases  # noqa: E402
warnings.simplefilter("ignore")


class Kernel:
    """Backend of cases.py."""
    def __init__(self): self.m = sc.Model()
    def box(self, o, d): return self.m.box(*d, origin=o)
    def cyl(self, o, a, r, h): return self.m.cylinder(r, h, o, a)
    def cone(self, o, a, r1, r2, h): return self.m.cone(r1, r2, h, o, a)
    def sphere(self, c, r): return self.m.sphere(r, c)
    def torus(self, c, a, R, r): return self.m.torus(R, r, c, a)
    def rot(self, s, o, a, t): return s.rotate(t, a, o)
    def fuse(self, a, b): return a + b
    def cut(self, a, b): return a - b
    def common(self, a, b): return a & b


def shapes(what):
    if what == "import":
        for p in sorted(glob.glob(f"{here}/../import/out/*.step")):
            yield os.path.basename(p)[:-5], lambda: sc.Model().read_step(p)
    elif what == "cases":
        k = Kernel()
        for n, f in cases(k):
            def make():
                k.m = sc.Model()
                return f()
            yield n, make
    else:
        for i in range(200):
            yield f"dome-{i}", lambda: dome(i, i % 3 > 0)


what, args = sys.argv[1], sys.argv[2:]
part, of = map(int, args.pop(0).split("/")) if args and "/" in args[0] else (0, 1)
bad = n = 0
worst = tight = 0.
for i, (name, f) in enumerate(shapes(what)):
    if i % of != part or args and not any(a in name for a in args):
        continue
    try:
        s = f()
        if s.dim < 2:
            continue
        size = float(np.linalg.norm(np.subtract(*s.bbox)))
        out, ok, V, A = [], True, s.volume if s.solids else 0, sum(q.area for q in s.faces)
        t0 = time.perf_counter()
        for rel, angle in ((.02, 1.), (.002, .35), (.0003, .35)):
            r = examine(s, rel * size, angle, 4, 6000)
            v, a = volume(s, rel * size, angle)
            # nothing between the triangles and the shape is thicker than the deflection
            good = r["dev"] <= 1.01 and r["bound"] <= 1 + 1e-9 and not r["fold"] and not r["same"] and (not s.solids or not r["open"] and abs(v - V) <= rel * size * A * 1.01)
            worst, tight, ok = max(worst, r["dev"]), max(tight, r["bound"]), ok and good
            out.append(f"{r['n']} dev {r['dev']:.2f}/{r['bound']:.2f} open {r['open']} fold {r['fold']}" + (f" dV {v / V - 1:+.0e}" if V else ""))
        if not ok or "-v" in sys.argv:
            print(f"{'ok ' if ok else 'BAD'} {name:28s} " + " | ".join(out), flush=True)
    except Exception as e:
        ok = False
        print(f"BAD {name:28s} {type(e).__name__}: {str(e)[:150]}", flush=True)
    n += 1
    bad += not ok
print(f"{what} {part}/{of}: {n - bad} of {n} shapes pass; worst measured deflection {worst:.3f}, worst bound {tight:.3f} of the tolerance")
sys.exit(bad > 0)
