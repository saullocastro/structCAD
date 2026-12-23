import json
import os
import sys
import time
sys.path[:0] = [os.path.join(os.path.dirname(__file__), "..", "..", "python"), os.path.dirname(__file__)]
import structcad as sc
from cases import cases


class K:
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


k, out = K(), {}
for name, f in cases(k):
    k.m = sc.Model()
    t = time.time()
    try:
        s = f()
        t1 = time.time() - t
        v = s.volume if s.solids else 0
        out[name] = dict(v=v, a=s.area if s.solids else 0, c=list(s.centroid) if s.solids else [0, 0, 0], n=len(s.solids), f=len(s.faces), t=t1)
    except Exception as e:
        out[name] = dict(err=str(e)[:200])
json.dump(out, open(sys.argv[1], "w"))
