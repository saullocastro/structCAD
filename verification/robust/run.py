"""Random Booleans with one kernel; every case is checked with formulas only.

    python run.py sc|occ FROM TO [--conf=touch] [--pair=cyl-sphere] [--lib=DIR] [--limit=SECONDS] [--shake=N]  > cases.jsonl
    python run.py sc|occ --seeds=2,19,35                                                             only these cases
    python run.py table A.jsonl [B.jsonl ...]                                                        failures and wrong results for every pair of surfaces

--shake moves every number of the solids by up to one unit in the last place, another way for every N, as other mathematical libraries do: the answer may not depend on it.

A line for every case: ok, inexact (volumes off by 1e-9 to 1e-6), near (a warning told that parts closer than a larger tolerance were taken as touching, and the answer
is as good as that), refused (an exception), wrong, late or crashed. Wrong: a volume of A & B, A + B, A - B, B - A or of the pieces of A | B does not agree with the
volumes of the operands, or a point is on the wrong side. Surfaces with a gap below the tolerance (1e-7 of the size) may be treated as touching: then an error of the volume of
the gap is allowed, and points closer to a wall than twice the tolerance are not asked."""
import json
import math
import os
import subprocess
import sys
import time

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import numpy as np
import random_pairs


def angle_axis(q):
    w = np.linalg.eigh(np.array([
        [q[0, 0] + q[1, 1] + q[2, 2], q[2, 1] - q[1, 2], q[0, 2] - q[2, 0], q[1, 0] - q[0, 1]], [q[2, 1] - q[1, 2], q[0, 0] - q[1, 1] - q[2, 2], q[0, 1] + q[1, 0], q[0, 2] + q[2, 0]],
        [q[0, 2] - q[2, 0], q[0, 1] + q[1, 0], q[1, 1] - q[0, 0] - q[2, 2], q[1, 2] + q[2, 1]], [q[1, 0] - q[0, 1], q[0, 2] + q[2, 0], q[1, 2] + q[2, 1], q[2, 2] - q[0, 0] - q[1, 1]]]))[1][:, -1]
    n = np.linalg.norm(w[1:])
    return (2 * math.atan2(n, w[0]), w[1:] / n) if n > 1e-15 else (0., np.array([0, 0, 1.]))


class SC:
    def __init__(self, lib):
        sys.path.insert(0, lib or os.path.join(here, "..", "..", "python"))
        import structcad
        self.sc = structcad

    def start(self):
        self.m = self.sc.Model()

    def make(self, s):
        m, k, o = self.m, s["kind"], tuple(s["o"])
        x, z = tuple(s["q"][:, 0]), tuple(s["q"][:, 2])
        if k == "cyl":
            return m.cylinder(s["r"], s["h"], origin=o, axis=z, xdir=x)
        if k == "cone":
            return m.cone(s["r1"], s["r2"], s["h"], origin=o, axis=z, xdir=x)
        if k == "torus":
            return m.torus(s["R"], s["r"], center=o, axis=z, xdir=x)
        if k == "box":
            r = m.box(s["a"], s["b"], s["c"])
        elif k == "sphere":
            r = m.sphere(s["r"])
        else:
            a, y = s["a"], s["y"]
            r = m.face(m.wire(m.polyline([(0, y[0], 0), (0, 0, 0), (a, 0, 0), (a, y[3], 0)]), m.bspline([(a * (3 - i) / 3, y[3 - i], 0) for i in range(4)]))).extrude((0, 0, s["w"]))
        t, n = angle_axis(s["q"])
        return (r.rotate(t, tuple(n)) if t else r).translate(*o)

    def op(self, a, b, k): return {0: lambda: a & b, 1: lambda: a + b, 2: lambda: a - b, 3: lambda: a | b}[k]()
    def volume(self, s): return s.volume
    def inside(self, s, P): return np.array([s.contains(tuple(p)) for p in P])
    def valid(self, s): return True
    def near(self): return getattr(self.m._m, "near", 0.)


class OCC:
    def near(self): return 0.
    def start(self): pass

    def make(self, s):
        from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire, BRepBuilderAPI_Transform
        from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism, BRepPrimAPI_MakeSphere, BRepPrimAPI_MakeTorus
        from OCC.Core.Geom import Geom_BezierCurve
        from OCC.Core.TColgp import TColgp_Array1OfPnt
        from OCC.Core.gp import gp_Ax2, gp_Ax3, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec
        k, o, q = s["kind"], gp_Pnt(*map(float, s["o"])), s["q"]
        z, x = gp_Dir(*map(float, q[:, 2])), gp_Dir(*map(float, q[:, 0]))
        A = gp_Ax2(o, z, x)
        if k == "cyl":
            return BRepPrimAPI_MakeCylinder(A, s["r"], s["h"]).Solid()
        if k == "cone":
            return BRepPrimAPI_MakeCone(A, s["r1"], s["r2"], s["h"]).Solid()
        if k == "sphere":
            return BRepPrimAPI_MakeSphere(A, s["r"]).Solid()
        if k == "torus":
            return BRepPrimAPI_MakeTorus(A, s["R"], s["r"]).Solid()
        if k == "box":
            return BRepPrimAPI_MakeBox(A, s["a"], s["b"], s["c"]).Solid()
        a, y = s["a"], s["y"]
        T = TColgp_Array1OfPnt(1, 4)
        for i in range(4):
            T.SetValue(i + 1, gp_Pnt(a * i / 3, y[i], 0))
        p = [gp_Pnt(0, y[0], 0), gp_Pnt(0, 0, 0), gp_Pnt(a, 0, 0), gp_Pnt(a, y[3], 0)]
        w = BRepBuilderAPI_MakeWire(*[BRepBuilderAPI_MakeEdge(p[i], p[i + 1]).Edge() for i in range(3)])
        w.Add(BRepBuilderAPI_MakeEdge(Geom_BezierCurve(T)).Edge())
        r = BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(w.Wire()).Face(), gp_Vec(0, 0, s["w"])).Shape()
        t = gp_Trsf()
        t.SetTransformation(gp_Ax3(A))
        t.Invert()
        return BRepBuilderAPI_Transform(r, t, True).Shape()

    def op(self, a, b, k):
        from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
        from OCC.Core.BOPAlgo import BOPAlgo_Builder
        if k == 3:
            f = BOPAlgo_Builder()
            f.AddArgument(a)
            f.AddArgument(b)
            f.Perform()
            bad = f.HasErrors()
        else:
            f = (BRepAlgoAPI_Common, BRepAlgoAPI_Fuse, BRepAlgoAPI_Cut)[k](a, b)
            bad = not f.IsDone() or f.HasErrors()
        if bad:
            raise RuntimeError("not done")
        return f.Shape()

    def volume(self, s):
        from OCC.Core.BRepGProp import brepgprop
        from OCC.Core.GProp import GProp_GProps
        g = GProp_GProps()
        brepgprop.VolumeProperties(s, g, 1e-7)
        return g.Mass()

    def valid(self, s):
        from OCC.Core.BRepCheck import BRepCheck_Analyzer
        return BRepCheck_Analyzer(s).IsValid()

    def inside(self, s, P):
        from OCC.Core.BRepClass3d import BRepClass3d_SolidClassifier
        from OCC.Core.TopAbs import TopAbs_IN, TopAbs_ON, TopAbs_SOLID
        from OCC.Core.TopExp import TopExp_Explorer
        from OCC.Core.gp import gp_Pnt
        r, e = -np.ones(len(P), int), TopExp_Explorer(s, TopAbs_SOLID)
        while e.More():
            c = BRepClass3d_SolidClassifier(e.Current())
            for i, p in enumerate(P):
                c.Perform(gp_Pnt(*map(float, p)), 1e-9)
                r[i] = max(r[i], {TopAbs_IN: 1, TopAbs_ON: 0}.get(c.State(), -1))
            e.Next()
        return r


NAMES = ("A&B", "A+B", "A-B", "A|B", "B-A", "B&A")


def case(K, c):
    P, d = random_pairs.points(c)
    fa, fb = random_pairs.depth(c["a"], P), random_pairs.depth(c["b"], P)
    va, vb = random_pairs.volume(c["a"]), random_pairs.volume(c["b"])
    keep = np.minimum(abs(fa), abs(fb)) > 2e-7 * d + 2e-14 * np.abs(P).max()
    P, x, y, clear = P[keep], fa[keep] > 0, fb[keep] > 0, np.minimum(abs(fa), abs(fb))[keep]
    K.start()
    A, B = K.make(c["a"]), K.make(c["b"])
    v, bad, inv, t, near = {}, [], [], 0, 0.
    for n, a, b, k, want in zip(NAMES, (A, A, A, A, B, B), (B, B, B, B, A, A), (0, 1, 2, 3, 2, 0), (x & y, x | y, x & ~y, x | y, y & ~x, x & y)):
        z = time.perf_counter()
        try:
            s = K.op(a, b, k)
        except Exception as e:
            return dict(r="refused", msg=f"{n}: {e}"[:200])
        t += time.perf_counter() - z
        near = max(near, K.near())
        try:
            v[n] = K.volume(s)
            q = K.inside(s, P)
        except Exception as e:
            return dict(r="refused", msg=f"{n} unusable: {e}"[:200])
        w = np.flatnonzero(((q > 0) != want) & (clear > 2 * near))
        if len(w):
            bad.append([n, len(w), P[w[0]].tolist()])
        if not K.valid(s):
            inv.append(n)
    e = {"A&B+A+B": v["A&B"] + v["A+B"] - va - vb, "A&B+A-B": v["A&B"] + v["A-B"] - va, "A|B": v["A|B"] - v["A+B"], "A&B+B-A": v["A&B"] + v["B-A"] - vb, "order": v["A&B"] - v["B&A"]}
    k = max(e, key=lambda q: abs(e[q]))
    r = dict(err=abs(e[k]) / max(va, vb), t=t)
    allow = 1e-9 if c["gap"] == 0 or abs(c["gap"]) * c["size"] > 1.01e-7 * d else 1e-6
    if inv:
        r["invalid"] = inv
    if near:      # answered with a larger tolerance, and said so
        r.update(near=near, r="wrong" if bad or r["err"] * max(va, vb) > near * d * d else "near", msg=f"{k} {r['err']:.1e}, points {bad}")
    elif bad or r["err"] > 1e-6:
        r.update(r="wrong", msg=f"{k} {r['err']:.1e}, points {bad}")
    else:
        r.update(r="ok" if r["err"] <= allow else "inexact", msg="" if r["err"] <= allow else f"{k} {r['err']:.1e}")
    return r


def shaken(c, n):
    """The case with the last digits of its solids changed."""
    g = np.random.default_rng([c["seed"], n])
    f = lambda v: np.where(v == 0, v, np.nextafter(v, v + g.integers(-1, 2, np.shape(v)))) if n else v
    for s in (c["a"], c["b"]):
        s.update({k: v if k == "kind" else [float(x) for x in f(np.array(v))] if k == "y" else f(np.asarray(v, float)) if k in "oq" else float(f(np.float64(v))) for k, v in s.items()})
    return c


def worker(kernel, conf, pair, lib, shake):
    K = SC(lib) if kernel == "sc" else OCC()
    out = os.fdopen(os.dup(1), "w")
    os.dup2(2, 1)
    for line in sys.stdin:
        c = shaken(random_pairs.make(int(line), pair and pair.split("-"), conf), int(shake or 0))
        try:
            r = case(K, c)
        except Exception as x:
            r = dict(r="refused", msg=f"making: {type(x).__name__} {x}"[:200])
        print(json.dumps(dict(seed=c["seed"], pair=c["pair"], conf=c["conf"], gap=c["gap"], **r), default=float), file=out, flush=True)


def main(kernel, seeds, o):
    import select
    cmd = [sys.executable, os.path.abspath(__file__), "worker", kernel, o.get("conf", ""), o.get("pair", ""), o.get("lib", ""), o.get("shake", "")]
    start = lambda: subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=0)
    w, limit = start(), float(o.get("limit", 15))
    stop = time.time() + float(o.get("spend", 1e9))
    for i in seeds:
        if time.time() > stop:
            break
        w.stdin.write(f"{i}\n".encode())
        line = w.stdout.readline() if select.select([w.stdout], [], [], limit)[0] else None
        if not line:
            r = "late" if line is None else "crashed"
            w.kill()
            w.wait()
            w = start()
            c = random_pairs.make(i, o.get("pair") and o["pair"].split("-"), o.get("conf") or None)
            line = (json.dumps(dict(seed=i, pair=c["pair"], conf=c["conf"], gap=c["gap"], r=r, msg="")) + "\n").encode()
        sys.stdout.write(line.decode())
        sys.stdout.flush()
    w.stdin.close()
    w.wait()


def table(files):
    from collections import Counter
    R = [[json.loads(x) for x in open(f)] for f in files]
    for key in ("pair", "conf"):
        names = sorted({q[key] for r in R for q in r}, key=lambda n: [f"{a}-{b}" for a, b in random_pairs.PAIRS].index(n) if key == "pair" else random_pairs.CONFS.index(n))
        print(f"{key:14s}" + "".join(f"{os.path.basename(f)[:26]:>36s}" for f in files) + "\n" + " " * 14 + "".join(f"{'n':>8s}{'refused':>9s}{'wrong':>7s}{'near':>6s}{'inex':>6s}" for _ in files))
        for n in names + ["all"]:
            s = f"{n:14s}"
            for r in R:
                k = Counter(q["r"] for q in r if n == "all" or q[key] == n)
                s += f"{sum(k.values()):8d}{k['refused'] + k['late'] + k['crashed']:9d}{k['wrong']:7d}{k['near']:6d}{k['inexact']:6d}"
            print(s)
    for f, r in zip(files, R):
        import re
        print(os.path.basename(f), f"mean time of the six operations {1e3 * np.mean([q['t'] for q in r if 't' in q]):.1f} ms, invalid by its own check {sum('invalid' in q for q in r)}")
        k = {}
        for q in r:
            if q["r"] in ("refused", "late", "crashed", "wrong", "inexact", "near"):
                m = q["r"] + " " + ("" if q["r"] in ("wrong", "inexact", "near") else re.sub(r"\d+", "#", re.sub(r"^\S+( unusable)?: ", "", q["msg"]))[:100])
                k.setdefault(m, []).append(q["seed"])
        for m, s in sorted(k.items(), key=lambda z: -len(z[1])):
            print(f"  {len(s):4d} {m}: {s[:10]}")


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    o = dict(x[2:].split("=", 1) for x in sys.argv[1:] if x.startswith("--"))
    if sys.argv[1] == "worker":
        worker(sys.argv[2], sys.argv[3] or None, sys.argv[4] or None, sys.argv[5], sys.argv[6])
    elif a[0] == "table":
        table(a[1:])
    else:
        main(a[0], [int(x) for x in o["seeds"].split(",")] if "seeds" in o else range(int(a[1]), int(a[2])), o)
