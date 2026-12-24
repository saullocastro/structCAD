"""Speed and accuracy next to OCCT on one core. Run with either environment:
  bench.py occ out/occ.json     bench.py sc out/sc.json     bench.py compare
Each case returns a shape; the time to build it, to integrate its volume and to triangulate it are taken apart (best of a few runs)."""
import json
import math
import os
import runpy
import sys
import time
here = os.path.dirname(os.path.abspath(__file__))
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
R15 = .15


def cases(k):
    def plate(n, one):
        b = k.box((0, 0, 0), (n, n, .3))
        t = [k.cyl((i + .5, j + .5, -.1), Z, .3, 1) for i in range(n) for j in range(n)]
        if one:
            return k.cut_all(b, t)
        for q in t:
            b = k.cut(b, q)
        return b

    def panel(n):                                           # skin with n blade stiffeners and ribs, all fused
        s = [k.box((0, 0, 0), (n, 4, .05))] + [k.box((i + .5, 0, .05), (.04, 4, .3)) for i in range(n)]
        return k.fuse_all(s)
    yield "primitives (box, cylinder, cone, sphere, torus)", lambda: [k.box((0, 0, 0), (1, 2, 3)), k.cyl((0, 0, 0), Z, 1, 2), k.cone((0, 0, 0), Z, 1, .5, 2), k.sphere((0, 0, 0), 1), k.torus((0, 0, 0), Z, 2, .5)][-1]
    yield "block - cylinder", lambda: k.cut(k.box((0, 0, 0), (4, 3, 1)), k.cyl((2, 1.5, -1), Z, .5, 3))
    yield "cylinder + skew cylinder", lambda: k.fuse(k.cyl((0, 0, -3), Z, 1, 6), k.cyl((-3, .35, .1), X, .8, 6))
    yield "torus - skew cylinder", lambda: k.cut(k.torus((0, 0, 0), Z, 3, 1), k.cyl((-5, .2, .1), (1, .1, .05), .5, 10))
    yield "plate, 25 holes one by one", lambda: plate(5, False)
    yield "plate, 100 holes one by one", lambda: plate(10, False)
    yield "plate, 100 holes together", lambda: plate(10, True)
    yield "plate, 400 holes together", lambda: plate(20, True)
    yield "panel, 40 stiffeners together", lambda: panel(40)
    yield "block, 12 edges rounded", lambda: k.fillet(k.box((0, 0, 0), (3, 2, 1)), .2)
    yield "crossing cylinders, rounded", lambda: k.fillet_x(k.fuse(k.cyl((0, 0, -3), Z, 1, 6), k.cyl((0, 0, 0), X, .6, 3)), .15)
    yield "wing: loft of 5 spline sections", lambda: k.wing(5)
    yield "wing - 3 holes", lambda: k.cut_all(k.wing(5), [k.cyl((.35, y, -1), Z, .05, 2) for y in (.7, 1.6, 2.8)])
    yield "wing, hollow", lambda: k.hollow(k.wing(3), .004)


def section(y, c, n=20):
    p = []
    for i in range(2 * n + 1):                              # open trailing edge
        x = (1 + math.cos(math.pi * i / n)) / 2
        t = .6 * (.2969 * math.sqrt(x) - .126 * x - .3516 * x**2 + .2843 * x**3 - (.1036 - .004) * x**4)
        p.append((.1 * y + c * x, y, c * (t if i <= n else -t)))
    return p


def best(f, vol, tri, fresh, tmax=2.):
    """Shortest times over a few complete runs, every one from scratch."""
    r, t0, n = None, time.perf_counter(), 0
    while n < 1 or (n < 5 and time.perf_counter() - t0 < tmax):
        fresh()
        a = time.perf_counter()
        s = f()
        b = time.perf_counter()
        v = vol(s)
        c = time.perf_counter()
        tri(s)
        d = time.perf_counter()
        q = dict(build=b - a, volume=c - b, facets=d - c, total=d - a)
        r = q if r is None else {k: min(r[k], q[k]) for k in q}
        n += 1
    return dict(r, v=v), s


def occ():
    sys.argv = [sys.argv[0], os.devnull]
    sys.path.insert(0, os.path.join(here, "..", "import"))
    M = runpy.run_path(os.path.join(here, "..", "import", "make_occ.py"), run_name="lib")
    from OCC.Core.BOPAlgo import BOPAlgo_BOP
    from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
    from OCC.Core.BRepFilletAPI import BRepFilletAPI_MakeFillet
    from OCC.Core.BRepGProp import brepgprop
    from OCC.Core.BRepMesh import BRepMesh_IncrementalMesh
    from OCC.Core.BRepTools import breptools
    from OCC.Core.GProp import GProp_GProps
    from OCC.Core.TopAbs import TopAbs_EDGE
    from OCC.Core.TopExp import TopExp_Explorer
    from OCC.Core.TopTools import TopTools_ListOfShape
    from OCC.Core.BRepAdaptor import BRepAdaptor_Curve
    from OCC.Core.GeomAbs import GeomAbs_BSplineCurve
    from OCC.Core.TopoDS import topods

    class B:
        box, cyl, cone, sphere = (staticmethod(M[n]) for n in ("box", "cyl", "cone", "sph"))
        torus = staticmethod(lambda o, z, R, r: M["K"].torus(None, o, z, R, r))
        cut, fuse, fillet = (staticmethod(M[n]) for n in ("cut", "fuse", "fillet"))

        def many(self, a, t, op):
            la, lt = TopTools_ListOfShape(), TopTools_ListOfShape()
            la.Append(a)
            for q in t:
                lt.Append(q)
            f = op()
            f.SetArguments(la)
            f.SetTools(lt)
            f.Build()
            return f.Shape()

        def cut_all(self, a, t): return self.many(a, t, BRepAlgoAPI_Cut)
        def fuse_all(self, s): return self.many(s[0], s[1:], BRepAlgoAPI_Fuse)

        def fillet_x(self, s, r):
            f, x = BRepFilletAPI_MakeFillet(s), TopExp_Explorer(s, TopAbs_EDGE)
            seen = []
            while x.More():
                e = topods.Edge(x.Current())
                if BRepAdaptor_Curve(e).GetType() == GeomAbs_BSplineCurve and not any(e.IsSame(q) for q in seen):
                    seen.append(e)
                    f.Add(r, e)
                x.Next()
            return f.Shape()

        def wing(self, n):
            return M["loft"]([M["wire"](M["spline"](section(4. * i / (n - 1), 1 - .5 * i / (n - 1))), M["line"](section(4. * i / (n - 1), 1 - .5 * i / (n - 1))[-1], section(4. * i / (n - 1), 1 - .5 * i / (n - 1))[0])) for i in range(n)])

        def hollow(self, s, t): return M["hollow"](s, -t, (.6, 4, 0))

    def vol(s):
        g = GProp_GProps()
        brepgprop.VolumeProperties(s, g, 1e-9)
        return g.Mass()

    def tri(s):
        breptools.Clean(s)
        return BRepMesh_IncrementalMesh(s, .005, False, .3)
    return B(), vol, tri, lambda s: M["count"](s, M["TopAbs_FACE"])


def sc():
    sys.path.insert(0, os.path.join(here, "..", "..", "python"))
    import structcad as S

    class B:
        def fresh(self): self.m = S.Model()
        def box(self, o, d): return self.m.box(*d, origin=o)
        def cyl(self, o, a, r, h): return self.m.cylinder(r, h, o, a)
        def cone(self, o, a, r1, r2, h): return self.m.cone(r1, r2, h, o, a)
        def sphere(self, c, r): return self.m.sphere(r, c)
        def torus(self, c, a, R, r): return self.m.torus(R, r, c, a)
        def fuse(self, a, b): return a + b
        def cut(self, a, b): return a - b
        def cut_all(self, a, t): return self.m.cut(a, t) if hasattr(self.m, "cut") else a - self.m.fuse(t)
        def fuse_all(self, s): return self.m.fuse(s)
        def fillet(self, s, r): return s.fillet(r)
        def fillet_x(self, s, r): return s.fillet(r, lambda e: e.type not in ("line", "circle"))

        def wing(self, n):
            w = []
            for i in range(n):
                p = section(4. * i / (n - 1), 1 - .5 * i / (n - 1))
                w.append(self.m.wire(self.m.spline(p), self.m.line(p[-1], p[0])))
            return self.m.loft(w)

        def hollow(self, s, t): return s.shell(t, lambda f: f.point[1] > 3.9999)
    b = B()

    def tri(s):
        for f in s.faces:                                   # kept by the model after the first time: see the total
            s.model._m.facets(f.index)
    return b, lambda s: s.volume, tri, lambda s: len(s.faces)


def compare():
    a, b = (json.load(open(f"{here}/out/{n}.json")) for n in ("occ", "sc"))
    print(f"{'':48s}{'build ms':>18s} {'volume ms':>18s} {'facets ms':>18s} {'total ms':>18s}   dV")
    print(f"{'':48s}" + f"{'OCCT':>8s}{'sC':>8s}  " * 4)
    for n, p in a.items():
        q = b.get(n, {})
        if "v" not in q or "v" not in p:
            print(f"{n:48s} {p.get('err', 'ok')[:60]} | {q.get('err', 'ok')[:60]}")
            continue
        t = "".join(f"{p[k] * 1e3:8.1f}{q[k] * 1e3:8.1f}{'*' if q[k] > p[k] else ' '} " for k in ("build", "volume", "facets", "total"))
        print(f"{n:48s}{t} {q['v'] / p['v'] - 1:+.0e} {p['f']} {q['f']}")


if __name__ == "__main__":
    if sys.argv[1] == "compare":
        compare()
        sys.exit()
    which, path, pick = sys.argv[1], os.path.abspath(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else ""
    k, vol, tri, nf = {"occ": occ, "sc": sc}[which]()
    out = {}
    for n, f in cases(k):
        if pick not in n:
            continue
        try:
            r, s = best(f, vol, tri, getattr(k, "fresh", lambda: None))
            r["f"] = nf(s)
        except Exception as e:
            r = dict(err=f"{type(e).__name__}: {e}")
        out[n] = r
        print(n, {k: round(q, 5) if isinstance(q, float) else q for k, q in r.items()}, flush=True)
        json.dump(out, open(path, "w"), indent=1)
