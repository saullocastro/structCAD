"""The requests of typical.py in structCAD: python typical_sc.py OUT.json [words] [--root=another checkout] [--part=1/3] [--step=folder]. Written are volume, area, derivatives
of the volume, their error against rebuilt parts, defects found by check() and the time. The STEP files are
read by typical_occ.py, which samples the surfaces of both programs."""
import inspect
import json
import os
import sys
import time
import warnings
here = os.path.dirname(os.path.abspath(__file__))
opt = {a[2:].split("=")[0]: a.split("=")[-1] for a in sys.argv if a.startswith("--")}
args = [a for a in sys.argv[1:] if not a.startswith("--")]
sys.path[:0] = [here, os.path.join(opt.get("root", os.path.join(here, "..", "..")), "python")]
import structcad as sc  # noqa: E402
import typical  # noqa: E402


class K:
    """The methods used by typical.py. The numbers may be parameters. `blend`: seconds in the operations that are compared."""
    def __init__(self, m):
        self.m, self.blend, self.steps = m, 0., 0

    num = staticmethod(lambda x: float(getattr(x, "value", x)))
    sin, cos = staticmethod(sc.sin), staticmethod(sc.cos)

    def box(self, x0, y0, z0, x1, y1, z1):
        return self.m.box(x1 - x0, y1 - y0, z1 - z0, origin=(x0, y0, z0))

    def cylinder(self, o, r, h, axis=(0, 0, 1)):
        return self.m.cylinder(r, h, origin=o, axis=axis)

    def sphere(self, c, r):
        return self.m.sphere(r, center=c)

    def polyhedron(self, p, f):
        return self.m.polyhedron(p, f)

    def wire(self, p, at):
        """Lines and arcs: a point, then points, ("line", point) or ("arc", point between, end)."""
        c, a = [], at(p[0])
        for q in p[1:]:
            q = q if isinstance(q[0], str) else ("line", q)
            b = at(q[-1])
            c.append(self.m.line(a, b) if q[0] == "line" else self.m.arc3(a, at(q[1]), b))
            a = b
        return self.m.wire(*c)

    def closed(self, p):
        return p if any(isinstance(q[0], str) for q in p) else p + p[:1]

    def prism(self, p, z, h):
        return self.m.face(self.wire(self.closed(p), lambda q: (q[0], q[1], z))).extrude((0, 0, h))

    def prism_y(self, p, y, t):
        """Prism along y over an outline in x and z."""
        return self.m.face(self.wire(self.closed(p), lambda q: (q[0], y, q[1]))).extrude((0, t, 0))

    def sheet(self, p, d):
        return self.wire(p, tuple).extrude(d)

    def sheets(self, p, d, p2, d2):
        return self.sheet(p, d).fragment(self.sheet(p2, d2))

    fuse = staticmethod(lambda a, b: a + b)
    cut = staticmethod(lambda a, b: a - b)
    join = staticmethod(lambda a, b: a.fragment(b))         # two solids with a common face

    def edges(self, s, points):
        return self.nearest(s, points, "edges", lambda e: [e.point_at(i / 48) for i in range(49)])

    @classmethod
    def nearest(cls, s, points, what, at):
        r, E = [], [(e, at(e)) for e in getattr(s, what)]
        for x in points:
            x, best = [cls.num(c) for c in x], (1e300, None)
            for e, q in E:
                for a, b in zip(q, q[1:]):
                    d = [t - u for t, u in zip(b, a)]
                    w = min(1, max(0, sum((t - u) * c for t, u, c in zip(x, a, d)) / sum(c * c for c in d)))
                    best = min(best, (sum((t - u - w * c)**2 for t, u, c in zip(x, a, d))**.5, e.index, e), key=lambda q: q[0])
            if best[0] > .5:
                raise KeyError(f"no edge at {x}")
            r += [] if best[2] in r else [best[2]]
        return r

    def face_at(self, s, points):
        r = []
        for x in points:
            x = [self.num(c) for c in x]
            d = s.distances([x])
            assert abs(d.value[0]) < 1e-6 and d.entity[0] in s.faces, f"no face at {x}"
            r.append(d.entity[0])
        return r

    def timed(self, f):
        t = time.perf_counter()
        try:
            return f()
        finally:
            self.blend, self.steps = self.blend + time.perf_counter() - t, self.steps + 1

    def fillet(self, s, *sets):
        E = [(r, self.edges(s, p)) for r, p in sets]
        if len(E) == 1:
            return self.timed(lambda: s.fillet(E[0][0], E[0][1]))
        if "dict" in inspect.getdoc(sc.Shape.fillet).split("Returns")[0]:
            return self.timed(lambda: s.fillet({tuple(e): r for r, e in E}))
        for r, p in sets:                                   # before: one step for each radius, in the order of the request
            e = self.edges(s, p)
            s = self.timed(lambda: s.fillet(r, e))
        return s

    def chamfer(self, s, *sets):
        for c, p in sets:
            e = self.edges(s, p)
            s = self.timed(lambda: s.chamfer(c, e))
        return s

    def draft(self, s, a, faces, plane, d, other=None):
        f = self.face_at(s, faces)
        return self.timed(lambda: s.draft(a, f, plane if isinstance(plane, sc.Shape) else (plane, d), direction=d, other=other))

    def shell(self, s, t, open):
        f = self.face_at(s, open)
        return self.timed(lambda: s.shell(t, open=f))

    def offset(self, s, d, round=False):
        return self.timed(lambda: s.offset(d, joints="round" if round else "sharp"))

    def thicken(self, s, t, inside):
        r = self.timed(lambda: s.thicken(t, "above"))
        return r if r.contains(inside) > 0 else s.thicken(t, "below")


def run(name, c, folder):
    p, r = c["p"], {}

    def build(q):
        k = K(sc.Model(**q))
        return c["make"](k, **{n: k.m[n] for n in q}), k
    try:
        s, k = build(p)
        v = s.measure()
        r = dict(volume=v["measure"], area=s.area, d=list(v["d_measure"]), time=k.blend, steps=k.steps, faces=len(s.faces), solids=len(s.solids), info={a: float(b) for a, b in s.info.items() if isinstance(b, (int, float))})
        r["defects"] = [str(x)[:200] for x in s.check()][:3]
        r["accidental"] = sorted(s.degenerate_parameters())
        err = []
        for i, n in enumerate(p):                           # central differences of rebuilt parts, extrapolated
            h = 1e-3 * abs(p[n])
            try:
                f = [build(dict(p, **{n: p[n] + z * h}))[0].volume for z in (-2, -1, 1, 2)]
                err.append(abs((8 * (f[2] - f[1]) - f[3] + f[0]) / (12 * h) - v["d_measure"][i]) / max(1, abs(v["d_measure"][i]), 1e-3 * r["volume"] / abs(p[n])))
            except (ValueError, RuntimeError, KeyError) as x:
                err.append(str(x)[:160])
        r["gradient"] = err
        if folder:
            s.export(os.path.join(folder, name + ".step"))
    except (ValueError, RuntimeError, KeyError, AssertionError, NotImplementedError) as x:
        r["refused"] = f"{type(x).__name__}: {str(x)[:400]}"
    return r


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    i, n = map(int, opt.get("part", "1/1").split("/"))
    names = [c for c in typical.CASES if len(args) < 2 or any(w in c for w in args[1:])]
    R = {}
    for c in names[i - 1::n]:
        t = time.perf_counter()
        R[c] = run(c, typical.CASES[c], opt.get("step"))
        q = R[c]
        print(f"{c:28s} {time.perf_counter() - t:6.1f} s ", q.get("refused") or f"{q['volume']:.8f} gradient {q.get('gradient')} {q.get('defects') or ''} {q.get('accidental') or ''}", flush=True)
    json.dump(R, open(args[0] + (f".{i}" if n > 1 else ""), "w"))
