"""Random parts of blend_parts.py in structCAD: python cases_sc.py OUT.json [root of another checkout] [--part=1/3] [--large] [--ends]. Volumes, areas, derivatives and types of
faces are written for compare.py; method="general" is run as well where the exact blends are compared with it."""
import json
import math
import os
import sys
import time
import warnings
here = os.path.dirname(os.path.abspath(__file__))
args = [a for a in sys.argv[1:] if not a.startswith("--")]
sys.path[:0] = [here, os.path.join(args[1] if len(args) > 1 else os.path.join(here, "..", ".."), "python")]
from blend_parts import parts  # noqa: E402
import structcad as sc  # noqa: E402


def make(m, p):
    """The part with all lengths times the parameter k; r is the parameter of the blends."""
    k, s = m["k"], None
    for sign, shape, v in p["solids"]:
        if shape == "box":
            q = m.box(*(k * (v[i + 3] - v[i]) for i in range(3)), origin=[k * x for x in v[:3]])
        elif shape == "cyl":
            q = m.cylinder(k * v[3], k * v[4], origin=[k * x for x in v[:3]])
        elif shape == "cone":
            q = m.cone(k * v[3], k * v[7], k * (v[6] - v[2]), origin=[k * x for x in v[:3]])
        elif shape == "axis":
            q = m.cylinder(k * v[6], k * v[7] * sum(x * x for x in v[3:6])**.5, origin=[k * x for x in v[:3]], axis=v[3:6])
        elif shape == "sphere":
            q = m.sphere(k * v[3], center=[k * x for x in v[:3]])
        elif shape == "outline":
            a, c = ([(k * x, k * y, 0) for x, y in w] for w in v[:2])
            b = a[1:] + a[:1]
            flat = [math.hypot(*(2 * y - x - z for x, y, z in zip(v[0][i], v[1][i], v[0][(i + 1) % len(a)]))) < 1e-9 for i in range(len(a))]
            q = m.face(m.wire(*(m.line(x, z) if f else m.arc3(x, y, z) for x, y, z, f in zip(a, c, b, flat)))).extrude(k * v[2])
        else:
            q = m.polygon([(k * x, k * y, 0) for x, y in v[0]]).extrude(k * v[1])
        s = q if s is None else s + q if sign == "+" else s - q
    return s


def chosen(s, p):
    """Edges nearest to the points."""
    r = []
    E = [(e, [e.point_at(i / 24) for i in range(25)]) for e in s.edges]
    for x in p["edges"]:
        x = [p["k"] * c for c in x]
        near = []
        for e, q in E:
            for a, b in zip(q, q[1:]):
                d = [t - u for t, u in zip(b, a)]
                w = min(1, max(0, sum((t - u) * c for t, u, c in zip(x, a, d)) / sum(c * c for c in d)))
                near.append((sum((t - u - w * c)**2 for t, u, c in zip(x, a, d))**.5, e.index, e))
        d, _, e = min(near)
        if d < 1e-2 * p["k"] and e not in r:                # a hole in the middle can have removed the edge
            r.append(e)
    return r


def run(p, method):
    m = sc.Model(k=p["k"], r=p["r"] * p["k"])
    b = make(m, p)
    e = chosen(b, p)
    old, c, t = {f.index for f in b.faces}, m._m.counts()[2], time.perf_counter()
    try:
        s = b.fillet(m["r"], e, method=method) if p["op"] == "fillet" else b.chamfer(m["r"], e)
        t, new = time.perf_counter() - t, m._m.counts()[2] - c
        v = s.measure()
        return dict(volume=v["measure"], area=s.area, dvolume=list(v["d_measure"]), types=sorted(f.type for f in s.faces), blends=len(s.faces_with(p["op"])), time=t, n=len(e),
                    before=b.volume, in_place=new == sum(f.index not in old for f in s.faces), degenerate=sorted(s.degenerate_parameters()))
    except (ValueError, RuntimeError) as x:
        return dict(refused=str(x)[:200], n=len(e))


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    i, n = next((map(int, a[7:].split("/")) for a in sys.argv if a.startswith("--part=")), (1, 1))
    r = {}
    for p in parts()[i - 1::n]:
        r[p["name"]] = dict(p, result=run(p, None), general=run(p, "general") if p["op"] == "fillet" and len(args) == 1 else None)
    json.dump(r, open(args[0] + (f".{i}" if n > 1 else ""), "w"))
