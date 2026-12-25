"""Random corners of 3 to 6 edges with convex and concave edges: a box whose top consists of plane wedges around one point. The complement in a taller
box has the same edges with the other signs, and blends of the same size leave the same surface between the two: their volumes add up to the
box, whatever the kernel does at the corner. That is the check that does not need another kernel.

corners.py sc|occ first last writes one line of JSON per part; compare_corners.py compares them."""
import json
import math
import random
import sys
import time


def part(seed):
    """Points, faces of the part, faces of the complement, size of the blend and kind of blend."""
    g = random.Random(seed)
    n = g.choice((3, 4, 4, 4, 5, 5, 6))
    while True:
        w = sorted(g.uniform(0, 2 * math.pi) for _ in range(n))
        gap = [(w[(i + 1) % n] - w[i]) % (2 * math.pi) for i in range(n)]
        if min(gap) > .45 and max(gap) < 2.7 and all(abs(math.remainder(a - math.pi / 4, math.pi / 2)) > .12 for a in w):
            break
    slope = [g.uniform(-.7, .7) for _ in range(n)]
    P, ring = [(0, 0, 0)], []
    for i in range(n):                                      # around the box: ends of the edges and corners of the box in the wedges
        c, s = math.cos(w[i]), math.sin(w[i])
        k = 1 / max(abs(c), abs(s))
        P.append((k * c, k * s, k * slope[i]))
    X = []
    for i in range(n):
        a, b, j = P[1 + i], P[1 + (i + 1) % n], []
        for q in (math.pi / 4 + k * math.pi / 2 for k in range(8)):
            if w[i] < q < w[i] + gap[i]:
                x, y = math.copysign(1, math.cos(q)), math.copysign(1, math.sin(q))
                d = a[0] * b[1] - a[1] * b[0]
                u, v = (x * b[1] - y * b[0]) / d, (a[0] * y - a[1] * x) / d
                P.append((x, y, u * a[2] + v * b[2]))
                j.append(len(P) - 1)
        X.append(j)
        ring += [1 + i] + j
    top = [[0, 1 + i, *X[i], 1 + (i + 1) % n] for i in range(n)]

    def closed(z):
        Q, F, box = list(P), [list(f) for f in top], [i for i in ring if abs(abs(P[i][0]) - 1) < 1e-12 and abs(abs(P[i][1]) - 1) < 1e-12]
        low = {}
        for i in box:
            Q.append((P[i][0], P[i][1], z))
            low[i] = len(Q) - 1
        for a, b in zip(box, box[1:] + box[:1]):
            s, k = [a], ring.index(a)
            while s[-1] != b:
                k = (k + 1) % len(ring)
                s.append(ring[k])
            F.append(s + [low[b], low[a]])
        F.append([low[i] for i in box])
        return Q, F
    return dict(seed=seed, n=n, r=g.uniform(.03, .1), op="fillet" if seed % 3 else "chamfer", low=closed(-3), high=closed(3))


def sc_volume(Q, F, op, r):
    import structcad as sc
    m = sc.Model(r=r)
    s = m.polyhedron(Q, F)
    E = [e for e in s.edges if any(max(map(abs, v.point)) < 1e-12 for v in e.vertices)]
    t = time.perf_counter()
    q = getattr(s, op)(m["r"], E)
    t = time.perf_counter() - t
    if q.check():
        raise ValueError(f"check: {q.check()}")
    return dict(v=q.volume, ms=1e3 * t, **q.info)


def occ_volume(Q, F, op, r):
    from OCC.Core.BRep import BRep_Tool
    from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeSolid, BRepBuilderAPI_Sewing
    from OCC.Core.BRepCheck import BRepCheck_Analyzer
    from OCC.Core.BRepFilletAPI import BRepFilletAPI_MakeChamfer, BRepFilletAPI_MakeFillet
    from OCC.Core.BRepGProp import brepgprop
    from OCC.Core.GProp import GProp_GProps
    from OCC.Core.TopAbs import TopAbs_EDGE, TopAbs_SHELL, TopAbs_VERTEX
    from OCC.Core.TopExp import TopExp_Explorer
    from OCC.Core.TopoDS import topods
    from OCC.Core.gp import gp_Pnt

    def vol(s):
        g = GProp_GProps()
        brepgprop.VolumeProperties(s, g, 1e-10)
        return g.Mass()
    sew = BRepBuilderAPI_Sewing(1e-7)
    for f in F:
        w = BRepBuilderAPI_MakePolygon()
        for i in f:
            w.Add(gp_Pnt(*map(float, Q[i])))
        w.Close()
        sew.Add(BRepBuilderAPI_MakeFace(w.Wire()).Face())
    sew.Perform()
    shell = topods.Shell(TopExp_Explorer(sew.SewedShape(), TopAbs_SHELL).Current())
    s = BRepBuilderAPI_MakeSolid(shell).Solid()
    if vol(s) < 0:
        s = BRepBuilderAPI_MakeSolid(topods.Shell(shell.Reversed())).Solid()
    f, seen = (BRepFilletAPI_MakeFillet if op == "fillet" else BRepFilletAPI_MakeChamfer)(s), []
    x = TopExp_Explorer(s, TopAbs_EDGE)
    while x.More():
        e = topods.Edge(x.Current())
        x.Next()
        y, on = TopExp_Explorer(e, TopAbs_VERTEX), False
        while y.More():
            on |= BRep_Tool.Pnt(topods.Vertex(y.Current())).Distance(gp_Pnt(0, 0, 0)) < 1e-9
            y.Next()
        if on and not any(e.IsSame(q) for q in seen):
            seen.append(e)
            f.Add(r, e)
    t = time.perf_counter()
    f.Build()
    t = time.perf_counter() - t
    if not f.IsDone():
        raise ValueError("not done")
    return dict(v=vol(f.Shape()), ms=1e3 * t, valid=bool(BRepCheck_Analyzer(f.Shape()).IsValid()))


if __name__ == "__main__":
    run = dict(sc=sc_volume, occ=occ_volume)[sys.argv[1]]
    for seed in range(int(sys.argv[2]), int(sys.argv[3])):
        p = part(seed)
        r = dict(seed=seed, n=p["n"], op=p["op"], r=p["r"])
        for k in ("low", "high"):
            try:
                r[k] = run(*p[k], p["op"], p["r"])
            except (ValueError, RuntimeError) as x:
                r[k] = dict(error=str(x)[:200])
        print(json.dumps(r), flush=True)
