"""`Model.cells` against OCCT's cells builder (BOPAlgo_CellsBuilder) on the assemblies of assemblies.py:

    python cells_occ.py FROM TO > cells.jsonl          # structCAD: shapes, rules, volumes of the materials, ms
    REF_PYTHON cells_occ.py compare cells.jsonl        # OCCT: the same with AddToResult(take, avoid, material); prints differences and the sums

OCCT adds a cell to the first material that takes it as well (later additions of the same cell are ignored). Its time includes the general fuse, as ours. Volumes of boxes are also compared with exact ones."""
import json
import os
import sys
import time

here = os.path.dirname(os.path.abspath(__file__))


def ours(a, b):
    sys.path.insert(0, here)
    import assemblies as A
    import numpy as np
    import structcad as sc
    for seed in range(a, b):
        g = np.random.default_rng(seed)
        P, B, boxes, grid = A.primitives(g)
        Q = P + B
        rules = {str(i): [([int(x) for x in g.choice(len(Q), g.integers(1, 3), replace=False)], [int(x) for x in g.choice(len(Q), g.integers(0, 3), replace=False)]) for _ in range(g.integers(1, 3))] for i in (1, 2, 3)}
        m = sc.Model()
        S = [A.make(m, q) for q in Q]
        t = time.perf_counter()
        r = m.cells(S, {k: [(tuple(p), tuple(q)) for p, q in v] for k, v in rules.items()})
        t = time.perf_counter() - t
        v = {k: sum(s.volume for s, n in zip(r.solids, r.info["materials"]) if n == k) for k in rules}
        e = A.exact(Q, 0, 0., lambda k: next((n for n, w in rules.items() if any(all(k >> i & 1 for i in p) and not any(k >> i & 1 for i in q) for p, q in w)), None)) if boxes else None
        print(json.dumps(dict(seed=seed, shapes=Q, rules=rules, volumes=v, exact=e, solids=len(r.solids), ms=t * 1e3)), flush=True)


def occt(path):
    from OCC.Core import BOPAlgo, BRepGProp, BRepPrimAPI, GProp, TopTools
    from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pnt
    from OCC.Core.TopAbs import TopAbs_SOLID
    from OCC.Core.TopExp import TopExp_Explorer

    def make(q):
        k, o, d, axis = q
        x = gp_Ax2(gp_Pnt(*o), gp_Dir(*axis))
        return (BRepPrimAPI.BRepPrimAPI_MakeBox(gp_Pnt(*o), *d) if k == "box" else BRepPrimAPI.BRepPrimAPI_MakeCylinder(x, d[0] / 2, d[1]) if k == "cylinder"
                else BRepPrimAPI.BRepPrimAPI_MakeSphere(gp_Pnt(*o), d[0] / 2) if k == "sphere" else BRepPrimAPI.BRepPrimAPI_MakeCone(x, d[0] / 2, 0, d[1])).Shape()

    def volume(s):
        p = GProp.GProp_GProps()
        BRepGProp.brepgprop.VolumeProperties(s, p, 1e-10)
        return p.Mass()

    def count(s):
        e, n = TopExp_Explorer(s, TopAbs_SOLID), 0
        while e.More():
            n += 1
            e.Next()
        return n
    n = differ = ours_off = occt_off = failed = 0
    T = [0., 0.]
    for line in open(path):
        c = json.loads(line)
        S = [make(q) for q in c["shapes"]]
        v = {}
        t = time.perf_counter()
        b = BOPAlgo.BOPAlgo_CellsBuilder()
        for s in S:
            b.AddArgument(s)
        b.Perform()
        for k, rule in c["rules"].items():
            for p, q in rule:
                L, N = TopTools.TopTools_ListOfShape(), TopTools.TopTools_ListOfShape()
                for i in p:
                    L.Append(S[i])
                for i in q:
                    N.Append(S[i])
                b.AddToResult(L, N, int(k), False)
            v[k] = b.Shape()
        b.RemoveInternalBoundaries()
        t = time.perf_counter() - t
        n += 1
        if b.HasErrors():
            failed += 1
            print("OCCT failed", c["seed"])
            continue
        T = [T[0] + c["ms"], T[1] + t * 1e3]
        total = volume(b.Shape())
        mine, solids = sum(c["volumes"].values()), count(b.Shape())
        if abs(total - mine) > 1e-6 or solids != c["solids"]:
            differ += 1
            print(f"seed {c['seed']}: volume {mine:.9f}, OCCT {total:.9f}" + (f", exact {sum(c['exact'].values()):.9f}" if c["exact"] is not None else "") + f"; solids {c['solids']}, OCCT {solids}")
        if c["exact"] is not None:
            w = sum(c["exact"].values())
            ours_off += any(abs(c["volumes"][k] - c["exact"].get(k, 0.)) > 1e-9 for k in c["volumes"])
            occt_off += abs(total - w) > 1e-9
    print(f"{n} cases, {differ} different, OCCT failed {failed}; boxes off the exact volume: {ours_off}, OCCT {occt_off}; {T[0] / n:.1f} ms, OCCT {T[1] / n:.1f} ms on average")


if __name__ == "__main__":
    occt(sys.argv[2]) if sys.argv[1] == "compare" else ours(int(sys.argv[1]), int(sys.argv[2]))
