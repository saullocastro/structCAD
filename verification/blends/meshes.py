"""Meshes of the parts of features.py, shared.py and drafts_blended.py: python meshes.py [number of each] [first seed] [--sizes=4,1.5] [--orders=1,2] [--only=shared] [-v]

A part counts if it can be made. The mesh has to have the volume of the part within the error of its chords, no inverted element and a closed surface, and solids that share a
face have to have the same triangles on it: every triangle of the tetrahedra is used once (outside, or a crack) or twice, and the ones used once must have the area of the outer faces."""
import json
import os
import sys
import time
import warnings
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import drafts_blended  # noqa: E402
import features  # noqa: E402
import shared  # noqa: E402
from features import sc  # noqa: E402


def make(kind, seed):
    if kind == "drafts":
        q = drafts_blended.part(seed)
        return drafts_blended.make(q, sc.Model(**{k: q[k] for k in ("r", "r2", "a")}), True)[0], q["name"]
    if kind == "features":
        q = features.part(seed)
        m = sc.Model()
        s = q["base"][0][0](m)
        for f, _ in q["base"][1:]:
            s = s + f(m)
        for z, (f, _) in q["features"]:
            s = s + f(m) if z > 0 else s - f(m)
        return getattr(s, q["blend"])(q["r"], q["edge"]), q["name"]
    q, kept = shared.part(seed), []
    m = sc.Model(r=q["r"])
    P = [f(m) for f, _ in q["solids"]]
    s = P[0]
    for p in P[1:]:
        s = s.fragment(p)
    near = lambda e: any(np.min(np.linalg.norm([np.subtract(e.point_at(i / 48), p) for i in range(49)], axis=1)) < .7 and abs(e.midpoint[2] - p[2]) < 1e-6 and abs(e.point_at(.3)[2] - p[2]) < 1e-6 for p in q["at"])
    kept = [e for e in s.edges if near(e) and (len(q["at"]) != 1 or abs(e.midpoint[0]) < 1e-6)]
    return getattr(s, q["blend"])(m["r"], kept), q["name"]


def surface(M, order):
    """Area of the triangles of the tetrahedra that are used once, and the number used more than twice; corners only."""
    T = np.concatenate([np.asarray(c)[:, :4] for k, c in M.cells.items() if k.startswith("tet")])
    F = np.sort(np.concatenate([T[:, [0, 1, 2]], T[:, [0, 1, 3]], T[:, [0, 2, 3]], T[:, [1, 2, 3]]]), axis=1)
    F, n = np.unique(F, axis=0, return_counts=True)
    X = np.asarray(M.nodes)
    A = .5 * np.linalg.norm(np.cross(X[F[:, 1]] - X[F[:, 0]], X[F[:, 2]] - X[F[:, 0]]), axis=1)
    return A[n == 1].sum(), int((n > 2).sum())


def run(kind, seed, h, order):
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s, name = make(kind, seed)
    except (ValueError, RuntimeError) as e:
        return dict(r="no part", msg=str(e)[:100])
    t = time.perf_counter()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            M = s.mesh(h, order=order)
    except (ValueError, RuntimeError) as e:
        return dict(r="refused", msg=str(e)[:200], name=name)
    t = time.perf_counter() - t
    count = {}
    for S in s.solids:
        for f in S.faces:
            count[f.index] = count.get(f.index, 0) + 1
    A, many = surface(M, order)
    outside = sum(f.area for f in s.faces if count.get(f.index) == 1)
    d = dict(r="ok", name=name, t=round(t, 3), n=len(M.nodes), inv=int(M.n_inverted()), ang=round(min(M._m.smallest_dihedral(i)[0] for i in range(len(s.solids))), 2),
             err=float(f"{M.measure() / s.volume - 1:.1e}"), area=float(f"{A / outside - 1:.1e}"), common=sum(c > 1 for c in count.values()))
    if d["inv"] or many or abs(d["area"]) > .03 or abs(d["err"]) > .03:
        d["r"] = "WRONG"
    return d


if __name__ == "__main__":
    a = [int(x) for x in sys.argv[1:] if x[0] != "-"]
    q = dict(x[2:].split("=") for x in sys.argv[1:] if x[:2] == "--")
    n, first = a[0] if a else 20, a[1] if len(a) > 1 else 0
    R = []
    for kind in q.get("only", "features,shared,drafts").split(","):
        for i in range(first, first + n):
            for h in q.get("sizes", "4,1.5").split(","):
                for order in q.get("orders", "1,2").split(","):
                    r = dict(kind=kind, seed=i, h=float(h), o=int(order), **run(kind, i, float(h), int(order)))
                    R.append(r)
                    if "-v" in sys.argv or r["r"] in ("refused", "WRONG"):
                        print(json.dumps(r), flush=True)
        S = [r for r in R if r["kind"] == kind and r["r"] in ("ok", "WRONG")]
        c = {w: sum(r["r"] == w for r in R if r["kind"] == kind) for w in ("ok", "refused", "WRONG", "no part")}
        print(kind, c, "smallest angle %.2f, median %.1f; volume at most %.1e off; %d with common faces; %.1f s" % (
            min(r["ang"] for r in S), np.median([r["ang"] for r in S]), max(abs(r["err"]) for r in S), sum(r["common"] > 0 for r in S), sum(r["t"] for r in S)), flush=True)
