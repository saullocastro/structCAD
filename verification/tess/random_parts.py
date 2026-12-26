"""Triangles and default meshes of the parts of all random scripts: python random_parts.py [parts of every script] [first seed] [--part=K/N] [--limit=20] [--only=offsets,chains] [-v]

Offsets and shells (../offsets/rule.py), blends with holes and ribs (../blends/features.py), edges to round or chamfer (../blends/blend_parts.py), touching solids (../robust/sides.py), chains
of Booleans (../robust/chains.py) and random pairs (../robust/random_pairs.py). A part that its own script does not make or refuses is counted as "none". Every other part is triangulated at 1/100,
1/500 and 1/2000 of its diagonal and gets a tetrahedral mesh of 1/20 of it; every step has --limit seconds in a process of its own. The triangles have to be closed (check.py), within the
deflection by their own bound and by measurement, and may not be folded unless they are narrower than a quarter of it; the mesh has to have positive elements and the volume of the solid."""
import collections
import json
import os
import signal
import sys
import time
import warnings

here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here] + [os.path.join(here, "..", d) for d in ("offsets", "blends", "robust")]
ARGS, sys.argv = sys.argv[1:], sys.argv[:1]                 # the other scripts read them too
warnings.simplefilter("ignore")
import numpy as np  # noqa: E402
from check import examine, weights  # noqa: E402
import structcad as sc  # noqa: E402
from structcad import _core  # noqa: E402


def offsets(seed):
    import rule
    g = np.random.default_rng(seed)
    P, name, side, sharp, kind, t = rule.request(g)
    m = sc.Model()
    s = P[0].make(m)
    for p in P[1:]:
        s = s + p.make(m) if p.sign > 0 else s - p.make(m)
    if kind == "offset":
        return s.offset(side * t, joints="sharp" if sharp else "round")
    smooth = {e.index for e in s.edges if e.angle is not None and e.angle < 1e-2}
    flat = [f for f in s.faces if f.type == "plane" and not any(e.index in smooth for e in f.edges)]
    o = flat[int(g.integers(len(flat)))]
    kept = [f for f in flat if abs(np.dot(np.array(f.point) - o.point, o.normal)) < 1e-9 and np.dot(f.normal, o.normal) > .999]
    return s.shell(t, open=kept, outward=side > 0)


def features(seed):
    import features as F
    q, m = F.part(seed), sc.Model()
    s = q["base"][0][0](m)
    for f, _ in q["base"][1:]:
        s = s + f(m)
    for z, (f, _) in q["features"]:
        s = s + f(m) if z > 0 else s - f(m)
    return getattr(s, q["blend"])(q["r"], q["edge"])


def blends(seed):
    import blend_parts
    import cases_sc
    p = blend_parts.parts(seed % 90 + 1, seed // 90)[-1]
    s = cases_sc.make(sc.Model(k=p["k"], r=p["r"] * p["k"]), p)
    return getattr(s, p["op"])(s.model["r"], cases_sc.chosen(s, p))


def sides(seed):
    import sides as S
    g = np.random.default_rng(seed)
    (a, _), (b, _), _ = S.CASES[seed % len(S.CASES)]
    m = sc.Model()
    a, b = a(m), b(m).rotate(float(g.choice([0, 0, .3, 1e-3])), (0, 0, 1)).translate(*(g.normal(size=3) * g.choice([0, 1e-4, 1e-2, .2])))
    return (a - b, a + b, a & b)[seed // len(S.CASES) % 3]


def chains(seed):
    from solid_meshes import solid
    A, _, why = solid(seed, 8)
    if A is None:
        raise RuntimeError(why)
    return A


def pairs(seed):
    import random_pairs
    import rates
    a, b = rates.shapes(random_pairs.make(seed), (0, 0, 0), False)
    return (a - b, a + b, a & b)[seed % 3]


KINDS = dict(offsets=offsets, features=features, blends=blends, sides=sides, chains=chains, pairs=pairs)


def apart(f, limit):
    """What f() returns, from a process of its own; "SLOW" after `limit` seconds, "CRASH" if it dies."""
    r, w = os.pipe()
    pid = os.fork()
    if pid == 0:
        os.close(r)
        signal.signal(signal.SIGALRM, signal.SIG_DFL)
        signal.alarm(int(limit))
        try:
            q = f()
        except Exception as e:  # noqa: BLE001
            q = dict(fault=f"{type(e).__name__}: {e}"[:300])
        os.write(w, json.dumps(q).encode()[:60000])
        os._exit(0)
    os.close(w)
    q = b""
    while b := os.read(r, 65536):
        q += b
    os.close(r)
    s = os.waitpid(pid, 0)[1]
    return json.loads(q) if q else dict(fault="SLOW" if s == signal.SIGALRM else f"CRASH signal {s}")


def far(s, d):
    """Largest distance of the triangles from dense points of the faces: where a face folds, the projection of check.py can end on the wrong sheet."""
    from scipy.spatial import cKDTree
    m, top = s.model._m, 0.
    T = _core.tessellate(m, s._b, d, .35)
    for i, f in enumerate(T.faces.tolist()):
        if m.face_info(f)["type"] == "plane":
            continue
        q = T.points[T.point_start[i]:T.point_start[i + 1]][T.triangles[T.triangle_start[i]:T.triangle_start[i + 1]]]
        Y = np.einsum("wk,tkj->twj", weights(6), T.nodes[q]).reshape(-1, 3)
        a = np.linalg.norm(_core.surface_points(m, f, Y)[1] - Y, axis=1)
        bad = a > d * (1 + 1e-6)
        if not bad.any():
            continue
        S = _core.surface_data(m, f)
        if S["type"] != "nurbs":
            return float(a.max() / d)
        c = np.stack(np.meshgrid(*(np.linspace(S[k][0], S[k][-1], 1200) for k in ("ku", "kv"))), -1).reshape(-1, 2)
        Z = np.asarray(_core.surface_at(m, f, c[np.asarray(_core.in_outline(m, f, c))], True)[0])
        top = max(top, float(np.minimum(cKDTree(Z).query(Y[bad])[0], a[bad]).max() / d))
    return top


def triangles(s, k):
    d = float(np.linalg.norm(s.bbox[1] - s.bbox[0])) / k
    c = time.perf_counter()
    s.tessellate(d)
    q = dict(s=time.perf_counter() - c)
    r = examine(s, d)
    if r["dev"] > 1 + 1e-6:
        r["dev"] = far(s, d)
    why = [f"{n} {r[n]:.4g}" for n, top in (("open", 0), ("same", 0), ("bound", 1 + 1e-6), ("dev", 1 + 1e-3)) if r[n] > top]
    if r["fold"]:
        T = _core.tessellate(s.model._m, s._b, d, .35)
        for i in range(len(T.faces)):
            t, v, n = T.triangles[T.triangle_start[i]:T.triangle_start[i + 1]], T.points[T.point_start[i]:T.point_start[i + 1]], T.normals[T.point_start[i]:T.point_start[i + 1]]
            P = T.nodes[v[t]]
            A = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
            L = (np.linalg.norm(A, axis=1) / np.linalg.norm(P - np.roll(P, 1, 1), axis=2).max(1))[((A[:, None] * n[t]).sum(2) <= 0).any(1)]
            if len(L) and L.max() > d / 4:
                why.append(f"folded triangles of face {T.faces[i]}, {L.max() / d:.3g} wide")
                break
    return dict(q, fault=", ".join(why)) if why else q


def mesh(s):
    c = time.perf_counter()
    h = float(np.linalg.norm(s.bbox[1] - s.bbox[0])) / 20
    M = s.mesh(h)
    q = dict(s=time.perf_counter() - c)
    x = M.nodes[M.cells["tet4"]]
    v = np.einsum("ij,ij->i", x[:, 1] - x[:, 0], np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0])) / 6
    off = abs(v.sum() / s.volume - 1)
    return dict(q, fault=f"{(v <= 0).sum()} elements turned over") if (v <= 0).any() else dict(q, fault=f"volume off by {off:.3g}") if off > .1 and off * s.volume > .02 * s.area * h else q


if __name__ == "__main__":
    opt = dict(a[2:].split("=") for a in ARGS if a.startswith("--"))
    n, first = [int(a) for a in ARGS if not a.startswith("-")] + [100, 1][len([a for a in ARGS if not a.startswith("-")]):]
    k, parts = map(int, opt.get("part", "1/1").split("/"))
    limit, count, worst = float(opt.get("limit", 20)), collections.Counter(), {}
    for kind in opt.get("only", ",".join(KINDS)).split(","):
        for seed in range(first + k - 1, first + n, parts):
            signal.alarm(int(limit))                        # making the part is not the subject here
            signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(RuntimeError("slow to make")))
            try:
                s = KINDS[kind](seed)
                if not s.solids:
                    raise RuntimeError("empty")
            except Exception as e:  # noqa: BLE001
                count[kind + " none"] += 1
                if "-v" in ARGS:
                    print(json.dumps(dict(kind=kind, seed=seed, none=f"{type(e).__name__}: {e}"[:160])), flush=True)
                continue
            finally:
                signal.alarm(0)
            count[kind + " parts"] += 1
            for name, f in [(f"1/{q}", lambda q=q: triangles(s, q)) for q in (100, 500, 2000)] + [("mesh", lambda: mesh(s))]:
                q = apart(f, limit)
                worst[name] = max(worst.get(name, (0,)), (round(q.get("s", limit), 2), kind, seed))
                if q.get("fault"):
                    count[f"{kind} {name} FAILED"] += 1
                    print(json.dumps(dict(kind=kind, seed=seed, step=name, **q)), flush=True)
    print(json.dumps(dict(count=dict(count), slowest=worst)))
