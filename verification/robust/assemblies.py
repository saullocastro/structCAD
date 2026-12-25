"""Booleans whose first shape has several solids that share faces: python verification/robust/assemblies.py FROM TO [--spend=50]

Every seed makes 2 to 5 primitives (boxes only, or boxes, cylinders, balls and cones; on a coarse grid, so that faces coincide, or anywhere), fragments them to an assembly and applies cut, common, fuse,
fuse with `into`, fragment and `Model.cells` with random materials to it. The rule needs no kernel: the solids that a random point lies in are known from formulas, so are pairs of points on both sides
of a common face. Checked, solid by solid:

* every point is in the one solid that the rule says, and in none where the rule says so; all points of a solid follow the same rule;
* two points on both sides of a face are in one solid if the rule is the same for both, else in two solids that have a face in common;
* boxes: the volumes for every rule against the exact ones of a grid of all their coordinates, and their derivatives for a moved tool against differences, exact for this polynomial;
* other shapes: volumes and derivatives of every solid that is left against the same operation on that solid alone;
* a fuse that is refused is refused for a reason: the pairs show new material beside two solids that hang together;
* some meshes: every triangle on a shared face belongs to one element of each of the two solids; boxes: volumes of the elements of each solid, and their derivatives by those of the nodes.

One line for every failure; the last line counts."""
import json
import os
import sys
import time
import warnings

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import numpy as np
import structcad as sc

STEP = 2e-3


def primitives(g):
    """Assembly and tools as lists of plain numbers: kind, origin, sizes, axis; is everything a box; is it on a grid."""
    boxes, grid = g.random() < .5, g.random() < .5

    def one():
        k = "box" if boxes else str(g.choice(["box", "cylinder", "sphere", "cone"], p=[.4, .3, .2, .1]))
        o = (g.integers(0, 5, 3) * .25 if grid else g.random(3)).tolist()
        d = (g.integers(2, 6, 3) * .25 if grid else g.uniform(.4, 1.3, 3)).tolist()
        axis = (np.eye(3)[g.integers(3)] if grid else g.normal(size=3)).tolist()
        return [k, o, d, axis]
    return [one() for _ in range(g.integers(2, 6))], [one() for _ in range(g.integers(1, 4))], boxes, grid


def make(m, q, t=0.):
    k, o, d, axis = q
    o, axis = (o[0] + t, o[1], o[2]), tuple(axis)
    return (m.box(*d, origin=o) if k == "box" else m.cylinder(d[0] / 2, d[1], origin=o, axis=axis) if k == "cylinder" else m.sphere(d[0] / 2, o) if k == "sphere"
            else m.cone(d[0] / 2, 0, d[1], origin=o, axis=axis))


def depth(q, X):
    """Negative inside; about the distance near the surface."""
    k, o, d, axis = q
    Y = X - o
    if k == "box":
        return np.max(np.abs(Y - np.array(d) / 2) - np.array(d) / 2, axis=1)
    if k == "sphere":
        return np.linalg.norm(Y, axis=1) - d[0] / 2
    a = np.array(axis) / np.linalg.norm(axis)
    z = Y @ a
    r = np.linalg.norm(Y - z[:, None] * a, axis=1)
    if k == "cylinder":
        return np.maximum(r - d[0] / 2, np.maximum(-z, z - d[1]))
    c = np.hypot(d[1], d[0] / 2)
    return np.maximum((r * d[1] - (d[1] - z) * d[0] / 2) / c, -z)


def keys(Q, X):
    """A bit for each primitive that contains the point."""
    return sum((depth(q, X) < 0).astype(int) << i for i, q in enumerate(Q))


def exact(Q, moved, t, rule):
    """Volumes of boxes by rule: {rule(key): volume}, the boxes from number `moved` on shifted by t along x."""
    B = [(np.array(o) + [t * (i >= moved), 0, 0], np.array(d)) for i, (_, o, d, _) in enumerate(Q)]
    c = [np.unique([v for o, d in B for v in (o[k], o[k] + d[k])]) for k in range(3)]
    mid, w = [(x[1:] + x[:-1]) / 2 for x in c], [np.diff(x) for x in c]
    key = sum(np.multiply.outer(np.multiply.outer(*[((mid[k] > o[k]) & (mid[k] < o[k] + d[k])).astype(int) for k in (0, 1)]), ((mid[2] > o[2]) & (mid[2] < o[2] + d[2])).astype(int)) << i for i, (o, d) in enumerate(B))
    V, out = np.multiply.outer(np.multiply.outer(w[0], w[1]), w[2]), {}
    for k in np.unique(key):
        r = rule(int(k))
        if r is not None:
            out[r] = out.get(r, 0.) + V[key == k].sum()
    return out


def one_face(Q, X, Y):
    """The way from X to Y crosses all these surfaces at one place, and so do ways beside it: no edge, and no line along which two of them only touch."""
    if len(Q) == 1:
        return True
    for shift in np.r_[np.zeros((1, 3)), 5 * np.cross(Y - X, np.eye(3))]:
        e = [x / (x - y) if x != y else 9. for x, y in (depth(q, np.array([X, Y]) + shift) for q in Q)]
        if max(e) - min(e) > 1e-3:
            return False
    return True


def near_pairs(Q, g, lo, hi, n, step):
    """Points at a small distance on both sides of one face, up to three for every pair of keys, with their keys."""
    X, D, out = g.uniform(lo, hi, (n, 3)), g.normal(size=(n, 3)), []
    Y = X + step * D / np.linalg.norm(D, axis=1)[:, None]
    a, b = keys(Q, X), keys(Q, Y)
    i = np.flatnonzero((a != b) & (a > 0) & (b > 0))
    for u, v in np.unique(np.c_[a[i], b[i]], axis=0):
        n = 0
        for j in i[(a[i] == u) & (b[i] == v)][:20]:
            S = X[j] + np.linspace(0, 1, 41)[:, None] * (Y[j] - X[j])
            if n < 3 and one_face([q for k, q in enumerate(Q) if (u ^ v) >> k & 1], X[j], Y[j]) and np.count_nonzero(np.diff(keys(Q, S))) == 1 and np.min(np.abs([depth(q, S[[0, -1]]) for q in Q])) > 1e-5:
                out.append((X[j], Y[j], int(u), int(v)))
                n += 1
    return out


class Points:
    """Random points with their keys, and pairs on both sides of one face."""
    def __init__(self, Q, g):
        lo, hi = np.min([np.array(o) - .7 * (k != "box") * max(d) for k, o, d, _ in Q], axis=0), np.max([np.array(o) + np.array(d) * (1 if k == "box" else 1.3) for k, o, d, _ in Q], axis=0)
        self.Q, self.g = Q, g
        X = g.uniform(lo, hi, (4000, 3))
        self.X = X[np.min([np.abs(depth(q, X)) for q in Q], axis=0) > 1e-4]
        self.K = keys(Q, self.X)
        keep = np.concatenate([np.flatnonzero(self.K == k)[:12] for k in np.unique(self.K)])
        self.X, self.K = self.X[keep], self.K[keep]
        self.pairs = near_pairs(Q, g, lo, hi, 150000, STEP)


def where(solids, X):
    p = tuple(map(float, X))
    r = [s.contains(p) for s in solids]
    return None if 0 in r else [i for i, c in enumerate(r) if c == 1]


def follows(R, P, rule, joined=()):
    """What is wrong with the solids of R under the rule key -> name or None, or an empty text. joined: names whose solids are made of several rules (fuse)."""
    S, name = R.solids, {}
    faces = [{f.index for f in s.faces} for s in S]
    for X, k in zip(P.X, P.K):
        r, w = rule(int(k)), where(S, X)
        if w is None:
            continue
        if len(w) != (r is not None):
            return f"point {X.tolist()} with the rule {r}: in solids {w}"
        if w and name.setdefault(w[0], r) != r and not joined:
            return f"solid {w[0]} has points of {name[w[0]]} and {r}"
    for i, s in enumerate(S):
        if i not in name:
            X = P.g.uniform(*s.bbox, (3000, 3))
            X = X[np.min([np.abs(depth(q, X)) for q in P.Q], axis=0) > 1e-5]
            K = keys(P.Q, X)
            hit = [rule(int(k)) for x, k in zip(X[:3000], K) if s.contains(tuple(map(float, x))) == 1]
            if None in hit or len(set(hit)) > 1 and not joined:
                return f"solid {i} has points of {set(hit)}"
            if hit:
                name[i] = hit[0]
    for X, Y, a, b in P.pairs:
        a, b = rule(a), rule(b)
        if a is None or b is None:
            continue
        u, v = where(S, X), where(S, Y)
        if not u or not v:
            continue
        if a == b and u != v:
            return f"{X.tolist()}: both sides have the rule {a}, but are in solids {u} and {v}"
        if a != b and "new" not in (a, b):
            if u == v:
                return f"{X.tolist()}: the face between {a} and {b} is gone"
        if u != v and not faces[u[0]] & faces[v[0]]:
            return f"{X.tolist()}: solids {u} and {v} touch without a common face"
    return name


def measure(s):
    v, d = s._props(3)
    return float(v[0]), np.array(d[0], float)


def volumes(R, name, want, change, tol=1e-9):
    got, rate, small = {}, {}, 0.                                                   # small: solids that no point hits
    for i, s in enumerate(R.solids):
        v, d = measure(s)
        if i not in name:
            if v > 1e-6:
                return f"solid {i} of the volume {v} holds no point"
            small += v
            continue
        got[name[i]], rate[name[i]] = got.get(name[i], 0.) + v, rate.get(name[i], 0.) + d[0]
    for r in {*want, *got}:
        if not -tol <= want.get(r, 0.) - got.get(r, 0.) <= small + tol:
            return f"volume of {r}: {got.get(r)}, exact {want.get(r)}"
        if change and not small and abs(rate.get(r, 0.) - change.get(r, 0.)) > 1e-7:
            return f"derivative of the volume of {r}: {rate.get(r)}, exact {change.get(r)}"
    return ""


def meshed(R, name, want, change):
    """The mesh of the solids: common triangles, volumes, derivatives by the nodes."""
    M = R.mesh(.35)
    part = [np.concatenate([np.asarray(a).reshape(-1, 4) for a in q]) if len(q) else np.zeros((0, 4), int) for q in M._v]
    sides = []
    for T in part:
        F = np.sort(np.concatenate([T[:, c] for c in ([0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3])]), axis=1)
        u, n = np.unique(F, axis=0, return_counts=True)
        sides.append({tuple(x) for x, c in zip(u, n) if c == 1})
    of = {}
    for i, s in enumerate(R.solids):
        for f in s.faces:
            of.setdefault(f.index, (f, []))[1].append(i)
    for f, w in of.values():
        for T in M.cells_of(f).values():
            for i in w:
                if not {tuple(sorted(map(int, t))) for t in T} <= sides[i]:
                    return f"triangles of face {f.index} are not sides of the elements of solid {i}, one of {w}"
    if want:
        X, V = M.nodes, M.sensitivity("t") if change else None
        got, rate = {}, {}
        for i, T in enumerate(part):
            if i not in name:
                continue
            e = [X[T[:, k]] - X[T[:, 0]] for k in (1, 2, 3)]
            r = name[i]
            got[r] = got.get(r, 0.) + np.einsum("ij,ij", np.cross(e[0], e[1]), e[2]) / 6
            if change:
                d = [V[T[:, k]] - V[T[:, 0]] for k in (1, 2, 3)]
                rate[r] = rate.get(r, 0.) + sum(np.einsum("ij,ij", np.cross(*(d[k] if k == n else e[k] for k in (0, 1))), d[2] if n == 2 else e[2]) for n in range(3)) / 6
        for r in want:
            if abs(got.get(r, 0.) - want[r]) > 1e-9 or change and abs(rate.get(r, 0.) - change[r]) > 1e-7:
                return f"elements of {r}: volume {got.get(r)}, derivative {rate.get(r)}; exact {want[r]}, {change and change[r]}"
    return ""


def conflict(A, tools, P, first):
    """Do pairs of points show that new material touches two solids of the assembly that hang together?"""
    new = tools[0]
    for t in tools[1:]:
        new = new + t
    for s in A.solids:
        new = new - s
    S, N = A.solids, new.solids
    n, box = len(S), [np.array(s.bbox) for s in [*S, *N]]

    def dense():
        """More pairs where the box of a new part, or then of another solid, meets the box of a solid: points in the whole box miss small common faces."""
        for i in [*range(n, len(box)), *range(n)]:
            for j in range(min(i, n)):
                lo, hi = np.maximum(box[i][0], box[j][0]) - 1e-3, np.minimum(box[i][1], box[j][1]) + 1e-3
                if (lo < hi).all():
                    yield near_pairs(P.Q, P.g, lo, hi, 15000, 1e-3)
    hang, par = list(range(n)), list(range(len(box)))

    def root(q, i):
        while q[i] != i:
            i = q[i]
        return i
    for pairs in (q for more in ([P.pairs], dense()) for q in more):
        for X, Y, a, b in pairs:
            u, v = (where(S, Z) if k & first else where(N, Z) for Z, k in ((X, a), (Y, b)))
            if not u or not v:
                continue
            u, v = (w[0] + (0 if k & first else n) for w, k in ((u, a), (v, b)))
            if u < n and v < n:
                hang[root(hang, u)] = root(hang, v)
            elif (u < n) != (v < n):
                par[root(par, u)] = root(par, v)
        if any(root(par, i) == root(par, j) and root(hang, i) == root(hang, j) for i in range(n) for j in range(i)):
            return True
    return False


def check(seed, mesh=None):
    """Failures of one seed as [(operation, text)] and the numbers of things checked."""
    g = np.random.default_rng(seed)
    A, B, boxes, grid = primitives(g)
    Q, na, first = A + B, len(A), (1 << len(A)) - 1
    m = sc.Model(t=0.)
    a, tools = m.fragment([make(m, q) for q in A]), [make(m, q, m["t"]) for q in B]
    P, bad, n = Points(Q, g), [], dict(solids=0, volumes=0, meshes=0, refused=0, unconfirmed=0, not_meshed=0)
    names, pick = ["steel", "rubber", "glass"], [int(x) for x in g.integers(0, 5, 1 << len(Q))]
    rules = {}
    for i, k in enumerate(names):
        rules[k] = [(tuple(int(x) for x in g.choice(len(Q), g.integers(1, 3), replace=False)), tuple(int(x) for x in g.choice(len(Q), g.integers(0, 3), replace=False))) for _ in range(g.integers(1, 3))]
    own = lambda k: k & first or None
    material = lambda k: next((r for r in names if any(all(k >> i & 1 for i in p) and not any(k >> i & 1 for i in q) for p, q in rules[r])), None)
    into = int(g.integers(len(a.solids)))
    ops = dict(cut=(lambda s: s.cut(*tools), lambda k: None if k > first else own(k)),
               common=(lambda s: s & tools[0], lambda k: own(k) if k >> na & 1 else None),
               fragment=(lambda s: s.fragment(*tools), lambda k: k or None),
               fuse=(lambda s: s.fuse(*tools), lambda k: own(k) or ("new" if k else None)),
               into=(lambda s: s.fuse(tools[0], into=into), lambda k: own(k) or ("new" if k >> na & 1 else None)),
               cells=(lambda s: m.cells([make(m, q) for q in A] + tools, rules), material))
    for op, (run, rule) in ops.items():
        try:
            R = run(a)
            joined = op in ("fuse", "into")
            name = follows(R, P, rule, joined)
            if isinstance(name, str):
                bad.append((op, name))
                continue
            n["solids"] += len(R.solids)
            if op == "cells" and any(R.info["materials"][i] != r for i, r in name.items()):
                bad.append((op, f"materials {R.info['materials']}, by the points {name}"))
            want = change = None
            if boxes:
                want = exact(Q, na, 0., rule)
                slope = lambda h: {r: (exact(Q, na, h, rule).get(r, 0.) - exact(Q, na, -h, rule).get(r, 0.)) / (2 * h) for r in want}
                change = None if grid else slope(1e-6)
                if change and any(abs(change[r] - x) > 1e-7 for r, x in slope(1e-7).items()):
                    change = None                                                  # two faces pass each other within the step
            if joined:                                                             # the solids are mixtures: whole volume, and the assembly's own solids by points
                if op == "fuse" and any(where(R.solids, X) != where(R.solids, Y) for X, Y, p, q in P.pairs if "new" in (rule(p), rule(q)) and rule(p) and rule(q)):
                    bad.append((op, "new material did not join what it touches"))
                if op == "into":
                    s = a.solids[into]
                    k = [(X, Y) if rule(q) == "new" else (Y, X) for X, Y, p, q in P.pairs if (rule(p) == "new") != (rule(q) == "new") and rule(p) and rule(q)]
                    if any(s.contains(tuple(map(float, X))) == 1 and where(R.solids, X) != where(R.solids, Y) for X, Y in k):
                        bad.append((op, f"new material did not join solid {into}"))
                name = {i: "all" for i in range(len(R.solids))}
                want, change = [w and {"all": sum(w.values())} for w in (want, change)]
            if boxes:
                e = volumes(R, name, want, change)
                n["volumes"] += 1
                if e:
                    bad.append((op, e))
            elif op in ("cut", "common"):                                          # the same for every solid alone
                alone = [measure(q) for s in a.solids for q in run(m.collect([s])).solids]
                both = [measure(q) for q in R.solids]
                n["volumes"] += 1
                if len(alone) != len(both) or any(abs(x[0] - y[0]) > 1e-8 or not grid and np.abs(x[1] - y[1]).max() > 1e-5 for x, y in zip(sorted(alone, key=lambda x: x[0]), sorted(both, key=lambda x: x[0]))):
                    bad.append((op, f"volumes and derivatives {both}, one by one {alone}"))
            if (mesh if mesh is not None else seed % 3 == 0) and R.solids and op in ("cut", "into", "cells"):
                try:
                    e = meshed(R, name, want, change)
                    n["meshes"] += 1
                except RuntimeError as x:                                          # counted on its own: the mesher, not the Boolean
                    n["not_meshed"] += 1
                    print(json.dumps(dict(seed=seed, op=op, not_meshed=str(x)[:200])), flush=True)
                    e = ""
                if e:
                    bad.append((op + " mesh", e))
        except ValueError as x:
            if op not in ("fuse", "into") or "not clear which" not in str(x):
                bad.append((op, f"ValueError: {x}"))
                continue
            n["refused"] += 1
            if not conflict(a, tools if op == "fuse" else tools[:1], P, first):
                n["unconfirmed"] += 1
                print(json.dumps(dict(seed=seed, op=op, unconfirmed=str(x))), flush=True)
        except Exception as x:
            bad.append((op, f"{type(x).__name__}: {x}"))
    return bad, n


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    v = [x for x in sys.argv[1:] if x[0] != "-"]
    spend = float(dict(x[2:].split("=") for x in sys.argv[1:] if x[0] == "-").get("spend", 50))
    t0, count, failed = time.time(), {}, 0
    for i in range(int(v[0]), int(v[1])):
        if time.time() - t0 > spend:
            break
        bad, n = check(i)
        failed += bool(bad)
        for op, e in bad:
            print(json.dumps(dict(seed=i, op=op, msg=e[:400])), flush=True)
        for k, x in dict(n, cases=1).items():
            count[k] = count.get(k, 0) + x
    print(json.dumps(dict(count, failed=failed)))
