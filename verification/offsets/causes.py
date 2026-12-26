"""Why offsets are refused, sorted by geometry: python causes.py rule|structural seed [seed ...]   (the seeds that rule.py or structural.py report as refused).

The cloud of rule.py is moved along its normals; a point that comes nearer to the original than the distance is lost. From this follows, without a kernel, which surfaces vanish, which split, and
which meet although they were no neighbours. Radii come from the primitives, corners and smooth edges from the solid. One line of JSON for each seed, then a table: a request can have many causes."""
import collections
import json
import re
import sys
import warnings
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
import rule
import structural
import structcad as sc


def parts(x, h):
    """Number of connected groups of points."""
    if not len(x):
        return 0
    p = cKDTree(x).query_pairs(h, output_type="ndarray")
    k, l = connected_components(coo_matrix((np.ones(len(p)), (p[:, 0], p[:, 1])), (len(x),) * 2), directed=False)
    return int((np.bincount(l) > 12).sum())


def causes(seed, draw):
    P, name, side, sharp, kind, t = draw(np.random.default_rng(seed))
    m = sc.Model()
    s = P[0].make(m)
    for p in P[1:]:
        s = s + p.make(m) if p.sign > 0 else s - p.make(m)
    X, N, I, F = rule.cloud(P)
    tree, Y = cKDTree(X), X + side * t * N
    D = np.concatenate([tree.query(y)[0] for y in np.array_split(Y, 8)])
    keep = D > t - 2e-2 - rule.H**2 / t * .5 * (t < 1)
    near = collections.defaultdict(set)                         # surfaces that touch
    for i, l in zip(I, tree.query_ball_point(X, 1.2 * rule.H)):
        near[i].update(I[l].tolist())
    c, vanish, split, meet = set(), 0, 0, set()
    for i in np.unique(I):
        a, k = X[I == i], keep[I == i]
        n0, n1 = parts(a, 2.5 * rule.H), parts(Y[I == i][k], 2.5 * rule.H * (1.4 if k.any() else 1))
        vanish += n1 == 0
        split += n1 > max(n0, 1)
        lost = Y[I == i][~k]
        for j in set(I[tree.query(lost)[1]].tolist()) - near[i] if len(lost) else ():
            if keep[I == j].any() and k.any():
                meet.add(tuple(sorted((int(i), int(j)))))
    small = [p for p in P if p.kind != "box" and p.sign * side < 0 and (p.v[1] if p.kind == "sphere" else min(p.v[3:])) <= t]
    at = collections.defaultdict(set)
    for f in s.faces:
        for e in f.edges:
            for v in e.vertices:
                at[v.index].add(f.index)
    r = dict(vanish=vanish > 0, split=split > 0, meet=bool(meet), radius=bool(small), corner=any(len(q) > 3 for q in at.values()), smooth=any(e.angle is not None and e.angle < 1e-2 for e in s.edges),
             tip=any(p.kind == "cone" and p.v[4] == 0 for p in P), nothing=side < 0 and not keep.any())
    return dict(seed=seed, name=name, kind=kind, side=side, sharp=bool(sharp), t=round(t, 3), causes=[k for k, v in r.items() if v] or ["none of these"], n=[int(vanish), int(split), len(meet)])


def message(w):
    """The kind of a message, without places and numbers."""
    w = w.split("another topology: ")[-1].split("beyond that, ")[-1]
    return re.sub(r"\([^()]*\)|[-\d.]+(e[-+]?\d+)?", "", w).replace("offset: ", "").strip()[:80]


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    draw = {"rule": rule.request, "structural": structural.request}[sys.argv[1]]
    for n in sys.argv[2:]:
        try:
            print(json.dumps(causes(int(n), draw)), flush=True)
        except Exception as e:                                  # noqa: BLE001 one part must not stop the table
            print(json.dumps(dict(seed=int(n), error=repr(e)[:200])), flush=True)
