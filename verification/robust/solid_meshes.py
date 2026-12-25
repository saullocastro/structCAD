"""Meshes of random solids (err: volume, for surfaces the area): python verification/robust/solid_meshes.py FROM TO [--sizes=.5,.15] [--orders=1,2] [--spend=60] [--seeds=1,2] [--kinds=surface,solid]

The solids are the ones that `chains.py` ends with, without its checks of the volumes. One line of JSON for each mesh. `size` is relative to the scale of the part."""
import json
import os
import sys
import time
import warnings

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import chains
import structcad as sc
from structcad import _core
from structcad.mesh import FEMesh


def solid(seed, steps=20):
    """The last solid of a chain, with its scale; None if the chain stops before."""
    g = np.random.default_rng(seed)
    s = float(g.choice([1, 1, 1e-3, 1e3]))
    o = (np.array([0., 0, 0]) if g.random() < .7 else np.round(g.normal(size=3) * 100) * s)
    m = sc.Model()
    try:
        A = chains.start(m, g, s, o)[1]
        for _ in range(steps):
            B = chains.tool(m, g, A, s, o)[1]
            op = str(g.choice(["-", "+", "&"], p=[.5, .45, .05]))
            g.uniform(-.05, 1.05, (12, 3))                 # the points that chains.py tests
            n = {"-": A.__sub__, "+": A.__add__, "&": A.__and__}[op](B)
            A = n if n.solids and n.volume > .05 * s**3 else A
    except Exception as e:
        return None, s, str(e)[:120]
    return A, s, ""


def triangle_angle(x, t):
    a, b, c = x[t[:, 0]], x[t[:, 1]], x[t[:, 2]]
    r = 180.
    for p, q, w in ((a, b, c), (b, c, a), (c, a, b)):
        u, v = q - p, w - p
        r = min(r, float(np.degrees(np.arctan2(np.linalg.norm(np.cross(u, v), axis=1), (u * v).sum(1))).min()))
    return r


def surface(A, h, order):
    """Only the surface mesh of a solid, with the default options."""
    o = _core.MeshOpts()
    o.size, o.order, o.angle, o.growth, o.min_size, o.surface_only, o.sweep = h, order, .35, 1.35, -1., True, False
    return FEMesh(A, _core.make_mesh(A.model._m, A._b, o), "tri")


def one(A, h, order, kind, s=1.):
    t = time.perf_counter()
    try:
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter("always")
            M = A.mesh(h, order=order) if kind == "solid" else surface(A, h, order)
    except Exception as e:
        return dict(r="refused", msg=str(e)[:230], t=round(time.perf_counter() - t, 2))
    d = dict(r="ok", t=round(time.perf_counter() - t, 2), n=len(M.nodes))
    if kind == "solid":
        d.update(inv=int(M.n_inverted()), ang=round(min(M._m.smallest_dihedral(i)[0] for i in range(len(A.solids))), 3), err=float(f"{M.measure() / A.volume - 1:.2e}"))
    else:
        x = np.asarray(M.nodes)
        q = np.concatenate([np.asarray(c)[:, :3] for k, c in M.surface_cells.items()])
        e = np.sort(np.concatenate([q[:, [0, 1]], q[:, [1, 2]], q[:, [2, 0]]]), axis=1)
        a = .5 * np.linalg.norm(np.cross(x[q[:, 1]] - x[q[:, 0]], x[q[:, 2]] - x[q[:, 0]]), axis=1).sum()
        d.update(closed=bool((np.unique(e, axis=0, return_counts=True)[1] % 2 == 0).all()), ang=round(triangle_angle(x, q), 3), err=float(f"{a / sum(f.area for f in A.faces) - 1:.2e}"))
    n = [float(str(w.message).split("up to ")[1].split()[0]) for w in W if "straight sides" in str(w.message)]
    return dict(d, off=n[0] / s) if n else d                    # largest distance from the surface


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x[0] != "-"]
    q = dict(x[2:].split("=") for x in sys.argv[1:] if x[0] == "-")
    t0 = time.time()
    for i in [int(x) for x in q["seeds"].split(",")] if "seeds" in q else range(int(a[0]), int(a[1])):
        if time.time() - t0 > float(q.get("spend", 60)):
            break
        A, s, why = solid(i)
        if A is None:
            print(json.dumps(dict(seed=i, r="no solid", msg=why)), flush=True)
            continue
        c = A.check() if "check" in q else []
        for h in q.get("sizes", ".5,.15").split(","):
            for order in q.get("orders", "1").split(","):
                for kind in q.get("kinds", "solid").split(","):
                    print(json.dumps(dict(seed=i, h=float(h), o=int(order), k=kind, **one(A, float(h) * s, int(order), kind, s), **(dict(check=str(c)[:150]) if c else {}))), flush=True)
