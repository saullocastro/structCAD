"""Usual parts with the default options: python usual.py sc OUT.json [k/n] [--orders=1,2] [--parts=a,b], then with the Python that has Gmsh python usual.py gmsh SC.json OUT.json [k/n], python usual.py table A.json [B.json ..] and python usual.py against SC.json GMSH.json.

All solids of verification/parts and those below, each with three sizes between 3 and 19 % of its longest side, order 1 and 2, nothing else given. The angles are the smallest dihedral
angles of the tetrahedra between their corners. Next to them stands the smallest angle of the shape itself: between two faces at an edge, and between two edges at the corner of a face.
Times are those of the processor with one thread; a mesh is given up after 30 s. Gmsh gets the surface triangles of the linear mesh (Delaunay with both optimisers, and HXT); the size inside is changed until the number of tetrahedra agrees."""
import glob
import json
import os
import sys
import time
import warnings
from math import cos, pi, sin

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, os.path.join(here, "..", "parts"), os.path.join(here, "..", "..", "python")]
from tets import angles  # noqa: E402

OUT = os.path.join(here, "out", "usual")
MORE = {}


def more(f):
    MORE[f.__name__] = f
    return f


def ring(e, z, r):
    q = e.midpoint
    return e.type == "circle" and abs(q[2] - z) < 1e-6 and abs(np.hypot(q[0], q[1]) - r) < 1e-6


@more
def shoulder(m):                                                        # the shaft that started this list
    s = m.cylinder(22.5, 30) + m.cylinder(17.5, 50, origin=(0, 0, 30))
    return s.fillet(2.5, lambda e: ring(e, 30, 17.5))


@more
def gearbox_shaft(m):                                                   # five steps, small fillets at the shoulders, chamfers at the ends
    R, z, s = [12.5, 15, 20, 17.5, 12.5], [0, 25, 60, 95, 130, 160], None
    for r, a, b in zip(R, z, z[1:]):
        c = m.cylinder(r, b - a, origin=(0, 0, a))
        s = c if s is None else s + c
    s = s.fillet(1., lambda e: any(ring(e, a, r) for a, r in zip(z[1:5], (12.5, 15, 17.5, 12.5))))
    return s.chamfer(1., lambda e: ring(e, 0, 12.5) or ring(e, 160, 12.5))


@more
def flanged_shaft(m):                                                   # flange with six holes on a hollow shaft
    s = (m.cylinder(60, 12) + m.cylinder(25, 90, origin=(0, 0, 12))).fillet(4, lambda e: ring(e, 12, 25))
    return s.cut(m.cylinder(15, 102), *[m.cylinder(5.5, 12, origin=(45*cos(k*pi/3), 45*sin(k*pi/3), 0)) for k in range(6)])


@more
def rounded_bracket(m):                                                 # angle with an inner fillet, rounded corners and two bolt holes in each leg
    s = m.box(80, 60, 8) + m.box(8, 60, 70)
    s = s.fillet(6, lambda e: abs(e.midpoint[0] - 8) < 1e-6 and abs(e.midpoint[2] - 8) < 1e-6)
    s = s.fillet(10, lambda e: e.type == "line" and (abs(e.midpoint[0] - 80) < 1e-6 and abs(e.tangent[2]) > .9 or abs(e.midpoint[2] - 70) < 1e-6 and abs(e.tangent[0]) > .9))
    return s.cut(*[m.cylinder(4.5, 8, origin=(60, y, 0)) for y in (15, 45)], *[m.cylinder(4.5, 8, origin=(0, y, 50), axis=(1, 0, 0)) for y in (15, 45)])


@more
def open_housing(m):                                                    # box with rounded walls inside and outside, a flange and four bosses
    s = m.box(120, 80, 50).fillet(12, lambda e: abs(e.tangent[2]) > .9)
    s = s - m.box(108, 68, 44, origin=(6, 6, 6)).fillet(6, lambda e: abs(e.tangent[2]) > .9 or e.midpoint[2] < 7)
    s = s + (m.box(144, 104, 6, origin=(-12, -12, 44)).fillet(12, lambda e: abs(e.tangent[2]) > .9) - m.box(108, 68, 6, origin=(6, 6, 44)).fillet(6, lambda e: abs(e.tangent[2]) > .9))
    return s.cut(*[m.cylinder(3.5, 6, origin=(x, y, 44)) for x in (-5, 125) for y in (-5, 85)])


@more
def bearing_housing(m):                                                 # foot, round body, a stepped bore and fillets between them
    s = m.box(120, 50, 14, origin=(-60, -25, 0)) + m.box(60, 50, 45, origin=(-30, -25, 0)) + m.cylinder(30, 50, origin=(0, -25, 45), axis=(0, 1, 0))
    s = s.fillet(5, lambda e: abs(abs(e.midpoint[0]) - 30) < 1e-6 and abs(e.midpoint[2] - 14) < 1e-6)
    return s.cut(m.cylinder(16, 50, origin=(0, -25, 45), axis=(0, 1, 0)), m.cylinder(20, 15, origin=(0, -25, 45), axis=(0, 1, 0)), *[m.cylinder(5.5, 14, origin=(x, 0, 0)) for x in (-45, 45)])


@more
def rounded_lug(m):                                                     # lug on a plate, a small fillet at its foot
    s = m.box(100, 60, 12) + m.box(50, 14, 50, origin=(25, 23, 12)) + m.cylinder(25, 14, origin=(50, 23, 62), axis=(0, 1, 0))
    s = s.fillet(2.5, lambda e: abs(e.midpoint[2] - 12) < 1e-6 and 24 < e.midpoint[0] < 76 and 22 < e.midpoint[1] < 38)
    return s.cut(m.cylinder(10, 14, origin=(50, 23, 62), axis=(0, 1, 0)), *[m.cylinder(4.5, 12, origin=(x, y, 0)) for x in (10, 90) for y in (10, 50)])


@more
def rounded_casting(m):                                                 # block with a round boss and a pocket, all roundings of 3
    s = m.box(100, 70, 30) + m.cylinder(20, 25, origin=(50, 35, 30))
    s = s.fillet(3, lambda e: e.midpoint[2] > 1)
    return s.cut(m.cylinder(10, 55, origin=(50, 35, 0)), *[m.cylinder(4, 30, origin=(x, y, 0)) for x in (12, 88) for y in (12, 58)])


@more
def grooved_pin(m):                                                     # pin with a groove for a ring and rounded ends
    s = m.cylinder(10, 60) - (m.cylinder(12, 1.3, origin=(0, 0, 50)) - m.cylinder(9, 1.3, origin=(0, 0, 50)))
    return s.fillet(1, lambda e: ring(e, 0, 10) or ring(e, 60, 10))


def shapes():
    import structcad as sc
    import drawn
    import parts
    r = {}
    for P in (parts.PARTS, drawn.PARTS):
        for name, q in P.items():
            if name not in ("dome_bulkhead", "tee_stiffened_sheets"):          # sheets
                r[name] = lambda q=q: q["build"](sc.Model(**q["values"]))
    r.update({n: lambda f=f: f(sc.Model()) for n, f in MORE.items()})
    return r


def own_angle(s):
    """Smallest angle of the shape in degrees: between two faces at an edge (inside the material; an inner corner has more than 180), or between two edges at the corner of a face."""
    low = 180.
    for e in s.edges:
        if e.angle is not None and len(e.faces) == 2:
            low = min(low, 180 - np.degrees(abs(e.angle)))
    for f in s.faces:
        at = {}
        for e in f.edges:
            for t, way in ((0, 1), (1, -1)):
                x = np.array(e.point_at(t))
                at.setdefault(tuple(np.round(x, 5) + 0.), []).append(way*np.array(e.tangent_at(t)))
        for q in at.values():
            if len(q) == 2:
                low = min(low, np.degrees(np.arccos(np.clip(q[0] @ q[1], -1, 1))))
    return float(low)


def one(name, s, own, h, j, order):
    """The entry of one mesh; the surface of the linear one is kept for Gmsh."""
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        t = time.process_time()
        try:
            M, why = s.mesh(h, order=order), ""
        except Exception as e:
            M, why = None, str(e)[:300]
        t = time.process_time() - t
    r = dict(size=h, order=order, time=t, own=own, refused=why, warn=[str(w.message)[:300] for w in W])
    if M is None:
        return r
    X, T = np.asarray(M.nodes), np.concatenate([c[:, :4] for n, c in M.cells.items() if n.startswith("tet")])
    A = angles(X, T)
    said = [w for w in r["warn"] if "straight sides" in w]
    r.update(n=len(T), low=float(A.min()), at=X[T[A.argmin()]].mean(0).round(3).tolist(), mean=float(A.mean()), below=[int((A < v).sum()) for v in (10, 15, 20)], inverted=int(M.n_inverted), straight=int(said[0].split()[0]) if said else 0)
    if order == 1:
        np.savez(os.path.join(OUT, f"{name}_{j}.npz"), x=X, t=np.concatenate([c for c in M.surface_cells.values()]), parts=len(s.solids))
    return r


def side_by_side(jobs, limit, n=3):
    """Results of functions, each in a process of its own that is stopped after `limit` seconds of its processor: {key: result or None}."""
    import resource                                                         # not on Windows
    R, running, jobs = {}, {}, list(jobs)[::-1]
    while jobs or running:
        while jobs and len(running) < n:
            key, f = jobs.pop()
            a, b = os.pipe()
            pid = os.fork()
            if not pid:
                resource.setrlimit(resource.RLIMIT_CPU, (int(time.process_time() + limit) + 1,)*2)
                os.close(a)
                try:
                    text = json.dumps(f())
                except Exception as e:
                    text = json.dumps(dict(refused=repr(e)[:300]))
                with os.fdopen(b, "w") as w:
                    w.write(text)
                os._exit(0)
            os.close(b)
            running[pid] = key, os.fdopen(a)
        pid = os.wait()[0]
        key, f = running.pop(pid)
        text = f.read()
        R[key] = json.loads(text) if text else None
    return R


def run(out, a, b, orders, only, limit=30):
    os.makedirs(OUT, exist_ok=True)
    jobs = []
    for k, (name, make) in enumerate(shapes().items()):
        if k % b != a - 1 or only and name not in only:
            continue
        s = make()
        L, own = np.ptp(np.array(s.bbox), axis=0).max(), own_angle(s)
        for j, z in enumerate((.03, .06, .12)):
            h = float(f"{L*z*(1, 1.25, 1.6)[k % 3]:.2g}")
            jobs += [(f"{name} {j} {q}", lambda name=name, s=s, own=own, h=h, j=j, q=q: one(name, s, own, h, j, q)) for q in orders]
    R = side_by_side(jobs, limit)
    json.dump({k: r or dict(refused=f"not finished after {limit} s", late=1, time=limit) for k, r in R.items()}, open(out, "w"))


def gmsh_one(file, n, algorithm):
    """Tetrahedra of Gmsh inside the given surface triangles. Their size is changed until the number differs by less than 5 %, at most six times; the nearest is kept."""
    import gmsh
    d = np.load(file)
    keep = np.unique(d["t"])
    at = np.zeros(len(d["x"]), int)
    at[keep] = np.arange(1, len(keep) + 1)
    x, t, f, best = d["x"][keep], at[d["t"]], 1., None
    h = np.linalg.norm(d["x"][d["t"][:, 0]] - d["x"][d["t"][:, 1]], axis=1).max()
    for _ in range(6):
        gmsh.initialize(["", "-nt", "1"])
        try:
            for k, v in (("General.Verbosity", 0), ("Mesh.Algorithm3D", 10 if algorithm == "hxt" else 1), ("Mesh.Optimize", 1), ("Mesh.OptimizeNetgen", int(algorithm != "hxt")), ("Mesh.MeshSizeFactor", f), ("Mesh.MeshSizeMax", f*h)):
                gmsh.option.setNumber(k, v)
            gmsh.model.addDiscreteEntity(2, 1)
            gmsh.model.mesh.addNodes(2, 1, list(range(1, len(x) + 1)), x.ravel())
            gmsh.model.mesh.addElementsByType(1, 2, [], t.ravel())
            gmsh.model.geo.addSurfaceLoop([1], 1)
            gmsh.model.geo.addVolume([1], 1)
            gmsh.model.geo.synchronize()
            c = time.process_time()
            gmsh.model.mesh.generate(3)
            c = time.process_time() - c
            tags, X, _ = gmsh.model.mesh.getNodes()
            to = np.zeros(int(tags.max()) + 1, int)
            to[tags.astype(int)] = np.arange(len(tags))
            T = to[gmsh.model.mesh.getElementsByType(4)[1].astype(int).reshape(-1, 4)]
        except Exception as e:
            return best or dict(refused=str(e)[:200], time=0.)
        finally:
            gmsh.finalize()
        if not len(T):
            return best or dict(refused="no tetrahedra", time=0.)
        A = angles(X.reshape(-1, 3), T)
        r = dict(n=len(T), low=float(A.min()), mean=float(A.mean()), below=[int((A < v).sum()) for v in (10, 15, 20)], time=c)
        if best is None or abs(r["n"] - n) < abs(best["n"] - n):
            best = r
        if abs(r["n"]/n - 1) < .05 or time.process_time() > 15:
            break
        f *= (r["n"]/n)**.5
    return best


def run_gmsh(sc, out, a, b, limit=30):
    R = json.load(open(sc))
    jobs = []
    for i, (key, r) in enumerate(R.items()):
        name, j, order = key.split()
        file = os.path.join(OUT, f"{name}_{j}.npz")
        if order != "1" or i % b != a - 1 or not r.get("n") or np.load(file)["parts"] > 1:
            continue
        jobs += [(f"{key} {q}", lambda file=file, n=r["n"], q=q: gmsh_one(file, n, q)) for q in ("delaunay", "hxt")]
    G = side_by_side(jobs, limit)
    json.dump({k: dict(r or dict(refused=f"not finished after {limit} s", late=1, time=limit), own=R[k.rsplit(" ", 1)[0]]["own"]) for k, r in G.items()}, open(out, "w"))


def against(sc, gm):
    """Table of the surfaces for which Gmsh gives a mesh with the same number of elements within 10 %."""
    R, G = json.load(open(sc)), json.load(open(gm))
    print("| | surfaces | elements | smallest | median of the smallest | < 10 | < 15 | < 20 | mean of the means | better mean than Gmsh | better smallest | time (s) |")
    print("|" + "---|"*12)
    for q in ("delaunay", "hxt"):
        P = [(R[k], G[f"{k} {q}"]) for k in R if G.get(f"{k} {q}", {}).get("n") and abs(G[f"{k} {q}"]["n"]/R[k]["n"] - 1) < .1]
        for who, Q in (("here", [p[0] for p in P]), (q, [p[1] for p in P])):
            n = sum(r["n"] for r in Q)
            low = np.array([r["low"] for r in Q])
            print(f"| {who} | {len(Q)} | {n} | {low.min():.1f} | {np.median(low):.1f} | " + " | ".join(f"{100*sum(r['below'][k] for r in Q)/n:.3f} %" for k in range(3)) + f" | {np.mean([r['mean'] for r in Q]):.2f} | "
                  + (f"{sum(a['mean'] >= b['mean'] for a, b in P)} | {sum(a['low'] >= b['low'] for a, b in P)} | " if who == "here" else "| | ") + f"{sum(r['time'] for r in Q):.0f} |")
        print(f"{q}: {sum(1 for k in G if k.endswith(q))} surfaces, {sum('refused' in r and not r.get('n') for k, r in G.items() if k.endswith(q))} without a mesh; the numbers of the others differ by more than 10 %")


def table(names):
    print("| | meshes | refused | not finished | elements | smallest | median of the smallest | < 10 | < 15 | < 20 | mean | under 10 degrees* | inverted | straightened | flat, warned | time (s) | s per million, worst |")
    print("|" + "---|"*17)
    for name in names:
        R = {}
        for f in sorted(glob.glob(name)):
            R.update(json.load(open(f)))
        Q = [r for r in R.values() if r and r.get("n")]
        n, low = sum(r["n"] for r in Q), np.array([r["low"] for r in Q])
        own = np.array([r.get("own", 180) for r in Q])
        share = [f"{100*sum(r['below'][k] for r in Q)/n:.3f} %" for k in range(3)]
        rate = max(1e6*r["time"]/max(r["n"], 20000) for r in Q)
        print(f"| {name} | {len(R)} | {len(R) - len(Q) - sum('late' in r for r in R.values())} | {sum('late' in r for r in R.values())} | {n} | {low.min():.1f} | {np.median(low):.1f} | {' | '.join(share)} | {np.mean([r['mean'] for r in Q]):.2f} | {int(((low < 10) & (own >= 10)).sum())} | "
              f"{sum(r.get('inverted', 0) for r in Q)} | {sum(r.get('straight', 0) for r in Q)} | {sum(any('flat' in w for w in r.get('warn', [])) for r in Q)} | {sum(r['time'] for r in R.values()):.0f} | {rate:.0f} |")


if __name__ == "__main__":
    opt = dict(q[2:].split("=") for q in sys.argv[1:] if q.startswith("--"))
    arg = [q for q in sys.argv[1:] if not q.startswith("--")]
    a, b = map(int, arg.pop().split("/")) if "/" in arg[-1] and arg[-1].replace("/", "").isdigit() else (1, 1)
    if arg[0] == "sc":
        run(arg[1], a, b, [int(q) for q in opt.get("orders", "1,2").split(",")], [q for q in opt.get("parts", "").split(",") if q])
    elif arg[0] == "gmsh":
        run_gmsh(arg[1], arg[2], a, b)
    elif arg[0] == "against":
        against(arg[1], arg[2])
    elif arg[0] == "table":
        table(arg[1:])
