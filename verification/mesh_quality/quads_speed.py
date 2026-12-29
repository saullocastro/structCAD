"""python quads_speed.py OUT.json [words...]: time and quality of quadrilateral meshes of flat sheets, from some hundred elements to a hundred thousand.
python quads_speed.py --compare BEFORE.json AFTER.json: the table of both.
python quads_speed.py --gmsh IN.json OUT.json [words...]: the same faces with Gmsh, with its size changed until the number of elements is that of IN.json (environment structcad_ref).

Rings like the frames of a fuselage (whole, half, with notches, with holes), polygons with 5 to 200 corners, plates with holes, and the faces of `quads.py` and of the tests.
The quality is measured in `quads.summary`, without the mesher: the scaled Jacobian is the smallest sine at a corner. The time is the least of up to three runs on one processor."""
import json
import os
import sys
import time
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import quads
pi = np.pi


def ring(m, a=0., b=2 * pi, r0=1545., r1=1600.):
    """Plane ring, or a part of it from the angle a to b."""
    if b - a > 6.28:
        return m.disk(r1) - m.disk(r0)
    p = lambda r, t: (r * np.cos(t), r * np.sin(t), 0.)
    return m.face(m.wire(m.arc(r1, a, b), m.line(p(r1, b), p(r0, b)), m.arc(r0, a, b), m.line(p(r0, a), p(r1, a))))


def notched(m, n=76, r0=1545., r1=1600., wide=22., deep=16.):
    """Ring with n notches from the outside, as for the stringers that pass through a frame."""
    P = [(r1 * np.cos(t), r1 * np.sin(t)) for t in 2 * pi * np.arange(n) / n]
    s = m.disk(r1) - m.disk(r0)
    for (x, y), t in zip(P, 2 * pi * np.arange(n) / n):
        c, d = np.array((np.cos(t), np.sin(t))), np.array((-np.sin(t), np.cos(t)))
        q = [np.array((x, y)) + u * c + v * d for u, v in ((-deep, -wide / 2), (deep, -wide / 2), (deep, wide / 2), (-deep, wide / 2))]
        s = s - m.polygon([(*map(float, k), 0.) for k in q])
    return s


def corners(m, n, seed=1):
    """Polygon with n corners at uneven radii."""
    g = np.random.default_rng(seed)
    t = (np.arange(n) + g.uniform(-.25, .25, n)) * 2 * pi / n
    r = 100 * (1 + g.uniform(-.12, .12, n) * min(1, 12 / n))
    return m.polygon([(float(a * np.cos(b)), float(a * np.sin(b)), 0.) for a, b in zip(r, t)])


def holes(m, k):
    """Plate 200 x 200 with k x k holes at uneven places."""
    g, d = np.random.default_rng(2), 200 / k
    s = m.rect(200, 200)
    for i in range(k):
        for j in range(k):
            x, y = (np.array((i, j)) + .5 + g.uniform(-.12, .12, 2)) * d
            s = s - m.disk(float(d * g.uniform(.15, .25)), (float(x), float(y), 0.))
    return s


def cases():
    """Name -> (function of a model, size)."""
    C = {}
    for h in (30, 15, 12, 6, 3, 1.5):
        C["ring %g" % h] = (ring, h)
    for h in (15, 12, 3):
        C["half ring %g" % h] = (lambda m: ring(m, 0., pi), h)
    for h in (12, 5):
        C["ring, 76 notches %g" % h] = (notched, h)
        C["ring sector, 5 holes %g" % h] = (lambda m: _holed_ring(m), h / 2)
    for n in (5, 8, 20, 60, 200):
        for h in (10, 3, 1):
            C["%d corners %g" % (n, h)] = (lambda m, n=n: corners(m, n), h)
    C["5 corners 0.5"] = (lambda m: corners(m, 5), .5)
    for k, H in ((1, (20, 5, 2, 1)), (4, (5, 2, 1)), (8, (3, 1))):
        for h in H:
            C["%d holes %g" % (k * k, h)] = (lambda m, k=k: holes(m, k), h)
    sys.path.insert(0, os.path.join(here, "../../tests"))
    import test_mesh_quads
    for name, f in test_mesh_quads.FACES.items():
        C["test: " + name] = (f[0], f[1])
    for name, f in quads.shapes().items():
        C["quads: " + name] = (lambda m, f=f: f(), None)                  # with its own model and size
    return C


def _holed_ring(m):
    s = ring(m, 0., .3)
    for t in (.03, .09, .15, .21, .27):
        s = s - m.disk(14., (1572.5 * np.cos(t), 1572.5 * np.sin(t), 0.))
    return s


def measure(words):
    import structcad as sc
    os.makedirs(os.path.join(here, "out"), exist_ok=True)
    R = {}
    for name, (f, h) in cases().items():
        if words and not any(w in name for w in words):
            continue
        s = f(sc.Model())
        s, h = s if h is None else (s, h)
        s.export(os.path.join(here, "out", "q_" + name.replace(" ", "_").replace(",", "") + ".step"))
        best = 1e9
        for k in range(3):
            t = time.perf_counter()
            M = s.mesh(h, element="quad")
            best = min(best, time.perf_counter() - t)
            if best > 1.5:
                break
        q = quads.summary(M.nodes, M.cells.get("quad4", np.zeros((0, 4), int)), M.cells.get("tri3", np.zeros((0, 3), int)))
        J = np.array(q["J"])
        R[name] = dict(size=h, time=best, n=q["n"], tri=q["tri"], ntri=round(q["tri"] * q["n"]), least=float(J.min()), low=float(np.quantile(J, .01)), mean=float(J.mean()), area=abs(M.measure() / s.area - 1))
        r = R[name]
        print(f"{name:34s} {r['n']:7d} el {r['time']:8.3f} s {1e6 * r['time'] / r['n']:7.1f} us/el  J min {r['least']:.3f} 1% {r['low']:.3f} mean {r['mean']:.4f} tri {r['ntri']}", flush=True)
    return R


def gmsh(R, words):
    from quads_gmsh import run
    out = {}
    for name, r in R.items():
        if words and not any(w in name for w in words):
            continue
        h = r["size"]
        for _ in range(5):
            t = time.perf_counter()
            try:
                q = run(name, h, 1)
            except Exception as e:
                print("Gmsh refuses", name, e)
                break
            t = time.perf_counter() - t
            J = np.array(q["J"])
            out[name] = dict(size=h, time=t, n=q["n"], tri=q["tri"], ntri=round(q["tri"] * q["n"]), least=float(J.min()), low=float(np.quantile(J, .01)), mean=float(J.mean()))
            if abs(q["n"] / r["n"] - 1) < .05:
                break
            h *= (q["n"] / r["n"])**.5
        if name in out:
            r = out[name]
            print(f"{name:34s} {r['n']:7d} el {r['time']:8.3f} s {1e6 * r['time'] / r['n']:7.1f} us/el  J min {r['least']:.3f} 1% {r['low']:.3f} mean {r['mean']:.4f} tri {r['ntri']}", flush=True)
    return out


def compare(a, b):
    print(f"{'shape and size':34s} {'elements':>15s} {'time, ms':>17s} {'faster':>6s} {'smallest J':>13s} {'mean J':>15s} {'triangles':>9s}")
    for k in a:
        if k in b:
            p, q = a[k], b[k]
            worse = ("J " if q["least"] < p["least"] - 1e-3 else "") + ("T " if q["tri"] > p["tri"] + 1e-9 else "") + ("M" if q["mean"] < p["mean"] - 1e-3 else "")
            print(f"{k:34s} {p['n']:7d} {q['n']:7d} {1e3 * p['time']:8.1f} {1e3 * q['time']:8.1f} {p['time'] / q['time']:6.1f} {p['least']:6.3f} {q['least']:6.3f} {p['mean']:7.4f} {q['mean']:7.4f} {p['ntri']:4d} {q['ntri']:4d} {worse}")


if __name__ == "__main__":
    A = sys.argv[1:]
    if A[0] == "--compare":
        compare(*(json.load(open(f)) for f in A[1:3]))
    elif A[0] == "--gmsh":
        json.dump(gmsh(json.load(open(A[1])), A[3:]), open(A[2], "w"))
    else:
        sys.path.insert(0, os.path.join(here, "../../python"))
        os.environ.setdefault("OMP_NUM_THREADS", "1")
        json.dump(measure(A[1:]), open(A[0], "w"))
