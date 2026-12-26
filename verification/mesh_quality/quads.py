"""python quads.py OUT.json [part]: quadrilateral meshes of single faces and sheets, and the STEP files for quads_gmsh.py.

The measure is written here from the definition, without the mesher: the scaled Jacobian of a quadrilateral is the smallest of
the sines at its four corners, with the sign from the normal of its diagonals. Elements are straight."""
import json
import os
import sys
import time
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))


def shapes():
    """Name -> function that gives (shape, size)."""
    import structcad as sc
    S = {}

    def add(name, h):
        return lambda f: S.setdefault(name, lambda: (f(sc.Model()), h))
    disk = lambda m, x, y, r: m.disk(r, (x, y, 0))
    add("rectangle", .2)(lambda m: m.rect(4, 2.3))
    add("plate, one hole", .25)(lambda m: m.rect(4, 4) - disk(m, 2, 2, .8))
    add("plate, small hole", .4)(lambda m: m.rect(6, 4) - disk(m, 2, 2, .2))
    add("plate, 4 holes", .25)(lambda m: m.rect(6, 4) - disk(m, 1, 1, .4) - disk(m, 5, 1, .4) - disk(m, 1, 3, .4) - disk(m, 5, 3, .4))
    add("plate, 7 uneven holes", .2)(lambda m: m.rect(6, 4) - disk(m, 1, 1, .5) - disk(m, 2.4, .8, .3) - disk(m, 4, 1.2, .7) - disk(m, 5.4, 2.4, .25) - disk(m, 1.2, 2.9, .6) - disk(m, 3, 2.7, .4) - disk(m, 4.6, 3.3, .3))
    add("plate, slot", .25)(lambda m: m.rect(6, 3) - (m.rect(2, .6, origin=(2, 1.2, 0)) + disk(m, 2, 1.5, .3) + disk(m, 4, 1.5, .3)))
    add("plate, square cut-out", .25)(lambda m: m.rect(5, 4) - m.rect(1.7, 1.2, origin=(1.4, 1.3, 0)))
    add("disk", .2)(lambda m: disk(m, 0, 0, 1.5))
    add("ring", .2)(lambda m: disk(m, 0, 0, 2) - disk(m, 0, 0, .9))
    add("eccentric ring", .2)(lambda m: disk(m, 0, 0, 2) - disk(m, .7, 0, .9))
    add("ellipse with hole", .25)(lambda m: m.face(m.wire(m.ellipse(3, 1.6, (0, 0, 0)))) - disk(m, 1, 0, .5))
    add("L", .2)(lambda m: m.polygon([(0, 0, 0), (3, 0, 0), (3, 1, 0), (1, 1, 0), (1, 3, 0), (0, 3, 0)]))
    add("trapezoid", .2)(lambda m: m.polygon([(0, 0, 0), (4, 0, 0), (3, 1.5, 0), (.5, 2, 0)]))
    add("triangle", .2)(lambda m: m.polygon([(0, 0, 0), (3, 0, 0), (1, 2.5, 0)]))
    add("hexagon with hole", .25)(lambda m: m.polygon([(2 * np.cos(t), 2 * np.sin(t), 0) for t in np.arange(6) * np.pi / 3]) - disk(m, .2, .1, .6))
    add("star", .2)(lambda m: m.polygon([((2.5 if i % 2 else 1.3) * np.cos(t), (2.5 if i % 2 else 1.3) * np.sin(t), 0) for i, t in enumerate(np.arange(10) * np.pi / 5)]))
    add("wing rib", .12)(lambda m: _rib(m))
    add("gusset", .2)(lambda m: m.polygon([(0, 0, 0), (3, 0, 0), (3, .6, 0), (.6, 3, 0), (0, 3, 0)]) - disk(m, .8, .8, .35))
    add("narrow strip", .2)(lambda m: m.polygon([(0, 0, 0), (6, 0, 0), (6, .7, 0), (0, .3, 0)]))
    add("graded plate", .5)(lambda m: m.rect(8, 6) - disk(m, 1, 1, .1) - disk(m, 5, 3, 1.2))
    add("tube, hole", .25)(lambda m: m.cylinder(1, 4).sheet("side") - m.cylinder(.5, 3, origin=(0, 0, 2), axis=(1, 0, 0)))
    add("tube, 3 holes", .2)(lambda m: m.cylinder(1, 5).sheet("side") - m.cylinder(.3, 3, origin=(0, 0, 1), axis=(1, 0, 0)) - m.cylinder(.45, 3, origin=(0, 0, 2.6), axis=(0, 1, 0)) - m.cylinder(.2, 3, origin=(0, 0, 4), axis=(-1, .3, 0)))
    add("cone", .25)(lambda m: m.cone(1.5, .6, 3).sheet("side"))
    add("sphere, cut", .2)(lambda m: (m.sphere(1.5) - m.box(4, 4, 4, origin=(-2, -2, -4.4)) - m.cylinder(.5, 4, origin=(0, 0, 0))).faces[0] and _biggest(m.sphere(1.5) - m.box(4, 4, 4, origin=(-2, -2, -4.4)) - m.cylinder(.5, 4)))
    add("torus piece", .2)(lambda m: _biggest(m.torus(2, .7) & m.box(4, 4, 4, origin=(0, 0, -2))))
    add("spline skin", .25)(lambda m: _skin(m))
    add("spline skin, 2 holes", .2)(lambda m: _skin(m) - m.cylinder(.5, 9, origin=(1.2, 1, -4)) - m.cylinder(.35, 9, origin=(2.9, 1.9, -4)))
    add("spline skin, oblique trim", .2)(lambda m: _skin(m) - m.box(9, 9, 9, origin=(0, 0, 0)).rotate(.5, axis=(0, 0, 1)).translate(3.2, -1, -4) - m.cylinder(.4, 9, origin=(1.4, 1.5, -4)))
    add("curved skin, frame joints", .25)(lambda m: _joined(m))
    add("stiffened panel", .3)(lambda m: (m.rect(5, 3) - disk(m, 1.2, .5, .3) - disk(m, 3.4, 2.4, .35)).fragment(m.line((0, 1, 0), (5, 1, 0)).extrude((0, 0, .8)), m.line((0, 2, 0), (5, 2, 0)).extrude((0, 0, .8))))
    add("I-beam web with cut-outs", .25)(lambda m: (m.rect(8, 2) - disk(m, 1.3, 1, .6) - disk(m, 4, 1, .6) - disk(m, 6.7, 1, .6)).rotate(np.pi / 2, axis=(1, 0, 0)).fragment(m.rect(8, 1.6, origin=(0, -.8, 0)), m.rect(8, 1.6, origin=(0, -.8, 2))))
    add("arc sector", .2)(lambda m: _biggest((disk(m, 0, 0, 3) - disk(m, 0, 0, 1.4)) & m.polygon([(0, 0, 0), (5, .5, 0), (3, 5, 0)])))
    add("lug", .15)(lambda m: (m.rect(2.5, 2, origin=(-2.5, -1, 0)) + disk(m, 0, 0, 1)) - disk(m, 0, 0, .45))
    add("half plate, fine notch", .4)(lambda m: m.rect(6, 4) - disk(m, 3, 0, .25))
    return S


def _rib(m):
    x = np.linspace(0, 1, 15)**1.6
    y = .6 * (.2969 * np.sqrt(x) - .126 * x - .3516 * x**2 + .2843 * x**3 - .1036 * x**4)
    keep = x > .02
    up = [(4 * a, 4 * b + .02, 0) for a, b in zip(x[keep], y[keep])]
    dn = [(a, -b, 0) for a, b, _ in up[::-1]]
    f = m.face(m.wire(m.spline(up), m.line(up[-1], dn[0]), m.spline(dn), m.line(dn[-1], up[0])))
    return f - m.disk(.12, (.75, 0, 0)) - m.disk(.15, (1.3, 0, 0)) - m.disk(.12, (1.95, 0, 0))


def _skin(m):
    x, y = np.meshgrid(np.linspace(0, 4, 7), np.linspace(0, 3, 6), indexing="ij")
    return m.surface_through(np.stack([x, y, .5 * np.sin(1.1 * x) * np.cos(.8 * y) + .1 * x * y], -1).tolist())


def _joined(m):
    q = m.arc3((0, 0, 0), (2, 0, .5), (4, 0, 0)).extrude((0, 3, 0)) - m.cylinder(.4, 3, origin=(1, .7, -1))
    return q.fragment(m.rect(4, 2, origin=(0, 1.5, -1), normal=(0, -1, 0), xdir=(1, 0, 0)))


def _biggest(s):
    return s.sheet([max(s.faces, key=lambda f: f.area)])


def summary(X, Q, T):
    """Scaled Jacobians of quadrilaterals, share of triangles, spread of the edge lengths."""
    P = X[Q]
    n = np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 1])
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    J = np.min([np.einsum("ij,ij->i", np.cross(a, b), n) / np.linalg.norm(a, axis=1) / np.linalg.norm(b, axis=1)
                for a, b in ((P[:, (k + 1) % 4] - P[:, k], P[:, k - 1] - P[:, k]) for k in range(4))], 0)
    N = len(Q) + len(T)
    return dict(n=N, tri=len(T) / N, J=np.round(J, 4).tolist())


if __name__ == "__main__":
    sys.path.insert(0, os.path.join(here, "../../python"))
    from structcad import io  # noqa: F401
    os.makedirs(os.path.join(here, "out"), exist_ok=True)
    R, k = {}, [int(x) for x in sys.argv[2].split("/")] if len(sys.argv) > 2 else (1, 1)
    for name, f in list(shapes().items())[k[0] - 1::k[1]]:
        s, h = f()
        s.export(os.path.join(here, "out", "q_" + name.replace(" ", "_").replace(",", "") + ".step"))
        t = time.process_time()
        M = s.mesh(h, element="quad")
        t = time.process_time() - t
        R[name] = dict(summary(M.nodes, M.cells.get("quad4", np.zeros((0, 4), int)), M.cells.get("tri3", np.zeros((0, 3), int))), size=h, time=t, area=s.area, got=M.measure())
        J = np.array(R[name]["J"])
        print(f"{name:28s} {R[name]['n']:6d} tri {R[name]['tri']:.3f} J min {J.min():.3f} 5% {np.quantile(J, .05):.3f} mean {J.mean():.3f}  {t:.2f} s area {M.measure() / s.area - 1:+.4f}", flush=True)
    json.dump(R, open(sys.argv[1], "w"))
    J = np.concatenate([r["J"] for r in R.values()])
    print("ALL n", len(J), "min %.3f 1%% %.3f 5%% %.3f median %.3f mean %.3f" % (J.min(), *np.quantile(J, (.01, .05, .5)), J.mean()), "median of the worst %.3f" % np.median([min(r["J"]) for r in R.values()]))
