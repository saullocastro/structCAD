"""python options.py [k/n]: what effort=2 and rounding="nearest" of the mesher change in quadrilateral meshes. The numbers of docs/COVERAGE.md; about a minute.

effort    30 webs of height 100 and length 300 to 600 with two to four round holes, size 15
rounding  150 sheets 200 to 400 long and 100 to 200 wide with one to three upright ribs 10 to 40 high, size 15
Scaled Jacobians are those of quads.py, written from the definition; heights are those of FEMesh.heights()."""
import os
import sys

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, os.path.join(here, "..", "..", "python")]
import structcad as sc  # noqa: E402
from quads import summary  # noqa: E402


def web(g):
    m, n = sc.Model(), int(g.integers(2, 5))
    L = g.uniform(300, 600)
    s = m.rect(L, 100)
    return s.cut(*[m.disk(g.uniform(12, 32), (L * (i + .5 + g.uniform(-.1, .1)) / n, g.uniform(45, 55), 0)) for i in range(n)])


def ribbed(g):
    m = sc.Model()
    L, W = g.uniform(200, 400), g.uniform(100, 200)
    ribs = [m.rect(W * g.uniform(.4, .9), g.uniform(10, 40), origin=(x, W * .05, 0), normal=(1, 0, 0), xdir=(0, 1, 0)) for x in L * np.sort(g.choice(np.arange(1, 10), int(g.integers(1, 4)), replace=False)) / 10]
    return m.rect(L, W).fragment(*ribs)


def values(s, **kw):
    M = s.mesh(15., element="quad", **kw)
    q = summary(M.nodes, M.cells["quad4"], M.cells.get("tri3", np.zeros((0, 3), int)))
    return q["n"], round(q["tri"] * q["n"]), min(q["J"]), min(h.min() for h in M.heights().values())


if __name__ == "__main__":
    k, n = (int(x) for x in sys.argv[1].split("/")) if len(sys.argv) > 1 else (1, 1)
    for name, make, N, options in (("effort", web, 30, (1, 2)), ("rounding", ribbed, 150, ("up", "nearest"))):
        S = [make(np.random.default_rng([7, i])) for i in range(N)[k - 1::n]]
        for o in options:
            V = np.array([values(s, **{name: o}) for s in S])
            print(f"{name}={o}: {len(S)} meshes, {V[:, 0].sum():.0f} elements, {V[:, 1].sum():.0f} triangles; worst scaled Jacobian mean {V[:, 2].mean():.3f} median {np.median(V[:, 2]):.3f}; smallest height mean {V[:, 3].mean():.2f}", flush=True)
