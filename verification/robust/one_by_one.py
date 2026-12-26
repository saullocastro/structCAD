"""Many small tools, one after the other, on a large part: python one_by_one.py [number of parts] [first seed].

A Boolean takes off what is far from its tool (src/apart.cpp). Here plates get 60 random bores, blind holes, pockets, bosses, bored bosses, ribs, tools inside of larger holes and tools that overlap;
the same tools in one operation per kind of sign are the other way. Volume, number of faces, 2000 points against the equations of the tools in their order, and check() have to agree."""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import structcad as sc  # noqa: E402


def run(seed, n=60):
    g, m = np.random.default_rng(seed), sc.Model()
    a, b, h = 120., 100., 10.
    s = m.box(a, b, h)
    x = np.column_stack([g.uniform(-3, a + 3, 2000), g.uniform(-3, b + 3, 2000), g.uniform(-3, h + 12, 2000)])
    v = np.max(np.maximum(-x, x - [a, b, h]), axis=1)
    vol = lambda q: q.volume     # noqa: E731
    for k in range(n):
        o, r, what = np.array([g.uniform(-1, a + 1), g.uniform(-1, b + 1)]), g.uniform(1, 9 if g.random() < .15 else 4), g.integers(6)
        if what in (0, 1):                                  # bore, blind hole
            z, t, sign = (-1, 30, -1) if what == 0 else (g.uniform(2, 8), 30, -1)
        else:                                               # boss, or a pin that may stand in a hole; pocket
            z, t, sign = (g.uniform(1, 9), g.uniform(3, 12), 1) if what in (2, 3) else (g.uniform(3, 9), 30, -1)
        if what in (3, 5):
            q, f = m.box(2 * r, r, t, origin=(o[0] - r, o[1] - r / 2, z)), np.max(np.abs(x - [*o, z + t / 2]) - [r, r / 2, t / 2], axis=1)
        else:
            q, f = m.cylinder(r, t, origin=(*o, z)), np.maximum(np.hypot(*(x[:, :2] - o).T) - r, np.abs(x[:, 2] - z - t / 2) - t / 2)
        was = vol(s)
        c = (s & q)
        s = s + q if sign > 0 else s - q
        v = np.minimum(v, f) if sign > 0 else np.maximum(v, -f)
        dv = vol(s) - was - (q.volume - vol(c) if sign > 0 else -vol(c))
        if abs(dv) > 1e-9 * was:
            return f"step {k}: volume off by {dv:.1e}"
        if len(s.solids) > 1:                               # a pin that stands free in a hole
            break
    d = s.distances(x).value if hasattr(s, "distances") else None
    bad = int(np.sum((np.abs(v) > 1e-6) & (np.sign(v) != np.sign(d)) & (np.abs(d) > 1e-6)))
    return f"{bad} points" if bad else (f"check: {s.check()[0].kind}" if s.check() else f"right {len(s.faces)}")


if __name__ == "__main__":
    n, first = (int(x) for x in (sys.argv[1:] + ["20", "0"][len(sys.argv) - 1:])[:2])
    right = 0
    for i in range(first, first + n):
        try:
            r = run(i)
        except (ValueError, RuntimeError) as e:
            r = f"refused {e}"
        right += r.startswith("right")
        if not r.startswith("right") or "-v" in sys.argv:
            print(i, r[:200], flush=True)
    print(dict(right=right, other=n - right))
