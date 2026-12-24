"""Round offsets that change the topology, against the distance to unions of boxes: formula of the distance, midpoint rule on a grid; no kernel involved."""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import structcad as sc

BIG = 50.
# the solid as a union of boxes (lower, upper corner), its complement likewise, and the distances
split = lambda *b: [tuple(np.array(x, float) for x in q) for q in b]
C = {
    "slot closes": (lambda m: m.box(3, 2, 2) - m.box(.3, 2, 1, origin=(1, 0, 1)), split(((0, 0, 0), (3, 2, 1)), ((0, 0, 1), (1, 2, 2)), ((1.3, 0, 1), (3, 2, 2))), .2),
    "step": (lambda m: m.box(3, 2, 1) + m.box(1, 2, .1, origin=(0, 0, 1)), split(((0, 0, 0), (3, 2, 1)), ((0, 0, 1), (1, 2, 1.1))), .2),
    "square boss": (lambda m: m.box(3, 2, 1) + m.box(.5, .4, .1, origin=(1, .8, 1)), split(((0, 0, 0), (3, 2, 1)), ((1, .8, 1), (1.5, 1.2, 1.1))), .25),
    "U gap": (lambda m: m.box(2, 1, 2) - m.box(.4, 1, 1.2, origin=(.8, 0, .8)), split(((0, 0, 0), (2, 1, .8)), ((0, 0, .8), (.8, 1, 2)), ((1.2, 0, .8), (2, 1, 2))), .25),
    # inwards: distance to the complement; the web of 0.3 vanishes and two solids remain
    "web vanishes": (lambda m: m.box(3, 1, 1) - m.box(1, 1, .7, origin=(1, 0, .3)), split(((-BIG, -BIG, -BIG), (0, BIG, BIG)), ((3, -BIG, -BIG), (BIG, BIG, BIG)), ((-BIG, -BIG, -BIG), (BIG, 0, BIG)), ((-BIG, 1, -BIG), (BIG, BIG, BIG)),
                     ((-BIG, -BIG, -BIG), (BIG, BIG, 0)), ((-BIG, -BIG, 1), (BIG, BIG, BIG)), ((1, -BIG, .3), (2, BIG, BIG))), -.2),
}


def within(boxes, d, lo, hi, n=240):
    """Volume of the points within d of the boxes, inside lo..hi; the edge of the region is smoothed over a cell."""
    x = [lo[k] + (np.arange(n) + .5) * (hi[k] - lo[k]) / n for k in range(3)]
    h = (np.array(hi) - lo) / n
    total = 0.
    for z in x[2]:
        D = np.full((n, n), np.inf)
        for a, b in boxes:
            q = [np.maximum(np.maximum(a[k] - v, v - b[k]), 0) for k, v in ((0, x[0][:, None]), (1, x[1][None]), (2, z))]
            D = np.minimum(D, q[0]**2 + q[1]**2 + q[2]**2)
        total += np.clip((d - np.sqrt(D)) / h.mean() + .5, 0, 1).sum()
    return total * h.prod()


bad = 0
for k, (make, boxes, d) in C.items():
    s = make(sc.Model())
    lo, hi = np.array(s.bbox, float)
    pad = max(d, 0) + .05
    w = np.array(hi - lo).max() / 2 + pad
    c = (lo + hi) / 2
    V = [within(boxes, abs(d), c - w, c + w, n) for n in (120, 240)]
    V = [v if d > 0 else (2 * w)**3 - v for v in V]
    r = s.offset(d, joints="round").volume
    e = r / V[1] - 1
    bad += abs(e) > 1e-3
    print(f"{'ok  ' if abs(e) <= 1e-3 else 'FAIL'} {k:14s} V {r:.8g}, grid of 240 {e:+.1e}, of 120 {r / V[0] - 1:+.1e}", flush=True)
sys.exit(int(bad > 0))
