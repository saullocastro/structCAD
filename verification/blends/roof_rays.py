"""Volumes of the partly blended tips of typical.py without a CAD kernel: python roof_rays.py [n]. Takes about 10 s for n = 3000.

The solid is a prism with a pyramid. Every chosen edge replaces the wedge of its two faces, continued past the tip, by the wedge with a rounded edge; the part is the
intersection of all wedges. The height of each over a grid of n x n points is found from the crossing of a vertical ray with planes and cylinders, the least one counts.
The error of the sum over the grid is about 1e-3 mm^3 for n = 3000 (seen from the change with n)."""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import typical  # noqa: E402

CASES = {"corner_four_one": (typical.FOUR, [0], 4.), "corner_four_two_adjacent": (typical.FOUR, [0, 1], 4.), "corner_four_two_opposite": (typical.FOUR, [0, 2], 4.),
         "corner_four_three": (typical.FOUR, [0, 1, 2], 4.), "corner_five_three": (typical.FIVE, [0, 1, 2], 3.)}


def volume(p, chosen, r, h=30., n=3000):
    p, tip = np.array(p, float), np.array([5, 3, h])
    base = np.c_[p, np.zeros(len(p))]
    nrm = np.array([np.cross(b - a, tip - a) for a, b in zip(base, np.roll(base, -1, 0))])
    nrm /= np.linalg.norm(nrm, axis=1)[:, None]
    lo, cell = p.min(0), np.ptp(p, axis=0) / n
    x, y = np.meshgrid(*(lo[a] + (np.arange(n) + .5) * cell[a] for a in (0, 1)), indexing="ij")
    top = np.min([tip[2] - (k[0] * (x - tip[0]) + k[1] * (y - tip[1])) / k[2] for k in nrm], axis=0)
    z = top.copy()
    for i in chosen:
        a, b = nrm[i - 1], nrm[i]                                       # the faces next to the edge i, and its direction t
        t, m = np.cross(a, b), (a + b) / np.linalg.norm(a + b)
        t /= np.linalg.norm(t)
        o = tip - m * r / (a @ m)                                       # the axis of the cylinder goes through o
        d = np.array([0, 0, 1.]) - t * t[2]
        q = np.stack([x - o[0], y - o[1], 0 * x - o[2]], -1)
        q -= (q @ t)[..., None] * t
        A, B, D = d @ d, q @ d, (q * q).sum(-1) - r * r
        D = B * B - A * D
        s = np.where(D > 0, (np.sqrt(np.maximum(D, 0)) - B) / A, 0)
        e, ab = (q + s[..., None] * d) / r, a @ b                       # normal at the upper crossing: on the blend if it lies between a and b
        on = (D > 0) & (e @ a > ab * (e @ b)) & (e @ b > ab * (e @ a))
        z = np.where(on, np.minimum(z, s), z)
    area = abs(sum(u[0] * v[1] - v[0] * u[1] for u, v in zip(p, np.roll(p, -1, 0)))) / 2
    return area * (20 + h / 3) - (top - z)[top > 0].sum() * cell[0] * cell[1]


if __name__ == "__main__":
    for name, c in CASES.items():
        print(f"{name:26s} {volume(*c, n=int(sys.argv[1]) if len(sys.argv) > 1 else 3000):.4f}")
