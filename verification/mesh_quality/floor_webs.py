"""python floor_webs.py: webs of floor beams whose quadrilaterals are distorted at one size and not at the next.
python floor_webs.py N [SEED]: N random webs with rows of holes, slots, notches and ribs.

Three numbers of poor elements, with the limits 45 and 135 degrees of Abaqus: at a corner; as Abaqus counts for S4, the angle between the lines of the
element at the four integration points; for S4R, the same at the centre. The last two agreed element by element with data checks of Abaqus 2021.HF9."""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../python"))
import structcad as sc  # noqa: E402

CASES = {      # length, height, holes (x, y, r), rectangular openings (x, y, width, height), lines across, sizes
    "holes and ribs": (814.4, 136.5, [(65.6 + 109.33 * i, 68.25, 37.1) for i in range(7)], [], [120.3 + 109.33 * i for i in range(7)], (18.95, 19.52, 20.09)),
    "slots": (732.14, 80.58, [], [(86.38 + 143.96 * i, 40.29, 62.85, 52.07) for i in range(4)], [], (15.46, 16.39, 16.85))}


def web(m, L, H, holes, slots, ribs):
    s = m.rect(L, H)
    for x, y, r in holes:
        s = s - m.disk(r, (x, y, 0.))
    for x, y, a, b in slots:
        s = s - m.rect(a, b, origin=(x - a / 2, y - b / 2, 0.))
    return s.fragment(*[m.line((x, 0, 0), (x, H, 0)).extrude((0, 0, 20.)) for x in ribs]) if ribs else s


def angle(a, b, n):
    return np.degrees(np.arctan2((np.cross(a, b) * n).sum(-1), (a * b).sum(-1)))


def poor(P):
    """Masks for corners, S4 and S4R, and the angles at the corners; P: (elements, 4, 3)."""
    n = np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 1])
    n /= np.linalg.norm(n, axis=1)[:, None]
    A = np.array([angle(P[:, (k + 1) % 4] - P[:, k], P[:, k - 1] - P[:, k], n) for k in range(4)])
    g = 3**-.5
    S = np.array([angle((P[:, 1] - P[:, 0]) * (1 - y) + (P[:, 2] - P[:, 3]) * (1 + y), (P[:, 3] - P[:, 0]) * (1 - x) + (P[:, 2] - P[:, 1]) * (1 + x), n)
                  for x, y in ((-g, -g), (g, -g), (g, g), (-g, g), (0, 0))])
    return [(z.min(0) < 45) | (z.max(0) > 135) for z in (A, S[:4], S[4:])], A


def random_web(g):
    L, H, p = g.uniform(400, 1200), g.uniform(70, 160), g.uniform(90, 300)
    x, kind = np.arange(.6 * p, L - 60 - .3 * p, p), g.integers(4)
    holes = [(float(c), float(H / 2), float(r)) for r in [g.uniform(8, min(H / 2 - 8, p / 2 - 8))] for c in x] if kind < 2 else []
    a, b = g.uniform(15, min(60, p - 20)), g.uniform(15, H - 16)
    slots = [(float(c), float(H / 2 if kind == 2 else H), float(a), float(b)) for c in x] if kind > 1 else []
    return float(L), float(H), holes, slots, [float(c + p / 2) for c in x] if kind == 1 else []


def main():
    if len(sys.argv) == 1:
        for name, (*shape, sizes) in CASES.items():
            s = web(sc.Model(), *shape)
            for h in sizes:
                M = s.mesh(h, element="quad")
                Q = M.surface_cells["quad4"]
                k = abs(M.nodes[Q][:, :, 2]).max(1) < 1e-9      # without the ribs
                (c, s4, s4r), A = poor(M.nodes[Q[k]])
                z = np.asarray(M.heights()["quad4"])[k]
                print(f"{name}, size {h}: {len(c)} elements, corners {c.sum()}, S4 {s4.sum()}, S4R {s4r.sum()}; corner angles {A.min():.1f} to {A.max():.1f}, smallest height {z.min():.2f}, in the poor ones {z[c].min() if c.any() else np.nan:.2f}")
        return
    g, r = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1), []
    for _ in range(int(sys.argv[1])):
        s = web(sc.Model(), *random_web(g))
        M = s.mesh(float(g.uniform(9, 20)), element="quad")
        r.append([len(M.surface_cells["quad4"]), *(int(z.sum()) for z in poor(M.nodes[M.surface_cells["quad4"]])[0])])
    print("elements %d, corners %d, S4 %d, S4R %d" % tuple(np.sum(r, 0)), "| meshes with any: %d, %d, %d of" % tuple((np.array(r)[:, 1:] > 0).sum(0)), len(r))


if __name__ == "__main__":
    main()
