"""Tips with 4 to 6 edges, some of them filleted on their own: python verification/robust/tips.py FROM TO [--tol=1e-7] [--lib=PYTHON_DIR]

A pyramid of random slopes with two to all but one of its edges filleted: by the exact method, or with a radius each by cutting off the wedges one by one. The contact lines of the
blends cross at the tip at any angle, often a very small one, and places that are apart by about the tolerance are rare: a larger one, --tol=1e-5, makes them a hundred times more frequent. The right answer comes from formulas: a point of the pyramid is lost where it lies in the wedge between an edge and its two contact lines and outside of the cylinder. Checked:
points around the tip, and the volume along 160 000 vertical rays on two grids; their difference tells how good it is. One line for every failure, the last line counts."""
import json
import os
import sys
import time

lib = next((a[6:] for a in sys.argv if a.startswith("--lib=")), os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
sys.path.insert(0, lib)
import numpy as np
import structcad as sc

tol = float(next((a[6:] for a in sys.argv if a.startswith("--tol=")), 1e-7))


def make(seed):
    """Outline of the base, height of the tip at the origin of x and y, filleted edges with their radii."""
    g = np.random.default_rng(seed)
    n = int(g.integers(4, 7))
    a = (np.arange(n) + g.uniform(-.28, .28, n)) * 2 * np.pi / n + g.uniform(0, 6)
    base = np.c_[np.cos(a), np.sin(a)] * (g.uniform(.95, 1.05) if n == 6 else g.uniform(.8, 1.2, (n, 1))) * 50
    k = int(g.integers(2, n))
    chosen = sorted(g.choice(n, k, replace=False).tolist())
    r = np.full(k, g.uniform(1, 5)) if g.uniform() < .5 else g.uniform(1, 5, k)
    return base, float(g.uniform(8, 60)), chosen, r.tolist()


def convex(base):
    d = np.roll(base, -1, 0) - base
    e = np.roll(d, -1, 0)
    return (d[:, 0] * e[:, 1] - d[:, 1] * e[:, 0]).min() > 50


def faces(base, h):
    """Outward normals and offsets of the sides; side i lies between the edges i and i + 1."""
    T = np.array([0, 0, h])
    B = np.c_[base, np.zeros(len(base))]
    N = np.cross(B - T, np.roll(B, -1, 0) - T)
    N /= np.linalg.norm(N, axis=1)[:, None]
    return N, N @ T, B, T


def tools(base, h, chosen, r):
    """Half spaces (N, c) of the wedge of every blend, N x < c, its axis and radius, and where it ends."""
    N, _, B, T = faces(base, h)
    out = []
    for i, q in zip(chosen, r):
        t = (B[i] - T) / np.linalg.norm(B[i] - T)
        n1, n2 = N[i - 1], N[i]
        C = T - (n1 + n2) * q / (1 + n1 @ n2)      # of the axis, beside the tip
        s = []
        for n in (n1, n2):
            m = np.cross(t, n)
            m *= np.sign(m @ (C - T))
            s.append((m, m @ C))      # from the edge as far as the contact line, on both faces
        k = n1 @ n2
        out.append((s, C, t, q, t @ T - 3 * (q * np.sqrt((1 - k) / (1 + k)) + q)))      # the blend goes on past the tip so far
    return out


def reach(n, T, C, t):
    """From the edge to the contact line whose half space has the normal n."""
    return n * (n @ (C - T))


def inside(P, base, h, tool):
    N, c, _, _ = faces(base, h)
    ok = (P[:, 2] > 0) & (P @ N.T < c).all(1)
    for s, C, t, q, end in tool:
        w = P - C
        ok &= ~(kite(s, P) & (P @ t > end) & ((w * w).sum(1) - (w @ t)**2 > q * q))
    return ok


def kite(s, P):
    return (P @ s[0][0] < s[0][1]) & (P @ s[1][0] < s[1][1])


def volume(base, h, tool, shift, n=400):
    """Along vertical rays: the middle of every piece between two crossings decides for it."""
    N, c, B, _ = faces(base, h)
    lo, hi = base.min(0), base.max(0)
    x, y = ((np.arange(n) + shift) / n * (hi[k] - lo[k]) + lo[k] for k in (0, 1))
    X = np.stack(np.meshgrid(x, y), -1).reshape(-1, 2)
    P = np.c_[X, np.zeros(len(X))]
    zs = [np.zeros(len(X))] + [(ci - P @ ni) / ni[2] for ni, ci in zip(N, c)]
    for s, C, t, q, end in tool:
        zs += [(ci - P @ ni) / ni[2] for ni, ci in s if abs(ni[2]) > 1e-9]
        zs.append((end - P @ t) / t[2])
        w = P - C
        a, b, k = 1 - t[2]**2, w[:, 2] - (w @ t) * t[2], (w * w).sum(1) - (w @ t)**2 - q * q
        d = np.sqrt(np.maximum(b * b - a * k, 0))
        zs += [(-b - d) / a, (-b + d) / a]
    Z = np.sort(np.clip(np.array(zs), 0, h), 0)
    v = 0.
    for k in range(len(Z) - 1):
        l = Z[k + 1] - Z[k]
        on = np.flatnonzero(l > 1e-12)
        v += l[on][inside(np.c_[X[on], .5 * (Z[k + 1] + Z[k])[on]], base, h, tool)].sum()
    return v * np.prod((hi - lo) / n)


def edge(s, b, h):
    """The edge that is left of the one from the corner b to the tip."""
    B, T = np.array([*b, 0]), np.array([0, 0, h])
    off = [max(np.linalg.norm(np.cross(np.array(e.point_at(f)) - T, B - T)) for f in (0, .5, 1)) for e in s.edges]
    return s.edges[int(np.argmin(off))]


def case(seed):
    base, h, chosen, r = make(seed)
    if not convex(base):
        return None
    m, tool = sc.Model(), tools(base, h, chosen, r)
    m._m.tol = tol
    n = len(base)
    s = m.polyhedron([(float(x), float(y), 0.) for x, y in base] + [(0., 0., h)], [list(range(n))[::-1]] + [[i, (i + 1) % n, n] for i in range(n)])
    try:
        E = [edge(s, base[i], h) for i in chosen]
        if len(set(r)) == 1:
            s = s.fillet(r[0], E, method="exact")
        else:
            T, k = np.array([0, 0, h]), lambda p: tuple(map(float, p))
            for i, q, (w, C, t, _, end) in zip(chosen, r, tool):
                a, L = end - t @ T, np.hypot(np.hypot(*base[i]), h) + 6 * q - (end - t @ T)
                f = m.polygon([k(p + t * a) for p in (T, T + reach(w[0][0], T, C, t), C, T + reach(w[1][0], T, C, t))]).extrude(k(t * L))
                s = s - (f - m.cylinder(q, L + 2, origin=k(C + t * (a - 1)), axis=k(t)))
        got = s.volume
    except Exception as e:
        return dict(r="refused" if "boolean" in str(e) or "chart" in str(e) else "not made", msg=str(e)[:160])      # by the operation, or by the rules of the blend
    g = np.random.default_rng(seed)
    P = np.array([0, 0, h]) + g.normal(size=(300, 3)) * max(r) * g.choice([.3, 1, 3], (300, 1))
    want = inside(P, base, h, tool)
    near = np.array([inside(P + d, base, h, tool) != want for d in max(1e-4, 1e3 * tol) * np.vstack([np.eye(3), -np.eye(3)])]).any(0)
    bad = sum((s.contains(tuple(map(float, p))) > 0) != w for p, w, z in zip(P, want, near) if not z)
    a, b = volume(base, h, tool, .31), volume(base, h, tool, .77)
    err, room = abs(got - .5 * (a + b)) / got, 5 * abs(a - b) / got + 3e-6 + 10 * tol
    return dict(r="wrong" if bad or err > room else "ok", err=err, room=room, msg=f"{bad} points" if bad else "")


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    count, z, worst = {}, time.time(), 0.
    for i in range(int(a[0]), int(a[1])):
        q = case(i)
        if q is None:
            continue
        count[q["r"]] = count.get(q["r"], 0) + 1
        worst = max(worst, q.get("room", 0))
        if q["r"] in ("refused", "wrong"):
            print(json.dumps(dict(seed=i, edges=len(make(i)[0]), blends=len(make(i)[2]), **q)))
        if time.time() - z > 95:
            count["until"] = i
            break
    print(json.dumps(dict(count, room=worst)))
