"""Fillets at the foot of a boss beside the edge of its plate, over which the ball rolls on: python rolled.py [number] [first seed] [folder]

Random plates with a sharp, a rounded, a chamfered or a sloping edge, and a cylinder or a cone near it. Two checks without the kernel: the centre of the ball at every sampled point of the blend has
exactly the distance r from the plate and the boss, whose distances are closed formulas; and the volume, for a cylinder beside a sharp upright edge, is an integral over the border of the blend.
The folder gets STEP files and the edges for larger_occ.py."""
import collections
import json
import math
import os
import sys
import time
import warnings
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import structcad as sc  # noqa: E402
import structcad.io  # noqa: E402


def volume(R, d, r):
    """Fillet of radius r between a plane, a cylinder R upright on it, and the straight edge of the plane at the distance d from the axis, R <= d < R + r.

    A third of the integral of X . n over its border, with the origin in the foot of the axis: nothing on the plane, -R on the cylinder. The ball touches the edge for an angle below p1."""
    p1 = math.acos(d / (R + r))
    g, w = np.polynomial.legendre.leggauss(80)

    def centre(p):
        y = (R + r) * np.cos(p)
        return np.array([y, (R + r) * np.sin(p), np.sqrt(r * r - (y - d)**2)])
    p, h = (g + 1) / 2 * p1, 1e-30
    C, dC = centre(p), np.imag(centre(p + 1j * h)) / h
    t0 = (g + 1) / 2                                        # along the arc from the edge to the cylinder: by angle between both contacts
    l, k = (np.array([np.full_like(p, d), C[1], 0 * p]) - C) / r, (C * np.array([[R / (R + r)], [R / (R + r)], [1]]) - C) / r

    def unit_on(l, k, s):                                   # on the great circle, by angle
        a = np.arccos(np.clip(np.sum(l * k, axis=0), -1, 1))
        return (np.sin((1 - s) * a) * l + np.sin(s * a) * k) / np.sin(a), a
    # the area of the envelope of balls: the angle times r (|C'| - r e . K), where e . K comes from the derivative of the point itself
    total = 0.
    L = lambda q: ((np.array([np.full_like(q, d), centre(q)[1], 0 * q]) - centre(q)) / r, (centre(q) * np.array([[R / (R + r)], [R / (R + r)], [1]]) - centre(q)) / r)
    for s, ws in zip(t0, w / 2):
        def Y(q):
            u, v = L(q)
            c = np.sum(u * v, axis=0)
            a = np.arccos(c)
            return centre(q) + r * (np.sin((1 - s) * a) * u + np.sin(s * a) * v) / np.sin(a)
        e, a = unit_on(l, k, s)
        y = Y(p)
        dp = np.imag(Y(p + 1j * h)) / h
        ds = r * a * (np.cos(s * a) * k - np.cos((1 - s) * a) * l) / np.sin(a)
        n = np.cross(dp.T, ds.T).T
        n *= -np.sign(np.sum(n * e, axis=0))
        total += ws * np.sum(w / 2 * p1 * np.sum(y * n, axis=0))
    total -= R * R * np.sum(w / 2 * p1 * C[2])
    ring = (math.pi - p1) * 2 * ((1 - math.pi / 4) * r * r * R + r**3 * (5 / 6 - math.pi / 4))      # over the plane: the area r^2 (1 - pi / 4) at its centre
    return 2 * total / 3 + ring


def polygon(P, x):
    """Signed distance of points from a convex polygon (counterclockwise), and whether the nearest point is a corner; numpy only."""
    P = np.asarray(P, float)
    e = np.roll(P, -1, axis=0) - P
    n = np.stack([e[:, 1], -e[:, 0]], axis=1) / np.linalg.norm(e, axis=1)[:, None]
    h = np.max(np.einsum("ijk,jk->ij", x[:, None, :] - P[None], n), axis=1)
    t = np.clip(np.einsum("ijk,jk->ij", x[:, None, :] - P[None], e) / np.sum(e * e, axis=1), 0, 1)
    return np.where(h <= 0, h, np.min(np.linalg.norm(x[:, None, :] - P[None] - t[..., None] * e[None], axis=2), axis=1))


def part(seed, model=None, k=1., wiggle=0.):
    """Shape, radius, rule for the foot, rule for the distance, volume of the fillet or None, name."""
    g = np.random.default_rng(seed)
    R, r, kind = g.uniform(3, 12), g.uniform(1, 6), ("sharp", "round", "chamfer", "slope")[seed % 4]
    size = g.uniform(.3, 1.5) if kind in ("round", "chamfer") else 0.
    d = R + size + g.uniform(.02, .95) * max(r - size, .3 * r)       # from the axis to the side; the foot stays on the plate
    if seed % 20 == 0:
        d = R                                               # touches the side
    lean = g.uniform(.05, .6) if kind == "slope" else 0.
    cone = max(g.uniform(-.2, .15), -.8 * R / (3 * r + 5)) if g.random() < .4 and seed % 20 else 0.
    H, T = 3 * r + 5, r + 8 + g.uniform(0, 5)
    R, r, size, d, H, T = (k * (1 + wiggle * z) * x for x, z in zip((R, r, size, d, H, T), g.uniform(-1, 1, 6)))
    if seed % 20 == 0:
        d = R
    m = model or sc.Model()
    W, B = 30 * k, 60 * k                                   # width beyond the axis and half length
    s = m.polygon([(-B, -W, -T), (-B, d + T * math.tan(lean), -T), (-B, d, 0), (-B, -W, 0)]).extrude((2 * B, 0, 0))
    edge = lambda e: all(abs(e.point_at(t)[1] - d) + abs(e.point_at(t)[2]) < 1e-6 * k for t in (0, .5, 1))
    if kind == "round":
        s = s.fillet(size, edge)
    if kind == "chamfer":
        s = s.chamfer(size, edge)
    s = s + (m.cone(R, R + cone * H, H) if cone else m.cylinder(R, H))
    foot = lambda e: all(abs(math.hypot(*e.point_at(t)[:2]) - R) + abs(e.point_at(t)[2]) < 1e-6 * k for t in (.1, .5, .8))
    c = size

    def plate(x):
        q = np.stack([x[:, 1], x[:, 2]], axis=1)
        prof = {"sharp": [(-W, -T), (d, -T), (d, 0), (-W, 0)], "slope": [(-W, -T), (d + T * math.tan(lean), -T), (d, 0), (-W, 0)], "chamfer": [(-W, -T), (d, -T), (d, -c), (d - c, 0), (-W, 0)],
                "round": [(-W, -T), (d - c, -T), (d - c, -c), (-W, -c)]}[kind]      # made smaller by the radius, and larger again
        return polygon(prof, q) - (c if kind == "round" else 0)

    def distance(x):
        b = polygon([(-R - cone * H, H), (-R, 0), (R, 0), (R + cone * H, H)], np.stack([np.hypot(x[:, 0], x[:, 1]), x[:, 2]], axis=1))
        return np.minimum(plate(x), b)
    distance.plate, distance.boss = plate, (cone, R + r * math.hypot(1, cone))
    want = None
    if kind == "sharp" and not cone:
        want = volume(R, d, r)
    return s, r, foot, distance, want, f"{kind} {'cone' if cone else 'cylinder'} R={R:.4g} r={r:.4g} d={d:.4g}" + (f" size={size:.3g}" if size else "") + (f" lean={lean:.3g}" if lean else "") + (f" growth={cone:.3g}" if cone else "")


def check(q, s, r, distance, want):
    """The largest difference from r of the distance between points of the blend and the path of the centres, and the error of the volume, both relative; and the defects.

    The path: at an angle about the axis, the height where a point at the distance r from the boss has the distance r from the plate too, found by halving intervals."""
    slope, base = distance.boss

    def centre(p):
        lo, hi = np.full(len(p), -.9999999 * r), np.full(len(p), 1.0001 * r)
        X = lambda z: np.stack([(base + slope * z) * np.sin(p), (base + slope * z) * np.cos(p), z], axis=1)
        for _ in range(60):
            z = (lo + hi) / 2
            far = distance.plate(X(z)) > r
            lo, hi = np.where(far, lo, z), np.where(far, z, hi)
        return X((lo + hi) / 2)
    X = np.concatenate([s.model._m.facets(f.index)[0] for f in q.faces_with("fillet")])
    X = X[distance(X) > 1e-7 * r]                           # the contact lines, and the round of the edge, which has the tag too
    X = X[np.random.default_rng(0).permutation(len(X))[:400]]
    p = np.arctan2(X[:, 0], X[:, 1])
    a, b, gold = p - .6, p + .6, (5**.5 - 1) / 2            # the nearest centre, by golden sections; its angle is near that of the point
    far = lambda p: np.linalg.norm(X - centre(p), axis=1)
    for _ in range(28):
        c, d = b - gold * (b - a), a + gold * (b - a)
        left = far(c) < far(d)
        a, b = np.where(left, a, c), np.where(left, d, b)
    worst = float(np.abs(far((a + b) / 2) / r - 1).max())
    return worst, 0. if want is None else (q.volume - s.volume) / want - 1, q.check()


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    a = [x for x in sys.argv[1:]]
    n, first, out = int(a[0]) if a else 60, int(a[1]) if len(a) > 1 else 0, a[2] if len(a) > 2 else None
    count, T, data = collections.Counter(), [], []
    for i in range(first, first + n):
        s, r, foot, distance, want, name = part(i)
        if out:
            os.makedirs(out, exist_ok=True)
            sc.io.write_step(s, f"{out}/{len(data)}.step")
            data.append(dict(n=name, r=r, e=[[list(map(float, e.point_at(t))) for t in (.2, .5, .8)] for e in s.edges if foot(e)]))
            json.dump(data, open(f"{out}/list.json", "w"))
        t = time.perf_counter()
        try:
            q = s.fillet(r, foot)
        except (ValueError, RuntimeError) as e:
            count["refused"] += 1
            print(i, name, "refused:", str(e)[-230:], flush=True)
            continue
        T.append(time.perf_counter() - t)
        a, b, c = check(q, s, r, distance, want)
        ok = a < 1e-7 and abs(b) < 1e-8 and not c
        count["right" if ok else "WRONG"] += 1
        if not ok:
            print(i, name, f"WRONG: ball {a:.1e}, volume {b:.1e}, {c[:1]}", flush=True)
    print(dict(count), f"median {1e3 * float(np.median(T)) if T else 0:.0f} ms")
