"""Sides of points beside tips, pointed corners, sharp and tangent edges and places where a surface meets its own axis: python verification/robust/tip_sides.py [NUMBER] [FIRST SEED] [-v] [--solids]

Every body is made of primitives: an outer part, cavities that end close to its wall, and one more piece that is added or cut. The side of a point follows from the inequalities of the primitives, without a
kernel, faces, normals or triangles. The points lie in all directions around the tips, corners, edges and contacts, from 1e-5 to 1 times the size away, and in the whole box; those closer than 1e-6 of the
size to a surface are not asked. contains() and distances() have to give the same side. --solids: Booleans of the bodies instead: a ball at a place beside a tip is cut out of the solid, or lies in the cavity;
the volume and the faces, the distance to the ball and the mesh with a node there tell whether the side was right. STRUCTCAD=folder takes another build. The last line counts."""
import collections
import math
import os
import sys
import warnings

sys.path.insert(0, os.environ.get("STRUCTCAD") or os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import numpy as np
import structcad as sc


class Piece:
    """name, make(model), f(points): negative inside and never larger than the distance, places: points of interest"""
    def __init__(self, name, make, f, places=()):
        self.name, self.make, self.f, self.places = name, make, f, [np.asarray(p, float) for p in places]


def heights(X, o, a):
    z = (X - o) @ a
    return z, np.linalg.norm(X - o - z[:, None] * a, axis=1)


def around(a):
    u = np.cross(a, np.eye(3)[np.argmin(abs(a))])
    u /= np.linalg.norm(u)
    return u, np.cross(a, u)


def cone(o, a, r0, r1, h):
    """Radius r0 at o, r1 at the height h; one of them may be 0."""
    s = (r1 - r0) / h
    c = 1 / math.hypot(1, s)

    def f(X):
        z, r = heights(X, o, a)
        return np.max([-z, z - h, (r - r0 - s * z) * c], axis=0)
    u, v = around(a)
    rim = [o + a * z + r * (math.cos(w) * u + math.sin(w) * v) for z, r in ((0, r0), (h, r1)) for w in ((.3, 2.1, 4.4) if r else (0,))]
    return Piece("tip" if r0 * r1 == 0 else "cone", lambda m: m.cylinder(r0, h, origin=tuple(o), axis=tuple(a)) if r0 == r1 else m.cone(r0, r1, h, origin=tuple(o), axis=tuple(a)), f, rim)


def flat(name, P, faces, places=None):
    """Convex body with plane faces."""
    P, mid = np.array(P, float), np.mean(P, axis=0)
    N = []
    for q in faces:
        n = np.cross(P[q[1]] - P[q[0]], P[q[2]] - P[q[0]])
        n /= np.linalg.norm(n)
        N.append((n * (1 if n @ (P[q[0]] - mid) > 0 else -1), P[q[0]]))
    return Piece(name, lambda m: m.polyhedron([tuple(p) for p in P], faces), lambda X: np.max([(X - p) @ n for n, p in N], axis=0), P if places is None else places)


def ball(c, r):
    return Piece("ball", lambda m: m.sphere(r, center=tuple(c)), lambda X: np.linalg.norm(X - c, axis=1) - r)


def turned(name, c, a, R, r):
    """A disk about an axis that it touches (R = r) or crosses: the larger part of it (R > 0) or the smaller one (R < 0) is turned. Tips at both ends of the chord."""
    u, _ = around(a)
    h = math.sqrt(max(r * r - R * R, 0))

    def make(m):
        at = lambda x, z: tuple(c + x * u + z * a)
        if h == 0:
            s = m.face(m.circle(r, center=at(R, 0), normal=tuple(np.cross(a, u))))
        else:
            s = m.face(m.wire(m.arc3(at(0, -h), at(R + r, 0), at(0, h)), m.line(at(0, h), at(0, -h))))
        return s.revolve(axis=tuple(a), origin=tuple(c))

    def f(X):
        z, q = heights(X, c, a)
        return np.hypot(q - R, z) - r
    return Piece(name, make, f, [c + h * a, c - h * a])


def direction(g):
    v = g.normal(size=3)
    return v / np.linalg.norm(v)


def frame(g):
    q = np.linalg.qr(g.normal(size=(3, 3)))[0]
    return q * np.sign(np.linalg.det(q))


def cavity(g, wall):
    """A piece with a sharp place at the distance t from the point p of the wall, whose outward normal is n; it stays within 5 of p."""
    p, n, r = wall
    t, L, u = 10**g.uniform(-2.3, -.1), g.uniform(1.5, 5), g.uniform
    a = n + (direction(g) * u(0, .6) if g.random() < .6 else 0)
    a /= np.linalg.norm(a)
    T = p - n * t                                            # the tip
    v, w = around(a)
    k = str(g.choice(["tip", "blunt", "pyramid", "wedge", "lemon", "apple", "ring", "ball", "half cone", "lens", "rod", "touching"]))
    if k == "tip":                                           # half angles from 1 to 75 degrees
        return cone(T - a * L, a, min(L * math.tan(math.radians(10**u(0, 1.87))), 2.5), 0., L), T
    if k == "blunt":
        q = u(.2, 1.5)
        return cone(T - a * L, a, q * u(.1, 3), q, L), T
    if k == "pyramid":
        i, s = int(g.integers(3, 6)), min(L * math.tan(math.radians(10**u(.3, 1.8))), 2.5)
        b = [T - a * L + s * (math.cos(2 * math.pi * j / i) * v + math.sin(2 * math.pi * j / i) * w) for j in range(i)]
        return flat(k, [T] + b, [list(range(1, i + 1))] + [[0, j + 1, (j + 1) % i + 1] for j in range(i)]), T
    if k == "wedge":                                         # an edge with an angle from 1 to 150 degrees
        s, l, q = min(L * math.tan(math.radians(10**u(-.3, 1.87))), 2.5), u(.5, 2.5), u(0, 1)
        P = [T - l * w, T - a * L + s * v - l * w, T - a * L - q * s * v - l * w, T + l * w, T - a * L + s * v + l * w, T - a * L - q * s * v + l * w]
        return flat(k, P, [[0, 1, 2], [3, 4, 5], [0, 1, 4, 3], [1, 2, 5, 4], [2, 0, 3, 5]], P + [T, T + .4 * l * w]), T
    if k in ("lemon", "apple", "ring"):                      # tips where the surface meets its own axis; a "ring" only touches it
        q = u(.4, 1.2)
        R = {"lemon": -q * u(.3, .95), "apple": q * u(.1, .95), "ring": q}[k]
        return turned(k, T - a * (math.sqrt(q * q - R * R) if k == "lemon" else q), a, R, q), T
    if k == "ball":
        return ball(p - n * (t + (q := u(.3, 2))), q), T
    if k == "touching":                                      # two balls or cylinders of one direction, tangent inside
        q, s = u(.5, 1.6), u(.3, .9)
        if g.random() < .5:
            A, B = ball(p - n * (t + q), q), ball(p - n * (t + s * q), s * q)
            return Piece("tangent balls", lambda m: A.make(m) - B.make(m), lambda X: np.maximum(A.f(X), -B.f(X)), [T]), T
        A, B = cone(p - n * (t + q) - w * L / 2, w, q, q, L), cone(p - n * (t + s * q) - w * L, w, s * q, s * q, 2 * L)
        return Piece("tangent edge", lambda m: A.make(m) - B.make(m), lambda X: np.maximum(A.f(X), -B.f(X)), [T, T + .3 * L * w, T - .5 * L * w]), T
    if k == "half cone":
        A = cone(T - a * L, a, min(L * math.tan(math.radians(10**u(.3, 1.8))), 2.5), 0., L)
        Q = frame(g)
        Q[2] -= a * (Q[2] @ a) * (g.random() < .7)           # the plane contains the axis, or only the tip
        Q[2] /= np.linalg.norm(Q[2])
        e, z = around(Q[2])
        B = flat("block", [T + 9 * (x * e + y * z) + q * Q[2] for q in (0, 9) for x, y in ((-1, -1), (1, -1), (1, 1), (-1, 1))], [[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]])
        return Piece(k, lambda m: A.make(m) - B.make(m), lambda X: np.maximum(A.f(X), -B.f(X)), [T, T - .3 * L * a]), T
    if k == "lens":                                          # circular edge of an angle between small and large
        q, x = u(.6, 1.6), u(.05, 1.52)
        A, B = (ball(T - q * (a * math.cos(x) + z * v * math.sin(x)), q) for z in (-1, 1))
        o = T - q * a * math.cos(x)                          # centre of the edge
        return Piece(k, lambda m: A.make(m) & B.make(m), lambda X: np.maximum(A.f(X), B.f(X)), [T, 2 * o - T]), T
    q = u(.1, .8)
    return cone(T - a * L, a, q, q, L), T


def body(seed):
    """Pieces (sign, piece), the places of interest and the size."""
    g = np.random.default_rng(seed)
    u, Q = g.uniform, frame(g) if g.random() < .7 else np.eye(3)
    c, k = (u(-20, 20, 3) if g.random() < .3 else np.zeros(3)), str(g.choice(["rod", "cone", "ball", "block", "spike"]))
    h, a = u(8, 20), Q[2]
    r = u(4, 7)
    if k in ("rod", "cone", "spike"):
        r1 = {"rod": r, "cone": r * u(.4, .9), "spike": 0.}[k]
        P = [(1, cone(c, a, r, r1, h))]
    elif k == "ball":
        P = [(1, ball(c, r))]
    else:
        b = np.array([u(6, 14), u(6, 14), h])
        P = [(1, flat(k, [c + (np.array(e) * b) @ Q for e in ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))], [[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]))]

    def wall():
        w = u(0, 2 * math.pi)
        d = math.cos(w) * Q[0] + math.sin(w) * Q[1]
        if k == "ball":
            n = direction(g)
            return c + r * n, n, r
        if k == "block":
            i, s = int(g.integers(3)), int(g.integers(2))
            y = u(.3, .7, 3)
            y[i] = s
            return c + (y * b) @ Q, Q[i] * (2 * s - 1), 9.
        if g.random() < .2:
            return c + d * r * u(0, .5), -a, 9.
        s, z = (r1 - r) / h, u(.2, .7)
        return c + a * z * h + d * (r + s * z * h), (d - s * a) / math.hypot(1, s), r
    names = [k]
    for _ in range(int(g.integers(1, 4))):
        q, T = cavity(g, w := wall())
        q.places, q.way = q.places + [T], w[1]
        P.append((-1, q))
        names.append("-" + q.name)
    if g.random() < .4:                                      # a horn, a rod through the wall, or a cavity that is filled again
        p, n, _ = wall()
        q = cone(p - n * .5, n, u(.3, 1.5), 0. if g.random() < .7 else .2, u(1, 5))
        P.append((1, q))
        names.append("+" + q.name)
    return P, "".join(names), g


def value(P, X):
    v = P[0][1].f(X)
    for s, q in P[1:]:
        v = np.minimum(v, q.f(X)) if s > 0 else np.maximum(v, -q.f(X))
    return v


def points(P, g, n=26):
    """Around the places, at distances from 1e-5 to 1 times 5, and in the box around the whole."""
    at = np.array([p for s, q in P for p in q.places])
    if not len(at):
        at = np.zeros((1, 3))
    if len(at) > 14:
        at = np.concatenate([at[g.choice(len(at) - 1, 13, replace=False)], at[-1:]])
    d = g.normal(size=(len(at), n, 3))
    X = at[:, None] + d / np.linalg.norm(d, axis=2)[..., None] * (5 * 10**g.uniform(-5, 0, (len(at), n)))[..., None]
    lo, hi = at.min(0) - 3, at.max(0) + 3
    # straight towards the wall and away from it, a little aside: there two walls that touch are equally near, and a tip is nearest
    way = [q.places[-1] + z * q.way * 5 * 10**g.uniform(-4, 0) + g.normal(size=3) * 10**g.uniform(-9, -2) for s, q in P[1:] if s < 0 for z in (-1, 1) * 10]
    return np.concatenate([X.reshape(-1, 3), way, g.uniform(lo, hi, (60, 3))])


def made(P, m):
    s = P[0][1].make(m)
    for k, q in P[1:]:
        s = s + q.make(m) if k > 0 else s - q.make(m)
    return s


def sides(seed):
    """what happened, name, number of points, wrong ones of contains() and of distances(), one of them, all of them"""
    P, name, g = body(seed)
    X = points(P, g)
    v = value(P, X)
    try:
        s = made(P, sc.Model())
        if (unit := float(np.random.default_rng(seed + 10**7).choice([1, 1, 1, 1e-3, 1e3]))) != 1:
            s, X, v = s.scale(unit), X * unit, v * unit
    except (ValueError, RuntimeError) as e:
        return "not made", name, 0, 0, 0, str(e)[:150], X[:0]
    size = float(np.linalg.norm(np.subtract(*s.bbox)))
    X, v = X[abs(v) > 1e-6 * size], v[abs(v) > 1e-6 * size]
    try:
        d = np.asarray(s.distances(X).value)
        c = np.array([s.contains(tuple(x)) for x in X])
    except RuntimeError as e:
        return "refused", name, 0, 0, 0, str(e)[:150], X[:0]
    w1, w2 = c != np.where(v < 0, 1, -1), (d < 0) != (v < 0)
    k = np.nonzero(w1 | w2)[0]
    return "right" if not len(k) else "WRONG", name, len(X), int(w1.sum()), int(w2.sum()), [(X[i].tolist(), float(v[i]), float(d[i]), int(c[i])) for i in k[:2]], X[k]


def solids(seed, X=None):
    """The same with solids: what happened, name, number of questions, wrong Booleans, wrong distances, wrong meshes."""
    P, name, g = body(seed)
    m, X = sc.Model(), points(P, g) if X is None else np.asarray(X)
    v, wrong, asked = value(P, X), [[], [], []], 0
    try:
        s = made(P, m)
        n = len(s.faces)
    except (ValueError, RuntimeError) as e:
        return "not made", name, 0, 0, 0, 0, str(e)[:150]
    size = float(np.linalg.norm(np.subtract(*s.bbox)))
    X, v = X[abs(v) > 1e-5 * size], v[abs(v) > 1e-5 * size]
    # those beside a sharp place, nearer to it than to 1.5 times the nearest surface, first; 8 of them
    at = np.array([p for _, q in P[1:] for p in q.places]).reshape(-1, 3)
    near = np.array([np.linalg.norm(at - x, axis=1).min() < 1.5 * abs(w) for x, w in zip(X, v)], bool)
    k = np.concatenate([g.permutation(np.nonzero(near)[0]), np.nonzero(~near)[0]])[:8]
    for x, w in zip(X[k], v[k]):
        asked += 1
        r = .5 * abs(w)
        b, U = m.sphere(r, center=tuple(x)), 4 / 3 * math.pi * r**3
        try:
            got = [(s & b).volume / U, 1 - (b - s).volume / U, float(len((s - b).faces) > n), float(len((s + b).faces) == n)]       # small balls do not show in the volume of s
            if max(abs(q - (w < 0)) for q in got) > 1e-6:
                wrong[0].append((x.tolist(), float(w), got))
        except (ValueError, RuntimeError) as e:
            wrong[0].append((x.tolist(), float(w), str(e)[:150]))
        if (s.distance(b).value == 0) != (w < 0):
            wrong[1].append((x.tolist(), float(w)))
    for x, w in [(x, w) for x, w in zip(X[k], v[k]) if w < 0][:1]:      # a point in the solid becomes a node of its elements
        try:
            M = m.collect([s, m.point(tuple(x))]).mesh(size / 6)
        except (ValueError, RuntimeError):                  # the mesh of such a body may be refused for other reasons
            continue
        used = np.unique(np.concatenate([np.ravel(c) for c in M.solid_cells.values()]))
        asked += 1
        if np.linalg.norm(M.nodes[used] - x, axis=1).min() > 1e-9 * size:
            wrong[2].append((x.tolist(), float(w)))
    return "WRONG" if any(wrong) else "right", name, asked, *map(len, wrong), [q[0] for q in wrong if q]


def main():
    a = [int(x) for x in sys.argv[1:] if x[0] != "-"]
    n, first = a[0] if a else 100, a[1] if len(a) > 1 else 0
    warnings.simplefilter("ignore")                          # thin walls and flat tetrahedra are meant to be there
    count, total = collections.Counter(), np.zeros(4, int)
    names = ("Booleans", "distances of shapes", "meshes") if "--solids" in sys.argv else ("contains()", "distances()")
    for seed in range(first, first + n):
        what, name, asked, *wrong, why = solids(seed) if "--solids" in sys.argv else sides(seed)[:-1]
        count[what] += 1
        total[:1 + len(wrong)] += (asked, *wrong)
        if what in ("WRONG", "refused") or "-v" in sys.argv:
            print(seed, what, name, asked, *wrong, why, flush=True)
    print(dict(count), f"{total[0]} asked, wrong:", ", ".join(f"{q} {k}" for q, k in zip(names, total[1:])))


if __name__ == "__main__":
    main()
