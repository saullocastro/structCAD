"""Random offsets and shells against the definition, without a kernel for the expected side of a point: python rule.py [number] [first seed] [-v] [--count: only made or refused, nothing is checked] [--save=FOLDER of refused requests, for rule_occ.py]
[--deep=N: N times as many points, and as many on both sides of every face of the result] [--known: requests whose result was wrong once].

The part is a list of boxes, cylinders, cones and spheres that are added or cut. The rule only uses their equations: a dense cloud of points on the primitives, of which those stay that
separate inside from outside, gives distances with an error of about h^2 / 2t. A point x on the side to which the faces move is swept
    round joints   if a moving face is nearer than its distance t, and the straight way to it does not leave that side;
    sharp joints   also if the nearest place p on a face is at an edge or a corner, and x is not farther than t_i from each of the continued surfaces that meet at p (0 for an open face).
offset = part + swept, or part - swept inwards; shell = the swept part. Points within the error of the cloud are left out. More checks: volume against the share of uniform points,
check(), a mesh whose volume agrees. Every result has to be right, or refused.

Random points find a wrong piece only if it is large. Every wrong piece has a wrong border, though, and that consists of faces of the result: so --deep asks for points on both sides of every one of
them, just outside of the error of the cloud, and small distances get a finer cloud."""
import collections
import json
import math
import os
import sys
import time
import warnings
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import structcad as sc  # noqa: E402

E = 1e-4                                                    # the cloud keeps this distance from the edges, where inside and outside are not defined
H = .3                                                      # spacing of the cloud; the parts have 20 to 40
# Requests that had a wrong result without a message, or a cut joint that only looked wrong (1100327, 1100928, 1101899, 1102502, 1103495, 1104019, 1100114, 1100490, 1101108, 1101362, 1105747, 1101189). They must be right or refused. 1600652, 1601784, 1601864 and 1701570 had a right body, whose distances() or contains() was wrong; 1600335, 1600437 and 1601513 only looked wrong.
KNOWN = [970099, 970583, 1000086, 1000097, 1000108, 1100010, 1100037, 1100096, 1100327, 1100452, 1100550, 1100765, 1100831, 1100928, 1100936, 1101116, 1101148, 1101836, 1101899, 1102126, 1102232, 1102339, 1102402, 1102502,
         1103179, 1103249, 1103490, 1103495, 1103685, 1104019, 1104207, 1104381, 1104921, 1100114, 1100490, 1101108, 1101362, 1101012,
         1104105, 1104593, 1105473, 1105554, 1105627, 1105662, 1105747, 1100199, 1101189, 1105438, 1201973, 1200306, 1203125, 1205973, 1301795, 1402911,
         1600652, 1601784, 1601864, 1600335, 1600437, 1601513, 1603930, 1701570]
DEEP = next((int(x[7:]) for x in sys.argv if x.startswith("--deep=")), 0)


class Prim:
    """A convex primitive: surfaces f (signed distances, negative inside) and points on them with normals."""
    def __init__(self, sign, kind, *v):
        self.sign, self.kind, self.v = sign, kind, v
        if kind == "box":
            lo, hi = (np.array(x, float) for x in v)
            self.f = [lambda x, k=k, z=z: z * (x[:, k] - (hi if z > 0 else lo)[k]) for k in range(3) for z in (-1, 1)]
            self.X = []
            for k in range(3):
                a, b = [j for j in range(3) if j != k]
                u, w = (np.linspace(lo[j] + E, hi[j] - E, max(3, int((hi - lo)[j] / H) + 2)) for j in (a, b))
                g = np.stack(np.meshgrid(u, w), -1).reshape(-1, 2)
                for z in (-1, 1):
                    x, n = np.empty((len(g), 3)), np.zeros((len(g), 3))
                    x[:, a], x[:, b], x[:, k], n[:, k] = g[:, 0], g[:, 1], (hi if z > 0 else lo)[k], z
                    self.X.append((x, n))
        elif kind == "sphere":
            c, r = np.array(v[0], float), v[1]
            self.f = [lambda x: np.linalg.norm(x - c, axis=1) - r]
            n = int(4 * math.pi * r * r / H**2) + 50
            i = np.arange(n) + .5
            t, p = np.arccos(1 - 2 * i / n), math.pi * (1 + 5**.5) * i
            q = np.stack([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)], 1)
            self.X = [(c + r * q, q)]
        else:                                               # cylinder or cone: origin, axis, length, radii at both ends
            o, a, l, r0, r1 = v
            o, a = np.array(o, float), np.array(a, float) / np.linalg.norm(a)
            e = np.cross(a, [1, 0, 0] if abs(a[0]) < .6 else [0, 1, 0])
            e /= np.linalg.norm(e)
            e2, s, c = np.cross(a, e), (r1 - r0) / l, 1 / math.hypot(1, (r1 - r0) / l)
            rad = lambda x: np.linalg.norm(x - o - ((x - o) @ a)[:, None] * a, axis=1)
            self.f = [lambda x: -((x - o) @ a), lambda x: (x - o) @ a - l, lambda x: (rad(x) - r0 - s * ((x - o) @ a)) * c]
            ring = lambda r, z: o + z * a + r * (np.cos(w)[:, None] * e + np.sin(w)[:, None] * e2)
            self.X = []
            for z, r, d in ((0, r0, -1), (l, r1, 1)):
                if r == 0:                                  # a tip has no end face
                    self.X.append((np.empty((0, 3)),) * 2)
                    continue
                x = [o[None] + z * a]
                for q in np.linspace(0, r - E, max(2, int(r / H) + 2))[1:]:
                    w = np.linspace(0, 2 * math.pi, int(2 * math.pi * q / H) + 8)
                    x.append(ring(q, z))
                x = np.concatenate(x)
                self.X.append((x, np.tile(d * a, (len(x), 1))))
            x, n, w = [], [], np.linspace(0, 2 * math.pi, int(2 * math.pi * max(r0, r1) / H) + 8)
            for z in np.linspace(E, l - E, int(l / H) + 2):
                x.append(ring(r0 + s * z, z))
                n.append((np.cos(w)[:, None] * e + np.sin(w)[:, None] * e2 - s * a) * c)
            self.X.append((np.concatenate(x), np.concatenate(n)))

    def value(self, x):
        return np.max([f(x) for f in self.f], axis=0)

    def make(self, m):
        v = self.v
        if self.kind == "box":
            return m.box(*(float(b - a) for a, b in zip(*v)), origin=tuple(map(float, v[0])))
        if self.kind == "sphere":
            return m.sphere(v[1], center=tuple(map(float, v[0])))
        o, a, l, r0, r1 = v
        return m.cylinder(r0, l, origin=tuple(o), axis=tuple(a)) if r0 == r1 else m.cone(r0, r1, l, origin=tuple(o), axis=tuple(a))


def value(P, x):
    r = P[0].value(x)
    for p in P[1:]:
        r = np.minimum(r, p.value(x)) if p.sign > 0 else np.maximum(r, -p.value(x))
    return r


def part(g):
    u = g.uniform
    a, b, h = u(18, 36), u(18, 36), u(6, 24)
    P = [Prim(1, "box", (0, 0, 0), (a, b, h))] if g.random() < .75 else [Prim(1, "cyl", (a / 2, b / 2, 0), (0, 0, 1), h, (R := u(8, 14)), R if g.random() < .6 else R * u(.3, .9))]
    names = []
    for _ in range(int(g.integers(1, 4))):
        x, y, r = a * u(.25, .75), b * u(.25, .75), u(1.5, 7)
        what = str(g.choice(["boss", "bored", "cone", "tip", "rib", "step", "hole", "inclined", "blind", "pocket", "cross", "ball", "dimple", "notch", "slot end"]))
        names.append(what)
        l = u(4, 20)
        if what in ("boss", "bored"):
            P.append(Prim(1, "cyl", (x, y, h / 2), (0, 0, 1), h / 2 + l, r, r))
            if what == "bored":
                P.append(Prim(-1, "cyl", (x, y, -h), (0, 0, 1), 3 * h + l, (q := r * u(.3, .8)), q))
        elif what == "cone":
            P.append(Prim(1, "cone", (x, y, h), (0, 0, 1), l, r, r * u(.2, .8)))
        elif what == "tip":
            P.append(Prim(1, "cone", (x, y, h), (0, 0, 1), l, r, 0.))
        elif what == "rib":
            w = u(1, 4)
            P.append(Prim(1, "box", (x - w, 0 if g.random() < .5 else b * .1, h * .5), (x + w, b * u(.6, 1), h + l)))
        elif what == "step":
            P.append(Prim(1, "box", (0, 0, h * .5), (x, b if g.random() < .5 else y, h + l)))
        elif what in ("hole", "inclined"):
            d = (0, 0, 1) if what == "hole" else (u(-.4, .4), u(-.4, .4), 1)
            P.append(Prim(-1, "cyl", (x - 40 * d[0], y - 40 * d[1], h - 40), d, 90, r, r))
        elif what == "blind":
            P.append(Prim(-1, "cyl", (x, y, h * u(.2, .8)), (0, 0, 1), 60, r, r))
        elif what == "pocket":
            P.append(Prim(-1, "box", (x - r, y - r * u(.4, 1), h * u(.2, .8)), (x + r, y + r, 90)))
        elif what == "cross":
            P.append(Prim(1, "cyl", (a * u(-.4, .3), y, h * u(.4, .7)), (1, 0, 0), a * u(.8, 1.4), r, r))
        elif what == "ball":
            P.append(Prim(1, "sphere", (x, y, h + r * u(-.6, .6)), r))
        elif what == "dimple":
            P.append(Prim(-1, "sphere", (x, y, h + r * u(-.3, .6)), r))
        elif what == "notch":
            P.append(Prim(-1, "box", (x, -9, h * u(.2, .7)), (x + 2 * r, 99, 99)))
        else:
            P.append(Prim(1, "cyl", (a, b / 2, 0), (0, 0, 1), h * u(.5, 1), b / 2, b / 2))
    return P, "+".join(names)


def meet(x, f, others, P):
    """Points of the surface f = 0 next to the surfaces of `others`, moved along f to the distance E from one of them, on either side: first edges, then corners."""
    grad = lambda q, y: np.stack([(q(y + 1e-6 * e) - q(y - 1e-6 * e)) / 2e-6 for e in np.eye(3)], 1)
    out, last = [], [(x, ())]
    for left in (2, 1):
        new = []
        for y, held in last:
            y = y[np.abs(value(P, y)) < 3.01 * H * left]    # a point moves by less than 3 H at a time: from farther away none reaches the border of the part
            for j, q in enumerate(others):
                if held and j <= held[-1][0]:
                    continue
                z = y[np.abs(q(y)) < 1.5 * H]
                if not len(z):
                    continue
                for w in (-E, E):
                    want = [(None, f, 0.)] + list(held) + [(j, q, w)]
                    v, live = z.copy(), np.ones(len(z), bool)
                    for turn in range(12):
                        miss = np.stack([g(v) - c for _, g, c in want], 1)
                        if turn == 4:                       # Newton's method is at 1e-6 by now, unless there is no such point
                            live &= np.abs(miss).max(1) < 1e-3
                        go = live & (np.abs(miss).max(1) > 1e-10)
                        if not go.any():
                            break
                        step = np.einsum("nij,nj->ni", np.linalg.pinv(np.stack([grad(g, v[go]) for _, g, _ in want], 1), rcond=1e-3), miss[go])
                        v[go] -= step
                        live[go] = np.abs(step).max(1) > 1e-11      # it stands still between two surfaces that never meet, as equal planes
                    ok = np.all([np.abs(g(v) - c) < 1e-9 for _, g, c in want], axis=0) & (np.linalg.norm(v - z, axis=1) < 3 * H)
                    if ok.any():
                        new.append((np.unique(np.round(v[ok], 9), axis=0), held + ((j, q, w),)))
        out += [y for y, _ in new]
        last = new
    return out


def cloud(P):
    """Boundary of the part: points, outward normals, number of the surface; and the signed functions of the surfaces."""
    X, N, I, F = [], [], [], []
    for p in P:
        others = [f for q in P if q is not p for f in q.f]
        for f, (x, n) in zip(p.f, p.X):
            if len(x):
                x = np.concatenate([x] + meet(x, f, others, P))
                n = np.stack([(f(x + 1e-6 * e) - f(x - 1e-6 * e)) / 2e-6 for e in np.eye(3)], 1) * p.sign
            ok = (value(P, x + 1e-6 * n) > 0) & (value(P, x - 1e-6 * n) < 0) & (np.abs(p.value(x)) < 1e-7) if len(x) else np.zeros(0, bool)
            X.append(x[ok]), N.append(n[ok]), I.append(np.full(ok.sum(), len(F)))
            F.append(lambda y, f=f, s=p.sign: s * f(y))
    return np.concatenate(X), np.concatenate(N), np.concatenate(I), F


class Rule:
    """swept(x): 1, 0 or -1 where the rule cannot say (too near to the border, or not on the side of the motion)."""
    def __init__(self, P, t, side, sharp, open=(), points=None):
        self.P, self.side, self.sharp = P, side, sharp
        self.X, self.N, self.I, self.F = points or cloud(P)
        self.tips = [np.array(p.v[0], float) + p.v[2] * np.array(p.v[1], float) for p in P if p.kind == "cone" and p.v[4] == 0]
        self.near_too = 0.
        self.known = {}                                     # surfaces around a place of the cloud, and is a tip there
        self.corners = {}
        self.t = np.array([0. if i in open else t for i in range(len(self.F))])
        self.all, self.trees = cKDTree(self.X), {i: cKDTree(self.X[self.I == i]) for i in np.unique(self.I)}

    def ends(self, meets, q):
        """Does an edge of the surfaces `meets` end at surface q? Then q is at the corner, however far along the edge that is."""
        k = (*meets, q)
        if k not in self.corners:
            self.corners[k] = len(meets) > 1 and bool(np.all([np.abs(self.F[i](self.X)) < 5 * E for i in k], axis=0).any())
        return self.corners[k]

    def clear(self, x, near, r):
        """Answers in r what no edge and no open face can change; the points that are left, and the surfaces that matter for them."""
        z, keys = self.side, list(self.trees)
        ask = z * value(self.P, x) > 1e-3
        t = self.t[keys]
        e = 1e-3 + H * H / np.maximum(near, .1) * .6
        height = np.stack([z * self.F[i](x) for i in keys], 1)
        foot = np.stack([self.trees[i].data[self.trees[i].query(x)[1]] for i in keys], 1)
        still = [i for i in range(len(self.F)) if self.t[i] == 0 and i in self.trees]
        for j, i in enumerate(keys):
            k = np.nonzero(ask & (r < 0) & (t[j] > 0) & (near[:, j] < t[j] - 1.01 * e[:, j]))[0]
            p = foot[k, j]
            for q in still:                                 # far from the open faces, and on the same side of them
                ok = (self.F[q](x[k]) * self.F[q](p) > 0) & (self.trees[q].query(p)[0] > 1.7 * H)
                k, p = k[ok], p[ok]
            if len(k):
                w = p[:, None] + np.linspace(.02, .98, 25)[:, None] * (x[k] - p)[:, None]
                r[k[(z * value(self.P, w.reshape(-1, 3)).reshape(len(k), -1) >= -2e-2).all(1)]] = 1
        todo = (t > 0) & (self.sharp | (near <= 6 * t))
        for j, i in enumerate(keys):                        # farther than the distance: only a joint at another surface reaches so far, and only within the distance from this one
            k = np.nonzero(ask & (r < 0) & todo[:, j] & (near[:, j] > t[j] + e[:, j]))[0]
            alone = np.min([self.trees[q].query(foot[k, j])[0] for q in keys if q != i] + [np.full(len(k), 9.)], axis=0) > 1.7 * H
            tip = np.any([np.linalg.norm(foot[k, j] - q, axis=1) < 1.7 * H for q in self.tips] + [np.zeros(len(k), bool)], axis=0)
            todo[k[(height[k, j] > t[j] + 5e-2) | alone & ~tip | (not self.sharp)], j] = False
        r[ask & (r < 0) & ~todo.any(1)] = 0
        return np.nonzero(ask & (r < 0))[0], todo

    def swept(self, x):
        z, near = self.side, np.stack([t.query(x)[0] for t in self.trees.values()], 1)
        keys = list(self.trees)
        r = np.full(len(x), -1)
        asked, todo = self.clear(x, near, r)
        # for all these points at once: the feet, the heights over the surfaces and whether the straight ways are free
        K, J = np.nonzero(todo[asked]) if len(asked) else (np.zeros(0, int),) * 2
        K, at = asked[K], -np.ones(near.shape, int)
        at[K, J] = np.arange(len(K))
        feet, nr = np.zeros((len(K), 3)), np.zeros(len(K), int)
        for j, i in enumerate(keys):
            nr[J == j] = (q := self.trees[i].query(x[K[J == j]])[1])
            feet[J == j] = self.trees[i].data[q]
        height, below = np.stack([f(x) for f in self.F], 1), np.stack([f(feet) for f in self.F], 1) if len(K) else None
        w = feet[:, None] + np.linspace(.02, .98, 25)[:, None] * (x[K] - feet)[:, None]
        blocked = np.concatenate([np.zeros(0, bool)] + [(z * value(self.P, v.reshape(-1, 3)).reshape(len(v), -1) < -2e-2).any(1) for v in np.array_split(w, len(w) // 4000 + 1) if len(v)])
        for k in asked:
            yes = doubt = False
            for j, i in enumerate(keys):
                D, t = near[k, j], self.t[i]
                if not todo[k, j]:
                    continue
                e = 1e-3 + H * H / max(D, .1) * .6
                a = at[k, j]
                p = feet[a]
                if (i, nr[a]) not in self.known:
                    self.known[i, nr[a]] = np.unique(self.I[self.all.query_ball_point(p, 1.6 * H)]).tolist(), any(np.linalg.norm(p - q) < 1.6 * H for q in self.tips)
                around, tip = self.known[i, nr[a]]
                f = {q: z * height[k, q] for q in around}
                if D > t + e and not (self.sharp and (len(around) > 1 or tip)):
                    continue
                if D > t + e and any(near[k, keys.index(q)] < D - e - self.near_too for q in around if q in self.trees and self.t[q] > 0):
                    doubt = doubt or sum(f[q] < self.t[q] for q in around) > 1 or f[i] < self.t[i] and any(self.t[q] == 0 and f[q] > 0 for q in around)     # another face of this corner is nearer: x is not beyond p, but perhaps beyond the edge elsewhere
                    continue
                if blocked[a]:
                    doubt = doubt or D < t + e
                    continue
                if any(self.t[q] == 0 and near[k, j] < 3 * t and height[k, q] * below[a, q] < 0 for j, q in enumerate(keys)):
                    doubt = doubt or D < t + e or self.sharp    # the way goes through the plane of an open face near by, where the wall may end
                    continue
                v = {q: f[q] - self.t[q] for q in around if q != i or self.sharp and D > t - e}
                # an open face ends the layer of its neighbour only beside their edge, not over the neighbour itself
                opened = [v[q] for q in around if self.t[q] == 0 and q in v and near[k, keys.index(q)] < D + e + .5 * H]
                if opened and z < 0:                        # inwards the whole layer lies in the part, on the inner side of the open face
                    q = np.stack([self.F[i](x[k] + 1e-6 * u[None]) - self.F[i](x[k] - 1e-6 * u[None]) for u in np.eye(3)], 1) / 2e-6     # is the foot on the face, away from the open one?
                    foot = x[k] - self.F[i](x[k][None])[0] * q[0]
                    if D < t - e and value(self.P, foot[None] + 1e-6 * q)[0] > 0 > value(self.P, foot[None] - 1e-6 * q)[0] and min(abs(self.F[j](foot[None])[0]) for j in around if self.t[j] == 0) > 2e-2:
                        yes = True
                    else:
                        doubt = doubt or f[i] < t + e
                    continue
                if opened and max(opened) > -5e-2 and D * D - f[i]**2 < H * H:
                    doubt = doubt or D < t + e
                    continue
                if D <= t + e:
                    if abs(D - t) <= e or any(q > -5e-2 for q in opened):       # past an open face the wall ends, or goes on if their edge is concave
                        doubt = True
                    elif all(q < 0 for q in opened):
                        yes = True
                    continue
                # beyond an edge: within the distances of all surfaces that meet there, as far as they grow apart
                # `around` may hold a surface that is only near, as the lower side of a small step: it must not matter
                say = set()
                for meets in (around, [q for q in around if abs(below[a, q]) < 5 * E]):
                    if len(meets) < 2 and not tip:
                        continue
                    w = max(v[q] for q in meets)
                    if any(self.t[q] == 0 and f[q] > 0 for q in meets) and all(f[q] < self.t[q] for q in meets if self.t[q] > 0):
                        say.add(None)                       # over an open face: the layer of a sloping wall that stands on it ends at the normals of the edge, or goes on down to the open plane
                        continue
                    if abs(w) < 5e-2 or not all(f[q] > .2 * D for q in meets):
                        say.add(None if w < 5e-2 or len(meets) > 2 and sum(v[q] < 0 for q in meets) > 1 else False)     # the third surface may only be near
                    else:
                        say.add(w < 0)
                if len(say) > 1 or None in say:
                    doubt = True
                elif True in say:
                    # at a corner near by, or at the end of this edge, the moved surface of the third face may cut the joint off, as three moved planes that meet, or the joint may go on beside it
                    cut = any(self.t[q] > 0 and z * h > self.t[q] and z * b < 0 and (self.trees[q].query(p)[0] < D + H or self.ends([j for j in around if abs(below[a, j]) < 5 * E], q))
                              for q, h, b in zip(keys, height[k, keys], below[a, keys]) if q not in around)
                    yes, doubt = yes or D <= 6 * t and not cut, True    # a longer joint, as the tip of a slender cone, is right, and so is one that is cut off
            r[k] = 1 if yes else -1 if doubt else 0
        return r


def divided(rule, x, say, g):
    """Does the rule give both answers in the cell around x, which no surface and no moved surface divides? A pointed joint can end where no surface is; then a body with the moved faces as its border
    has to take the whole cell or nothing of it, and both are right. What is nearer than the distance to a moving face is no matter of joints."""
    t = rule.t.max()
    if any(tree.query(x)[0] < rule.t[i] - 1e-2 for i, tree in rule.trees.items() if rule.t[i]):
        return False
    side = lambda y: np.stack([np.stack([f(y) > 0, rule.side * f(y) > d], 1) for f, d in zip(rule.F, rule.t)], 1).reshape(len(y), -1)
    y = x + g.normal(size=(1500, 3)) * t * g.uniform(.05, 1.5, 1500)[:, None]
    here = side(x[None])[0]
    y = y[(side(y) == here).all(1)]
    if not len(y):
        return False
    way = x + np.linspace(0, 1, 40)[:, None] * (y - x)[:, None]
    y = y[(side(way.reshape(-1, 3)) == here).reshape(len(y), 40, -1).all((1, 2))]
    rule.near_too = 0 if say else .1 * t                    # another face that is hardly nearer than the edge does not end its joint
    answers = rule.swept(y) if len(y) else np.zeros(0)
    rule.near_too = 0
    return bool((answers == 1 - say).any())


def request(g):
    """A part and what is asked: primitives, name, side, sharp joints, kind, distance."""
    P, name = part(g)
    side, sharp, kind = 1 if g.random() < .5 else -1, g.random() < .6, "shell" if g.random() < .4 else "offset"
    t = float(g.choice([g.uniform(.2, 1), g.uniform(1, 3), g.uniform(3, 5)]))
    return P, name, side, sharp or kind == "shell", kind, t


def beside(r, t, g, n, e=None):
    """n points for each face of the result r, on both sides, and as many next to its edges, where thin pieces begin."""
    try:
        T = r.tessellate()
        F = [(q[0], np.asarray(T.nodes)[q[2][q[1]]]) for q in T.faces]
    except (ValueError, RuntimeError):                      # the triangles of one face fail: the others alone
        F = []
        for f in r.faces:
            for angle in (.35, .1, 1.):
                try:
                    T = r.sheet([f]).tessellate(angle=angle)
                except (ValueError, RuntimeError):
                    continue
                F.append((f.index, np.asarray(T.nodes)[np.asarray(T.triangles)]))
                break
    v, of = np.concatenate([q[1] for q in F]), np.concatenate([np.full(len(q[1]), q[0]) for q in F])
    normal = np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0])
    size = np.linalg.norm(normal, axis=1)
    v, of, normal, size = (q[size > 1e-12] for q in (v, of, normal, size))
    X, e = [], e or 3e-2 + .6 * H * H / t
    for f in np.unique(of):
        i = np.nonzero(of == f)[0]
        i = g.choice(i, 2 * n, p=size[i] / size[i].sum())
        w = g.dirichlet((1, 1, 1), 2 * n)
        w[n:] = g.dirichlet((.15, .15, .15), n)
        X.append(np.einsum("ni,nij->nj", w, v[i]) + (normal[i] / size[i][:, None]) * (e * g.choice([-3, -1.5, -1, 1, 1.5, 3], 2 * n))[:, None])
    return np.concatenate(X)


def run(seed, mesh=True, save=None, draw=request, count=False):
    global H
    g = np.random.default_rng(seed)
    P, name, side, sharp, kind, t = draw(g)
    if DEEP and .5 * t < .3 and not count:                  # the same part with a finer cloud
        H, g = max(.12, .5 * t), np.random.default_rng(seed)
        P = draw(g)[0]
    try:
        return judged(seed, g, P, name, side, sharp, kind, t, mesh, save, count)
    finally:
        H = .3


def judged(seed, g, P, name, side, sharp, kind, t, mesh, save, count):
    global H
    m = sc.Model()
    q = dict(seed=seed, name=f"{kind} {'out' if side > 0 else 'in'} {'sharp' if sharp else 'round'} {t:.3f} {P[0].kind}+{name}")
    try:
        s = P[0].make(m)
        for p in P[1:]:
            s = s + p.make(m) if p.sign > 0 else s - p.make(m)
        if s.check() or len(s.solids if hasattr(s, "solids") else [1]) > 1:
            return dict(q, what="part itself not sound")
    except (ValueError, RuntimeError) as e:
        return dict(q, what="part not made", why=str(e)[:200])
    if not count:
        x0, n0, i0, F = cloud(P)
    opened, sel = set(), []
    if kind == "shell":
        smooth = {e.index for e in s.edges if e.angle is not None and e.angle < 1e-2}
        flat = [f for f in s.faces if f.type == "plane" and not any(e.index in smooth for e in f.edges)]     # where an opening joins its neighbour smoothly, its border is a choice
        if not flat:
            return dict(q, what="no face to open")
        o = flat[int(g.integers(len(flat)))]
        on = lambda f: f.type == "plane" and abs(np.dot(np.array(f.point) - o.point, o.normal)) < 1e-9 and np.dot(f.normal, o.normal) > .999
        sel = [f for f in flat if on(f)]
        for i in () if count else np.unique(i0):
            y = x0[i0 == i]
            if np.abs((y - o.point) @ np.array(o.normal)).max() < 1e-9 and n0[i0 == i][0] @ np.array(o.normal) > .999:
                opened.add(int(i))
    def expected(r=None):
        """Points and what the rule says of them: 1 in the result, 0 not, -1 cannot tell."""
        rule = Rule(P, t, side, sharp, opened, (x0, n0, i0, F))
        lo, hi = s.bbox[0] - (1.5 * t if side > 0 else .1), s.bbox[1] + (1.5 * t if side > 0 else .1)
        k = g.integers(len(x0), size=250)
        x = np.concatenate([g.uniform(lo, hi, (900, 3)), x0[k] + side * n0[k] * t * np.repeat([.85, .97, 1.03, 1.2, .5], 50)[:, None] + g.uniform(-.2, .2, (250, 3)) * t])
        if DEEP and r is not None:
            q = np.random.default_rng(seed)
            k = q.integers(len(x0), size=250 * DEEP)
            x = np.concatenate([x, q.uniform(lo, hi, (900 * DEEP, 3)), x0[k] + side * n0[k] * t * q.choice([.5, .85, .97, 1.03, 1.2, 1.6], len(k))[:, None] + q.uniform(-.2, .2, (len(k), 3)) * t, beside(r, t, q, 8 * DEEP)])
        v0, want = value(P, x), rule.swept(x)
        inside = v0 < 0
        expect = np.where(np.abs(v0) < 1e-3, -1, np.where(inside == (side < 0), want if kind == "shell" or side > 0 else np.where(want < 0, -1, 1 - want), 0 if kind == "shell" else np.where(inside, 1, 0)))
        return x, expect, lo, hi, rule, want

    c = time.perf_counter()
    try:
        r = s.shell(t, open=sel, outward=side > 0) if kind == "shell" else s.offset(side * t, joints="sharp" if sharp else "round")
    except (ValueError, RuntimeError) as e:
        if save and not count:                                            # for rule_occ.py
            s.export(os.path.join(save, f"{seed}.step"))
            x, expect, *_ = expected()
            json.dump(dict(q, why=str(e), kind=kind, d=side * t, sharp=sharp, faces=[list(f.point) for f in sel], volume=s.volume, x=x[expect >= 0].tolist(), inside=expect[expect >= 0].tolist()), open(os.path.join(save, f"{seed}.json"), "w"))
        return dict(q, what="refused", why=str(e), ms=1e3 * (time.perf_counter() - c))
    q["ms"] = 1e3 * (time.perf_counter() - c)
    if count:
        return dict(q, what="made")
    bad = []
    try:
        V = r.volume
        c = time.perf_counter()
        d = r.check()
        q["check"] = 1e3 * (time.perf_counter() - c)
        if d:
            bad.append("check: " + d[0].kind + f" {len(d)}")
    except (ValueError, RuntimeError) as e:
        return dict(q, what="INVALID", why="check: " + str(e)[:200])
    x, expect, lo, hi, law, want = expected(r)
    d = np.asarray(r.distances(x).value)
    wrong = (expect >= 0) & (np.abs(d) > .06) & ((d < 0) != (expect == 1))
    for k in np.nonzero(wrong)[0] if sharp else ():         # one answer for each cell
        wrong[k] = want[k] < 0 or not divided(law, x[k], want[k], np.random.default_rng(int(k)))
    if (k := np.nonzero(wrong & (want >= 0))[0]).size and H > .1:      # the same places with a finer cloud: at a grazing edge its spacing can decide
        global_h, H = H, .1
        wrong[k] = Rule(P, t, side, sharp, set(np.nonzero(law.t == 0)[0].tolist())).swept(x[k]) == want[k]
        H = global_h
    if wrong.any():
        w = np.nonzero(wrong)[0][np.argmax(np.abs(d[wrong]))]
        bad.append(f"{wrong.sum()} points, as {tuple(np.round(x[w], 3).tolist())}, {abs(d[w]):.3g} from the surface, should be {'inside' if expect[w] else 'outside'}")
    u = expect[:900]
    share, doubt, box = (u == 1).mean(), (u < 0).mean(), np.prod(hi - lo)
    if abs(V / box - share - doubt / 2) > doubt / 2 + 5 * math.sqrt(.25 / 900) * 2 * math.sqrt(max(p := min(share + doubt, max(share, .5)), .02) * (1 - min(p, .98))):
        bad.append(f"volume {V:.6g}, by points {share * box:.6g} to {(share + doubt) * box:.6g}")
    if mesh:
        try:
            v = r.mesh(max(r.bbox[1] - r.bbox[0]) / 6).measure()
            if abs(v / V - 1) > .05:                        # flat elements on a thin or curved part, or an error?
                v = r.mesh(max(r.bbox[1] - r.bbox[0]) / 24).measure()
            if abs(v / V - 1) > .05:
                bad.append(f"mesh {v:.6g}, volume {V:.6g}")
        except Exception as e:                              # noqa: BLE001 any failure of the mesher counts
            bad.append("mesh: " + str(e)[:150])
    return dict(q, what="INVALID" if any(b.startswith("check") for b in bad) else "WRONG" if any(b[0].isdigit() or b.startswith("volume") for b in bad) else "mesh fails" if bad else "right", why="; ".join(bad), used=int((expect >= 0).sum()))


def main(draw=request):
    warnings.simplefilter("ignore")
    save = next((x[7:] for x in sys.argv if x.startswith("--save=")), None)
    if save:
        os.makedirs(save, exist_ok=True)
    a = [int(x) for x in sys.argv[1:] if x[0] != "-"]
    n, first, count, T, C = a[0] if a else 100, a[1] if len(a) > 1 else 0, collections.Counter(), [], []
    for i in KNOWN if "--known" in sys.argv else range(first, first + n):
        q = run(i, "--no-mesh" not in sys.argv, save, draw, "--count" in sys.argv)
        count[q["what"]] += 1
        if "check" in q:
            T.append(q["ms"]), C.append(q["check"])
        if q["what"] != "right" or "-v" in sys.argv:
            print(json.dumps(q), flush=True)
    print(dict(count), f"median {np.median(T):.1f} ms, check {np.median(C):.1f} ms" if T else "")


if __name__ == "__main__":
    main()
