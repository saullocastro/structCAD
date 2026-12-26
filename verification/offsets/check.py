"""Compare the shapes of make.py with the definition of an offset, by the distances of points to the original solid. Needs OCCT (pythonocc), which finds the nearest
point on the original and tells whether a point lies in the result; no offset of OCCT or structCAD is used. check.py FOLDER [part/parts]

A point q on the moving side of the original (outside for growth, inside for a cavity) is swept if its nearest point c on the moving faces is nearer than t. With
sharp joints every face continues beyond its edges: q is swept if it lies in the cone of the normals at an edge or corner c and its signed distance to the continued surface of each face that meets at c is at most the distance
of that face, 0 for a face that stays. Tests:
  on       points on the faces of the result: the largest of these signed distances is t (or 0 on faces that stay): error of the shape
  in/out   random points, points just nearer or further than t from faces and edges: swept or not, against the solid that was made: missing or surplus parts
  volume   of the STEP file by OCCT, against the kernel's
"""
import glob
import itertools
import json
import math
import random
import sys
import numpy as np
from OCC.Core.Bnd import Bnd_Box
from OCC.Core.BRep import BRep_Builder, BRep_Tool
from OCC.Core.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCC.Core.BRepBndLib import brepbndlib
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCC.Core.BRepClass3d import BRepClass3d_SolidClassifier
from OCC.Core.BRepExtrema import BRepExtrema_DistShapeShape, BRepExtrema_IsInFace, BRepExtrema_IsVertex
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.BRepTools import breptools
from OCC.Core.BRepTopAdaptor import BRepTopAdaptor_FClass2d
from OCC.Core.GeomAPI import GeomAPI_ProjectPointOnSurf
from OCC.Core.GProp import GProp_GProps
from OCC.Core.STEPControl import STEPControl_Reader
from OCC.Core.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_IN, TopAbs_OUT, TopAbs_REVERSED, TopAbs_VERTEX
from OCC.Core.TopExp import TopExp_Explorer
from OCC.Core.TopoDS import TopoDS_Compound, topods
from OCC.Core.gp import gp_Pnt, gp_Pnt2d, gp_Vec


def read(path):
    r = STEPControl_Reader()
    assert r.ReadFile(path) == 1
    r.TransferRoots()
    return r.OneShape()


def parts(s, kind, cast):
    x, out = TopExp_Explorer(s, kind), []
    while x.More():
        if not any(o.IsSame(x.Current()) for o in out):
            out.append(cast(x.Current()))
        x.Next()
    return out


sub = lambda a, b: (a[0] - b[0], a[1] - b[1], a[2] - b[2])
dot = lambda a, b: a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
cross = lambda a, b: (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
norm = lambda a: math.sqrt(dot(a, a))
add = lambda a, b, k: (a[0] + k * b[0], a[1] + k * b[1], a[2] + k * b[2])
xyz = lambda p: (p.X(), p.Y(), p.Z())


class Face:
    """Surface of a face, with the outward normal and the signed distance to the surface continued beyond the face."""

    def __init__(self, f):
        self.f, self.A = f, BRepAdaptor_Surface(f)
        self.sign = -1. if f.Orientation() == TopAbs_REVERSED else 1.
        self.box, self.cls, self.kind = breptools.UVBounds(f), BRepTopAdaptor_FClass2d(f, 1e-9), self.A.GetType()
        self.surf, self.data = BRep_Tool.Surface(f), None
        G = GProp_GProps()
        brepgprop.SurfaceProperties(f, G, 1e-9)
        self.center = xyz(G.CentreOfMass())
        self.out, self.sign = self.sign, 1.                                         # out: orientation of the face; sign: turned by `sides`

    def at(self, u, v):
        p, a, b = gp_Pnt(), gp_Vec(), gp_Vec()
        self.A.D1(u, v, p, a, b)
        n = a.Crossed(b)
        l = n.Magnitude()
        return xyz(p), None if l < 1e-9 else tuple(self.out * q / l for q in xyz(n))

    def sample(self, g):
        for _ in range(200):
            u, v = g.uniform(*self.box[:2]), g.uniform(*self.box[2:])
            if self.cls.Perform(gp_Pnt2d(u, v)) == TopAbs_IN:
                p, n = self.at(u, v)
                if n:
                    return p, n
        return None

    def gap(self, q):
        return BRepExtrema_DistShapeShape(self.f, BRepBuilderAPI_MakeVertex(gp_Pnt(*q)).Vertex()).Value()

    def towards(self, p, T):
        """Direction in the face away from its edge, at the point p with the tangent T."""
        n, l = self.normal(p), norm(T)
        w = xyz(gp_Vec(*n).Crossed(gp_Vec(*T)))
        return tuple(x / l for x in w) if self.gap(add(p, w, 1e-3 / l)) < self.gap(add(p, w, -1e-3 / l)) else tuple(-x / l for x in w)

    def foot(self, q):
        """Signed distance to the continued surface and its outward normal at the nearest point; closed forms, a search only on splines."""
        k = self.kind
        if k == 0:
            if self.data is None:
                self.data = self.at(0, 0)
            p, n = self.data
            return dot(sub(q, p), n) * self.sign, tuple(self.sign * x for x in n)
        if k in (1, 2, 3, 4):
            if self.data is None:
                S = (self.A.Cylinder, self.A.Cone, self.A.Sphere, self.A.Torus)[k - 1]()
                self.data = xyz(S.Location()), xyz(S.Position().Direction()), S, 1.
                p, n = self.at((self.box[0] + self.box[1]) / 2, (self.box[2] + self.box[3]) / 2)
                self.data = *self.data[:3], math.copysign(1., dot(self.round(p)[1], n))
            d, n = self.round(q)
            t = self.data[3] * self.sign
            return d * t, tuple(t * x for x in n)
        P = GeomAPI_ProjectPointOnSurf(gp_Pnt(*q), self.surf)
        if P.NbPoints() == 0:
            return 0., (0., 0., 0.)
        p, n = self.at(*P.LowerDistanceParameters())
        if not n:
            return 0., (0., 0., 0.)
        return math.copysign(P.LowerDistance(), dot(sub(q, p), n) * self.sign), tuple(self.sign * x for x in n)

    def round(self, q):
        """Distance from a cylinder, cone, sphere or torus (outside of it positive) and the direction."""
        O, D, S, _ = self.data
        v = sub(q, O)
        if self.kind == 3:
            r = norm(v)
            return r - S.Radius(), tuple(x / (r or 1) for x in v)
        z = dot(v, D)
        w = add(v, D, -z)
        r = norm(w)
        w = tuple(x / (r or 1) for x in w)
        if self.kind == 1:
            return r - S.Radius(), w
        if self.kind == 2:
            a = S.SemiAngle()
            n = add(tuple(math.cos(a) * x for x in w), D, -math.sin(a))
            return (r - S.RefRadius()) * math.cos(a) - z * math.sin(a), n
        x = r - S.MajorRadius()
        l = math.hypot(x, z)
        return l - S.MinorRadius(), tuple((x * a + z * b) / (l or 1) for a, b in zip(w, D))

    def normal(self, q):
        return self.foot(q)[1]

    def signed(self, q):
        return self.foot(q)[0]


def off_span(v, N):
    """Distance of v from the space of the directions N."""
    U, w, _ = np.linalg.svd(np.array(N).T)
    U = U[:, :int((w > 1e-6).sum())]
    return float(np.linalg.norm(np.array(v) - U @ (U.T @ np.array(v))))


def in_cone(v, N):
    """Is v a combination of the directions N with weights >= 0 (every set of at most three, Caratheodory)."""
    for r in (2, 3):
        for M in itertools.combinations(N, r):
            A = np.array(M).T
            w, _, rank, _ = np.linalg.lstsq(A, np.array(v), rcond=None)
            if rank == r and w.min() > -1e-9 and np.abs(A @ w - v).max() < 1e-7:
                return True
    return False


class Original:
    def __init__(self, s, q, branch=None):
        self.q, self.t, self.sheet = q, q["d"] * (.5 if q.get("side") == "mid" else 1), q["op"] == "thicken"
        self.faces = [Face(f) for f in parts(s, TopAbs_FACE, topods.Face)]
        self.inside = None if self.sheet else BRepClass3d_SolidClassifier(s)
        if q["op"] in ("shell", "zmin"):                                            # the face that stays
            for f in self.faces:
                f.t = 0. if any(norm(sub(f.center, c)) < 1e-6 for c in q["stay"]) else self.t
            assert sum(f.t == 0 for f in self.faces) == len(q["stay"])
        else:
            for f in self.faces:
                f.t = self.t
        self.way = 1. if self.sheet else q["way"]
        self.meet = [[(e, f) for f in self.faces for e in parts(f.f, k, cast)] for k, cast in ((TopAbs_VERTEX, topods.Vertex), (TopAbs_EDGE, topods.Edge))]
        self.branches = [self]
        if self.sheet:
            self.sides(q["normal"])
            ids = sorted({f.branch for f in self.faces})
            if q["side"] != "mid" and len(ids) > 1:                                 # each branch has its own side: the result is their union
                if branch is None:
                    self.branches = [Original(s, q, i) for i in ids]
                    return
                self.faces = [f for f in self.faces if f.branch == branch]
                self.meet = [[x for x in m if x[1] in self.faces] for m in self.meet]
        c, B = TopoDS_Compound(), BRep_Builder()
        B.MakeCompound(c)
        for f in self.faces:
            if f.t:
                B.Add(c, f.f)
        self.ext = BRepExtrema_DistShapeShape()
        self.ext.LoadS1(c)
        self.corners = [] if q["op"] == "round" else self.opening(s)

    def sides(self, first):
        """Turn the normals of a sheet to one side: along edges of two faces and smooth ones they follow the first face (in the order of the model) of every branch."""
        for p, n in first:
            f = min(self.faces, key=lambda f: norm(sub(f.center, p)))
            assert norm(sub(f.center, p)) < 1e-6
            f.first = n
        self.faces.sort(key=lambda f: next(i for i, x in enumerate(first) if norm(sub(f.center, x[0])) < 1e-6))
        done = set()
        for f in self.faces:
            if f in done:
                continue
            f.sign *= math.copysign(1, dot(f.normal(f.center), f.first))
            done.add(f)
            f.branch, todo = len(done), [f]
            while todo:
                f = todo.pop()
                for e, h in self.meet[1]:
                    if h is not f:
                        continue
                    a, P, T = BRepAdaptor_Curve(e), gp_Pnt(), gp_Vec()
                    a.D1((a.FirstParameter() + a.LastParameter()) / 2, P, T)
                    P, T = xyz(P), xyz(T)
                    F = self.around(e, 1)
                    for g in F:
                        if g in done:
                            continue
                        w = f.towards(P, T), g.towards(P, T)
                        if len(F) > 2 and dot(*w) > -1 + 1e-9:
                            continue
                        k = [dot(cross(x.normal(P), T), v) for x, v in zip((f, g), w)]
                        g.sign *= -1 if k[0] * k[1] > 0 else 1
                        g.branch = f.branch
                        done.add(g)
                        todo.append(g)

    def opening(self, s):
        """Sharp edges and corners whose joints reach further than t: (shape, moving faces, normals at a point of the edge)."""
        out = []
        for k, cast, kind in ((0, topods.Vertex, TopAbs_VERTEX), (1, topods.Edge, TopAbs_EDGE)):
            for x in parts(s, kind, cast):
                F = self.around(x, k)
                if k and (BRep_Tool.Degenerated(x) or len(F) < 2):
                    continue
                if not k and len(F) < 3:
                    continue
                a = BRepAdaptor_Curve(x) if k else None
                P = [xyz(a.Value(a.FirstParameter() + r * (a.LastParameter() - a.FirstParameter()))) for r in ((.5,) if a.GetType() == 0 else (.2, .5, .8))] if k else [xyz(BRep_Tool.Pnt(x))]
                C = [min(dot(f.normal(p), g.normal(p)) for f in F for g in F) for p in P]
                if min(C) > 1 - 1e-9:                                               # smooth: nothing opens
                    continue
                reach = 8 * self.t if not k else min(8., 1.2 / math.sqrt(max(1e-4, (1 + min(C)) / 2))) * self.t
                box = Bnd_Box()
                brepbndlib.Add(x, box)
                box = box.Get()
                e = BRepExtrema_DistShapeShape()
                e.LoadS1(x)
                away = []                                                           # directions of the edges at a corner
                for y in [] if k else parts(s, TopAbs_EDGE, topods.Edge):
                    if BRep_Tool.Degenerated(y):
                        continue
                    a, p, T = BRepAdaptor_Curve(y), gp_Pnt(), gp_Vec()
                    for r, sign in ((a.FirstParameter(), 1), (a.LastParameter(), -1)):
                        a.D1(r, p, T)
                        if norm(sub(xyz(p), P[0])) < 1e-6:
                            away.append(tuple(sign * c / T.Magnitude() for c in xyz(T)))
                out.append((e, F, k, away, box, reach, a))
        return out

    def joint(self, q):
        """Excess over the joint of an edge or corner that is not the nearest one: q lies in the cone of the normals there and in front of all its faces."""
        best = 1e9
        for e, F, k, away, box, reach, a in self.corners:
            if any(q[i] < box[i] - reach or q[i] > box[i + 3] + reach for i in range(3)):
                continue
            e.LoadS2(BRepBuilderAPI_MakeVertex(gp_Pnt(*q)).Vertex())
            e.Perform()
            if e.Value() > reach or (k and e.SupportTypeShape1(1) == BRepExtrema_IsVertex):
                continue
            h = [abs(f.signed(q)) if self.sheet else self.way * f.signed(q) for f in F]
            x = max(a - f.t for a, f in zip(h, F))
            if self.sheet and self.q["side"] != "mid":
                x = max([x] + [-f.signed(q) * (1 if self.q["side"] == "above" else -1) for f in F])
            if x > best or min(h) < -1e-9:
                continue
            c = xyz(e.PointOnShape1(1))
            v, N = sub(q, c), [tuple(self.way * y for y in f.normal(c)) for f in F]
            if self.sheet:
                N = [n if dot(n, v) > 0 else tuple(-y for y in n) for n in N]
            if not in_cone(v, N):
                continue
            if k:
                p, T = gp_Pnt(), gp_Vec()
                a.D1(e.ParOnEdgeS1(1), p, T)
                away = [f.towards(c, xyz(T)) for f in F]
            if all(dot(v, w) < 1e-7 for w in away):                                 # c is the nearest point of its surroundings
                best = x
        return best

    def around(self, s, k):
        return [f for e, f in self.meet[k] if e.IsSame(s)]

    def excess(self, q):
        """How far q is outside the swept region (negative: swept), and the distance to the moving faces."""
        if self.branches[0] is not self:
            x = [b.excess(q) for b in self.branches]
            return (0. if any(abs(e) < 1e-9 for e, _ in x) else min(e for e, _ in x)), min(d for _, d in x)
        self.ext.LoadS2(BRepBuilderAPI_MakeVertex(gp_Pnt(*q)).Vertex())
        self.ext.Perform()
        d, best = self.ext.Value(), None
        if d < 1e-9:
            return -self.t, d
        for i in range(1, self.ext.NbSolution() + 1):                               # swept from one of the nearest points is enough
            k, c = self.ext.SupportTypeShape1(i), xyz(self.ext.PointOnShape1(i))
            if k == BRepExtrema_IsInFace or self.q["op"] == "round":
                e = d - self.t
                if not self.sheet:                                                  # seen from behind, through an open face
                    f = next(f for f in self.faces if f.f.IsSame(self.ext.SupportOnShape1(i))) if k == BRepExtrema_IsInFace else None
                    e = d if f and self.way * f.signed(q) < 0 else e
                if self.sheet and self.q["side"] != "mid":
                    f = next(f for f in self.faces if f.f.IsSame(self.ext.SupportOnShape1(i)))
                    e = max(e, -f.signed(q) * (1 if self.q["side"] == "above" else -1))
            else:
                F = self.around(self.ext.SupportOnShape1(i), 0 if k == BRepExtrema_IsVertex else 1)
                h, v, N = [f.signed(q) for f in F], sub(q, c), [f.normal(c) for f in F]
                if self.sheet:                                                      # the sides of a sheet are normal to it
                    e = max(max(abs(x) for x in h) - self.t, off_span(v, N))
                    if self.q["side"] != "mid":
                        # which side: by the middle of the normals. Beside a ridge that turns by more than a right angle a point above the sheet can be below one of the planes.
                        s = [sum(x) for x in zip(*N)]
                        e = max(e, -dot(v, s) / norm(s) * (1 if self.q["side"] == "above" else -1))
                elif any(f.t == 0 for f in F):
                    moving = [n for f, n in zip(F, N) if f.t]
                    still = [n for f, n in zip(F, N) if not f.t]
                    if any(dot(a, b) > 1 - 1e-7 for a in moving for b in still):    # an open face that continues a blend: the wall ends along the normal
                        e = max(d - self.t, off_span(v, moving))
                        if e > 1e-7:                                                # a blend smaller than t is gone inside: its neighbours count there, continued up to the rim
                            near = [g for f in F if f.t for x, f2 in self.meet[1] if f2 is f for g in self.around(x, 1) if g.t and g not in F]
                            e = min([e] + [max(self.way * g.signed(q) - self.t, 0. if self.way * g.signed(q) > 0 else d) for g in near])
                    else:
                        x = [(self.way * a, f.t) for f, a in zip(F, h) if f.t or self.way > 0 or in_cone(tuple(self.way * y for y in v), N)]      # moved faces are continued to one that stays
                        e = max(a - t for a, t in x) if any(a > 0 for a, t in x if t) else d
                else:
                    e = d - self.t if d <= self.t or not in_cone(tuple(self.way * x for x in v), N) else max(self.way * x for x in h) - self.t
            best = e if best is None else min(best, e)
        return min(best, self.joint(q)) if best > 1e-7 and self.corners else best, d

    def contains(self, q, e, d):
        """Does q belong to the result (e, d from excess); None if too close to a border to tell."""
        if abs(e) < 1e-6 or (not self.sheet and abs(d) < 1e-6):
            return None
        if self.sheet:
            return e < 0
        self.inside.Perform(gp_Pnt(*q), 1e-7)
        i = self.inside.State()
        if i not in (TopAbs_IN, TopAbs_OUT):
            return None
        i, swept = i == TopAbs_IN, e < 0
        if self.q["op"] == "shell":
            return swept and i == (self.way < 0)
        return i and not swept if self.way < 0 else i or swept


def volume(s):
    g = GProp_GProps()
    brepgprop.VolumeProperties(s, g, 1e-9)
    return g.Mass()


def check(base, q, n_on=250, n_in=350):
    g = random.Random(q["seed"])
    s, r = read(base + "-old.step"), read(base + "-new.step")
    O, new = Original(s, q), [Face(f) for f in parts(r, TopAbs_FACE, topods.Face)]
    t, bad, worst = O.t, [], 0.
    for i in range(n_on):                                                           # points on the result
        b = new[i % len(new)].sample(g)
        if b is None:
            continue
        p = b[0]
        e, d = O.excess(p)
        err = min(abs(e), d)
        if q["op"] in ("shell", "zmin"):
            err = min([err] + [abs(f.signed(p)) for f in O.faces if f.t == 0])
        if O.sheet and q["side"] != "mid":
            err = min(err, d)
        worst = max(worst, err)
        if err > 1e-6:
            bad.append(("on", [round(x, 4) for x in p], round(e, 6), round(d, 6)))
    C, edges = BRepClass3d_SolidClassifier(r), parts(s, TopAbs_EDGE, topods.Edge)
    P = [x[0] for x in (f.sample(g) for f in O.faces for _ in range(3)) if x]
    lo, hi = [min(p[k] for p in P) - 2 * t for k in range(3)], [max(p[k] for p in P) + 2 * t for k in range(3)]
    count = 0
    for i in range(n_in):
        k = 1 + g.choice([-1, 1]) * g.choice([1e-3, .03])
        if i % 3 == 0:
            p = tuple(g.uniform(a, b) for a, b in zip(lo, hi))
        elif i % 3 == 1:
            f = O.faces[i // 3 % len(O.faces)]
            b = f.sample(g)
            if not b:
                continue
            p = add(b[0], b[1], O.way * t * k * (g.choice([-1, 1]) if O.sheet else 1))
        else:
            e = edges[i // 3 % len(edges)]
            if BRep_Tool.Degenerated(e):
                continue
            a = BRepAdaptor_Curve(e)
            v = [g.gauss(0, 1) for _ in range(3)]
            p = add(xyz(a.Value(g.uniform(a.FirstParameter(), a.LastParameter()))), v, t * k / norm(v))
        e, d = O.excess(p)
        want = O.contains(p, e, d)
        C.Perform(gp_Pnt(*p), 1e-7)
        if want is None or C.State() not in (TopAbs_IN, TopAbs_OUT):
            continue
        count += 1
        if want != (C.State() == TopAbs_IN):
            bad.append(("missing" if want else "surplus", [round(x, 4) for x in p], round(e, 6), round(d, 6)))
    return worst, count, bad, volume(r) / q["V"] - 1


if __name__ == "__main__":
    part, of = map(int, sys.argv[2].split("/")) if len(sys.argv) > 2 else (1, 1)
    files, wrong, refused, good = sorted(glob.glob(sys.argv[1] + "/*.json"), key=lambda f: int(f.split("/")[-1][:-5])), 0, 0, 0
    for f in files[part - 1::of]:
        q = json.load(open(f))
        name = f"{q['seed']} {q['op']} {q.get('way', q.get('side'))} size {q['L']:g} d {q['d']:.3f} r {q['r']:.3f}"
        if "refused" in q:
            refused += 1
            print("refused", name, q["refused"][:260].replace("\n", " "))
            continue
        try:
            w, n, bad, dv = check(f[:-5], q)
        except Exception as e:
            print("ERROR  ", name, repr(e)[:200], flush=True)
            wrong += 1
            continue
        ok = not bad and abs(dv) < 1e-6 and not q["check"]
        good, wrong = good + ok, wrong + (not ok)
        print("ok     " if ok else "WRONG  ", name, f"on {w:.1e}, {n} points in/out, volume {dv:.1e}", "" if ok else f"{len(bad)} bad {bad[:4]} check {q['check'][:2]}", flush=True)
    print(f"checked {good + wrong}: {good} right, {wrong} to look at; {refused} refused")
