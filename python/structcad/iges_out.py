"""IGES 5.3 export: B-rep solids (186) and trimmed (144) or bounded (143) surfaces, with units, names and assemblies."""
import datetime
import os
import unicodedata
import numpy as np
from . import _core
from .iges_in import _part
from .io import Assembly, _fit_edge, _names, _remove_knots, color_of, _hex_rgb, _layers_of, _rigid

_UNITS = {"mm": (2, "MM", 1.0), "cm": (10, "CM", 10.0), "m": (6, "M", 1000.0), "in": (1, "IN", 25.4), "ft": (4, "FT", 304.8), "um": (9, "UM", 1e-3)}


def _spline_parts(d):
    """Degrees, knots and homogeneous net of a spline surface without the knots that its shape does not need."""
    nu, nv = d["nu"], d["nv"]
    w = np.array(d["w"]) if d["w"] else np.ones(nu * nv)
    H = np.c_[np.array(d["cp"]) * w[:, None], w].reshape(nu, nv, 4)
    ku, H = _remove_knots(d["pu"], d["ku"], H)
    kv, G = _remove_knots(d["pv"], d["kv"], H.transpose(1, 0, 2))
    return d["pu"], np.asarray(ku, float), d["pv"], np.asarray(kv, float), G.transpose(1, 0, 2), bool(d["w"])


class _Iges:
    """Entities of a file; add() returns the pointer (directory line) of the new entity."""

    def __init__(self):
        self.ents, self.memo = [], {}

    def add(self, t, *par, form=0, m=0, status="00000000", label="", props=(), color=0, level=0):
        """Entity of type t. par: strings (Hollerith), integers (also pointers) and floats. props: pointers to property entities."""
        par = list(par) + ([0, len(props), *props] if props else [])
        key = (t, tuple((type(v).__name__, v) for v in par), form, m, status, label, color, level)
        if t in (116, 123, 124, 314, 406) and key in self.memo:     # points, directions, placements, colours and properties are shared
            return self.memo[key]
        self.ents.append((t, par, form, m, status, label, color, level))
        self.memo[key] = 2 * len(self.ents) - 1
        return self.memo[key]

    @staticmethod
    def text(v):
        if isinstance(v, str):
            return f"{len(v)}H{v}" if v else ""
        if isinstance(v, (int, np.integer)):
            return str(int(v))
        s = repr(float(v))
        if s in ("nan", "inf", "-inf"):
            raise ValueError("IGES: a coordinate is not a finite number")
        if "e" not in s:
            return s
        a, b = s.split("e")
        return (a if "." in a else a + ".") + "D" + str(int(b))

    @classmethod
    def lines(cls, par, width):
        """Fields joined by commas on lines of the given width; only strings may continue on the next line."""
        out, l = [], ""
        for i, v in enumerate(par):
            q = cls.text(v) + (";" if i + 1 == len(par) else ",")
            if len(l) + len(q) > width:
                if isinstance(v, str) and len(q) > width:
                    l += q
                    while len(l) > width:
                        out.append(l[:width])
                        l = l[width:]
                    continue
                out.append(l)
                l = ""
            l += q
        return out + [l]

    def write(self, path, units, name, size, resolution):
        from . import __version__
        now = datetime.datetime.now().strftime("%Y%m%d.%H%M%S")
        flag, unit, _ = _UNITS[units]
        base = _ascii(os.path.basename(path))
        # author and organisation stay empty: a file says nothing about who wrote it
        G = [",", ";", name, base, "structCAD", __version__, 32, 38, 6, 308, 15, name, 1.0, flag, unit, 1, 0.0, now, float(resolution), float(size), "", "", 11, 0, now]
        S = [f"{'structCAD':<72}S{1:7d}"]
        g = [f"{x:<72}G{i + 1:7d}" for i, x in enumerate(self.lines(G, 72))]
        D, P = [], []
        for k, (t, par, form, m, st, label, color, level) in enumerate(self.ents):
            L = self.lines([t] + par, 64)
            d = 2 * k + 1
            D.append(f"{t:8d}{len(P) + 1:8d}{0:8d}{0:8d}{level:8d}{0:8d}{m:8d}{0:8d}{st}D{d:7d}")
            D.append(f"{t:8d}{0:8d}{color:8d}{len(L):8d}{form:8d}{'':16}{label:>8}{0:8d}D{d + 1:7d}")
            P += [f"{x:<64}{d:8d}P{len(P) + i + 1:7d}" for i, x in enumerate(L)]
        with open(path, "w", encoding="ascii", newline="\n") as f:
            f.write("\n".join(S + g + D + P + [f"S{1:7d}G{len(g):7d}D{len(D):7d}P{len(P):7d}{'':40}T{1:7d}"]) + "\n")

    # -- names, colours, layers
    def named(self, names, rgb=None, layers=()):
        """Keywords of add() for an entity: names (406 form 15; also the label if it is short), colour (314), levels (406 form 1)."""
        names = [_ascii(n) for n in names if n]
        k = dict(props=[self.add(406, 1, n, form=15, status="00010300") for n in names])
        if names and len(names[0]) <= 8:
            k["label"] = names[0]
        if rgb is not None:
            k["color"] = -self.add(314, *(100.0 * c for c in rgb), _hex_rgb(rgb), status="00010200")
        q = [int(l) for l in layers if l.isdigit() and int(l) > 0]      # levels are numbers in IGES
        if len(q) == 1:
            k["level"] = q[0]
        elif q:
            k["level"] = -self.add(406, len(q), *q, form=1, status="00010300")
        return k

    # -- geometry
    def point(self, p):
        return self.add(116, *map(float, p), 0, status="00010000")

    def direction(self, d):
        d = np.asarray(d, float)
        return self.add(123, *(d / np.linalg.norm(d)).tolist(), status="00010000")

    def frame(self, o, x, y):
        """Placement (124) with the columns x, y, x cross y and the origin o."""
        R = np.c_[x, y, np.cross(x, y), o]
        if np.array_equal(R, np.eye(3, 4)):
            return 0
        return self.add(124, *R.ravel().tolist(), status="00010000")

    def nurbs_curve(self, p, K, cp, w=(), use="00010000", flat=False):
        cp = np.asarray(cp, float)
        W = np.asarray(w, float) if len(w) else np.ones(len(cp))
        size = np.linalg.norm(np.ptp(cp, axis=0))
        n = np.zeros(3)
        if flat:
            n[2], plane = 1.0, True
        else:
            q = cp - cp.mean(0)
            _, s, V = np.linalg.svd(q, full_matrices=True)
            plane = s[-1] < 1e-12 * size if len(s) == 3 else True
            n = V[2] if plane else n
        closed = np.linalg.norm(cp[0] - cp[-1]) < 1e-12 * size
        return self.add(126, len(cp) - 1, int(p), int(plane), int(closed), int(np.ptp(W) == 0), 0, *map(float, K), *W.tolist(), *cp.ravel().tolist(), float(K[p]), float(K[len(cp)]),
                        *n.tolist(), status=use)

    def nurbs_surface(self, p, ku, q, kv, H, rational):
        w = H[..., 3]
        X = H[..., :3] / w[..., None]
        size = np.linalg.norm(np.ptp(X.reshape(-1, 3), axis=0))
        cu, cv = (np.abs(X[0] - X[-1]).max() < 1e-12 * size, np.abs(X[:, 0] - X[:, -1]).max() < 1e-12 * size)
        n, m = H.shape[:2]
        return self.add(128, n - 1, m - 1, p, q, int(cu), int(cv), int(not rational), 0, 0, *map(float, ku), *map(float, kv), *w.T.ravel().tolist(),
                        *X.transpose(1, 0, 2).ravel().tolist(), float(ku[p]), float(ku[n]), float(kv[q]), float(kv[m]), status="00010000")

    def line(self, a, b, use="00010000"):
        return self.add(110, *map(float, a), *map(float, b), status=use)

    def conic(self, d, t0, t1, whole=False):
        """Arc of a circle (100) or ellipse (104) from t0 to t1 > t0, in a plane of its own."""
        o, x, y, a, b = np.array(d["o"]), np.array(d["ex"]), np.array(d["ey"]), d["a"], d["b"]
        P = [a * np.cos(t0), b * np.sin(t0), a * np.cos(t1), b * np.sin(t1)]
        if whole:
            P[2:] = P[:2]
        P = [float(v) for v in P]
        if a == b:
            return self.add(100, 0.0, 0.0, 0.0, *P, m=self.frame(o, x, y), status="00010000")
        return self.add(104, b / a, 0.0, a / b, 0.0, 0.0, -a * b, 0.0, *P, form=1, m=self.frame(o, x, y), status="00010000")


class _Part:
    """Writes the faces of one shape."""

    def __init__(self, out, shape, colors):
        self.s, self.shape, self.m, self.colors = out, shape, shape.model._m, colors
        self.curves, self.data = {}, {}

    def curve(self, e):
        """(pointer, True if the curve runs against the edge)."""
        if e not in self.curves:
            d, (a, b) = _core.curve_data(self.m, e), self.m.edge_info(e)["verts"]
            back = False
            if d["type"] in ("line", "segment"):
                c = self.s.line(self.m.vertex_x(a), self.m.vertex_x(b))
            elif d["type"] == "ellipse":
                back = d["t1"] < d["t0"]                    # arcs run counterclockwise
                c = self.s.conic(d, *sorted((d["t0"], d["t1"])), whole=a == b)
            elif d["type"] == "nurbs":
                back = d["t1"] < d["t0"]
                w = np.array(d["w"]) if d["w"] else np.ones(len(d["cp"]))
                p, K, H = _part(d["p"], d["k"], np.c_[np.array(d["cp"]) * w[:, None], w], *sorted((d["t0"], d["t1"])))
                K, H = _remove_knots(p, K, H)
                c = self.s.nurbs_curve(p, K, H[:, :3] / H[:, 3:], H[:, 3] if d["w"] else ())
            else:
                cp, k, p = _fit_edge(lambda f: np.array(_core.curve_data(self.m, e, list(f))["points"]), len(d["points"]))
                c = self.s.nurbs_curve(p, k, cp)
            self.curves[e] = c, back
        return self.curves[e]

    def surface_data(self, f):
        if f not in self.data:
            self.data[f] = _core.surface_data(self.m, f)
        return self.data[f]

    def round_data(self, d, X):
        """Cone data at a point X of the surface: centre and radius of a circle on it, slope of the radius, radial direction."""
        o, z = np.array(d["o"]), np.array(d["ez"])
        r = X - o
        h = r @ z
        e = _unit(r - h * z)
        if d["type"] == "apex":
            t = np.tan(d["a"])
            return o + h * z, h * t, t, e
        return o, d["a"], d["b"], e

    # -- surfaces of solids: unbounded analytic surfaces with their natural (outward) normal
    def solid_surface(self, f, X):
        """(pointer, normal of the entity at X, None for the chart normal)."""
        d, s = self.surface_data(f), self.s
        t = d["type"]
        if t == "nurbs":
            return s.nurbs_surface(*_spline_parts(d)), None
        o, x, y, z = (np.array(d[k]) for k in ("o", "ex", "ey", "ez"))
        if t == "plane":
            n = np.cross(x, y)
            return s.add(190, s.point(o), s.direction(n), s.direction(x), form=1, status="00010000"), n
        r = X - o
        h = r - z * (r @ z)
        if t in ("cone", "apex"):
            c, R, b, e = self.round_data(d, X)
            if b == 0:
                return s.add(192, s.point(c), s.direction(z), float(R), s.direction(x), form=1, status="00010000"), e
            return (s.add(194, s.point(c), s.direction(z if b > 0 else -z), float(R), float(np.degrees(np.arctan(abs(b)))), s.direction(x), form=1, status="00010000"),
                    e - z * b)
        if t == "sphere":
            return s.add(196, s.point(o), float(d["a"]), s.direction(z), s.direction(x), form=1, status="00010000"), r
        return (s.add(198, s.point(o), s.direction(z), float(d["a"]), float(d["b"]), s.direction(x), form=1, status="00010000"),
                r - _unit(h) * d["a"])

    # -- trimmed surfaces: bounded, with the normal on the wanted side
    def trimmed_surface(self, f, X, N, pts):
        """(pointer, function points -> parameters of the entity or None). N: wanted normal at X; pts: points of the outlines."""
        d, s = self.surface_data(f), self.s
        t = d["type"]
        if t == "plane":                                    # 108 has no parameters of its own
            n = np.cross(d["ex"], d["ey"])
            n = n if n @ N > 0 else -n
            return s.add(108, *n.tolist(), float(n @ np.array(d["o"])), 0, 0.0, 0.0, 0.0, 0.0, status="00010000"), None
        if t in ("nurbs", "sphere"):
            p, ku, q, kv, H, rat = _spline_parts(d) if t == "nurbs" else self.sphere_patch(f, d, pts)
            same = np.array(self.m.face_info(f)["normal"]) @ N > 0
            if not same:                                    # exchanging the parameters turns the normal
                p, ku, q, kv, H = q, kv, p, ku, H.transpose(1, 0, 2)

            def uv(Y):
                a = _core.surface_points(self.m, f, Y)[0]
                return a if same else a[:, ::-1]
            return s.nurbs_surface(p, ku, q, kv, H, rat), uv
        # surfaces of revolution (120) about the axis of the chart: S_t x S_theta points outwards if the generatrix runs against the axis
        o, x, y, z = (np.array(d[k]) for k in ("o", "ex", "ey", "ez"))
        hand = 1.0 if np.cross(x, y) @ z > 0 else -1.0      # charts of mirrored faces are left-handed; turns about the axis are not
        z = hand * z
        q = self.chart(f, d, pts)
        turn = (q[:, 0].min() + q[:, 0].max()) / 2 - np.pi  # angle of the generatrix: opposite to the face
        e = x * np.cos(turn) + y * np.sin(turn)
        if t == "torus":
            r = X - o
            back = (r - _unit(r - z * (r @ z)) * d["a"]) @ N < 0
            w = hand * (q[:, 1].min() + q[:, 1].max()) / 2 - np.pi
            a, b = e * np.cos(w) + z * np.sin(w), z * np.cos(w) - e * np.sin(w)
            g = s.conic(dict(o=o + e * d["a"], ex=a, ey=b if back else -b, a=d["b"], b=d["b"]), 0.0, 2 * np.pi, whole=True)
            axis = s.line(o, o + z * d["a"])

            def uv(Y):
                q = self.chart(f, d, Y) * [1, hand] - [turn, w]
                return np.c_[q[:, 1] if back else 2 * np.pi - q[:, 1], q[:, 0]]
        else:
            c, R, b, r = self.round_data(d, X)
            b = hand * b
            h = (pts - c) @ z
            lo, hi = h.min(), h.max()
            pad = 0.05 * (hi - lo)
            lo, hi = lo - pad, hi + pad
            if b:                                           # not beyond the tip
                lo, hi = (max(lo, -R / b), hi) if b > 0 else (lo, min(hi, -R / b))
            back = (r - z * b) @ N < 0
            A, B = (c + z * v + e * (R + b * v) for v in ((lo, hi) if back else (hi, lo)))
            g, axis = s.line(A, B), s.line(c, c + z * (hi - lo))
            near = 1e-7 * np.linalg.norm(np.ptp(pts, axis=0))
            if t == "apex" and np.linalg.norm(pts - o, axis=1).min() < near:
                uv = None                                   # an outline through the tip is not closed in the parameters
            else:
                def uv(Y):
                    v = ((Y - c) @ z - lo) / (hi - lo)
                    return np.c_[v if back else 1 - v, self.chart(f, d, Y)[:, 0] - turn]
        return s.add(120, axis, g, 0.0, 2 * np.pi, status="00010000"), uv

    def sphere_patch(self, f, d, pts):
        """The chart of a sphere as a rational patch of degree 2 x 2 around the outline, with the same parameters.

        (2u, 2v, 1 - u^2 - v^2) a / (1 + u^2 + v^2) is a quotient of quadratic polynomials, so the patch is exact. Its control points are the values of the blossoms,
        (s + t) / 2 for u and s t for u^2, at neighbouring knots s, t. With a knot at 0 all products and so all weights are positive; some programs ignore
        the weights of a surface that has negative ones. The other knots are 60 degrees apart, which keeps the weights moderate. A surface of revolution would have
        poles, and every great circle around half a sphere either meets them or runs around one."""
        q = _core.surface_points(self.m, f, pts)[0]
        lo, hi = q.min(0), q.max(0)
        pad = 0.02 * (hi - lo)
        lo, hi = lo - pad, hi + pad
        o, x, y, z = (np.array(d[k]) for k in ("o", "ex", "ey", "ez"))
        T = np.tan(np.radians([-80, -60, -30, 0, 30, 60, 80]))
        K = [np.r_[[a] * 3, T[(T > a + 0.02 * (b - a)) & (T < b - 0.02 * (b - a)) | (T == 0) & (a < 0 < b)], [b] * 3] for a, b in zip(lo, hi)]
        (u, uu), (v, vv) = (((k[1:-2] + k[2:-1]) / 2, k[1:-2] * k[2:-1]) for k in K)
        w = 1 + uu[:, None] + vv[None]
        X = d["a"] * (2 * u[:, None, None] * x + 2 * v[None, :, None] * y + (2 - w)[..., None] * z) + w[..., None] * o
        return 2, K[0], 2, K[1], np.concatenate([X, w[..., None]], 2), True

    def chart(self, f, d, Y):
        """Angle about the axis and second parameter of points on a face of revolution."""
        q = _core.surface_points(self.m, f, Y)[0]
        return np.c_[np.arctan2(q[:, 1], q[:, 0]) / np.sin(d["a"]), np.hypot(q[:, 0], q[:, 1])] if d["type"] == "apex" else q

    # -- outlines
    def flat_curve(self, e, uv):
        """Edge in the parameters of a surface: (pointer, first point, last point)."""
        at = lambda f: uv(np.array(_core.curve_data(self.m, e, list(f))["points"]) if self.m.edge_info(e)["type"] == "intersection" else np.array([self.m.edge_point(e, q) for q in f]))
        q = at(np.linspace(0, 1, 9))
        a, b = q[0], q[-1]
        n = np.linalg.norm(b - a)
        if n > 0 and np.abs((q - a) @ [b[1] - a[1], a[0] - b[0]]).max() < 1e-10 * n * n and (np.diff(q @ (b - a)) > 0).all():
            c = self.s.line([*a, 0.0], [*b, 0.0], use="00010500")
        else:
            cp, k, p = _fit_edge(at, 17)
            c = self.s.nurbs_curve(p, k, np.c_[cp, np.zeros(len(cp))], use="00010500", flat=True)
        return c, a, b

    def outlines(self, f, sign, uv):
        """Per loop [(edge, forward)], counterclockwise about the wanted normal, and the pointers of the edges in the parameters (or None)."""
        loops = [[(e, not r) for e, r in l] if sign > 0 else [(e, r) for e, r in reversed(l)] for l in self.m.face_info(f)["loops"]]
        if uv is None:
            return loops, None
        flat = {e: self.flat_curve(e, uv) for l in loops for e, _ in l}
        size = max(np.linalg.norm(b - a) for _, a, b in flat.values()) or 1.0
        for l in loops:                                     # at a pole of a spline surface an outline is not closed in the parameters
            for (e, w), (g, v) in zip(l, l[1:] + l[:1]):
                if np.linalg.norm(flat[e][2 if w else 1] - flat[g][1 if v else 2]) > 1e-6 * size:
                    return loops, None
        return loops, {e: q[0] for e, q in flat.items()}

    def oriented(self, e, forward, flat=None):
        """Pointer of a curve that runs in the wanted direction."""
        c, back = (flat[e], False) if flat else self.curve(e)
        return c if back != forward else self.reversed(c)

    def reversed(self, c):
        key = "back", c
        if key not in self.curves:
            t, par, form, m, st, *_ = self.s.ents[(c - 1) // 2]
            if t == 110:
                q = self.s.add(110, *par[3:6], *par[:3], status=st)
            elif t == 126:
                n, p = par[0] + 1, par[1]
                K, w, X = np.array(par[6:7 + n + p]), par[7 + n + p:7 + 2 * n + p], np.array(par[7 + 2 * n + p:7 + 5 * n + p]).reshape(-1, 3)
                K = (K[0] + K[-1] - K)[::-1]
                q = self.s.add(126, *par[:6], *K.tolist(), *w[::-1], *X[::-1].ravel().tolist(), float(K[p]), float(K[n]), *par[-3:], status=st)
            else:                                           # arcs: the same curve seen from the other side of its plane (y and z turned)
                old = self.s.ents[(m - 1) // 2][1] if m else np.eye(3, 4).ravel().tolist()
                R = np.array(old, float).reshape(3, 4) * [1, -1, -1, 1]
                P = par[-4:]
                q = self.s.add(t, *par[:-4], P[2], -P[3], P[0], -P[1], form=form, m=self.s.add(124, *R.ravel().tolist(), status="00010000"), status=st)
            self.curves[key] = q
        return self.curves[key]

    # -- faces
    def label(self, f):
        t = self.m.face_info(f)["tags"]
        return self.s.named(_names(t), color_of(t, self.colors), _layers_of(t))

    def trimmed(self, f, sign, kind):
        i = self.m.face_info(f)
        X, N, s = np.array(i["point"]), np.array(i["normal"]) * sign, self.s
        F = np.linspace(0, 1, 33)
        pts = np.concatenate([[self.m.edge_point(e, q) for q in F] for l in i["loops"] for e, _ in l] + [X[None]])
        g, uv = self.trimmed_surface(f, X, N, pts)
        loops, flat = self.outlines(f, sign, uv)
        B = []
        for l in loops:
            c = [self.oriented(e, w) for e, w in l]
            p = [self.oriented(e, w, flat) for e, w in l] if flat else None
            if kind == 143:
                B.append(s.add(141, int(bool(p)), 1 if p else 2, g, len(l), *[v for k, q in enumerate(c) for v in ((q, 1, 1, p[k]) if p else (q, 1, 0))], status="00010000"))
            else:
                join = lambda q, st: q[0] if len(q) == 1 else s.add(102, len(q), *q, status=st)
                B.append(s.add(142, 0, g, join(p, "00010500") if p else 0, join(c, "00010000"), 1 if p else 2, status="00010000"))
        if kind == 143:
            return s.add(143, int(bool(flat)), g, len(B), *B, **self.label(f))
        return s.add(144, g, 1, len(B) - 1, *B, **self.label(f))

    def group(self, uses, kind):
        """Trimmed surfaces that belong together."""
        q = [self.trimmed(f, g, kind) for f, g in uses]
        return q if len(q) == 1 else [self.s.add(402, len(q), *q, form=7)]

    def solid(self, shells):
        """B-rep solid (186); vertices and edges are listed once for all of its shells."""
        s, m = self.s, self.m
        E = list(dict.fromkeys(e for sh in shells for f, _ in sh for l in m.face_info(f)["loops"] for e, _ in l))
        V = list(dict.fromkeys(v for e in E for v in m.edge_info(e)["verts"]))
        ne, nv = {e: k + 1 for k, e in enumerate(E)}, {v: k + 1 for k, v in enumerate(V)}
        lv = s.add(502, len(V), *[float(x) for v in V for x in m.vertex_x(v)], form=1, status="00010000")
        rows, back = [], {}
        for e in E:
            c, back[e] = self.curve(e)
            a, b = m.edge_info(e)["verts"][::-1 if back[e] else 1]
            rows += [c, lv, nv[a], lv, nv[b]]
        le = s.add(504, len(E), *rows, form=1, status="00010000")
        out = []
        for sh in shells:
            q = []
            for f, sign in sh:
                i = m.face_info(f)
                g, n = self.solid_surface(f, np.array(i["point"]))
                same = sign > 0 if n is None else n @ np.array(i["normal"]) * sign > 0          # the entity's normal is the outward one
                L = [s.add(508, len(l), *[v for e, r in (l if (sign > 0) == same else l[::-1]) for v in (0, le, ne[e], int(((not r) == ((sign > 0) == same)) != back[e]), 0)],
                           form=1, status="00010000") for l in i["loops"]]
                q += [s.add(510, g, len(L), 1, *L, form=1, status="00010000", **self.label(f)), int(same)]
            out.append(s.add(514, len(sh), *q, form=1, status="00010000"))
        return s.add(186, out[0], 1, len(out) - 1, *[v for q in out[1:] for v in (q, 1)])


def _ascii(t):
    """IGES has no other characters: accents are dropped, the rest becomes "?"."""
    return "".join(c for c in unicodedata.normalize("NFKD", t) if not unicodedata.combining(c)).encode("ascii", "replace").decode()


def _unit(v):
    return v / np.linalg.norm(v)


def write_iges(shape, path, units="mm", name="structCAD part", solids=186, sheets=144, colors=None):
    """Write solids and sheets, or an assembly of them, as an IGES 5.3 file.

    Parameters
    ----------
    shape : Shape or Assembly
        What to write. Parts of an assembly become subfigures (308), every use of them an instance (408).
    path : str
        File name.
    units : {"mm", "cm", "m", "in", "ft", "um"}, default "mm"
        Unit of the numbers of the model; the numbers themselves are written unchanged.
    name : str, default "structCAD part"
        Product name in the header of the file.
    solids : {186, 144, 143}, default 186
        Entity type for solids: B-rep solid with its topology, or trimmed (144) or bounded (143) surfaces, which every reader knows
        but which have to be sewn after reading.
    sheets : {144, 143}, default 144
        Entity type for the faces of sheets.
    colors : dict, optional
        ``{tag: "#rrggbb" or (r, g, b)}``, see :func:`structcad.io.color_of`.

    Raises
    ------
    ValueError
        If there is nothing to write (wires and points only) or an option is unknown.

    See Also
    --------
    structcad.io.write_step : keeps topology, colours and layers of sheets as well.
    structcad.Model.read_iges

    Notes
    -----
    The numbers of the entities below are those of IGES 5.3 [1]_. Every tag of a face is written as a name property (406, form 15), and as the label of the entity if it has at most 8 characters.
    Colours are colour definitions (314), layers with a number are levels; other layer names cannot be stored in IGES.

    *Solids* use the analytic surfaces 190 (plane), 192 (cylinder), 194 (cone), 196 (sphere) and 198 (torus) and splines (128).

    *Trimmed surfaces* use 108 (plane), 120 (surface of revolution) and 128, also for spheres: an exact rational patch without poles. Their normals point out of the solid, or along the chart
    normal of a sheet. For a surface of revolution with the generatrix C(t) about the axis l the normal is C' x (l x r), so the direction
    of the generatrix sets the side. Outlines are given in space and in the parameters of the surface, which are preferred; only in space
    on planes, whose entity 108 has no parameters, and at tips of cones and poles of splines, where the parameters jump.

    Lines, circles, ellipses and splines are written exactly; intersection curves as cubic splines within 1e-8 of their length.

    References
    ----------
    .. [1] Initial Graphics Exchange Specification IGES 5.3, U.S. Product Data Association, 1996.

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model()
    >>> m.box(3, 2, 1).export("box.igs")                    # doctest: +SKIP
    >>> m.box(3, 2, 1).export("faces.igs", solids=144)      # doctest: +SKIP
    """
    if units not in _UNITS:
        raise ValueError(f"unknown unit {units!r} (use {', '.join(_UNITS)})")
    if solids not in (186, 144, 143) or sheets not in (144, 143):
        raise ValueError("solids must be 186, 144 or 143, and sheets 144 or 143")
    s = _Iges()

    def part(q):
        """Pointers of the entities of a shape."""
        p, b, out = _Part(s, q, colors), q._b, []
        for i in range(b.n_solids):
            sh = [[tuple(u) for u in x] for x in b.shells(i)]
            out += [p.solid(sh)] if solids == 186 else p.group([u for x in sh for u in x], solids)
        if b.free_faces:
            out += p.group([(f, 1) for f in b.free_faces], sheets)
        if not out:
            raise ValueError("nothing to export: IGES output supports solids and sheets")
        return out
    done = {}

    def figure(q, title):
        """Subfigure definition of a part or subassembly, written once."""
        if id(q) not in done:
            c = [instance(*x) for x in q.parts] if isinstance(q, Assembly) else part(q)
            depth = q.depth() if isinstance(q, Assembly) else 0
            for i in c:
                t = s.ents[(i - 1) // 2]
                s.ents[(i - 1) // 2] = (*t[:4], "00010000", *t[5:])
            done[id(q)] = s.add(308, depth, _ascii(title), len(c), *c, status="00000200")
        return done[id(q)]

    def instance(q, title, M):
        if not _rigid(M):
            raise ValueError(f"IGES: the placement of {title!r} is not a rotation and translation; transform the shape itself")
        return s.add(408, figure(q, title), 0.0, 0.0, 0.0, 1.0, m=s.frame(M[:3, 3], M[:3, 0], M[:3, 1]))
    if isinstance(shape, Assembly):
        if not shape.parts:
            raise ValueError("nothing to export: the assembly is empty")
        for x in shape.parts:
            instance(*x)
    else:
        part(shape)
    lo, hi = shape.bbox
    s.write(path, units, _ascii(name), np.abs([lo, hi]).max(), 1e-7 * np.linalg.norm(hi - lo))
