"""Tools for structural design: cross-section properties, mid-surfaces, stiffened structures, and attributes of meshes.

The functions work on shapes and meshes of structCAD and return numbers with their exact derivatives with respect to the
design parameters, as :meth:`structcad.api.Shape.measure` does. The axes of a cross-section are called ``y`` and ``z``; the
beam runs along ``x``. The second moments are named after the axis of bending: ``Iyy`` is the integral of ``z**2`` and ``Izz`` that of
``y**2``.
"""
import math as _math
import warnings as _warnings
import numpy as _np
from . import _core
from .api import Edge, Expr, Face, Model, Shape, _cross, _dot, _frame, _unit, _val, _vsub, cos, sin, sqrt, tan

__all__ = ["cut_section", "section_properties", "thin_walled_properties"]

_H = 1e-30                                                 # step in the imaginary direction: derivatives exact to rounding


# ---------------------------------------------------------------------------------------------------- derivatives
def _grad(model, exprs):
    """Values and derivatives (n, n_params) of numbers and expressions."""
    return _core.expr_gradient(model._m, list(exprs))


def _model_of(*exprs):
    """True if one of the numbers is an expression."""
    return any(isinstance(e, Expr) and not e.is_constant for e in exprs)


def _forward(fun, args, dargs):
    """fun(*args) with derivatives, by a step in the imaginary direction for every parameter; fun returns a dict of arrays."""
    with _np.errstate(invalid="ignore"):
        return _forward_(fun, args, dargs)


def _forward_(fun, args, dargs):
    out = fun(*args)
    n = dargs[0].shape[-1]
    steps = [fun(*[a + 1j * _H * d[..., k] for a, d in zip(args, dargs)]) for k in range(n)]
    res = {k: _np.real(v) if _np.ndim(v) else float(_np.real(v)) for k, v in out.items()}
    for k, v in out.items():
        res["d_" + k] = _np.stack([_np.imag(s[k]) / _H for s in steps], -1) if n else _np.zeros(_np.shape(v) + (0,))
    return res


# ---------------------------------------------------------------------------------------------------- outline of a section
class _Outline:
    """Boundary of plane faces as polynomial pieces through points whose derivatives are known.

    The shape of a piece and its derivative with respect to the parameters are interpolated in Chebyshev points; pieces are
    halved until the interpolation is good to about 1e-11 of the size.
    """
    N = 10

    def __init__(self, shape, n):
        M = shape.model._m
        x = _np.cos(_np.pi * _np.arange(self.N + 1) / self.N)[::-1]
        self.x = (x + 1) / 2
        w = (-1.0)**_np.arange(self.N + 1)
        w[[0, -1]] /= 2
        self.w = w
        D = w[None, :] / w[:, None] / (self.x[:, None] - self.x[None, :] + _np.eye(self.N + 1))
        D[_np.arange(self.N + 1), _np.arange(self.N + 1)] = 0
        self.D = D - _np.diag(D.sum(1))
        used = {}
        for f in shape.faces:
            i = M.face_info(f.index)
            s = _np.dot(i["normal"], n) > 0
            for loop in i["loops"]:
                for e, rev in loop:
                    used.setdefault(e, []).append(rev == s)          # True: runs against the edge
        size = _np.linalg.norm(shape.bbox[1] - shape.bbox[0])
        X, dX = [], []
        for e, r in used.items():
            if len(r) == 2:
                continue
            todo = list(zip(*(lambda b: (b[:-1], b[1:]))(_core.edge_breaks(M, e))))
            while todo:
                a, b = todo.pop()
                p, d = _core.edge_motion(M, e, list(a + (b - a) * self.x))
                t = [a + (b - a) * q for q in (.03, .41, .77)]
                q, _ = _core.edge_motion(M, e, t)
                L = self.basis([.03, .41, .77])
                if abs(L @ p - q).max() > 1e-11 * size and b - a > 1e-3:
                    todo += [(a, (a + b) / 2), ((a + b) / 2, b)]
                    continue
                X.append(p[::-1] if r[0] else p)
                dX.append(d[::-1] if r[0] else d)
        self.X, self.dX = _np.array(X), _np.array(dX)

    def basis(self, t):
        """Values of the Lagrange polynomials at the fractions t: (n, N + 1)."""
        d = _np.asarray(t, float)[:, None] - self.x[None, :]
        hit = d == 0
        d[hit] = 1
        L = self.w / d
        L /= L.sum(1, keepdims=True)
        row = hit.any(1)
        L[row] = hit[row]
        return L

    def farthest(self, s):
        """Piece and fraction where s (values at the points of the pieces) is largest."""
        s = _np.real(s)
        t = _np.linspace(0, 1, 41)
        v = s @ self.basis(t).T
        k, j = _np.unravel_index(v.argmax(), v.shape)
        lo, hi = t[max(j - 1, 0)], t[min(j + 1, 40)]
        for _ in range(60):                                           # bisection of the slope
            mid = (lo + hi) / 2
            if self.basis([mid])[0] @ (self.D @ s[k]) > 0:
                lo = mid
            else:
                hi = mid
        c = [t[j], (lo + hi) / 2]
        return k, c[int(_np.argmax(self.basis(c) @ s[k]))]

    def rule(self, z, z0):
        """Pieces split where z = z0: index of the piece, Gauss points and weights."""
        z = _np.real(z)
        K, T, W = [], [], []
        g, w = _np.polynomial.legendre.leggauss(self.N + 2)
        t = _np.linspace(0, 1, 21)
        v = z @ self.basis(t).T - z0
        size = max(1e-300, _np.ptp(z))
        for k in range(len(z)):
            cut = [0.0]
            for j in _np.flatnonzero(v[k, 1:] * v[k, :-1] < 0):
                lo, hi, s = t[j], t[j + 1], _np.sign(v[k, j])
                if max(abs(v[k, j]), abs(v[k, j + 1])) < 1e-13 * size:
                    continue
                for _ in range(50):
                    mid = (lo + hi) / 2
                    if s * (self.basis([mid])[0] @ z[k] - z0) > 0:
                        lo = mid
                    else:
                        hi = mid
                cut.append((lo + hi) / 2)
            cut.append(1.0)
            for a, b in zip(cut[:-1], cut[1:]):
                K.append(_np.full(len(g), k))
                T.append(a + (b - a) * (g + 1) / 2)
                W.append(w * (b - a) / 2)
        return _np.concatenate(K), _np.concatenate(T), _np.concatenate(W)

    def neutral(self, y, z):
        """Value of z that halves the area."""
        def excess(z0):
            K, T, W = self.rule(z, z0)
            B = self.basis(T)
            at = lambda q: _np.einsum("ij,ij->i", B, q[K])
            return (W * at(y) * _np.sign(at(z) - z0) * at(z @ self.D.T)).sum()
        lo, hi = z.min(), z.max()
        flo, fhi = excess(lo), excess(hi)
        for _ in range(60):                                           # regula falsi, with a bisection now and then
            mid = (lo + hi) / 2 if _ % 3 == 2 or flo == fhi else min(max(lo - flo * (hi - lo) / (fhi - flo), lo), hi)
            f = excess(mid)
            if f == 0 or hi - lo < 1e-14 * max(abs(lo), abs(hi)):
                return mid
            if f > 0:
                lo, flo = mid, f
            else:
                hi, fhi = mid, f
        return (lo + hi) / 2

    def plastic(self, y, z):
        """Integral of |z - z0| over the area; z0 halves the area, so its own derivative does not count."""
        z0 = self.neutral(_np.real(y), _np.real(z))
        K, T, W = self.rule(z, z0)
        B = self.basis(T)
        at = lambda q: _np.einsum("ij,ij->i", B, q[K])
        q = at(z) - z0
        return (W * at(y) * q * _np.sign(q.real) * at(z @ self.D.T)).sum()


# ---------------------------------------------------------------------------------------------------- finite elements
class _SectionFE:
    """Torsion and shear of a prismatic bar on a mesh of 6-node triangles; the results are differentiated exactly."""
    growth = 1.35

    def __init__(self, shape, size, sizes, angle=.25):
        from .elements import _dN, _tri_rule
        from scipy.sparse import csc_matrix
        from scipy.sparse.csgraph import connected_components
        self.mesh = mesh = shape.mesh(size, order=2, sizes=sizes, angle=angle, growth=self.growth)
        self.c = c = mesh.surface_cells["tri6"]
        self.n = n = len(mesh.nodes)
        xi, self.w = _tri_rule()
        a, b = xi.T
        l = 1 - a - b
        self.N = _np.array([l * (2 * l - 1), a * (2 * a - 1), b * (2 * b - 1), 4 * l * a, 4 * a * b, 4 * b * l]).T
        self.dN = _dN("tri6", xi)
        self.sparse = lambda v: csc_matrix((v.ravel(), (_np.repeat(c, 6, 1).ravel(), _np.tile(c, 6).ravel())), (n, n))
        k = connected_components(self.sparse(_np.ones((len(c), 6, 6))), directed=False)[0]
        if k > 1:
            raise ValueError(f"the section has {k} separate parts: torsion and shear need a connected section")
        # boundary: elements on the edges that belong to one face; closed curves of them
        used = {}
        for f in shape.faces:
            for e in f.edges:
                used[e.index] = used.get(e.index, 0) + 1
        self.b = _np.vstack([mesh._e[e] for e, q in used.items() if q == 1])
        g = csc_matrix((_np.ones(2 * len(self.b)), (_np.tile(self.b[:, 0], 2), self.b[:, 1:].T.ravel())), (n, n))
        lab = connected_components(g, directed=False)[1]
        self.rings = [_np.flatnonzero(lab == r) for r in _np.unique(lab[self.b[:, 0]])]
        self.ring_of = _np.searchsorted(_np.unique(lab[self.b[:, 0]]), lab[self.b[:, 0]])

    def shape(self, Y):
        """Gradients of the shape functions, weights, and coordinates at the integration points."""
        x = Y[self.c]
        J = _np.einsum("gnk,eni->egik", self.dN, x)
        det = J[..., 0, 0] * J[..., 1, 1] - J[..., 0, 1] * J[..., 1, 0]
        s = _np.sign(det.real)
        inv = _np.stack([_np.stack([J[..., 1, 1], -J[..., 0, 1]], -1), _np.stack([-J[..., 1, 0], J[..., 0, 0]], -1)], -2) / det[..., None, None]
        return _np.einsum("gnk,egki->egni", self.dN, inv), self.w * det * s, _np.einsum("gn,eni->egi", self.N, x)

    def gather(self, v):
        """Sum of element vectors (n_elements, 6, ...) at the nodes."""
        out = _np.zeros((self.n,) + v.shape[2:], v.dtype)
        _np.add.at(out, self.c, v)
        return out

    def rings_area(self, Y):
        """Signed area inside each closed curve of the boundary; every curve is summed over its own elements, oriented by the domain."""
        a, b, m = (Y[self.b[:, i]] for i in range(3))
        cr = lambda p, q: p[:, 0] * q[:, 1] - p[:, 1] * q[:, 0]
        # integral of (y dz - z dy)/2 along the quadratic curve through a, m, b
        v = (4 * cr(a, m) + 4 * cr(m, b) - cr(a, b)) / 6
        return v

    def orient(self, Y):
        """+1 or -1 for every element of the boundary, so that the section lies on its left."""
        edges = {}
        e = self.c[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)
        x = Y[self.c[:, :3]].real
        s = _np.sign(_np.cross(_np.c_[x[:, 1] - x[:, 0], _np.zeros(len(x))], _np.c_[x[:, 2] - x[:, 0], _np.zeros(len(x))])[:, 2])
        for (i, j), k in zip(e, _np.repeat(s, 3)):
            edges[(i, j)] = k
        return _np.array([edges[(i, j)] if (i, j) in edges else -edges[(j, i)] for i, j in self.b[:, :2]])

    def prepare(self, Y):
        """Factorise the two problems for real coordinates."""
        from scipy.sparse.linalg import splu
        G, W, _ = self.shape(Y)
        K = self.sparse(_np.einsum("egni,egmi->enm", G * W[..., None, None], G, optimize=True))
        self.free = _np.arange(1, self.n)
        self.K = splu(K[1:, 1:])
        # stress function: zero on the outer curve, constant on every hole
        self.sg = self.orient(Y)
        area = _np.bincount(self.ring_of, self.rings_area(Y) * self.sg)
        self.outer = int(area.argmax())
        dof = _np.full(self.n, -1)
        inner = _np.ones(self.n, bool)
        for r in self.rings:
            inner[r] = False
        dof[inner] = _np.arange(inner.sum())
        k = int(inner.sum())
        self.hole = {}
        for i, r in enumerate(self.rings):
            if i != self.outer:
                self.hole[i] = dof[r] = k
                k += 1
        from scipy.sparse import csc_matrix
        on = dof >= 0
        P = csc_matrix((_np.ones(on.sum()), (_np.flatnonzero(on), dof[on])), (self.n, k))
        b = _np.zeros(self.n)
        b += self.gather(_np.einsum("gn,eg->en", self.N, W))
        rhs = 2 * (P.T @ b)
        for i, j in self.hole.items():
            rhs[j] += 2 * -area[i]
        self.phi = P @ splu((P.T @ K @ P).tocsc()).solve(rhs)

    def solve(self, Y, nu):
        """Warping functions for real coordinates about the centroid."""
        r = self.loads(Y, nu)
        u = _np.zeros_like(r)
        u[1:] = self.K.solve(r[1:])
        return u

    def loads(self, Y, nu, u=None):
        """Right-hand sides of torsion and of shear along y and z; with u the residual."""
        G, W, x = self.shape(Y)
        y, z = x[..., 0], x[..., 1]
        c = nu / (2 * (1 + nu))
        o = _np.zeros_like(y)
        F = _np.stack([_np.stack([z, -y], -1), c * _np.stack([(y * y - z * z) / 2, y * z], -1), c * _np.stack([y * z, (z * z - y * y) / 2], -1)], -1)
        if u is not None:
            F = F - _np.einsum("egni,enk->egik", G, u[self.c])
        v = _np.einsum("egni,egik->enk", G * W[..., None, None], F, optimize=True) + _np.einsum("gn,egk->enk", self.N, _np.stack([o, y, z], -1) * W[..., None], optimize=True)
        return self.gather(v)

    def results(self, Y, nu, u):
        """Properties from the warping functions u, for real or complex coordinates about the centroid of the mesh."""
        G, W, x = self.shape(Y)
        y, z = x[..., 0], x[..., 1]
        A = W.sum()
        g = _np.einsum("egni,enk->egik", G, u[self.c])
        t = g[..., 0] + _np.stack([-z, y], -1)
        up = ((t * t).sum(-1) * W).sum()
        gp = _np.einsum("egni,en->egi", G, self.phi[self.c])
        lo = 4 * ((self.phi[self.c] @ self.N.T) * W).sum() - ((gp * gp).sum(-1) * W).sum()
        if self.hole:
            ra = self.rings_area(Y) * self.sg
            for i in self.hole:
                lo = lo - 4 * self.phi[self.rings[i][0]] * ra[self.ring_of == i].sum()
        Q = _np.array([[(y * y * W).sum(), (y * z * W).sum()], [(y * z * W).sum(), (z * z * W).sum()]])
        S = _np.array([[Q[1, 1], -Q[0, 1]], [-Q[0, 1], Q[0, 0]]]) / (Q[0, 0] * Q[1, 1] - Q[0, 1]**2)
        om = _np.einsum("gn,en->eg", self.N, u[self.c][..., 0])
        om = om - (om * W).sum() / A
        m = _np.array([(y * om * W).sum(), (z * om * W).sum()])
        ys, zs = -S[1] @ m, S[0] @ m
        ws = om - zs * y + ys * z
        c = nu / (2 * (1 + nu))
        h = c * _np.stack([_np.stack([(y * y - z * z) / 2, y * z], -1), _np.stack([y * z, (z * z - y * y) / 2], -1)], -1)
        tau = _np.einsum("egik,kj->egij", g[..., 1:] - h, S)
        tau = tau - _np.einsum("egi,j->egij", t, _np.einsum("egij,egi->j", tau, t * W[..., None]) / up)      # force through the shear centre
        al = A * _np.einsum("egij,egik->jk", tau * W[..., None, None], tau)
        return dict(J=(up + lo) / 2, J_bounds=_np.array([lo, up]), shear_offset=_np.array([ys, zs]), Cw=(ws * ws * W).sum(), shear_flexibility=al)

    def centred(self, Y):
        _, W, x = self.shape(Y)
        return Y - _np.einsum("egi,eg->i", x, W) / W.sum()

    def run(self, T, dT, nu, derive):
        """Results, with derivatives if asked; T: directions of y and z."""
        X = self.mesh.nodes
        Y = self.centred(X @ T.T)
        self.prepare(Y)
        u = self.solve(Y, nu)
        res = self.results(Y, nu, u)
        if derive:
            dX = self.mesh.jacobian()
            cols = []
            for k in range(dX.shape[2]):
                Z = self.centred((X + 1j * _H * dX[..., k]) @ (T + 1j * _H * dT[..., k]).T)
                r = self.loads(Z, nu, u).imag / _H
                du = _np.zeros_like(r)
                du[1:] = self.K.solve(r[1:])
                cols.append(self.results(Z, nu, u + 1j * _H * du))
            for q in list(res):
                res["d_" + q] = _np.stack([_np.imag(s[q]) / _H for s in cols], -1) if cols else _np.zeros(_np.shape(res[q]) + (0,))
        return res


def _reentrant(mesh):
    """Vertices of the mesh where the section has an inner angle of more than half a turn."""
    c, X, o = mesh.surface_cells["tri6"][:, :3], mesh.nodes, mesh._m.owners
    ang = _np.zeros(len(X))
    for i in range(3):
        a, b = X[c[:, (i + 1) % 3]] - X[c[:, i]], X[c[:, (i + 2) % 3]] - X[c[:, i]]
        _np.add.at(ang, c[:, i], _np.arctan2(_np.linalg.norm(_np.cross(a, b), axis=1), (a * b).sum(1)))
    return [int(o[i, 1]) for i in _np.flatnonzero((o[:, 0] == 0) & (ang > _np.pi + .1) & (ang < 2 * _np.pi - 1e-3))]


def _principal(Iyy, Izz, Iyz):
    """I1 >= I2 and the angle from y to axis 1, for complex numbers as well."""
    d, m = (Iyy - Izz) / 2, (Iyy + Izz) / 2
    s2 = d * d + Iyz * Iyz
    if _np.real(s2) <= (1e-9 * _np.real(m))**2:                        # all axes are principal: no derivative exists
        bad = _np.nan * 1j if _np.iscomplexobj(s2) else 0
        return m + bad, m + bad, 0 * m + bad
    r = _np.sqrt(s2)
    # rotation by a: I(a) = m + d cos 2a - Iyz sin 2a is largest
    a = _np.arctan2(_np.real(-Iyz), _np.real(d)) / 2
    if _np.iscomplexobj(s2):
        a = a + 1j * (_np.real(d) * _np.imag(-Iyz) + _np.real(Iyz) * _np.imag(d)) / _np.real(s2) / 2
    return m + r, m - r, a


def _moduli(out, y, z, W, Z, names):
    """Elastic and plastic moduli about the two axes of the centroidal coordinates y, z."""
    (n1, I1), (n2, I2) = names
    for n, I, a, b in ((n1, I1, y, z), (n2, I2, -z, y)):
        out["W" + n], out["Z" + n] = I / W(b), Z(a, b)


# ---------------------------------------------------------------------------------------------------- public: sections
def cut_section(shape, origin=(0, 0, 0), normal=(1, 0, 0)):
    """Plane faces where a plane cuts a solid.

    Parameters
    ----------
    shape : Shape
        Solid.
    origin : tuple, optional
        Point of the plane, three numbers or expressions. The origin of the model by default.
    normal : tuple, optional
        Normal of the plane, three numbers or expressions. The x axis by default.

    Returns
    -------
    Shape
        Faces of the section, bounded by the exact intersections with the faces of the solid.

    Raises
    ------
    ValueError
        If the shape is not a solid or the plane does not cut it.

    See Also
    --------
    section_properties

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.structural import cut_section
    >>> m = sc.Model(r=1.0)
    >>> s = cut_section(m.cylinder(m["r"], 4), origin=(0, 0, 1), normal=(0, 1, 1))
    >>> print(round(s.area / 3.141592653589793, 6))
    1.414214
    """
    return shape.model._new("_st_cut", shape, tuple(origin), tuple(normal))


def _st_cut_(self, s, o, n):
    if s.dim != 3:
        raise ValueError(f"cut_section needs a solid, here the shape has dimension {s.dim}")
    lo, hi = s.bbox
    x, y, n = _frame(n)
    L = 2 * float(_np.linalg.norm(hi - lo)) + 2 * float(_np.linalg.norm([_val(c) for c in o] - (lo + hi) / 2))       # only has to reach past the solid
    P = [tuple(o[i] + a * L * x[i] + b * L * y[i] for i in range(3)) for a, b in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
    r = self._m.boolean(self._m.face([self._m.polyline(P, True)]), s._b, 2)
    if not self._m.entities(r)[0]:
        raise ValueError(f"the plane through ({', '.join(f'{_val(c):.6g}' for c in o)}) with the normal ({', '.join(f'{_val(c):.6g}' for c in n)}) does not cut the solid")
    return r


Model._st_cut_ = _st_cut_


def section_properties(shape, y=None, normal=None, nu=0.3, size=None, tol=1e-4, warping=True):
    r"""Properties of a plane cross-section, with their exact derivatives.

    Parameters
    ----------
    shape : Shape
        One or more faces in one plane, e.g. from :func:`cut_section`. They count as one homogeneous section.
    y : tuple, optional
        Direction of the y axis, three numbers or expressions; its part normal to the plane is removed. By default the global x
        axis, or the global y axis if the plane is nearly normal to x.
    normal : tuple, optional
        Vector on the side of the plane to which the beam axis points; only its sign counts. With it, y and z form a right-handed
        system, z being the cross product of the beam axis and y. By default the side where the largest component of the normal is positive.
    nu : float, optional
        Poisson's ratio, 0.3 by default. Only the shear flexibility depends on it.
    size : float, optional
        Size of the finite elements of the first mesh. By default twice the area over the perimeter, which is the thickness of a thin wall.
    tol : float, optional
        The mesh is made finer until the estimated relative errors are below this value, 1e-4 by default.
    warping : bool, optional
        If False, torsion and shear are left out and nothing is meshed. True by default.

    Returns
    -------
    dict
        The values below, and for each of them ``"d_" + name`` with one more axis at the end for the parameters.

        - ``area``, ``centroid`` (3,);
        - ``Iyy``, ``Izz``, ``Iyz``: integrals of z*z, y*y and y*z about the centroid;
        - ``I1``, ``I2``, ``angle``: principal values, the larger first, and the angle from y to axis 1;
        - ``Wy``, ``Wz``, ``W1``, ``W2``: elastic section moduli for bending about these axes, at the farthest fibre;
        - ``Zy``, ``Zz``, ``Z1``, ``Z2``: plastic moduli for a neutral axis parallel to these axes;
        - ``J``: torsion constant; ``J_bounds`` (2,): lower and upper bound;
        - ``shear_centre`` (3,), and ``shear_offset`` (2,), its y and z from the centroid;
        - ``Cw``: warping constant about the shear centre;
        - ``shear_flexibility`` (2, 2): the matrix alpha below; ``ky``, ``kz``: shear correction factors.

        Without derivatives: ``axes`` (3, 3), the directions of the beam and of y and z as rows; ``errors``, estimated relative errors
        by name; ``mesh``, the last mesh.

    Raises
    ------
    ValueError
        If the shape has no faces or solids, if the faces are not in one plane or not connected, or if nu is not between -1 and 0.5.

    Warns
    -----
    UserWarning
        If ``tol`` is not reached with 60000 elements.
    DegenerateTopologyWarning
        If derivatives with respect to some parameters are not valid.

    See Also
    --------
    cut_section, thin_walled_properties
    structcad.api.Shape.measure : Area, centroid and second moments of any shape.

    Notes
    -----
    *Area and second moments* are those of :meth:`structcad.api.Shape.measure`, exact to rounding. The *section moduli* are taken from the
    boundary curves: :math:`W = I/\max|z|` and :math:`Z = \min_{z_0} \int |z - z_0| \, dA`, the latter turned into a boundary integral. If two fibres
    are equally far, the derivative of :math:`W` is that of one of them. If :math:`I_1 = I_2`, every axis is principal and
    the derivatives of the principal values do not exist; they are ``nan``.

    *Torsion.* The warping function :math:`\omega` minimises :math:`\int |\nabla\omega + (-z, y)|^2 dA`; the minimum is :math:`J`, so finite elements
    give an upper bound. The stress function :math:`\phi`, zero on the outer boundary and constant on the holes with the areas :math:`A_i`,
    maximises :math:`4\int\phi \, dA + 4\sum\phi_i A_i - \int |\nabla\phi|^2 dA`, which gives a lower bound. ``J`` is the mean of both. The
    bounds hold for the meshed area, whose curved edges are parabolas. With
    :math:`Q = \int r r^T dA`, :math:`r = (y, z)`, the shear centre is

    .. math::

        y_s = -(Q^{-1})_{z \cdot} \int r \, \omega \, dA, \qquad z_s = (Q^{-1})_{y \cdot} \int r \, \omega \, dA .

    This is the centre of twist in the sense of Weber and Trefftz, which does not depend on Poisson's ratio [1]_. The warping constant is
    :math:`\int \omega_s^2 dA` with :math:`\omega_s = \omega - z_s y + y_s z` and zero mean.

    *Shear.* The shear stresses for a force :math:`V` that causes no torsion are those of the linear theory of elasticity for a
    bending moment that changes linearly along the beam,

    .. math::

        \tau = \nabla\chi - \frac{\nu}{2(1+\nu)} \begin{pmatrix} q_y (y^2-z^2)/2 + q_z y z \\ q_y y z + q_z (z^2-y^2)/2 \end{pmatrix},
        \qquad \nabla \cdot \tau = -q \cdot r, \quad q = Q^{-1} V ,

    with :math:`\tau \cdot n = 0` on the boundary. The flexibility follows from the energy, :math:`\int \tau^2 dA = V^T \alpha V / A`, and
    :math:`k_y = 1/\alpha_{yy}`, :math:`k_z = 1/\alpha_{zz}` as in [1]_. A factor of Cowper's type is another definition.

    *Finite elements.* Triangles with 6 nodes are used, smaller towards re-entrant corners, where the stresses are singular. The error of
    ``J`` is half the distance of the bounds; the others are compared with a mesh of twice the size. The derivatives
    are the exact derivatives of the computed values for a mesh that moves with the parameters.

    References
    ----------
    .. [1] F. Gruttmann and W. Wagner, "Shear correction factors in Timoshenko's beam theory for arbitrary shaped cross-sections",
       *Computational Mechanics* 27(3), 199-207, 2001. doi:10.1007/s004660100239

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.structural import section_properties
    >>> m = sc.Model(b=2.0, h=3.0)
    >>> q = section_properties(m.rect(m["b"], m["h"]))
    >>> print(round(q["Iyy"], 9), round(q["Zy"], 9), q["d_Iyy"].round(6))
    4.5 4.5 [2.25 4.5 ]
    >>> print(round(q["J"], 3), round(q["kz"], 3))
    4.697 0.832
    """
    if not shape.faces or shape.solids:
        raise ValueError(f"section_properties needs plane faces, not {shape!r}; use cut_section for solids")
    if not -1 < _val(nu) <= .5:
        raise ValueError(f"Poisson's ratio must be between -1 and 0.5, here {_val(nu):.6g}")
    M = shape.model._m
    bad = [f for f in shape.faces if f.type != "plane"]
    if bad:
        raise ValueError(f"face {bad[0].index} of the section is not plane but a {bad[0].type}")
    nx = M.face_normal(shape.faces[0].index)
    v = _np.array([_val(c) for c in nx])
    want = v[_np.abs(v).argmax()] if normal is None else _np.dot(v, [_val(c) for c in normal])
    if want < 0:
        nx = tuple(-c for c in nx)
        v = -v
    L = float(_np.linalg.norm(shape.bbox[1] - shape.bbox[0]))
    p0 = _np.array(shape.faces[0].center)
    for f in shape.faces:
        if abs(_np.dot(_np.array(f.center) - p0, v)) > 1e-7 * L or _np.linalg.norm(_np.cross(M.face_info(f.index)["normal"], v)) > 1e-7:
            raise ValueError(f"face {f.index} is not in the plane of face {shape.faces[0].index}")
    if y is None:
        y = (0.0, 1.0, 0.0) if abs(v[0]) > .9 else (1.0, 0.0, 0.0)
    if _np.linalg.norm(_np.cross(v, [_val(c) for c in y])) < 1e-6 * _np.linalg.norm([_val(c) for c in y]):
        raise ValueError("the y axis is normal to the section")
    ey, ez, _ = _frame(nx, y)
    T, dT = _grad(shape.model, [*ey, *ez])
    T, dT = T.reshape(2, 3), dT.reshape(2, 3, -1)
    m = shape.measure(2)
    out = _Outline(shape, v)

    def geometry(A, C, S, T, X):
        c = T @ C
        I = T @ S @ T.T - A * _np.outer(c, c)
        Iyy, Izz, Iyz = I[1, 1], I[0, 0], I[0, 1]
        I1, I2, a = _principal(Iyy, Izz, Iyz)
        r = dict(area=A, centroid=C, Iyy=Iyy, Izz=Izz, Iyz=Iyz, I1=I1, I2=I2, angle=a)
        Y = X @ T.T - c
        y, z = Y[..., 0], Y[..., 1]

        def far(q):
            k = [(lambda i: _np.dot(out.basis([i[1]])[0], s * q[i[0]]))(out.farthest(s * q)) for s in (1, -1)]
            return k[0] if k[0].real >= k[1].real else k[1]
        _moduli(r, y, z, far, out.plastic, (("y", Iyy), ("z", Izz)))
        ca, sa = _np.cos(a), _np.sin(a)
        _moduli(r, ca * y + sa * z, ca * z - sa * y, far, out.plastic, (("1", I1), ("2", I2)))
        return r

    res = _forward(geometry, [m["measure"], m["centroid"], m["moments"], T, out.X], [m["d_measure"], m["d_centroid"], m["d_moments"], dT, out.dX])
    res["axes"] = _np.vstack([v, T])
    res["errors"] = {}
    if not warping:
        return res
    per = sum(e.length for e in shape.edges)
    h = float(size) if size else 2 * shape.area / per
    first = _SectionFE(shape, 2 * h, None, .5)
    corners = _reentrant(first.mesh)
    fine = lambda h: {e: h * 1e-2 for e in shape.vertices if e.index in corners} or None
    if corners:
        first = _SectionFE(shape, 2 * h, fine(2 * h), .5)
    old = first.run(T, dT, float(nu), False)
    rg = _math.sqrt((res["Iyy"] + res["Izz"]) / res["area"])
    scale = lambda q: dict(J=abs(q["J"]), shear_offset=rg, Cw=max(abs(q["Cw"]), 1e-3 * res["area"]**3), shear_flexibility=_np.abs(q["shear_flexibility"]).max())
    angle = .25                                                       # refined with the size: otherwise the error of the curved boundary stays unseen
    while True:
        fe = _SectionFE(shape, h, fine(h), angle)
        new = fe.run(T, dT, float(nu), False)
        s = scale(new)
        err = {k: float(_np.abs(new[k] - old[k]).max() / s[k]) for k in s}
        err["J"] = float(_np.ptp(new["J_bounds"]) / 2 / s["J"])
        if max(err.values()) < tol:
            break
        if len(fe.c) > 15000:
            _warnings.warn(f"the estimated errors of the section are {err}, above tol = {tol}", stacklevel=2)
            break
        old, h, angle = new, h / 2, angle / 2
    q = fe.run(T, dT, float(nu), True)
    res.update(q)
    C, dC, o, do = res["centroid"], res["d_centroid"], res["shear_offset"], res["d_shear_offset"]
    res["shear_centre"], res["d_shear_centre"] = C + o @ T, dC + _np.einsum("ik,ij->jk", do, T) + _np.einsum("i,ijk->jk", o, dT)
    for i, k in enumerate("yz"):
        a = res["shear_flexibility"][i, i]
        res["k" + k], res["d_k" + k] = float(1 / a), -res["d_shear_flexibility"][i, i] / a**2
    res["errors"], res["mesh"] = err, fe.mesh
    for k in ("J", "Cw"):
        res[k] = float(res[k])
    return res


def thin_walled_properties(points, walls):
    r"""Properties of a thin-walled section given by its midlines, with their exact derivatives.

    Parameters
    ----------
    points : list of tuple
        Coordinates ``(y, z)`` of the corners, joints and ends, numbers or expressions.
    walls : list of tuple
        Straight walls ``(i, j, t)`` between the points ``i`` and ``j`` with the thickness ``t``, a number or an expression. The section can be open, closed,
        or have several cells.

    Returns
    -------
    dict
        The names of :func:`section_properties`, except ``J_bounds``, ``axes``, ``errors`` and ``mesh``. ``centroid`` and ``shear_centre`` have the two
        coordinates y and z. The derivatives ``"d_" + name`` have no entries if all inputs are numbers.

    Raises
    ------
    ValueError
        If a wall has no length or no thickness, if the walls are not connected, or if two walls cross or overlap away from the points.

    See Also
    --------
    section_properties : Solid sections, without the assumption of thin walls.

    Notes
    -----
    All integrals run over the midlines, :math:`dA = t \, ds`. Terms with :math:`t^3` are neglected, except in the torsion constant, so a single
    straight wall has no stiffness in bending about itself.

    The theory is that of :func:`section_properties` with stresses along the walls only. The warping function is linear along each wall with
    the distance :math:`r` of the wall from the centroid,

    .. math::

        J = \min_\omega \int t \, (\omega' + r)^2 \, ds + \frac{1}{3} \int t^3 \, ds .

    The first term vanishes for open sections; for closed cells it is the result of Bredt, here for any number of cells without choosing
    circulations. The shear flow :math:`t \chi'` satisfies :math:`(t \chi')' = -t \, q \cdot r`, and :math:`\chi` is a cubic polynomial in every wall. Both
    problems are solved exactly by one-dimensional elements with four nodes. With a slender wall the shear flexibility counts the stresses along the midline only.

    Examples
    --------
    Channel with flanges of 2 and a web of 4: the shear centre is 3 b^2 / (6 b + h) = 0.75 outside the web.

    >>> from structcad.structural import thin_walled_properties
    >>> q = thin_walled_properties([(2, 0), (0, 0), (0, 4), (2, 4)], [(0, 1, .1), (1, 2, .1), (2, 3, .1)])
    >>> print(q["shear_centre"].round(9))
    [-0.75  2.  ]
    """
    P, walls = [tuple(p) for p in points], [tuple(w) for w in walls]
    flat = [c for p in P for c in p] + [w[2] for w in walls]
    I, J = _np.array([w[0] for w in walls], int), _np.array([w[1] for w in walls], int)
    v = _np.array([_val(c) for c in flat], float)
    d = _np.zeros((len(v), 0))
    if _model_of(*flat):
        v, d = _core.expr_gradient_of(flat)
    n = 2 * len(P)
    X, t = v[:n].reshape(-1, 2), v[n:]
    size = _np.ptp(X, 0).max()
    for k, w in enumerate(walls):
        if not t[k] > 0:
            raise ValueError(f"the thickness of wall {k} must be positive, here {t[k]:.6g}")
        if not _np.linalg.norm(X[I[k]] - X[J[k]]) > 1e-9 * size:
            raise ValueError(f"wall {k} has no length")
    root = list(range(len(P)))

    def find(a):
        while root[a] != a:
            a = root[a]
        return a
    for a, b in zip(I, J):
        root[find(a)] = find(b)
    if len({find(a) for a in I}) > 1:
        raise ValueError("the walls are not connected")
    for a in range(len(walls)):
        for b in range(a):
            _apart(X, (I[a], J[a]), (I[b], J[b]), a, b, size)
    used, back = _np.unique(_np.r_[I, J], return_inverse=True)
    i, j = back[:len(I)], back[len(I):]
    ng, N = _np.polynomial.legendre.leggauss(4), len(used)
    s, w = (ng[0] + 1) / 2, ng[1] / 2
    V = _np.vander([0, 1 / 3, 2 / 3, 1], 4, increasing=True)
    C = _np.linalg.inv(V)
    B, dB = _np.vander(s, 4, increasing=True) @ C, _np.array([[0, 1, 2 * q, 3 * q * q] for q in s]) @ C
    dof = _np.c_[i, N + 2 * _np.arange(len(i)), N + 2 * _np.arange(len(i)) + 1, j]
    nd = N + 2 * len(i)

    def f(X, t):
        a, b = X[I], X[J]
        e = b - a
        L = _np.sqrt((e * e).sum(1))
        W = t[:, None] * L[:, None] * w
        x = a[:, None] + s[None, :, None] * e[:, None]
        A = W.sum()
        c = _np.einsum("kgi,kg->i", x, W) / A
        x = x - c
        Q = _np.einsum("kgi,kgj,kg->ij", x, x, W)
        r = dict(area=A, centroid=c, Iyy=Q[1, 1], Izz=Q[0, 0], Iyz=Q[0, 1])
        r["I1"], r["I2"], r["angle"] = _principal(Q[1, 1], Q[0, 0], Q[0, 1])
        Y = X - c

        def far(q):
            q = q[_np.r_[I, J]]
            k = _np.abs(q.real).argmax()
            return q[k] * _np.sign(q[k].real)

        def plastic(_, z):
            z0 = _halving(z.real[I], z.real[J], (t * L).real)
            p, q = z[I] - z0, z[J] - z0
            sp, sq = _np.sign(p.real), _np.sign(q.real)
            split = sp * sq < 0                                       # the neutral axis crosses the wall
            gap = _np.where(split, (p - q) * sp, 1)
            m = _np.where(split, (p * p + q * q) / (2 * gap), (p + q) / 2 * _np.where(sp + sq >= 0, 1, -1))
            return (m * t * L).sum()
        _moduli(r, Y[:, 0], Y[:, 1], far, plastic, (("y", Q[1, 1]), ("z", Q[0, 0])))
        ca, sa = _np.cos(r["angle"]), _np.sin(r["angle"])
        _moduli(r, ca * Y[:, 0] + sa * Y[:, 1], ca * Y[:, 1] - sa * Y[:, 0], far, plastic, (("1", r["I1"]), ("2", r["I2"])))
        # warping of torsion and shear
        ya, yb = a - c, b - c
        arm = (ya[:, 0] * yb[:, 1] - ya[:, 1] * yb[:, 0]) / L
        G = dB[None] / L[:, None, None]
        K = _np.zeros((nd, nd), X.dtype)
        F = _np.zeros((nd, 3), X.dtype)
        _np.add.at(K, (dof[:, :, None], dof[:, None, :]), _np.einsum("kga,kgb,kg->kab", G, G, W))
        _np.add.at(F, dof, _np.concatenate([-_np.einsum("kga,k,kg->ka", G, arm, W)[..., None], _np.einsum("ga,kgi,kg->kai", B, x, W)], -1))
        u = _np.zeros_like(F)
        u[1:] = _np.linalg.solve(K[1:, 1:], F[1:])
        g = _np.einsum("kga,kai->kgi", G, u[dof])
        tt = g[..., 0] + arm[:, None]
        cell = (tt * tt * W).sum()
        om = _np.einsum("ga,ka->kg", B, u[dof][..., 0])
        om = om - (om * W).sum() / A
        det = Q[0, 0] * Q[1, 1] - Q[0, 1]**2
        r["J"] = cell + (t**3 * L).sum() / 3
        flat_section = det.real <= 1e-18 * (Q[0, 0] + Q[1, 1]).real**2
        if flat_section:                                              # one straight line: bending about it is not resisted
            r["shear_offset"], r["Cw"], r["shear_flexibility"] = 0 * c, 0 * A, _np.nan * Q
        else:
            S = _np.array([[Q[1, 1], -Q[0, 1]], [-Q[0, 1], Q[0, 0]]]) / det
            m = _np.einsum("kgi,kg,kg->i", x, om, W)
            ys, zs = -S[1] @ m, S[0] @ m
            ws = om - zs * x[..., 0] + ys * x[..., 1]
            tau = g[..., 1:] @ S
            r["shear_offset"], r["Cw"], r["shear_flexibility"] = _np.array([ys, zs]), (ws * ws * W).sum(), A * _np.einsum("kgi,kgj,kg->ij", tau, tau, W)
        r["shear_centre"] = c + r["shear_offset"]
        r["ky"], r["kz"] = 1 / r["shear_flexibility"][0, 0], 1 / r["shear_flexibility"][1, 1]
        return r
    return _forward(f, [X, t], [d[:n].reshape(len(P), 2, d.shape[1]), d[n:]])


def _halving(a, b, m):
    """Value z0 with half of the mass m on either side; m[k] is spread evenly between a[k] and b[k]."""
    lo, hi = _np.minimum(a, b), _np.maximum(a, b)
    z = _np.unique(_np.r_[lo, hi])
    size = max(z[-1] - z[0], 1e-300)
    thin = hi - lo < 1e-12 * size

    def below(q):
        with _np.errstate(divide="ignore", invalid="ignore"):
            return (m * _np.where(thin, (hi < q) + .5 * ((hi >= q) & (lo <= q)), _np.clip((q - lo) / _np.where(thin, 1, hi - lo), 0, 1))).sum()
    p, q = z[0], z[-1]
    for _ in range(80):
        c = (p + q) / 2
        if below(c) < m.sum() / 2:
            p = c
        else:
            q = c
    k = _np.abs(z - q).argmin()
    return z[k] if abs(z[k] - q) < 1e-12 * size else (p + q) / 2


def _apart(X, a, b, ka, kb, size):
    """Refuse two walls that meet anywhere but at a common end."""
    p, r, q, s = X[a[0]], X[a[1]] - X[a[0]], X[b[0]], X[b[1]] - X[b[0]]
    cr = lambda u, v: u[0] * v[1] - u[1] * v[0]
    d, common = cr(r, s), set(a) & set(b)
    lr, ls = _np.linalg.norm(r), _np.linalg.norm(s)
    if abs(d) > 1e-9 * lr * ls:
        t, u = cr(q - p, s) / d, cr(q - p, r) / d
        e = 1e-9
        if -e <= t <= 1 + e and -e <= u <= 1 + e and not common:
            x = p + t * r
            raise ValueError(f"walls {kb} and {ka} meet at ({x[0]:.6g}, {x[1]:.6g}), which is not one of their common points")
    elif abs(cr(q - p, r)) < 1e-9 * lr * size:
        t = sorted([_np.dot(q - p, r) / lr**2, _np.dot(q + s - p, r) / lr**2])
        if min(t[1], 1) - max(t[0], 0) > 1e-9:
            raise ValueError(f"walls {kb} and {ka} overlap")
        if not common and min(t[1], 1) - max(t[0], 0) > -1e-9:
            raise ValueError(f"walls {kb} and {ka} touch at an end that is not a common point")
