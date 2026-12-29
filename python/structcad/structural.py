"""Tools for structural design: cross-section properties, mid-surfaces, stiffened structures, and attributes of meshes.

The functions work on shapes and meshes of structCAD and return numbers with their exact derivatives with respect to the
design parameters, as :meth:`structcad.api.Shape.measure` does. The axes of a cross-section are called ``y`` and ``z``; the
beam runs along ``x``. The second moments are named after the axis of bending: ``Iyy`` is the integral of ``z**2`` and ``Izz`` that of
``y**2``.
"""
import math as _math
import numpy as _np
from . import _core
from ._extras import needed_by as _needed_by
from .arguments import warn as _warn
from .api import Edge, Expr, Face, Model, Shape, _cross, _dot, _frame, _unit, _val, _vsub, cos, sin, sqrt, tan

__all__ = ["section_properties", "thin_walled_properties", "midsurface", "wall_thickness", "stiffened_panel", "rib_spar_grid", "nodal_loads",
           "material_directions", "mesh_sets", "mass_properties"]

_H = 1e-30                                                 # step in the imaginary direction: derivatives exact to rounding


# ---------------------------------------------------------------------------------------------------- derivatives
def _grad(model, exprs):
    """Values and derivatives (n, n_params) of numbers and expressions."""
    return _core.expr_gradient(model._m, list(exprs))


def _any_expr(*exprs):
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
        self.X, self.dX, self.halves = _np.array(X), _np.array(dX), {}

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
        best = None
        for k in _np.nonzero(v.max(1) >= v.max() - .01 * _np.abs(v).max())[0]:      # the largest value can lie just beyond the joint of two pieces
            c = self._peak(s[k], t, int(v[k].argmax()))
            if best is None or c[1] > best[2]:
                best = k, c[0], c[1]
        return best[:2] if best else (0, 0.0)                          # no value: undefined axes of equal inertia

    def _peak(self, s, t, j):
        """Fraction and value of the maximum near the sample t[j]."""
        lo, hi = t[max(j - 1, 0)], t[min(j + 1, 40)]
        for _ in range(60):                                           # bisection of the slope
            mid = (lo + hi) / 2
            if self.basis([mid])[0] @ (self.D @ s) > 0:
                lo = mid
            else:
                hi = mid
        c = [t[j], (lo + hi) / 2]
        b = self.basis(c) @ s
        i = int(_np.argmax(b))
        return c[i], b[i]

    def rule(self, z, z0):
        """Pieces split where z = z0: index of the piece, Gauss points and weights."""
        z = _np.real(z)
        K, T, W = [], [], []
        g, w = _np.polynomial.legendre.leggauss(self.N + 2)
        t = _np.linspace(0, 1, 21)
        v = z @ self.basis(t).T - z0
        size = max(1e-300, _np.ptp(z))
        k, j = _np.nonzero((v[:, 1:] * v[:, :-1] < 0) & (_np.maximum(abs(v[:, 1:]), abs(v[:, :-1])) >= 1e-13 * size))
        lo, hi, s = t[j], t[j + 1], _np.sign(v[k, j])
        for _ in range(50 if len(k) else 0):                          # bisection of all crossings at once
            mid = (lo + hi) / 2
            up = s * (_np.einsum("ij,ij->i", self.basis(mid), z[k]) - z0) > 0
            lo, hi = _np.where(up, mid, lo), _np.where(up, hi, mid)
        root = (lo + hi) / 2
        for i in range(len(z)):
            cut = [0.0, *root[k == i]]
            cut.append(1.0)
            for a, b in zip(cut[:-1], cut[1:]):
                K.append(_np.full(len(g), i))
                T.append(a + (b - a) * (g + 1) / 2)
                W.append(w * (b - a) / 2)
        return _np.concatenate(K), _np.concatenate(T), _np.concatenate(W)

    def neutral(self, y, z):
        """Value of z that halves the area; kept, as the steps for the derivatives ask for the same again."""
        key = z.tobytes()
        if key not in self.halves:
            self.halves[key] = self._neutral(y, z)
        return self.halves[key]

    def _neutral(self, y, z):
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
        with _needed_by("the calculation of section properties"):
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
        with _needed_by("the calculation of section properties"):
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
def section_properties(shape, y=None, normal=None, nu=0.3, size=None, tol=1e-4, warping=True):
    r"""Properties of a plane cross-section, with their exact derivatives.

    See :doc:`/structural`.

    Parameters
    ----------
    shape : Shape
        One or more faces in one plane, e.g. from :meth:`structcad.api.Shape.section`. They count as one homogeneous section.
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
        If ``tol`` is not reached by a mesh with more than 15000 elements, which is not refined again.
    DegenerateTopologyWarning
        If derivatives with respect to some parameters are not valid.

    See Also
    --------
    structcad.api.Shape.section, thin_walled_properties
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
    4.698 0.832
    """
    if not shape.faces or shape.solids:
        raise ValueError(f"section_properties needs plane faces, not {shape!r}; use solid.section((point, normal)) first")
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
    p0 = _np.array(shape.faces[0].centroid)
    for f in shape.faces:
        if abs(_np.dot(_np.array(f.centroid) - p0, v)) > 1e-7 * L or _np.linalg.norm(_np.cross(M.face_info(f.index)["normal"], v)) > 1e-7:
            raise ValueError(f"face {f.index} is not in the plane of face {shape.faces[0].index}")
    if y is None:
        y = (0.0, 1.0, 0.0) if abs(v[0]) > .9 else (1.0, 0.0, 0.0)
    _arguments.direction(y, "section_properties(): y")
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
            _warn(f"the estimated errors of the section are {err}, above tol = {tol}")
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

    See :doc:`/structural`.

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
    if _any_expr(*flat):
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


# ---------------------------------------------------------------------------------------------------- mid-surfaces
def midsurface(solid, max_thickness=None, steps="refuse"):
    r"""Sheets halfway between the two sides of the walls of a thin-walled solid, joined for a shell mesh.

    See :doc:`/structural`.

    Parameters
    ----------
    solid : Shape
        One or more solids made of walls: plates, box beams, stiffened panels, shells with fillets.
    max_thickness : float, optional
        Two faces are the sides of a wall only if they are at most this far apart. By default the distance must be smaller than
        twice the common area over the perimeter, about the width of a long wall.
    steps : {"refuse", "open"}, optional
        What to do where the thickness jumps on one side only, so that the mid-surfaces are parallel and do not meet. ``"refuse"``,
        the default, raises an error. ``"open"`` leaves the sheets apart; :func:`structcad.shellmodel.shell_model` connects them.

    Returns
    -------
    Shape
        Faces of the mid-surfaces, conforming at the joints. The tag ``"wall:..."`` of a face names the surfaces of its
        wall; :func:`wall_thickness` reads it.

    Raises
    ------
    ValueError
        If the shape has no solid, if an option is not valid, if no walls are found, or if the end or the joint of a wall is not understood. The message
        names the face or the place.

    Warns
    -----
    UserWarning
        If the walls make up less than 85 % or more than 125 % of the volume, e.g. because the solid has a thick block.

    See Also
    --------
    wall_thickness
    structcad.shellmodel.shell_model : Joins walls at different heights and several solids; elements with thickness and offset.
    structcad.api.Shape.thicken : The reverse, for one sheet.

    Notes
    -----
    *Walls.* Two faces belong together if they are planes that make an angle of at most 30 degrees, coaxial cylinders or cones, concentric
    spheres or tori with one centre line, or offsets of the same spline surface; if they face away from each other; if one covers the other at least partly; and if there is
    only material between them. The mid-surface of two planes is the plane that bisects them, so the thickness can vary. For the others it has the mean
    radius or offset.

    *Outlines.* The mid-surface has the outline of one side of the wall, with every neighbour replaced: a side wall by itself, a face of another
    wall by the mid-surface of that wall, and a wall that continues smoothly by the surface of the normals along the common edge.
    Fillets and other faces that belong to no wall are passed through. Every vertex is the intersection of three such surfaces; its derivatives with respect to
    the parameters are exact. The faces are then divided at the joints by :meth:`structcad.api.Shape.fragment`.

    The sheets overlap within the joints, by an area of the order of the thickness squared for each unit of length of a joint. Material of fillets is not represented.

    Examples
    --------
    An angle of two plates, 10 long, with sides of 2 and the thickness 0.2:

    >>> import structcad as sc
    >>> from structcad.structural import midsurface
    >>> m = sc.Model(t=0.2)
    >>> t = m["t"]
    >>> s = m.polygon([(0, 0, 0), (2, 0, 0), (2, t, 0), (t, t, 0), (t, 2, 0), (0, 2, 0)]).extrude(10)
    >>> mid = midsurface(s)
    >>> print(len(mid.faces), round(mid.area, 9), mid.measure()["d_measure"].round(6))
    2 38.0 [-10.]
    """
    if max_thickness is not None and not max_thickness > 0:
        raise ValueError(f"max_thickness must be positive, here {max_thickness}")
    if steps not in ("refuse", "open"):
        raise ValueError(f"steps must be 'refuse' or 'open', not {steps!r}")
    r = solid.model._new("_st_mid", solid, max_thickness, steps)
    V = 0.0
    for f in r.faces:
        x, w = _face_points(r.model, f)
        a = _np.abs(_np.diff(_core.wall_reach(r.model._m, *_wall_of(f), x, None)[0], axis=1))[:, 0]
        V += a @ w                                                     # a rough check: triangles are enough
    if not .85 < V / solid.volume < 1.25:
        _warn(f"the walls make up {100 * V / solid.volume:.0f} % of the volume of the solid")
    return r


def _st_mid_(self, s, limit, steps):
    if s.dim != 3:
        raise ValueError(f"midsurface needs a solid, here the shape has dimension {s.dim}")
    b = [_common_sheet(self, f, o) for f, o in _core.midsurface(self._m, self._m.unify(s._b), 0.0 if limit is None else float(_val(limit)), steps == "open")]
    return b[0] if len(b) == 1 else self._m.boolean_many(b[0], b[1:], 3)


Model._st_mid_ = _st_mid_


def _common_sheet(model, f, others, within=False):
    """Body of the sheet f, cut to the sheets that the other side of its wall gives if they do not cover it."""
    m = model._m
    a = _core.Body.of([f], [], [])
    if not others:
        return a
    if within:
        A = m.measured(a, 2)[0]
        if abs(A - m.measured(_core.Body.of(others, [], []), 2)[0]) < 1e-9 * A:
            return a
    b = [_core.Body.of([i], [], []) for i in others]
    return m.boolean_many(a, [m.boolean_many(b[0], b[1:], 0) if len(b) > 1 else b[0]], 2)


def _wall_of(f):
    """Surfaces (mid, side, side) of the wall that a face represents."""
    for t in f.tags:
        if t.startswith("wall:"):
            return tuple(int(i) for i in t.split(":")[1:4])
    raise ValueError(f"face {f.index} has no thickness: it was not made by midsurface()")


def _face_points(model, f):
    """Centres and areas of the triangles of a face, for a rough mean."""
    x, t, _ = model._m.facets(f.index)
    x = x[t]
    return x.mean(1), _np.linalg.norm(_np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), axis=1) / 2


def wall_thickness(mesh):
    r"""Thickness of the walls at the nodes of the shell elements, with derivatives.

    See :doc:`/structural`.

    Parameters
    ----------
    mesh : FEMesh
        Mesh of a shape made by :func:`midsurface`; the shape may have been cut or joined with others of this kind afterwards.

    Returns
    -------
    dict
        ``{type: (t, dt)}`` for the element types of ``mesh.surface_cells``, in the order of the elements: ``t`` has the shape (n_elements,
        n_nodes_per_element) and ``dt`` one more axis for the parameters. A node at a joint has the thickness of the wall of each element.

    Raises
    ------
    ValueError
        If a face does not come from :func:`midsurface`.

    See Also
    --------
    midsurface

    Notes
    -----
    The thickness is the distance of the two sides along the normal of the mid-surface. The derivative :math:`dt/dp` is that at the node, which moves with the
    parameters: :math:`t = t(X(p), p)`.

    Examples
    --------
    A plate whose thickness grows from 0.1 to 0.3:

    >>> import structcad as sc
    >>> from structcad.structural import midsurface, wall_thickness
    >>> m = sc.Model(t=0.3)
    >>> s = m.polygon([(0, 0, 0), (2, 0, 0), (2, 0, m["t"]), (0, 0, 0.1)]).extrude((0, 3, 0))
    >>> mesh = midsurface(s).mesh(1.0, element="quad")
    >>> t, dt = wall_thickness(mesh)["quad4"]
    >>> print(t.min().round(3), t.max().round(3), dt[..., 0].max().round(3))
    0.1 0.3 0.995
    """
    dX = mesh.jacobian()
    out = {}
    for f in mesh.shape.faces:
        w = _wall_of(f)
        for d in (mesh._t, mesh._q):
            if f.index not in d:
                continue
            c = d[f.index]
            n, back = _np.unique(c, return_inverse=True)
            r, dr, _ = _core.wall_reach(mesh.model._m, *w, mesh.nodes[n], dX[n])
            s = _np.sign(r[:, 0] - r[:, 1])
            back = back.reshape(c.shape)
            out.setdefault(mesh._name(2, c), {})[f.index] = ((s * (r[:, 0] - r[:, 1]))[back], (s[:, None] * (dr[:, 0] - dr[:, 1]))[back])
    order = {mesh._name(2, c): [i for i in d if mesh._name(2, d[i]) == mesh._name(2, c)] for d in (mesh._t, mesh._q) for c in d.values()}
    return {k: tuple(_np.concatenate([v[i][j] for i in order[k]]) for j in (0, 1)) for k, v in out.items()}


# ---------------------------------------------------------------------------------------------------- stiffened structures
_KINDS = {"blade": ("h", "tw"), "T": ("h", "tw", "b", "tb"), "I": ("h", "tw", "b", "tb", "f", "tf"), "Z": ("h", "tw", "b", "tb", "f", "tf"),
          "hat": ("h", "tw", "b", "tb", "f", "tf", "c")}


def _profile(kind, d):
    """Outline of a stiffener in (y, z) on the skin at z = 0, and its walls for a shell model.

    The walls are (points of the midline, tag); a foot is given by the range of y that it covers.
    """
    h, w = d["h"], d["tw"] / 2
    if kind == "blade":
        return [(-w, 0.0), (w, 0.0), (w, h), (-w, h)], [((0.0, None), (0.0, h), "web")], []
    b, tb = d["b"], d["tb"]
    k, top = h - tb, h - tb / 2
    if kind == "T":
        return ([(-w, 0.0), (w, 0.0), (w, k), (b / 2, k), (b / 2, h), (-b / 2, h), (-b / 2, k), (-w, k)],
                [((0.0, None), (0.0, top), "web"), ((-b / 2, top), (0.0, top), "cap"), ((0.0, top), (b / 2, top), "cap")], [])
    f, tf = d["f"], d["tf"]
    if kind == "I":
        return ([(-f / 2, 0.0), (f / 2, 0.0), (f / 2, tf), (w, tf), (w, k), (b / 2, k), (b / 2, h), (-b / 2, h), (-b / 2, k), (-w, k), (-w, tf), (-f / 2, tf)],
                [((0.0, None), (0.0, top), "web"), ((-b / 2, top), (0.0, top), "cap"), ((0.0, top), (b / 2, top), "cap")], [(-f / 2, f / 2)])
    if kind == "Z":                                                    # foot towards -y, cap towards +y; both widths from the outer side of the web
        return ([(w - f, 0.0), (w, 0.0), (w, k), (b - w, k), (b - w, h), (-w, h), (-w, tf), (w - f, tf)],
                [((0.0, None), (0.0, top), "web"), ((0.0, top), (b - w, top), "cap")], [(w - f, 0.0)])
    # hat: b is the width of the cap, c the distance of the feet at the skin, both at the outer sides of the webs
    c = d["c"]
    m = (c - b) / 2 / h                                                # slope of the webs, outwards for downwards
    s = d["tw"] * sqrt(1 + m * m)                                      # thickness of a web measured along y
    out = lambda z: c / 2 - m * z
    right = [(c / 2 + f - m * tf, 0.0), (c / 2 + f - m * tf, tf), (out(tf), tf), (b / 2, h)]
    inner = [(out(0.0) - s, 0.0), (out(k) - s, k)]
    neg = lambda p: (-p[0], p[1])
    P = [*right, *map(neg, right[::-1]), *map(neg, inner), *inner[::-1]]
    e = out(top) - s / 2
    walls = []
    for g in (1, -1):
        walls += [((g * (out(0.0) - s / 2), m * g), (g * e, top), "web"), ((0.0, top), (g * e, top), "cap")]
    return P, walls, [(out(0.0) - s / 2, c / 2 + f - m * tf), (-(c / 2 + f - m * tf), -(out(0.0) - s / 2))]


def stiffened_panel(model, length, width, skin, stiffeners, kind="blade", idealization="solid", runout=None, **dims):
    r"""Flat panel with parallel stiffeners, as a solid, as a shell model or with beams.

    See :doc:`/structural`.

    Parameters
    ----------
    model : Model
        Model that owns the parameters. All dimensions can be numbers or expressions.
    length : float or Expr
        Length along x, the direction of the stiffeners.
    width : float or Expr
        Width along y.
    skin : float or Expr
        Thickness of the skin, which lies between z = -skin and z = 0.
    stiffeners : int or list
        Number of stiffeners at equal distances, half a distance from the sides; or the list of their positions y.
    kind : {"blade", "T", "I", "Z", "hat"}, optional
        Shape of the section, ``"blade"`` by default.
    idealization : {"solid", "shell", "beam"}, optional
        ``"solid"``, the default; ``"shell"``: mid-surfaces; ``"beam"``: mid-surface of the skin with an edge for every stiffener.
    runout : tuple, optional
        ``(a, h0)``: the height grows linearly from ``h0`` at both ends to the full height at the distance ``a``. None, the default, for a constant section.
    **dims
        Dimensions of the section: ``h`` total height above the skin and ``tw`` thickness of the web; except for the blade, ``b`` width and ``tb`` thickness
        of the cap; for I, Z and hat, ``f`` width and ``tf`` thickness of the foot; for the hat, ``c`` distance of the outer sides of the webs at
        the skin, and ``f`` is the width of each foot next to the web.

    Returns
    -------
    dict
        - ``shape``: Shape. Its faces have the tags ``"skin"``, and in a shell model ``"foot"``, ``"web"`` and ``"cap"``; the edges of a beam model have the tag
          ``"stiffener"``;
        - ``positions``: the values of y;
        - ``thickness`` and ``offset``: for a shell or beam model, by tag, the thickness and the z distance of the middle of the material from the
          surface that is meshed. A foot also has the tag ``"skin"``; the first tag in the dict counts, as in :func:`mass_properties`;
        - ``section``: for a beam model, the section of one stiffener as a face normal to x, with the z of the model and y = 0 at its position.

    Raises
    ------
    ValueError
        If an option or a dimension is missing, unknown or not possible, if stiffeners overlap or reach over the sides, or if a beam model with a run-out is asked.

    See Also
    --------
    midsurface : Mid-surfaces of any thin-walled solid.
    section_properties : Properties of ``section``.
    rib_spar_grid

    Notes
    -----
    In the shell model the skin is meshed at z = -skin/2 and the webs start there. A foot is not a face of its own: it is the part of the skin
    below it, with the added thickness and an offset. The webs overlap with half the skin and with the foot. The run-out cuts web and cap by the same oblique
    plane in the solid and in the shell model.

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.structural import stiffened_panel
    >>> m = sc.Model(h=30.0, t=2.0)
    >>> p = stiffened_panel(m, 500, 300, m["t"], 3, h=m["h"], tw=3)
    >>> print(round(p["shape"].volume, 6), p["shape"].measure()["d_measure"].round(6))
    435000.0 [  4500. 150000.]
    >>> q = stiffened_panel(m, 500, 300, m["t"], 3, h=m["h"], tw=3, idealization="shell")
    >>> print(round(q["shape"].area, 6))
    196500.0
    """
    if kind not in _KINDS:
        raise ValueError(f"unknown kind of stiffener {kind!r}; known are {', '.join(_KINDS)}")
    if idealization not in ("solid", "shell", "beam"):
        raise ValueError(f"idealization must be 'solid', 'shell' or 'beam', not {idealization!r}")
    if set(dims) != set(_KINDS[kind]):
        raise ValueError(f"a {kind} stiffener needs the dimensions {', '.join(_KINDS[kind])}, here {', '.join(sorted(dims)) or 'none'}")
    for k, x in dims.items():
        _arguments.positive(x, k)
    v = {k: _val(x) for k, x in dims.items()}
    if v["h"] <= v.get("tb", 0) + v.get("tf", 0):
        raise ValueError(f"the height h = {v['h']:.6g} leaves no web between foot and cap")
    if kind in ("T", "I", "Z") and v["b"] <= v["tw"] or kind in ("I", "Z") and v["f"] <= v["tw"]:
        raise ValueError("the cap and the foot must be wider than the web")
    if kind == "hat" and min(v["b"], v["c"]) <= 2 * v["tw"] * _math.hypot(1, (v["c"] - v["b"]) / 2 / v["h"]):
        raise ValueError("the webs of the hat overlap")
    if not hasattr(stiffeners, "__len__") or getattr(stiffeners, "ndim", 1) == 0:
        stiffeners = int(stiffeners)
        if stiffeners < 1:
            raise ValueError("at least one stiffener is needed")
        Y = [width * ((2 * i + 1) / (2 * stiffeners)) for i in range(stiffeners)]
    else:
        Y = list(stiffeners)
    P, walls, feet = _profile(kind, dims)
    lo, hi = min(_val(p[0]) for p in P), max(_val(p[0]) for p in P)
    at = sorted(range(len(Y)), key=lambda i: _val(Y[i]))
    for i, j in zip([None, *at], [*at, None]):
        a = 0.0 if i is None else _val(Y[i]) + hi
        b = _val(width) if j is None else _val(Y[j]) + lo
        if not b - a > 1e-9 * _val(width):
            raise ValueError(f"the stiffener at y = {_val(Y[at[0] if i is None else i]):.6g} reaches over the side of the panel" if i is None or j is None else
                             f"the stiffeners at y = {_val(Y[i]):.6g} and {_val(Y[j]):.6g} overlap")
    out = dict(positions=[_val(y) for y in Y])
    if runout is not None:
        a, h0 = runout
        if idealization == "beam":
            raise ValueError("a beam model with a run-out has no constant section; use 'shell' or 'solid'")
        if not (0 < _val(a) < _val(length) / 2 and v.get("tf", 0) < _val(h0) < v["h"]):
            raise ValueError(f"the run-out (a, h0) = ({_val(a):.6g}, {_val(h0):.6g}) needs 0 < a < length / 2 and a height between foot and h")
        g, H = (dims["h"] - h0) / a, 2 * dims["h"]                     # what is above two oblique planes, wider than the stiffener
        wide = max(abs(lo), abs(hi)) * 1.5
        tools = [[(-a, h0 - g * a), (a * 1.5, h0 + 1.5 * g * a), (a * 1.5, h0 + 1.5 * g * a + H), (-a, h0 + 1.5 * g * a + H)]]
        tools.append([(length - x, z) for x, z in tools[0]])

        def trimmed(s, y):
            for q in tools:
                s = s - model.polygon([(x, y - wide, z) for x, z in q]).extrude((0, 2 * wide, 0))
            return s
    if idealization == "solid":
        parts = [model.box(length, width, skin, origin=(0, 0, -skin))]
        for y in Y:
            s = model.polygon([(0.0, y + p, z) for p, z in P]).extrude((length, 0, 0))
            parts.append(s if runout is None else trimmed(s, y))
        out["shape"] = model.fuse(parts)
        return out
    z0 = -skin / 2
    plate = model.rect(length, width, origin=(0, 0, z0), xdir=(1, 0, 0)).tag("skin")
    out["thickness"], out["offset"] = {"skin": skin}, {"skin": 0.0}
    if idealization == "beam":
        out["shape"] = model.fragment([plate, *[model.line((0, y, z0), (length, y, z0)).tag("stiffener") for y in Y]])
        out["section"] = model.polygon([(0.0, p, z) for p, z in P])
        return out
    parts = [plate]
    for y in Y:
        sheets = []
        for a, b, tag in walls:
            if a[1] is None or tag == "web":                          # down to the middle of the skin, along its own slope
                a = (a[0] + (0.0 if a[1] is None else a[1]) * skin / 2, z0)
            s = model.line((0.0, y + a[0], a[1]), (0.0, y + b[0], b[1])).extrude((length, 0, 0)).tag(tag)
            sheets.append(s if runout is None else trimmed(s, y))
        parts += sheets
        for a, b in feet:                                             # the foot is a part of the skin: imprint its outline
            inner = [w[0][0] + (0.0 if w[0][1] is None else w[0][1]) * skin / 2 for w in walls if w[2] == "web"]
            near = min(inner, key=lambda q: min(abs(_val(q) - _val(a)), abs(_val(q) - _val(b))))
            if kind == "hat":
                a, b = (near, b) if _val(b) > 0 else (a, near)
            parts.append(model.polygon([(0.0, y + a, z0), (length, y + a, z0), (length, y + b, z0), (0.0, y + b, z0)]).tag("foot"))
    out["shape"] = model.fragment(parts)
    for tag, k in (("web", "tw"), ("cap", "tb")):
        if any(w[2] == tag for w in walls):
            out["thickness"][tag], out["offset"][tag] = dims[k], 0.0
    if feet:                                                          # its faces have the tag "skin" too, so it comes first
        for k, x in (("thickness", skin + dims["tf"]), ("offset", dims["tf"] / 2)):
            out[k] = {"foot": x, **out[k]}
    return out


def rib_spar_grid(wing, ribs=(), spars=(), holes=(), skin=None, stringers=()):
    r"""Shell model of a wing box: ribs, spars and stringers cut to the inside of a loft, joined with its skin.

    See :doc:`/structural`.

    Parameters
    ----------
    wing : Shape
        Solid, e.g. a loft of aerofoils.
    ribs : list of tuple, optional
        Planes ``(point, normal)`` of the ribs, numbers or expressions.
    spars : list of tuple, optional
        Planes ``(point, normal)`` of the spars.
    holes : list of tuple, optional
        Lightening holes ``(rib, point, radius)``: a circular hole with the axis normal to the rib with this number, 0 for the first; the axis goes through
        the point.
    skin : callable, optional
        ``rule(face) -> bool`` that selects the faces of the solid for the skin. By default all but the ends of the loft, with the tags ``"start"`` and ``"end"``.
    stringers : list of tuple, optional
        Blade stringers ``(point, normal, height)``: a plane, and the height of the blade on the inner side of every skin face that the plane cuts. Give the
        height as a dictionary ``{tag: height}`` for blades on the faces with these tags only, or as a solid: the blades are then the section of the
        wing outside of this solid, e.g. a smaller loft for a height that changes along the span.

    Returns
    -------
    Shape
        Conforming faces with the tags ``"skin"``, ``"rib"``, ``"rib:0"``, ``"rib:1"``, ..., ``"spar"``, ``"spar:0"``, ..., ``"stringer"``, ``"stringer:0"``, ...

    Raises
    ------
    ValueError
        If the shape is not a solid, if a plane does not cut it, if no face is left for the skin, or if a hole does not lie inside one bay of its rib.
        If the height of a stringer is not positive, or so large that there is no room for it in the wing.

    See Also
    --------
    structcad.api.Shape.section, stiffened_panel, mesh_sets

    Notes
    -----
    The ribs and spars end at the exact intersection curves with the skin, so the nodes there lie on all surfaces that meet, for all values of the parameters. The faces are
    those of the solid itself: the sheets do not account for half the thickness of the skin.

    The blade of a stringer lies in its plane between the line on the skin and the same line moved inwards by the height, normal to the straight line between its ends.
    Stringers go through the ribs and are joined with them.

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.structural import rib_spar_grid
    >>> m = sc.Model(x=0.7)
    >>> box = m.box(4, 2, 0.5)
    >>> s = rib_spar_grid(box, ribs=[((1, 0, 0), (1, 0, 0)), ((3, 0, 0), (1, 0, 0))], spars=[((0, m["x"], 0), (0, 1, 0))], holes=[(0, (1, 1.4, 0.25), 0.1)])
    >>> print(round(sum(f.area for f in s.faces_with("rib")), 6), round(sum(f.area for f in s.faces_with("spar")), 6))
    1.968584 2.0
    >>> s = rib_spar_grid(box, stringers=[((0, 0.5, 0), (0, 1, 0), {"zmax": 0.1}), ((0, 1.5, 0), (0, 1, 0), 0.05)], skin=lambda f: abs(f.normal[2]) > 0.5)
    >>> [round(sum(f.area for f in s.faces_with(f"stringer:{i}")), 6) for i in (0, 1)]
    [0.4, 0.4]
    """
    if wing.dim != 3:
        raise ValueError(f"rib_spar_grid needs a solid, here the shape has dimension {wing.dim}")
    m, sheets = wing.model, []
    planes = [(_unit(n), p) for p, n in spars]
    for kind, L in (("rib", ribs), ("spar", spars)):
        for i, (p, n) in enumerate(L):
            s = wing.section((p, n))
            for j, c, r in (holes if kind == "rib" else ()):
                if j == i:
                    s = s - _bay_hole(wing, p, _unit(n), c, r, planes, i)
            sheets.append(s.tag(f"{kind}:{i}").tag(kind))
    bad = [j for j, _, _ in holes if not 0 <= j < len(ribs)]
    if bad:
        raise ValueError(f"there is no rib {bad[0]} for a hole")
    rule = skin or (lambda f: not {"start", "end"} & set(f.tags))
    for i, (p, n, h) in enumerate(stringers):
        sheets.append(m._new("_st_blade", wing, tuple(p), tuple(n), h, rule).tag(f"stringer:{i}").tag("stringer"))
    return m.fragment([m._new("_st_faces", wing, rule).tag("skin"), *sheets])


def _bay_hole(wing, p, n, c, r, planes, i):
    """Cylinder for a hole in the rib (p, n), after a check that its rim is inside the wing and does not touch a spar."""
    if not _val(r) > 0:
        raise ValueError(f"the radius of a hole must be positive, here {_val(r):.6g}")
    h = _dot(_vsub(p, c), n)
    c = tuple(a + h * b for a, b in zip(c, n))
    x, y, _ = _frame(n)
    C, X, Y = (_np.array([_val(q) for q in v]) for v in (c, x, y))
    a = _np.linspace(0, 2 * _np.pi, 24, endpoint=False)[:, None]
    rim = C + _val(r) * (_np.cos(a) * X + _np.sin(a) * Y)
    inside = all(wing.contains(tuple(q)) > 0 for q in rim)
    for k, q in planes:
        d = (rim - [_val(v) for v in q]) @ [_val(v) for v in k]
        inside = inside and d.min() * d.max() > 0
    if not inside:
        raise ValueError(f"the hole at ({', '.join(f'{v:.6g}' for v in C)}) with the radius {_val(r):.6g} does not lie inside one bay of rib {i}")
    return wing.model.cylinder(r, r * 2, origin=tuple(q - r * k for q, k in zip(c, n)), axis=n)


def _st_blade_(self, s, p, n, h, rule):
    """Section of a solid by a plane, as far as the height h from the skin faces that the plane cuts, or outside of the solid h."""
    at = f"the stringer at ({', '.join(f'{_val(c):.6g}' for c in p)})"
    cut = Shape(self, self._section_(s, p, n))
    if isinstance(h, Shape):
        r = cut.cut(h)
        if not r.faces:
            raise ValueError(f"nothing is left of {at} outside of the inner solid")
        return r._b
    if isinstance(h, dict):
        height = {f.index: next(v for t, v in h.items() if t in f.tags) for f in s.faces if rule(f) and set(h) & set(f.tags)}
    else:
        height = {f.index: h for f in s.faces if rule(f)}
    size = float(_np.linalg.norm(_np.subtract(*s.bbox)))
    on = {}                                                             # edge of the section on the skin: height
    for e in cut.edges:
        for f, v in height.items():
            if Shape(self, _core.Body.of([f], [], [])).distance(e.midpoint).value < 1e-6 * size:
                on[e] = v
    if not on:
        raise ValueError(f"{at} does not meet the skin" + (f" on a face with the tag {' or '.join(map(repr, h))}" if isinstance(h, dict) else ""))
    if not all(_val(v) > 0 for v in on.values()):
        raise ValueError(f"the height of {at} must be positive")
    blades = []
    for chain in _smooth_chains(on):
        v = on[chain[0]]
        ends = [q for q in {q for e in chain for q in e.vertices} if sum(q in e.vertices for e in chain) == 1]
        if len(ends) != 2:
            raise ValueError(f"{at} runs around the skin without an end; blades need an open line on the skin")
        w = Shape(self, _core.Body.of([], [e.index for e in chain], []))
        a, b = sorted(ends, key=lambda q: q.index)
        u = _unit(_cross(_unit(n), _vsub(b.expr, a.expr)))              # in the plane and normal to the chord of the line on the skin
        mid = _np.array(chain[len(chain) // 2].midpoint)
        inward = next((k for k in (1, -1) if s.contains(tuple(mid + k * 1e-3 * _val(v) * _np.array([_val(c) for c in u]))) > 0), 0)
        d = tuple(inward * v * c for c in u)
        far = [_np.array(e.point_at(x)) + [_val(c) for c in d] for e in chain for x in (0.25, 0.5, 0.75)]
        if not inward or any(s.contains(tuple(x)) <= 0 for x in far):
            raise ValueError(f"there is no room for {at} with the height {_val(v):.6g}: it reaches through the wing")
        o = w.translate(*d)
        sides = [self.line(q.expr, tuple(x + y for x, y in zip(q.expr, d))) for q in (a, b)]
        blades.append(self.face(self.wire(w, o, *sides)).common(cut))
    for i, q in enumerate(blades):
        for r in blades[:i]:
            if q.common(r).faces:
                raise ValueError(f"there is no room for {at}: its blades on two sides of the wing run into each other")
    return (self.collect(blades) if len(blades) > 1 else blades[0])._b


def _smooth_chains(edges):
    """Groups of edges that continue each other within 0.3 rad."""
    chains = []
    for e in edges:
        ends = {v: _np.array(e.tangent_at(x)) * s for v, x, s in zip(e.vertices, (0.0, 1.0), (1, -1))}      # directions into the edge
        near = [c for c in chains if any(v in ends and _dot(t, ends[v]) < -_math.cos(0.3) * _np.linalg.norm(t) * _np.linalg.norm(ends[v]) for v, t in c[1])]
        chains = [c for c in chains if c not in near] + [([e, *(x for c in near for x in c[0])], [*ends.items(), *(x for c in near for x in c[1])])]
    return [c[0] for c in chains]


Model._st_blade_ = _st_blade_


def _st_faces_(self, s, rule):
    keep = [f.index for f in s.faces if rule(f)]
    if not keep:
        raise ValueError("no face of the solid is left for the skin")
    return _core.Body.of(keep, [], [])


Model._st_faces_ = _st_faces_


# ---------------------------------------------------------------------------------------------------- attributes of meshes
def _shape_functions(name, xi):
    """Shape functions (n_points, n_nodes) and their derivatives (n_points, n_nodes, dim)."""
    from .elements import _dN, _N
    return _N(name, xi), _dN(name, xi)


def _entities(mesh, on):
    """Faces or edges named by an entity, a tag, or a list of these."""
    if isinstance(on, (Face, Edge)):
        return [on]
    if isinstance(on, str):
        r = mesh.shape.faces_with(on) or mesh.shape.edges_with(on)
        if not r:
            raise KeyError(f"no face or edge has the tag {on!r}")
        return r
    if not isinstance(on, (list, tuple, set)):
        raise TypeError(f"on: a face, an edge, a tag or a list of them is needed, not {type(on).__name__}")
    r = list(dict.fromkeys(e for q in on for e in _entities(mesh, q)))
    if len({type(e) for e in r}) > 1:
        raise ValueError("faces and edges cannot be loaded in one call: their loads have different units")
    return r


def nodal_loads(mesh, on=None, pressure=None, force=None, lumped=False, derivatives=False):
    r"""Forces at the nodes from a pressure, or from a force per volume, area or length.

    See :doc:`/structural`.

    Parameters
    ----------
    mesh : FEMesh
        Mesh with elements of any type.
    on : Face, Edge, str or list, optional
        Loaded faces or edges, or tags of them. None, the default, loads all elements of the highest dimension: a force per volume in solids, per
        area on sheets, per length on wires.
    pressure : float or callable, optional
        Pressure on faces. It acts against the outward normal of a solid, and against the normal of the element, given by the order of its nodes, on a free sheet.
    force : tuple or callable, optional
        Force per unit of the loaded domain, three numbers.
    lumped : bool, optional
        If True, the resultant of every element is distributed in proportion to the integrals of the squared shape functions, so all nodes get a part with
        the same sign. False, the default, gives consistent (work equivalent) loads.
    derivatives : bool, optional
        If True, the derivatives with respect to the parameters are returned as well.

    Returns
    -------
    F : numpy.ndarray
        Forces, shape (n_nodes, 3).
    dF : numpy.ndarray
        Derivatives, shape (n_nodes, 3, n_params), if asked for.

    Raises
    ------
    KeyError
        If no face or edge has the tag.
    ValueError
        If not exactly one of pressure and force is given, if faces and edges are mixed, if a pressure is given on edges or volumes, or if a face lies between two solids and
        has no outward side.

    See Also
    --------
    mesh_sets, structcad.mesh.FEMesh.vjp

    Notes
    -----
    A callable gets points as an array (n, 3) and returns n values of the pressure or an array (n, 3) of forces. For the derivatives it is called with complex
    numbers, so it must consist of analytic functions, without absolute values or comparisons.

    The consistent loads are :math:`F_a = \int N_a f \, d\Omega`, integrated with the rules of :func:`structcad.elements.measure`. As the shape functions add up to one and
    reproduce the coordinates, the resultant force and moment are those of the load on the meshed geometry. Lumped loads keep the resultant force; the moment is kept only
    if the load is uniform over the element and the element is symmetric. For quadratic elements consistent loads of a uniform pressure are
    zero or negative at corners, which contact and explicit analyses do not accept; that is the use of the lumped ones.

    The derivatives are those of the load on the moving mesh, :math:`F(X(p))`, computed with an imaginary step, exact to rounding.

    Examples
    --------
    Water pressure on a submerged body gives the buoyancy, the volume times the specific weight:

    >>> import structcad as sc
    >>> from structcad.structural import nodal_loads
    >>> m = sc.Model(h=1.0)
    >>> s = m.box(1, 2, m["h"], origin=(0, 0, -3))
    >>> F, dF = nodal_loads(s.mesh(0.5), on=s.faces, pressure=lambda x: -x[:, 2], derivatives=True)
    >>> print((F.sum(0) + 0.0).round(9)[2], dF.sum(0)[2].round(9))
    2.0 [2.]
    """
    if (pressure is None) == (force is None):
        raise ValueError("give either a pressure or a force")
    groups = []                                                       # (type, connectivity, side)
    if on is None:
        groups = [(k, c, 1.0) for k, c in mesh.cells.items()]
    else:
        side = {}
        for i in range(mesh.shape._b.n_solids):
            for f, s in (u for sh in mesh.shape._b.shells(i) for u in sh):
                side.setdefault(f, []).append(s)
        for e in _entities(mesh, on):
            s = side.get(e.index, [1]) if isinstance(e, Face) else [1]
            if pressure is not None and len(s) > 1:
                raise ValueError(f"face {e.index} lies between two solids: a pressure has no direction there; give a force")
            groups += [(k, c, float(s[0])) for k, c in mesh.cells_of(e).items()]
    if pressure is not None and any(k[:3] not in ("tri", "qua") for k, _, _ in groups):
        raise ValueError("a pressure acts on faces; give a force for edges and volumes")
    from .elements import _rule
    rules = {}
    for k in {g[0] for g in groups}:
        xi, w = _rule(k.rstrip("0123456789"))
        N, dN = _shape_functions(k, xi)
        rules[k] = w, N, dN

    load, dload = pressure if force is None else force, None                                            # a constant load may consist of expressions
    if not callable(load) and not isinstance(load, _np.ndarray):
        load, dload = _grad(mesh.shape.model, [load] if force is None else list(load))
        load, dload = (load[0], dload[0]) if force is None else (load, dload)

    def assemble(X, load):
        F = _np.zeros(X.shape, X.dtype)
        for k, c, side in groups:
            w, N, dN = rules[k]
            x = X[c]
            J = _np.einsum("gnk,eni->egik", dN, x)
            d = J.shape[3]
            n = _np.cross(J[..., 0], J[..., 1]) if d == 2 else None
            if d == 3:
                dV = (J[..., 0] * _np.cross(J[..., 1], J[..., 2])).sum(-1)
            else:
                v = n if d == 2 else J[..., 0]
                dV = _np.sqrt((v * v).sum(-1))
            P = _np.einsum("gn,eni->egi", N, x)
            q = P.reshape(-1, 3)
            if pressure is None:
                f = _np.broadcast_to(_np.asarray(load(q) if callable(load) else load), q.shape).reshape(P.shape) * dV[..., None]
            else:
                f = -side * _np.broadcast_to(_np.asarray(load(q) if callable(load) else load), q.shape[:1]).reshape(P.shape[:2])[..., None] * n
            if lumped:
                g = _np.einsum("gn,g,eg->en", N * N, w, dV)
                fe = _np.einsum("en,ei->eni", g / g.sum(1, keepdims=True), _np.einsum("g,egi->ei", w, f))
            else:
                fe = _np.einsum("gn,egi->eni", N * w[:, None], f)
            _np.add.at(F, c, fe)
        return F
    F = assemble(mesh.nodes, load)
    if not derivatives:
        return F
    dX = mesh.jacobian()
    dF = [assemble(mesh.nodes + 1j * _H * dX[..., k], load if dload is None else load + 1j * _H * dload[..., k]).imag / _H for k in range(dX.shape[2])]
    return F, (_np.stack(dF, -1) if dF else _np.zeros(F.shape + (0,)))


def material_directions(mesh, along, angle=0.0, on=None):
    r"""Material axes of the shell elements, at their centres.

    See :doc:`/structural`.

    Parameters
    ----------
    mesh : FEMesh
        Mesh with elements on faces.
    along : tuple, Edge, list of Edge or {"u", "v"}
        Reference direction: a vector that is projected onto the element; edges, whose tangent at the nearest point is projected; or a parameter
        direction of the surface of the face, e.g. ``"u"`` around and ``"v"`` along the axis of a cylinder.
    angle : float, optional
        Angle in radians by which axis 1 is turned from the reference direction about the normal of the element. 0 by default.
    on : Face, str or list, optional
        Faces, or tags of them, that need directions, for example the skin of a wing without its ribs, to which the span is normal. The elements of the others get NaN.
        By default all faces.

    Returns
    -------
    dict
        ``{type: axes}`` for the types of ``mesh.surface_cells``, in the order of the elements. ``axes`` has the shape (n_elements, 3, 3); the rows are the
        unit vectors of axis 1, axis 2 and the normal, a right-handed system.

    Raises
    ------
    ValueError
        If the reference direction is normal to an element, is zero, or is not known, or if `on` names no face.
    KeyError
        If no face has the tag `on`.

    See Also
    --------
    nodal_loads

    Notes
    -----
    The normal belongs to the centre of the element and to the order of its nodes. With a vector :math:`v`, axis 1 is
    :math:`v - (v \cdot n) n`, normalised, and then turned by the angle; axis 2 is :math:`n \times e_1`. The vector is what
    shell elements expect that take the material direction as a vector to be projected.

    The nearest point of an edge is searched among 200 points on every edge and then refined on the chord between them. The direction can jump
    where two points of the edges are equally near.

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.structural import material_directions
    >>> mesh = sc.Model().rect(2, 1).mesh(0.5, element="quad")
    >>> e = material_directions(mesh, (1, 0, 5), angle=sc.rad(90))["quad4"]
    >>> print((e[0] + 0.0).round(9))
    [[ 0.  1.  0.]
     [-1.  0.  0.]
     [ 0.  0.  1.]]
    """
    M = mesh.model._m
    curve = None
    if isinstance(along, Edge) or (isinstance(along, (list, tuple)) and along and all(isinstance(e, Edge) for e in along)):
        t = _np.linspace(0, 1, 201)
        curve = [(e, _core.edge_points(M, e.index, list(t))) for e in ([along] if isinstance(along, Edge) else along)]
        A = _np.vstack([p[:-1] for _, p in curve])
        D = _np.vstack([_np.diff(p, axis=0) for _, p in curve])
        own = [(e, k) for e, _ in curve for k in range(200)]
        with _needed_by("a direction along edges"):
            from scipy.spatial import cKDTree
        tree = cKDTree(A + D / 2)
    elif isinstance(along, str):
        if along not in ("u", "v"):
            raise ValueError(f"the direction must be a vector, edges, 'u' or 'v', not {along!r}")
    else:
        _arguments.point(along, "along", "a direction")
        _arguments.no_expressions(along, "along")
        along = _np.array([_val(c) for c in along])
        if along.shape != (3,) or not _np.linalg.norm(along) > 0:
            raise ValueError("the reference direction must be a vector that is not zero")
    wanted = None if on is None else {f.index for f in _entities(mesh, on) if isinstance(f, Face)}
    if wanted is not None and not wanted & (set(mesh._t) | set(mesh._q)):
        raise ValueError(f"on: {on!r} names no face of the mesh")
    out = {}
    for cells in (mesh._t, mesh._q):
        for f, c in cells.items():
            name = mesh._name(2, c)
            centre = _np.array([[1 / 3, 1 / 3]]) if name[0] == "t" else _np.zeros((1, 2))
            N, dN = _shape_functions(name, centre)
            if wanted is not None and f not in wanted:
                out.setdefault(name, []).append(_np.full((len(c), 3, 3), _np.nan))
                continue
            X = mesh.nodes[c]
            x = _np.einsum("n,eni->ei", N[0], X)
            J = _np.einsum("nk,eni->eik", dN[0], X)
            n = _np.cross(J[..., 0], J[..., 1])
            n /= _np.linalg.norm(n, axis=1)[:, None]
            if curve is not None:
                k = tree.query(x, min(4, len(A)))[1]
                s = _np.clip(((x[:, None] - A[k]) * D[k]).sum(-1) / (D[k]**2).sum(-1), 0, 1)
                j = _np.linalg.norm(A[k] + s[..., None] * D[k] - x[:, None], axis=-1).argmin(1)
                r = _np.arange(len(x))
                v = _np.array([own[a][0].tangent_at((own[a][1] + b) / 200) for a, b in zip(k[r, j], s[r, j])])
            elif isinstance(along, str):
                q = _core.chart_directions(M, f, x)
                v = q[:, 0] if along == "u" else _np.cross(q[:, 1], q[:, 0])
            else:
                v = _np.broadcast_to(along, x.shape)
            size = _np.linalg.norm(v, axis=1)
            e1 = v - (v * n).sum(1)[:, None] * n
            h = _np.linalg.norm(e1, axis=1)
            if (h < 1e-6 * size).any():
                raise ValueError(f"the reference direction is normal to an element of face {f} at ({', '.join(f'{q:.6g}' for q in x[(h / size).argmin()])}); `on` limits the directions to some faces")
            e1 = e1 / h[:, None]
            e1 = _math.cos(angle) * e1 + _math.sin(angle) * _np.cross(n, e1)
            out.setdefault(name, []).append(_np.stack([e1, _np.cross(n, e1), n], 1))
    return {k: _np.concatenate(v) for k, v in out.items()}


def mesh_sets(mesh, sets="given"):
    """Sets of nodes and elements from the tags of faces and edges, and one for every solid.

    See :doc:`/structural`.

    Parameters
    ----------
    mesh : FEMesh
        Mesh.
    sets : {"given", "all"}, optional
        ``"given"``, the default: tags that were given by the user or by an imported file, and the names of the sides of a box. ``"all"``: also the names ``"side"``, ``"start"`` and ``"end"`` where an extrusion,
        a revolution, a sweep or a loft gave them to its faces. Such a set can go through many parts.

    Returns
    -------
    dict
        ``{name: {"dim": 1, 2 or 3, "nodes": indices, "elements": {type: indices}}}``. The indices of elements count within
        ``mesh.line_cells``, ``mesh.surface_cells`` or ``mesh.solid_cells``. Names are the tags, and ``"part:0"``, ``"part:1"``, ... for the solids. A tag used for faces and
        edges stands for the faces, and the edges get the name with ``":edges"`` added.

    See Also
    --------
    structcad.mesh.FEMesh.nodes_of, nodal_loads

    Notes
    -----
    Nodes on the boundary of a set belong to it, so sets of neighbouring faces share nodes. Elements belong to one face, edge or solid only.

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.structural import mesh_sets
    >>> mesh = sc.Model().box(1, 1, 1).mesh(1.0, element="hex")
    >>> s = mesh_sets(mesh)
    >>> print(sorted(s)[:2], s["zmax"]["dim"], len(s["zmax"]["nodes"]) == len(mesh.nodes_of("zmax")))
    ['part:0', 'xmax'] 2 True
    >>> sorted(set(mesh_sets(mesh, sets="all")) - set(s))
    ['end', 'side', 'start']
    """
    from .io import _every_tag, _set_tags
    every = _every_tag(sets)
    if mesh._sets is not None:                                              # a mesh without a shape has its own
        return {n: {**s, "nodes": s["nodes"].copy(), "elements": {k: r.copy() for k, r in s["elements"].items()}} for n, s in mesh._sets.items()}
    out = {}

    def collect(dim, blocks, names):
        start = {}
        for key, c in blocks:
            k = mesh._name(dim, c)
            i = start.get(k, 0)
            start[k] = i + len(c)
            for n in names.get(key, ()):
                s = out.setdefault(n, dict(dim=dim, nodes=[], elements={}))
                if s["dim"] != dim:
                    s = out.setdefault(n + ":edges", dict(dim=dim, nodes=[], elements={}))
                s["nodes"].append(c.ravel())
                s["elements"].setdefault(k, []).append(_np.arange(i, i + len(c)))
    collect(3, [(i, c) for i, v in enumerate(mesh._v) for c in v], {i: [f"part:{i}"] for i in range(len(mesh._v))})
    collect(2, [(f, c) for d in (mesh._t, mesh._q) for f, c in d.items()], {f.index: _set_tags(f, every) for f in mesh.shape.faces})
    collect(1, mesh._e.items(), {e.index: _set_tags(e, every) for e in mesh.shape.edges})
    for s in out.values():
        s["nodes"] = _np.unique(_np.concatenate(s["nodes"]))
        s["elements"] = {k: _np.concatenate(v) for k, v in s["elements"].items()}
    return out


def mass_properties(shape, density=1.0, thickness=None):
    r"""Mass, centre of mass and inertia of every part and of the whole, with their exact derivatives.

    See :doc:`/structural`.

    Parameters
    ----------
    shape : Shape
        Solids, or sheets with a thickness.
    density : float, Expr, list or dict, optional
        Mass per volume, 1 by default: one value; a list with a value for every solid; or, for sheets, ``{tag: value}``.
    thickness : float, Expr or dict, optional
        Thickness of sheets: one value or ``{tag: value}``, as returned by :func:`stiffened_panel`. The first tag of the dict that a face has counts.

    Returns
    -------
    dict
        ``{name: properties}`` with ``"part:0"``, ... for solids or the tags for sheets, and ``"total"``. The properties are ``mass``, ``center`` (3,) and ``inertia`` (3, 3)
        about the centre of mass, and ``d_mass``, ``d_center`` and ``d_inertia`` with one more axis at the end for the parameters.

    Raises
    ------
    ValueError
        If the shape has neither solids nor faces, if a sheet has no thickness, if a face has none of the tags, or if the number of densities is not that of the solids.

    Warns
    -----
    DegenerateTopologyWarning
        If derivatives with respect to some parameters are not valid.

    See Also
    --------
    structcad.api.Shape.measure

    Notes
    -----
    The integrals are those of :meth:`structcad.api.Shape.measure`. With the second moments :math:`S` about the centre the inertia tensor is
    :math:`I = \mathrm{tr}(S) 1 - S`; its products of inertia have the minus sign. The mass of a sheet lies in its surface: terms with the cube of the thickness and offsets are
    neglected.

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.structural import mass_properties
    >>> m = sc.Model(a=2.0)
    >>> s = m.collect([m.box(m["a"], 1, 1), m.box(1, 1, 1, origin=(5, 0, 0))])
    >>> q = mass_properties(s, density=[1.0, 3.0])
    >>> print(round(q["total"]["mass"], 9), q["part:0"]["d_mass"].round(9), q["total"]["center"].round(9))
    5.0 [1.] [3.7 0.5 0.5]
    """
    M = shape.model
    if shape.solids:
        d = list(density) if isinstance(density, (list, tuple)) else [density] * len(shape.solids)
        if len(d) != len(shape.solids):
            raise ValueError(f"{len(d)} densities for {len(shape.solids)} solids")
        parts = [(f"part:{i}", shape._b.solid(i), 3, (r,)) for i, r in enumerate(d)]
    elif shape.faces:
        if thickness is None:
            raise ValueError("sheets need a thickness")
        groups = {}
        for f in shape.faces:
            r = []
            for v, what in ((thickness, "thickness"), (density, "density")):
                k = next((k for k in v if k in f.tags), None) if isinstance(v, dict) else None
                if isinstance(v, dict) and k is None:
                    raise ValueError(f"face {f.index} has none of the tags {', '.join(map(repr, v))} that have a {what}")
                r.append((k, v[k] if isinstance(v, dict) else v))
            name = r[0][0] or r[1][0] or "sheet"
            if name in groups and groups[name][1][1][0] != r[1][0]:
                name = f"{name}/{r[1][0]}"
            groups.setdefault(name, ([], r))[0].append(f.index)
        parts = [(k, _core.Body.of(f, [], []), 2, (r[0][1], r[1][1])) for k, (f, r) in groups.items()]
    else:
        raise ValueError("mass properties need solids or sheets")
    shape._warn_degenerate()
    ix = _np.array([[4, 7, 8], [7, 5, 9], [8, 9, 6]])
    np_ = len(M._m.param_names)
    raw, draw = {}, {}
    near = _np.mean(shape.bbox, axis=0)                                # moments about a point nearby: no digits are lost far from the origin
    for name, body, dim, factors in parts:
        v, d = M._m.props(body, dim, near)
        v, d = _np.array(v), _np.array(d).reshape(10, np_)
        v[1:4] -= near
        d[1:4] = d[1:4] * v[0] + v[1:4, None] * d[0]                   # first moments, which can be added
        v[1:4] *= v[0]
        g, dg = _grad(M, factors)
        for a, b in zip(g, dg):
            if not a > 0:
                raise ValueError(f"the density and thickness of {name} must be positive, here {a:.6g}")
            v, d = v * a, d * a + v[:, None] * b
        raw[name], draw[name] = v, d
    raw["total"], draw["total"] = sum(raw.values()), sum(draw.values())

    def tensor(v):
        c = v[1:4] / v[0]
        S = v[ix] - v[0] * _np.outer(c, c)
        return dict(mass=v[0], center=c + near, inertia=_np.trace(S) * _np.eye(3) - S)
    return {k: _forward(tensor, [raw[k]], [draw[k]]) for k in raw}


from . import arguments as _arguments  # noqa: E402

_arguments.guard(globals(), _arguments.STRUCTURAL)
