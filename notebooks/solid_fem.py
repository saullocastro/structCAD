"""Linear elasticity with quadratic tetrahedra, and exact derivatives with respect to the positions of the nodes.

The solver of the showcase notebooks: short enough to be read, and independent of structCAD, which only gives the mesh and turns the
derivatives dJ/dX of this file into derivatives dJ/dp of the design parameters by ``mesh.vjp(dJ/dX)``.

For a functional that depends on the displacements by their gradient, a motion of the nodes changes the gradients of the shape functions and the
volume of the integration points:

    d(N_a,j) = -N_a,k N_b,j dX_bk        d(w) = w N_b,k dX_bk

All derivatives below follow from these two lines. They are those of the discrete equations, so they agree with finite differences to rounding.
"""
from copy import copy
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.sparse import bsr_matrix
from scipy.sparse.linalg import LinearOperator, cg

MID = [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)]        # corners next to each mid-side node


def _rule():
    """Shape functions (4, 10) and their derivatives (4, 10, 3) at the four integration points."""
    a, b = (5 - 5**0.5)/20, (5 + 3*5**0.5)/20
    L = np.full((4, 4), a) + (b - a)*np.eye(4)
    dL = np.vstack([-np.ones(3), np.eye(3)])
    N = np.array([[l[i]*(2*l[i] - 1) for i in range(4)] + [4*l[i]*l[j] for i, j in MID] for l in L])
    dN = np.array([[(4*l[i] - 1)*dL[i] for i in range(4)] + [4*(l[i]*dL[j] + l[j]*dL[i]) for i, j in MID] for l in L])
    return N, dN


class Factors:
    """Approximate inverse of a stiffness matrix by nested dissection, in single precision: conjugate gradients need two or three steps with it.

    The elements are divided at a plane again and again. Two parts have only the nodes between them in common, so each can be eliminated by itself, down
    to the nodes that it shares with the rest; what is left of both is added, and the common nodes follow. All work is done on small dense matrices.

    X : corners decide where the elements are divided; cells : elements; k : matrices of the elements (n, 10, 10, 3, 3); fixed : supports.
    """

    def __init__(self, X, cells, k, fixed, leaf=60):
        self.centre, self.cells, self.k, self.fixed = X[cells[:, :4]].mean(1), cells, k, fixed.ravel()
        self.steps, self.leaf, self.done, self.place = [], leaf, np.zeros(len(X), bool), np.zeros(X.size, int)
        self._eliminate(np.arange(len(cells)))
        self.order, n = np.concatenate([i for i, *_ in self.steps]), 0
        self.place[self.order] = np.arange(len(self.order))        # numbers in the order of elimination
        for k, (i, r, *matrices) in enumerate(self.steps):
            self.steps[k] = slice(n, n + len(i)), self.place[r], *matrices
            n += len(i)
        del self.centre, self.cells, self.k, self.fixed, self.done, self.place

    def _eliminate(self, e):
        """Eliminates all nodes of the elements e that no other element has: returns the other degrees of freedom and their matrix."""
        nodes = np.unique(self.cells[e])
        rest = nodes[self.done[nodes]]                             # they belong to a cut further up
        if len(e) > self.leaf:
            halves, own = self._halves(e)
            own = own[~self.done[own]]
            self.done[own] = True
            parts = [self._eliminate(h) for h in halves]
        else:
            own = nodes[~self.done[nodes]]
            d = (3*self.cells[e][:, :, None] + np.arange(3)).reshape(len(e), 30)
            parts = None
        i, r = ((3*q[:, None] + np.arange(3)).ravel() for q in (own, rest))
        i, r = i[~self.fixed[i]], r[~self.fixed[r]]
        n, m = len(i), len(i) + len(r)
        self.place[i], self.place[r] = np.arange(n), np.arange(n, m)
        if parts is None:
            free, d = ~self.fixed[d], self.place[d]
            on = free[:, :, None] & free[:, None, :]
            k = self.k[e].transpose(0, 1, 3, 2, 4).reshape(on.shape)
            A = np.bincount((d[:, :, None]*m + d[:, None, :])[on], k[on], m*m).reshape(m, m).astype(np.float32)
        else:
            A = np.zeros((m, m), np.float32)
            for q, B in parts:
                A[np.ix_(self.place[q], self.place[q])] += B
        if not n:
            return r, A
        inverse = cho_solve(cho_factor(A[:n, :n]), np.eye(n, dtype=np.float32))
        G = A[n:, :n] @ inverse
        self.steps.append((i, r, inverse, G))
        return r, A[n:, n:] - G @ A[:n, n:]

    def _halves(self, e):
        """Two parts of the elements e, beside the plane across the longest side that cuts the fewest nodes with 30 to 70 % of them on each side; and these nodes."""
        x, n = self.centre[e], len(e)
        order = e[np.argsort(x[:, np.argmax(np.ptp(x, axis=0))], kind='stable')]
        nodes, first = np.unique(self.cells[order], return_index=True)
        last = n - 1 - np.unique(self.cells[order[::-1]], return_index=True)[1]//10
        first = first//10                                          # a cut before element k goes through the nodes with first < k <= last
        cut = np.cumsum(np.bincount(first + 1, minlength=n + 1)[:n] - np.bincount(last + 1, minlength=n + 1)[:n])
        k = 3*n//10 + np.argmin(cut[3*n//10:7*n//10 + 1])
        return (order[:k], order[k:]), nodes[(first < k) & (k <= last)]

    def solve(self, f):
        g = f[self.order].astype(np.float32)
        v, u = np.zeros_like(g), np.zeros(len(f))
        for i, r, _, G in self.steps:
            g[r] -= G @ g[i]
        for i, r, inverse, G in reversed(self.steps):
            v[i] = inverse @ g[i] - v[r] @ G
        u[self.order] = v
        return u


class Solid:
    """Solid of quadratic tetrahedra at the nodes X, clamped where `fixed` (n_nodes, 3) is True.

    near : Solid with the same elements and supports at a neighbouring design. Its factors then serve for conjugate gradients, which
        need a few steps instead of a new factorisation.
    """

    def __init__(self, X, cells, E, nu, fixed, near=None):
        self.X, self.c, self.fixed = X, cells, np.asarray(fixed, bool)
        self.la, self.mu = E*nu/(1 + nu)/(1 - 2*nu), E/2/(1 + nu)
        self.N, dN = _rule()
        J = np.einsum('qak,eai->eqik', dN, X[cells], optimize=True)
        self.G = np.einsum('qak,eqki->eqai', dN, np.linalg.inv(J), optimize=True)       # dN_a/dx_i
        self.w = np.linalg.det(J)/24
        if self.w.min() <= 0:
            raise ValueError('the nodes were moved so far that elements are turned over: make a new mesh of the rebuilt part')
        n = len(cells)
        g = self.G.reshape(n, 4, 30)
        T = np.einsum('eqm,eqn->emn', g*self.w[..., None], g, optimize=True).reshape(n, 10, 3, 10, 3).transpose(0, 1, 3, 2, 4).copy()
        self.k = self.la*T + self.mu*T.swapaxes(3, 4)
        self.k += self.mu*(T[..., 0, 0] + T[..., 1, 1] + T[..., 2, 2])[..., None, None]*np.eye(3)
        self.near = near.near or near if near else None
        if near:
            self.pattern = near.pattern
        else:                                                     # pairs of nodes with a common element, row by row, and the place of each block in this list
            pairs, place = np.unique(cells[:, :, None].astype(np.int64)*len(X) + cells[:, None, :], return_inverse=True)
            self.pattern = pairs % len(X), np.searchsorted(pairs, np.arange(len(X) + 1)*len(X)), place.ravel()
        column, start, place = self.pattern
        blocks = np.stack([np.bincount(place, k, len(column)) for k in self.k.reshape(-1, 9).T], 1).reshape(-1, 3, 3)
        self.K = bsr_matrix((blocks, column, start), (X.size, X.size))
        self._inverse = None

    def supported(self, fixed, near=None):
        """The same solid with other supports."""
        S = copy(self)
        S.fixed, S.near, S._inverse = np.asarray(fixed, bool), near.near or near if near else None, None
        return S

    def solve(self, F):
        """Displacements (n_nodes, 3) under the nodal forces F, by conjugate gradients; the factors are kept for further loads."""
        free = ~self.fixed.ravel()
        f = np.asarray(F, float).ravel()*free
        K = LinearOperator(self.K.shape, lambda u: (self.K @ u.ravel())*free, dtype=float)
        for S in (self.near, self):
            if S:
                back = S._factors().solve
                u, info = cg(K, f, x0=back(f), rtol=1e-10, atol=0, maxiter=60, M=LinearOperator(K.shape, lambda r: back(r.ravel()), dtype=float))
                if info == 0:
                    return u.reshape(-1, 3)
        raise ValueError('no equilibrium was found: is the solid held?')

    def _factors(self):
        if self._inverse is None:
            self._inverse = Factors(self.X, self.c, self.k, self.fixed)
        return self._inverse

    # ------------------------------------------------------------------ fields
    def gradient(self, U):
        """du_i/dx_j at the integration points, (n, 4, 3, 3)."""
        return np.einsum('eai,eqaj->eqij', U[self.c], self.G, optimize=True)

    def stress(self, H):
        e = (H + H.transpose(0, 1, 3, 2))/2
        return self.la*np.trace(e, axis1=2, axis2=3)[..., None, None]*np.eye(3) + 2*self.mu*e

    def von_mises(self, U):
        s = self.stress(self.gradient(U))
        d = s - np.trace(s, axis1=2, axis2=3)[..., None, None]/3*np.eye(3)
        return np.sqrt(1.5*(d*d).sum((2, 3)))

    def at_nodes(self, q):
        """Values at the integration points taken to the nodes: linear extrapolation in the element, then the mean of the elements."""
        a, b = (5 - 5**0.5)/20, (5 + 3*5**0.5)/20
        L = np.full((4, 4), a) + (b - a)*np.eye(4)
        corner = q @ np.linalg.inv(L).T
        v = np.concatenate([corner] + [(corner[:, i] + corner[:, j])[:, None]/2 for i, j in MID], 1)
        s, k = np.zeros(len(self.X)), np.zeros(len(self.X))
        np.add.at(s, self.c, v)
        np.add.at(k, self.c, 1)
        return s/np.maximum(k, 1)

    def nodal(self, v):
        """Sum of element vectors (n, 10, 3) at the nodes."""
        out = np.zeros_like(self.X)
        np.add.at(out, self.c, v)
        return out

    # ------------------------------------------------------------------ derivatives with respect to the nodes
    def pull(self, S, H, q):
        """dJ/dX for J = integral of f(H): S = df/dH at the points, q = f."""
        T = q[..., None, None]*np.eye(3) - np.einsum('eqik,eqij->eqkj', H, S, optimize=True)
        return self.nodal(np.einsum('eq,eqkj,eqaj->eak', self.w, T, self.G, optimize=True))

    def stiffness_product(self, U, V):
        """d(V K U)/dX at constant U and V."""
        A, B = self.gradient(U), self.gradient(V)
        s, t = self.stress(A), self.stress(B)
        q = (s*B).sum((2, 3))
        T = q[..., None, None]*np.eye(3) - np.einsum('eqik,eqij->eqkj', B, s, optimize=True) - np.einsum('eqik,eqij->eqkj', A, t, optimize=True)
        return self.nodal(np.einsum('eq,eqkj,eqaj->eak', self.w, T, self.G, optimize=True))

    def volume(self):
        """Volume and its derivative dV/dX."""
        return self.w.sum(), self.nodal(np.einsum('eq,eqak->eak', self.w, self.G))

    def largest_stress(self, U, p=20, use=None):
        """Smooth largest von Mises stress, (sum w s^p / sum w)^(1/p), with dJ/dU and dJ/dX at constant U. `use`: elements that count."""
        J, S, dX = self._smooth_maximum(self.gradient(U), p, use)
        return J, self.nodal(np.einsum('eq,eqij,eqaj->eai', self.w, S, self.G, optimize=True)), dX

    def _smooth_maximum(self, H, p, use):
        """J for the displacement gradients H, dJ/dH per volume and dJ/dX."""
        s = self.stress(H)
        dev = s - np.trace(s, axis1=2, axis2=3)[..., None, None]/3*np.eye(3)
        vm = np.sqrt(1.5*(dev*dev).sum((2, 3))) + 1e-30
        top = vm.max()
        on = np.ones(len(self.c)) if use is None else np.asarray(use, float)
        f = on[:, None]*(vm/top)**p
        V = (self.w*on[:, None]).sum()
        I = (self.w*f).sum()/V
        J = top*I**(1/p)
        S = (p*f/vm**2)[..., None, None]*1.5*2*self.mu*dev                       # df/dH: the stress of the deviator
        k = J/(p*I*V)
        dX = k*(self.pull(S, H, f) - I*self.nodal(np.einsum('eq,eqak->eak', self.w*on[:, None], self.G)))
        return J, k*S, dX

    def any_direction(self, U, V):
        """Von Mises stress at the integration points for the load c*A + s*B of the worst direction (c, s) = (cos, sin), where U and V are the
        displacements under A and B; and that direction. The square of the stress is a quadratic form in (c, s): its largest eigenvalue."""
        a, b = self.stress(self.gradient(U)), self.stress(self.gradient(V))
        a, b = (q - np.trace(q, axis1=2, axis2=3)[..., None, None]/3*np.eye(3) for q in (a, b))
        aa, ab, bb = (1.5*(p*q).sum((2, 3)) for p, q in ((a, a), (a, b), (b, b)))
        angle = np.arctan2(2*ab, aa - bb)/2
        return np.sqrt((aa + bb)/2 + np.hypot((aa - bb)/2, ab)), np.cos(angle), np.sin(angle)

    def largest_any_direction(self, U, V, p=20, use=None):
        """`largest_stress` of the worst direction, with dJ/dU, dJ/dV and dJ/dX. The direction maximises the stress at every point, so that its
        own change adds nothing to the derivatives."""
        _, c, s = self.any_direction(U, V)
        H = c[..., None, None]*self.gradient(U) + s[..., None, None]*self.gradient(V)
        J, S, dX = self._smooth_maximum(H, p, use)
        return J, *(self.nodal(np.einsum('eq,eq,eqij,eqaj->eai', self.w, q, S, self.G, optimize=True)) for q in (c, s)), dX

    def spin(self, k, axis=0):
        """Forces k*r of a rotation about a coordinate axis through the origin (k: density times speed squared)."""
        r = np.einsum('qa,eai->eqi', self.N, self.X[self.c])
        r[..., axis] = 0
        return self.nodal(k*np.einsum('eq,qa,eqi->eai', self.w, self.N, r, optimize=True))

    def spin_product(self, k, V, axis=0):
        """d(V F)/dX at constant V for the forces of `spin`."""
        r, v = (np.einsum('qa,eai->eqi', self.N, Y[self.c]) for Y in (self.X, V))
        r[..., axis] = 0
        v0 = v.copy()
        v0[..., axis] = 0
        a = np.einsum('eq,eq,eqak->eak', self.w, (r*v).sum(2), self.G, optimize=True)
        return k*self.nodal(a + np.einsum('eq,qa,eqk->eak', self.w, self.N, v0, optimize=True))


def pressure(X, tri, p):
    """Nodal forces of a pressure on tri6 faces whose normals point out of the solid. p: number or function of points."""
    F = np.zeros_like(X)
    for w, N, a, b, x in _points(X, tri):
        n = np.cross(a, b)
        q = p(x) if callable(p) else p
        np.add.at(F, tri, -w*np.einsum('e,ei,a->eai', np.broadcast_to(q, len(tri)), n, N))
    return F


def pressure_product(X, tri, p, V):
    """d(V F)/dX at constant V for the forces of a uniform pressure: V F = -p times the integral of V (X,u x X,v)."""
    out = np.zeros_like(X)
    for (w, N, a, b, x), (_, _, _, _, v), D in zip(_points(X, tri), _points(V, tri), _slopes()):
        np.add.at(out, tri, -w*p*(np.einsum('ei,a->eai', np.cross(b, v), D[:, 0]) + np.einsum('ei,a->eai', np.cross(v, a), D[:, 1])))
    return out


def traction(X, tri, t):
    """Nodal forces of a load t(x) per area on tri6 faces: a vector or a function of points (n, 3)."""
    F = np.zeros_like(X)
    for w, N, a, b, x in _points(X, tri):
        dA = np.linalg.norm(np.cross(a, b), axis=1)
        q = np.broadcast_to(t(x) if callable(t) else t, x.shape)
        np.add.at(F, tri, w*np.einsum('e,ei,a->eai', dA, q, N))
    return F


def _rule6():
    """Seven-point rule of degree 5 on triangles: weights, shape functions and their derivatives."""
    s = 15**0.5
    pts = [(1/3, 1/3, 9/80)]
    for a, w in (((6 - s)/21, (155 - s)/2400), ((6 + s)/21, (155 + s)/2400)):
        pts += [(a, a, w), (1 - 2*a, a, w), (a, 1 - 2*a, w)]
    d = np.array([[-1, -1], [1, 0], [0, 1.]])
    for u, v, w in pts:
        l = (1 - u - v, u, v)
        N = np.array([l[i]*(2*l[i] - 1) for i in range(3)] + [4*l[i]*l[j] for i, j in ((0, 1), (1, 2), (2, 0))])
        D = np.array([(4*l[i] - 1)*d[i] for i in range(3)] + [4*(l[i]*d[j] + l[j]*d[i]) for i, j in ((0, 1), (1, 2), (2, 0))])
        yield w, N, D


def _slopes():
    return [D for _, _, D in _rule6()]


def _points(X, tri):
    """Weights, shape functions, tangents and points."""
    Y = X[tri]
    for w, N, D in _rule6():
        yield w, N, np.einsum('a,eai->ei', D[:, 0], Y), np.einsum('a,eai->ei', D[:, 1], Y), np.einsum('a,eai->ei', N, Y)
