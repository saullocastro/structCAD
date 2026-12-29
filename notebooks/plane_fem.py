"""Plane stress with quadratic triangles, and exact derivatives with respect to the positions of the nodes.

The solver of the showcase notebook show_design_loop. A motion of the nodes changes the gradients of the shape functions and the areas of the integration points:

    d(N_a,j) = -N_a,k N_b,j dX_bk        d(w) = w N_b,k dX_bk

All derivatives below follow from these two lines. ``mesh.vjp(dJ/dX)`` turns them into derivatives with respect to the design parameters.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu


class Plane:
    """Plate of quadratic triangles at the nodes X (n, 2), clamped at the nodes where `fixed` (n,) is True."""
    points = np.array([[1/6, 1/6], [2/3, 1/6], [1/6, 2/3]])

    def __init__(self, X, cells, thickness, E, nu, fixed):
        self.X, self.c, self.t, self.E, self.nu = X, cells, thickness, E, nu
        dN = np.array([[[4*r + 4*s - 3]*2, [4*r - 1, 0], [0, 4*s - 1], [4 - 8*r - 4*s, -4*r], [4*s, 4*r], [-4*s, 4 - 4*r - 8*s]] for r, s in self.points])
        J = np.einsum('qak,eai->eqik', dN, X[cells])
        self.G = dN @ np.linalg.inv(J)                # dN_a/dx_i
        self.w = np.linalg.det(J)/6
        T = np.einsum('eq,eqak,eqbl->eakbl', self.w, self.G, self.G, optimize=True)
        k = E/(1 - nu**2)*thickness
        K = k*(nu*T + (1 - nu)/2*T.transpose(0, 1, 4, 3, 2))
        tr = k*(1 - nu)/2*np.einsum('eakbk->eab', T)
        K[:, :, 0, :, 0] += tr
        K[:, :, 1, :, 1] += tr
        d = (2*cells[:, :, None] + np.arange(2)).reshape(-1, 12)
        K = coo_matrix((K.ravel(), (np.repeat(d, 12, 1).ravel(), np.tile(d, 12).ravel())), (X.size, X.size)).tocsc()
        self.free = np.flatnonzero(~np.repeat(fixed, 2))
        self.lu = splu(K[self.free][:, self.free].tocsc(), permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))

    def solve(self, F):
        U = np.zeros(self.X.size)
        U[self.free] = self.lu.solve(F.ravel()[self.free])
        return U.reshape(-1, 2)

    def stress(self, H):
        return self.E/(1 - self.nu**2)*(self.nu*np.trace(H, axis1=2, axis2=3)[..., None, None]*np.eye(2) + (1 - self.nu)/2*(H + H.transpose(0, 1, 3, 2)))

    def slopes(self, U):
        return U[self.c].transpose(0, 2, 1)[:, None] @ self.G

    def nodal(self, T):
        """Sum over the elements of w T_ij N_a,j."""
        out = np.zeros_like(self.X)
        np.add.at(out, self.c, np.einsum('eq,eqij,eqaj->eai', self.w, T, self.G, optimize=True))
        return out

    def largest(self, F, use, p=24, A0=10.0):
        """Smooth largest von Mises stress and its derivative dJ/dX, by one more solution with the same factors."""
        U = self.solve(F)
        H = self.slopes(U)
        s = self.stress(H)
        tr = np.trace(s, axis1=2, axis2=3)
        self.vm = v = np.sqrt(1.5*(s*s).sum((2, 3)) - 0.5*tr**2)
        f = use[:, None]*(v/v.max())**p
        I = (self.w*f).sum()/A0
        J = v.max()*I**(1/p)
        dS = (J/(I*A0)*f/v**2)[..., None, None]*(1.5*s - 0.5*tr[..., None, None]*np.eye(2))              # dJ/dstress per area
        S = self.stress(dS)                                                                       # dJ/dH per area
        V = self.solve(self.nodal(S))
        B = self.slopes(V)
        b, one = self.stress(B), np.eye(2)
        q = J/(p*I*A0)*f - self.t*(s*B).sum((2, 3))
        T = q[..., None, None]*one - H.transpose(0, 1, 3, 2) @ S + self.t*(B.transpose(0, 1, 3, 2) @ s + H.transpose(0, 1, 3, 2) @ b)
        return J, self.nodal(T)


def pin_load(X, cells, radius, force, angle):
    """Nodal forces of a pin in a hole about the origin: the pressure p0 cos(t - angle) on half of the hole, integrated along the edges of the elements."""
    F = np.zeros_like(X)
    on = np.abs(np.hypot(*X.T) - radius) < 1e-6
    for i, j, k in ((0, 1, 3), (1, 2, 4), (2, 0, 5)):
        side = cells[on[cells[:, i]] & on[cells[:, j]]][:, [i, k, j]]
        for z, w in zip((-0.6**0.5, 0, 0.6**0.5), (5/9, 8/9, 5/9)):
            N, dN = np.array([z*(z - 1)/2, 1 - z*z, z*(z + 1)/2]), np.array([z - 0.5, -2*z, z + 0.5])
            x, length = np.einsum('a,eai->ei', N, X[side]), np.linalg.norm(np.einsum('a,eai->ei', dN, X[side]), axis=1)
            n = x/np.linalg.norm(x, axis=1)[:, None]
            p0 = 2*force/(np.pi*radius)*np.maximum(n @ [np.cos(angle), np.sin(angle)], 0)
            np.add.at(F, side, np.einsum('e,ei,a->eai', w*length*p0, n, N))
    return F
