"""Shells of four nodes, vectorised over the elements, and exact derivatives with respect to thicknesses and positions of the nodes.

Every node has three displacements and three rotations. The element is flat, in the plane through its centre: plane stress with the shear strain of the
centre, bending of Reissner-Mindlin with the assumed shear strains of Bathe and Dvorkin (MITC4), and a weak spring for the rotation about the normal.
All formulas accept complex coordinates, so an imaginary step gives derivatives that are exact to rounding.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

G1 = 1/3**0.5
GAUSS = [(-G1, -G1), (G1, -G1), (G1, G1), (-G1, G1)]


def _shape(r, s):
    N = np.array([(1 - r)*(1 - s), (1 + r)*(1 - s), (1 + r)*(1 + s), (1 - r)*(1 + s)])/4
    dN = np.array([[-(1 - s), 1 - s, 1 + s, -(1 + s)], [-(1 - r), -(1 + r), 1 + r, 1 - r]])/4
    return N, dN


def frames(x):
    """Axes of the elements as rows, (n, 3, 3): axis 1 along the element, axis 3 normal to it. x: (n, 4, 3)."""
    a, b = x[:, 1] + x[:, 2] - x[:, 0] - x[:, 3], x[:, 2] + x[:, 3] - x[:, 0] - x[:, 1]
    c = np.cross(a, b)
    a, c = a/np.sqrt((a*a).sum(1))[:, None], c/np.sqrt((c*c).sum(1))[:, None]
    return np.stack([a, np.cross(c, a), c], 1)


def strains(x):
    """Matrices B (n, ., 24) for global displacements, at the integration points: membrane, bending, shear and drilling, and the areas."""
    n = len(x)
    R = frames(x)
    y = np.einsum('eij,eaj->eai', R, x - x.mean(1)[:, None])[:, :, :2]
    out, area = [], []

    def slopes(r, s):
        N, dN = _shape(r, s)
        J = np.einsum('ka,eai->eki', dN, y)
        det = J[:, 0, 0]*J[:, 1, 1] - J[:, 0, 1]*J[:, 1, 0]
        inv = np.stack([np.stack([J[:, 1, 1], -J[:, 0, 1]], -1), np.stack([-J[:, 1, 0], J[:, 0, 0]], -1)], 1)/det[:, None, None]
        return N, dN, J, det, inv, np.einsum('eik,ka->eia', inv, dN)

    def tied(r, s, k):
        """Covariant shear strain w,k + J_k . (beta) at a point on the side; beta = (ry, -rx)."""
        N, dN = _shape(r, s)
        J = np.einsum('a,eai->ei', dN[k], y)
        B = np.zeros((n, 24), x.dtype)
        B[:, 2::6] = dN[k]
        B[:, 4::6], B[:, 3::6] = J[:, :1]*N, -J[:, 1:]*N
        return B
    low, high, left, right = tied(0, -1, 0), tied(0, 1, 0), tied(-1, 0, 1), tied(1, 0, 1)
    centre = slopes(0, 0)[-1]
    for r, s in GAUSS:
        N, dN, J, det, inv, d = slopes(r, s)
        B = np.zeros((n, 9, 24), x.dtype)
        B[:, 0, 0::6], B[:, 1, 1::6] = d[:, 0], d[:, 1]
        B[:, 2, 0::6], B[:, 2, 1::6] = centre[:, 1], centre[:, 0]
        B[:, 3, 4::6], B[:, 4, 3::6] = d[:, 0], -d[:, 1]
        B[:, 5, 4::6], B[:, 5, 3::6] = d[:, 1], -d[:, 0]
        c = np.stack([(1 - s)/2*low + (1 + s)/2*high, (1 - r)/2*left + (1 + r)/2*right], 1)
        B[:, 6:8] = np.einsum('eik,ekm->eim', inv, c)
        B[:, 8, 5::6], B[:, 8, 0::6], B[:, 8, 1::6] = N, centre[:, 1]/2, -centre[:, 0]/2
        out.append(B)
        area.append(det)
    B = np.stack(out, 1)
    return np.einsum('eqkai,eij->eqkaj', B.reshape(n, 4, 9, 8, 3), R).reshape(n, 4, 9, 24), np.stack(area, 1)


class Shell:
    """Shells at the nodes X with a thickness for every element; `fixed` (n_nodes, 6) marks supported degrees of freedom."""

    def __init__(self, X, cells, t, E, nu, fixed):
        self.X, self.c, self.t = X, cells, np.asarray(t, float)
        D = E/(1 - nu**2)*np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu)/2]])
        G = E/2/(1 + nu)
        self.D0 = np.zeros((9, 9))                                        # parts proportional to t ...
        self.D0[:3, :3], self.D0[6:8, 6:8], self.D0[8, 8] = D, 5/6*G*np.eye(2), 0.05*G
        self.D3 = np.zeros((9, 9))                                        # ... and to t^3
        self.D3[3:6, 3:6] = D/12
        self.Dm = D
        self.B, self.w = strains(X[cells])
        n = len(cells)
        S = self.t[:, None, None]*self.D0 + self.t[:, None, None]**3*self.D3
        DB = np.einsum('ekl,eqlm->eqkm', S, self.B, optimize=True)*self.w[..., None, None]
        K = np.matmul(self.B.reshape(n, 36, 24).transpose(0, 2, 1), DB.reshape(n, 36, 24))
        self.dof = (6*cells[:, :, None] + np.arange(6)).reshape(n, 24)
        self.K = coo_matrix((K.ravel(), (np.repeat(self.dof, 24, 1).ravel(), np.tile(self.dof, 24).ravel())), (6*len(X),)*2).tocsc()
        self.free = np.flatnonzero(~np.asarray(fixed, bool).ravel())
        self._lu = None

    def solve(self, F):
        """Displacements and rotations (n_nodes, 6)."""
        if self._lu is None:
            k = self.K[self.free][:, self.free]
            self._lu = splu(k, permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
        U = np.zeros(self.K.shape[0])
        U[self.free] = self._lu.solve(np.asarray(F, float).ravel()[self.free])
        return U.reshape(-1, 6)

    def membrane(self, U):
        """Membrane stresses (n, 3) at the centres: along axis 1, along axis 2 and shear, in the axes of `frames`."""
        return np.einsum('kl,elm,em->ek', self.Dm, self.B[:, :, :3].mean(1), U.ravel()[self.dof])

    def membrane_pull(self, g):
        """dJ/dU of a function of these stresses with g = dJ/dstress."""
        out = np.zeros(self.K.shape[0])
        np.add.at(out, self.dof, np.einsum('ek,kl,elm->em', g, self.Dm, self.B[:, :, :3].mean(1)))
        return out.reshape(-1, 6)

    def products(self, U, V, g=None):
        """For J = -V K U (U fixed, V one or several fields): dJ/dt of the elements and dJ/dX of the nodes.

        g: dJ/dstress for each V, if the stresses at fixed U belong to J too."""
        V = np.asarray(V).reshape(-1, *U.shape)
        u, v = U.ravel()[self.dof], np.stack([q.ravel()[self.dof] for q in V])
        eu, ev = np.einsum('eqkm,em->eqk', self.B, u), np.einsum('eqkm,vem->veqk', self.B, v)
        dt = -np.einsum('veqk,kl,eql,eq->ve', ev, self.D0, eu, self.w) - 3*self.t**2*np.einsum('veqk,kl,eql,eq->ve', ev, self.D3, eu, self.w)
        S = self.t[:, None, None]*self.D0 + self.t[:, None, None]**3*self.D3
        su, sv = np.einsum('ekl,eql->eqk', S, eu), np.einsum('ekl,veql->veqk', S, ev)
        e = np.einsum('veqk,eqk->veq', ev, su)
        dX = np.zeros((len(V), *self.X.shape))
        x = self.X[self.c].astype(complex)
        for a in range(4):
            for i in range(3):
                x[:, a, i] += 1e-30j
                B, w = strains(x)
                x[:, a, i] -= 1e-30j
                dB, dw = B.imag/1e-30, w.imag/1e-30
                r = np.einsum('eqk,eqkm->eqm', su*self.w[..., None], dB)
                q = np.einsum('veqk,eqkm->veqm', sv*self.w[..., None], dB)
                d = -np.einsum('veq,eq->ve', e, dw) - np.einsum('vem,em->ve', v, r.sum(1)) - np.einsum('veqm,em->ve', q, u)
                if g is not None:
                    d = d + np.einsum('vek,kl,elm,em->ve', np.asarray(g).reshape(len(V), -1, 3), self.Dm, dB[:, :, :3].mean(1), u)
                for k in range(len(V)):
                    np.add.at(dX[k][:, i], self.c[:, a], d[k])
        return dt, dX

    def areas(self):
        """Areas of the elements and the function that turns dJ/darea into dJ/dX."""
        x = self.X[self.c].astype(complex)

        def pull(g):
            out = np.zeros_like(self.X)
            for a in range(4):
                for i in range(3):
                    x[:, a, i] += 1e-30j
                    p, q = x[:, 2] - x[:, 0], x[:, 3] - x[:, 1]
                    x[:, a, i] -= 1e-30j
                    c = np.cross(p, q)
                    np.add.at(out[:, i], self.c[:, a], g*(np.sqrt((c*c).sum(1))/2).imag/1e-30)
            return out
        return self.w.sum(1), pull
