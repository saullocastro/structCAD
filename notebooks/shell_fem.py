"""Shells of four nodes, vectorised over the elements, and exact derivatives with respect to thicknesses and positions of the nodes.

Every node has three displacements and three rotations. The element is flat, in the plane through its centre: plane stress with the shear strain of the
centre, bending of Reissner-Mindlin with the assumed shear strains of Bathe and Dvorkin (MITC4), and a weak spring for the rotation about the normal.
All formulas accept complex coordinates, so an imaginary step gives derivatives that are exact to rounding.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import ArpackNoConvergence, LinearOperator, eigsh, splu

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

    def products(self, U, V, along, g):
        """For J = -V K U at constant U, with one row for each field in V: dJ/dt of the elements, and dJ/dp for nodes that move with
        along[k] = dX/dp_k. g: dJ/dstress for each V, for the direct influence of the stresses. The last result has the derivatives of the areas."""
        V = np.asarray(V).reshape(-1, *U.shape)
        u, v = U.ravel()[self.dof], np.stack([q.ravel()[self.dof] for q in V])
        eu, ev = (self.B.reshape(len(u), 36, 24) @ u[..., None])[..., 0].reshape(-1, 4, 9), np.stack([(self.B.reshape(len(u), 36, 24) @ q[..., None])[..., 0].reshape(-1, 4, 9) for q in v])
        dt = -np.einsum('veqk,eqk->ve', ev, (eu @ self.D0 + 3*self.t[:, None, None]**2*(eu @ self.D3))*self.w[..., None])
        S = self.t[:, None, None]*self.D0 + self.t[:, None, None]**3*self.D3
        su, sv = eu @ S, ev @ S                                           # both with the size of a force
        dp, d_area = np.zeros((len(V), len(along))), []
        for k, d in enumerate(along):
            B, w = strains(self.X[self.c] + 1e-30j*d[self.c])
            dB, dw = B.imag/1e-30, w.imag/1e-30
            d_area.append(dw.sum(1))
            du = (dB.reshape(len(u), 36, 24) @ u[..., None])[..., 0].reshape(-1, 4, 9)
            for i, q in enumerate(v):
                dv = (dB.reshape(len(u), 36, 24) @ q[..., None])[..., 0].reshape(-1, 4, 9)
                dp[i, k] = -(((ev[i]*su).sum(2)*dw).sum() + ((dv*su + sv[i]*du).sum(2)*self.w).sum())
                dp[i, k] += (g[i]*(du[:, :, :3].mean(1) @ self.Dm)).sum()
        return dt, dp, np.array(d_area)

    def buckling(self, U, k=1):
        """Load factors and modes of linear buckling under the membrane forces of U: (K + factor KG) mode = 0, the k smallest positive factors.

        KG has the products of the slopes of all three displacements, so plates and also stiffeners that bend in their own plane can buckle."""
        s = self.membrane(U)
        x = self.X[self.c]
        y = np.einsum('eij,eaj->eai', frames(x), x - x.mean(1)[:, None])[:, :, :2]
        A = 0
        for q, (r, z) in enumerate(GAUSS):
            dN = _shape(r, z)[1]
            d = np.einsum('eik,ka->eia', np.linalg.inv(np.einsum('ka,eai->eki', dN, y)), dN)
            H = np.stack([s[:, [0]]*d[:, 0] + s[:, [2]]*d[:, 1], s[:, [2]]*d[:, 0] + s[:, [1]]*d[:, 1]], 1)
            A = A + np.einsum('e,eia,eib->eab', self.w[:, q]*self.t, d, H)
        rows, cols, vals = [], [], []
        for i in range(3):
            rows.append(np.repeat(6*self.c + i, 4, 1).ravel()), cols.append(np.tile(6*self.c + i, 4).ravel()), vals.append(A.ravel())
        KG = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), self.K.shape).tocsc()[self.free][:, self.free]
        K = self.K[self.free][:, self.free]
        # A shift just below the wanted factors makes the search fast. In this mode of eigsh 'LA' gives the first factors above the shift; 'SA' gives one between 0 and the shift if there is any: then the shift is too high.
        shift = 0.5
        while True:
            search = dict(M=-KG, sigma=shift, mode='buckling', OPinv=LinearOperator(K.shape, splu((K + shift*KG).tocsc()).solve))
            below = eigsh(K, 1, which='SA', tol=1e-3, return_eigenvectors=False, **search)[0]
            if not 0 < below < shift:
                break
            shift = below/2
        try:
            factors, V = eigsh(K, k, which='LA', tol=1e-8, maxiter=200, **search)
        except ArpackNoConvergence:
            factors = np.array([-1.0])
        if not (0 < factors.min() and factors.max() < 1e9):
            raise ValueError('no %d positive load factors found: does anything carry compression?' % k)
        order = np.argsort(factors)
        modes = np.zeros((k, self.K.shape[0]))
        modes[:, self.free] = V.T[order]
        return factors[order], modes.reshape(k, -1, 6)
