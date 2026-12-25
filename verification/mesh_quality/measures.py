"""Measures of tetrahedra with 10 nodes, written from the definitions with numpy only; the same for the meshes of all programs."""
import itertools
import numpy as np

EDGES = list(itertools.combinations(range(4), 2))


def arrange(X, T):
    """Mid-side nodes in the order of EDGES: programs number them differently, so the place decides."""
    P, D = X[T], []
    for i, j in EDGES:
        d = np.linalg.norm(P[:, 4:] - .5*(P[:, i] + P[:, j])[:, None], axis=2)/np.linalg.norm(P[:, i] - P[:, j], axis=1)[:, None]
        D.append(4 + np.argmin(np.median(d, axis=0)))
    assert sorted(D) == list(range(4, 10))
    return T[:, [0, 1, 2, 3] + [int(d) for d in D]]


def shape(P):
    """6 sqrt(2) V / l^3 with the root mean square l of the edges: 1 for a regular tetrahedron, 0 for a flat one. Straight sides."""
    V = np.linalg.det(P[:, 1:4] - P[:, :1])/6
    l2 = np.mean([((P[:, i] - P[:, j])**2).sum(1) for i, j in EDGES], axis=0)
    return 6*np.sqrt(2)*V/l2**1.5


def dihedral(P):
    """Smallest and largest angle between two faces, degrees. At edge ij: between the parts of ik and il normal to ij."""
    A = []
    for i, j in EDGES:
        k, l = (q for q in range(4) if q not in (i, j))
        e = P[:, j] - P[:, i]
        e = e/np.linalg.norm(e, axis=1)[:, None]
        a, b = ((v - (v*e).sum(1)[:, None]*e) for v in (P[:, k] - P[:, i], P[:, l] - P[:, i]))
        A.append(np.degrees(np.arctan2(np.linalg.norm(np.cross(a, b), axis=1), (a*b).sum(1))))
    return np.min(A, axis=0), np.max(A, axis=0)


def jacobians(P):
    """Determinants of the mapping at the 10 nodes, the centre and the 4 points of integration, shape (elements, 15)."""
    a, b, I = (5 + 3*5**.5)/20, (5 - 5**.5)/20, np.eye(4)
    L = np.array(list(I) + [(I[i] + I[j])/2 for i, j in EDGES] + [np.full(4, .25)] + [np.where(I[k] > 0, a, b) for k in range(4)])
    G, J = np.array([[-1., -1, -1], [1, 0, 0], [0, 1, 0], [0, 0, 1]]), []
    for l in L:
        g = np.array([(4*l[i] - 1)*G[i] for i in range(4)] + [4*(l[i]*G[j] + l[j]*G[i]) for i, j in EDGES])
        J.append(np.linalg.det(np.einsum("eni,nj->eij", P, g)))
    return np.transpose(J)


def summary(X, T):
    """Worst values of a mesh. A ratio of Jacobians that is not positive anywhere means an inverted element; the ratio is then infinite."""
    P = X[arrange(X, T)]
    if np.median(shape(P)) < 0:
        P = P[:, [0, 2, 1, 3, 5, 4, 6, 7, 9, 8]]          # the other sense of rotation
    J, q, (lo, hi) = jacobians(P), shape(P), dihedral(P)
    bad = J.min(1) <= 0
    with np.errstate(divide="ignore"):
        ratio = np.where(bad, np.inf, J.max(1)/np.maximum(J.min(1), 1e-300))
    return dict(n=len(T), shape=float(q.min()), low=float(lo.min()), high=float(hi.max()), ratio=float(ratio.max()), inverted=int(bad.sum()), shape1=float(np.percentile(q, 1)),
                mean=float(q.mean()), ratio99=float(np.percentile(ratio, 99)), below=int((q < .1).sum()), volume=float((J[:, 11:].sum(1)/24).sum()))
