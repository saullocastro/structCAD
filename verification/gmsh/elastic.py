"""Energy-norm error of linear elasticity for each unknown, on tetrahedral meshes of structCAD and Gmsh of the same size.

    python verification/gmsh/elastic.py sc [size ...]       # in the environment of structCAD, with scipy
    python verification/gmsh/elastic.py gmsh [size ...]     # in the environment of Gmsh, with scipy

Two problems with closed solutions, E = 1 and nu = 0.3:
  sphere  an octant of a hollow sphere, radii 1 and 3, under inner pressure (Lame)
  bend    a bar 4 x 1 x 1 in pure bending
The solutions do not come from any mesh. That the errors fall like h (4 nodes) and h^2 (10 nodes) confirms them and the program.
"""
import os
import sys
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sl

E, NU = 1.0, 0.3
MU, LAM = E / 2 / (1 + NU), E * NU / (1 + NU) / (1 - 2 * NU)
PAIRS = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]


def rule(order):
    """Points and weights on the tetrahedron: 4 points of degree 2, or 15 points of degree 5 (Keast)."""
    if order == 1:
        a, b = 0.5854101966249685, 0.1381966011250105
        return np.where(np.eye(4) == 1, a, b), np.full(4, 0.25)
    P, W = [[0.25] * 4], [0.1817020685825351]
    for a, w in ((1 / 3, 0.0361607142857143), (1 / 11, 0.0698714945161738)):
        P += [[a] * i + [1 - 3 * a] + [a] * (3 - i) for i in range(4)]
        W += [w] * 4
    for i in range(4):
        for j in range(i):
            q = [0.4334498464263357] * 4
            q[i] = q[j] = 0.0665501535736643
            P.append(q)
            W.append(0.0656948493683187)
    return np.array(P), np.array(W)


def shape(L, n):
    """Shape functions, and their derivatives with respect to the four barycentric coordinates."""
    if n == 4:
        return L, np.broadcast_to(np.eye(4), (len(L), 4, 4))
    N = np.hstack([L * (2 * L - 1)] + [4 * L[:, [i]] * L[:, [j]] for i, j in PAIRS])
    D = np.zeros((len(L), 10, 4))
    for i in range(4):
        D[:, i, i] = 4 * L[:, i] - 1
    for k, (i, j) in enumerate(PAIRS):
        D[:, 4 + k, i], D[:, 4 + k, j] = 4 * L[:, j], 4 * L[:, i]
    return N, D


def solve(X, T, u, stress, fixed):
    """Number of unknowns and relative error in the energy norm. The load is the integral of the exact stress over the gradients."""
    n = T.shape[1]
    L, w = rule(1 if n == 4 else 2)
    N, D = shape(L, n)
    J = np.einsum("eni,qnk->eqik", X[T], D[:, :, 1:] - D[:, :, :1])
    G, W = np.einsum("qnk,eqki->eqni", D[:, :, 1:] - D[:, :, :1], np.linalg.inv(J)), np.linalg.det(J) / 6 * w
    dof, I, K = (3 * T[:, :, None] + np.arange(3)).reshape(len(T), -1), np.eye(3), 0
    for q in range(len(w)):
        g = G[:, q]
        a, gg = np.einsum("eai,ebj->eaibj", g, g), np.einsum("eaj,ebj->eab", g, g)
        K = K + W[:, q][:, None, None, None, None] * (LAM * a + MU * a.transpose(0, 1, 4, 3, 2) + MU * gg[:, :, None, :, None] * I[None, None, :, None, :])
    A = sp.csr_matrix((K.ravel(), (np.repeat(dof, 3 * n, 1).ravel(), np.tile(dof, (1, 3 * n)).ravel())), shape=(3 * len(X),) * 2)
    x = np.einsum("qn,eni->eqi", N, X[T])
    S = stress(x.reshape(-1, 3)).reshape(x.shape + (3,))
    b = np.bincount(dof.ravel(), np.einsum("eq,eqij,eqnj->eni", W, S, G).ravel(), 3 * len(X))
    m = fixed(X).ravel()
    U = np.where(m, u(X).ravel(), 0.0)
    r, F = (b - A @ U)[~m], A[~m][:, ~m].tocsr()
    z, bad = sl.cg(F, r, rtol=1e-9, M=sp.diags(1 / F.diagonal()), maxiter=20000)
    assert not bad
    U[~m] = z
    H = np.einsum("eni,eqnj->eqij", U.reshape(-1, 3)[T], G)
    e = (H + H.swapaxes(2, 3)) / 2
    Sh = LAM * np.trace(e, axis1=2, axis2=3)[..., None, None] * I + 2 * MU * e

    def energy(s):
        return np.einsum("eq,eqij,eqij->", W, s, (1 + NU) * s - NU * np.trace(s, axis1=2, axis2=3)[..., None, None] * I)
    return len(r), float(np.sqrt(energy(Sh - S) / energy(S)))


C = 1 / (3**3 - 1)


def sphere_u(X):
    return X * (C * (1 - 2 * NU) / E + C * 27 * (1 + NU) / 2 / E / (np.linalg.norm(X, axis=1)[:, None])**3)


def sphere_s(X):
    r = np.linalg.norm(X, axis=1)
    n = X / r[:, None]
    nn = n[:, :, None] * n[:, None, :]
    return (C * (1 - 27 / r**3))[:, None, None] * nn + (C * (1 + 27 / 2 / r**3))[:, None, None] * (np.eye(3) - nn)


def bend_u(X):
    x, y, z = X[:, 0], X[:, 1] - 0.5, X[:, 2] - 0.5
    return np.column_stack([x * z, -NU * y * z, -(x * x + NU * (z * z - y * y)) / 2]) / E


def bend_s(X):
    S = np.zeros((len(X), 3, 3))
    S[:, 0, 0] = X[:, 2] - 0.5
    return S


def end(X):
    m = np.zeros(X.shape, bool)
    m[np.abs(X[:, 0]) < 1e-9] = True
    return m


PROBLEMS = {"sphere": (sphere_u, sphere_s, lambda X: np.abs(X) < 1e-9), "bend": (bend_u, bend_s, end)}


def dihedral(X, T):
    """Smallest dihedral angle of each tetrahedron, in degrees."""
    v = X[T[:, :4]]
    g = np.linalg.inv(v[:, 1:] - v[:, :1]).transpose(0, 2, 1)
    g = np.concatenate([-g.sum(1, keepdims=True), g], 1)
    g /= np.linalg.norm(g, axis=2)[..., None]
    c = np.stack([-np.einsum("ei,ei->e", g[:, i], g[:, j]) for i in range(4) for j in range(i)], 1)
    return np.degrees(np.arccos(np.clip(c, -1, 1))).min(1)


def mesh_sc(problem, h, order, **kw):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
    import structcad as sc
    m = sc.Model()
    s = (m.sphere(3) - m.sphere(1)) & m.box(4, 4, 4) if problem == "sphere" else m.box(4, 1, 1)
    M = s.mesh(h, angle=None, order=order, **kw)
    return M.nodes, next(iter(M.cells.values()))


def mesh_gmsh(problem, h, order, algorithm=1):
    import gmsh
    if not gmsh.isInitialized():
        gmsh.initialize()
    gmsh.clear()
    o = gmsh.model.occ
    if problem == "sphere":
        shell = o.cut([(3, o.addSphere(0, 0, 0, 3))], [(3, o.addSphere(0, 0, 0, 1))])[0]
        o.intersect(shell, [(3, o.addBox(0, 0, 0, 4, 4, 4))])
    else:
        o.addBox(0, 0, 0, 4, 1, 1)
    o.synchronize()
    for k, v in {"General.Verbosity": 1, "General.NumThreads": 1, "Mesh.MeshSizeMin": h, "Mesh.MeshSizeMax": h, "Mesh.Algorithm3D": algorithm}.items():
        gmsh.option.setNumber(k, v)
    gmsh.model.mesh.generate(3)
    gmsh.model.mesh.setOrder(order)
    tag, X, _ = gmsh.model.mesh.getNodes()
    at = np.zeros(int(tag.max()) + 1, int)
    at[tag.astype(int)] = np.arange(len(tag))
    T = at[gmsh.model.mesh.getElementsByType(4 if order == 1 else 11)[1].astype(int)].reshape(-1, 4 if order == 1 else 10)
    if order == 2:
        T = T[:, [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]]             # Gmsh numbers the last two mid-side nodes the other way round
    used, T = np.unique(T, return_inverse=True)
    return X.reshape(-1, 3)[used], T.reshape(-1, 4 if order == 1 else 10)


if __name__ == "__main__":
    who = sys.argv[1]
    makers = {"sc": [("inner=1.25", mesh_sc, {}), ("inner=1", mesh_sc, {"inner": 1.0})], "gmsh": [("Delaunay", mesh_gmsh, {}), ("HXT", mesh_gmsh, {"algorithm": 10})]}[who]
    print(f"{'mesh':16s}{'problem':8s}{'nodes':>6s}{'h':>7s}{'tets':>8s}{'unknowns':>9s}{'error':>10s}{'error*n^(p/3)':>14s}{'smallest':>9s}{'1 %':>6s}{'time':>7s}")
    for problem, order, sizes in (("sphere", 1, (0.25, 0.125)), ("bend", 1, (0.14, 0.07)), ("sphere", 2, (0.5, 0.25))):
        for h in map(float, sys.argv[2:]) if sys.argv[2:] else sizes:
            for name, make, kw in makers:
                t = time.time()
                X, T = make(problem, h, order, **kw)
                t = time.time() - t
                n, e = solve(X, T, *PROBLEMS[problem])
                a = dihedral(X, T)
                print(f"{who + ' ' + name:16s}{problem:8s}{T.shape[1]:6d}{h:7.3f}{len(T):8d}{n:9d}{e:10.4f}{e * n**(order / 3):14.3f}{a.min():9.1f}{np.percentile(a, 1):6.1f}{t:6.2f}s", flush=True)
