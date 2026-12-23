"""Edge lengths over target size h, and element counts, of the structCAD and Gmsh meshes made by quality_sc.py / quality_gmsh.py."""
import json
import os
import gmsh
import numpy as np
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
R = json.load(open(f"{out}/sc.json"))
gmsh.initialize()
gmsh.option.setNumber("General.Verbosity", 1)


def stats(h):
    n, x, _ = gmsh.model.mesh.getNodes()
    X = np.zeros((int(n.max()) + 1, 3))
    X[n.astype(int)] = x.reshape(-1, 3)
    T = gmsh.model.mesh.getElementsByType(4)[1].reshape(-1, 4).astype(int)
    F = np.sort(np.vstack([T[:, [0, 1, 2]], T[:, [0, 1, 3]], T[:, [0, 2, 3]], T[:, [1, 2, 3]]]), 1)
    F, c = np.unique(F, axis=0, return_counts=True)
    B = F[c == 1]
    e = lambda A, p: np.unique(np.sort(np.vstack([A[:, q] for q in p]), 1), axis=0)
    ln = lambda E: np.linalg.norm(X[E[:, 0]] - X[E[:, 1]], axis=1) / h
    S = e(B, ([0, 1], [0, 2], [1, 2]))
    A = e(T, ([0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]))
    k = X.shape[0]
    I = A[~np.isin(A[:, 0] * k + A[:, 1], S[:, 0] * k + S[:, 1])]
    V = np.abs(np.einsum("ij,ij->i", X[T[:, 1]] - X[T[:, 0]], np.cross(X[T[:, 2]] - X[T[:, 0]], X[T[:, 3]] - X[T[:, 0]]))) / 6
    return len(T), len(np.unique(T)) - len(np.unique(B)), ln(S).mean(), ln(I).mean(), V.mean() / (h**3 / (6 * 2**.5))


print(f"{'':11s}{'structCAD':>40s}{'Gmsh':>42s}\n{'case':11s}" + 2 * f"{'tets':>8s}{'inner n':>8s}{'surf/h':>8s}{'inner/h':>8s}{'vol/reg':>8s}  ")
for k, r in R.items():
    h = r["3"]["h"]
    gmsh.clear(); gmsh.open(f"{out}/{k}_3.msh"); a = stats(h)
    gmsh.clear(); gmsh.model.occ.importShapes(f"{out}/{k}.step"); gmsh.model.occ.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeMin", h); gmsh.option.setNumber("Mesh.MeshSizeMax", h)
    gmsh.model.mesh.generate(3); b = stats(h)
    print(f"{k:11s}" + "  ".join(f"{q[0]:8d}{q[1]:8d}{q[2]:8.3f}{q[3]:8.3f}{q[4]:8.3f}" for q in (a, b)))
gmsh.finalize()
