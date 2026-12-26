"""Shape optimisation with exact mesh gradients: elliptical hole of fixed area in a plate under biaxial tension 2:1.

The compliance is minimal for an ellipse whose axes have the ratio of the stresses (equal-stress hole, Banichuk/Cherepanov),
so the optimum aspect ratio must tend to 2 as the plate grows. The gradient chain is: finite elements give dC/dX at the
nodes, and mesh.vjp gives dC/dp for the CAD parameters.
"""
import os
import sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from scipy.optimize import minimize_scalar
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "python"))
import structcad as sc

E, NU, SX, SY, AREA, L = 70e3, 0.3, 200.0, 100.0, np.pi, 24.0
D = E / (1 - NU**2) * np.array([[1, NU, 0], [NU, 1, 0], [0, 0, (1 - NU) / 2]])
GP = [(a, b) for a in (-1 / 3**.5, 1 / 3**.5) for b in (-1 / 3**.5, 1 / 3**.5)]


def element_k(x):
    """Stiffness of all 4-node elements; x (n_el, 4, 2), real or complex."""
    K = np.zeros((len(x), 8, 8), x.dtype)
    for r, s in GP:
        d = np.array([[-(1 - s), 1 - s, 1 + s, -(1 + s)], [-(1 - r), -(1 + r), 1 + r, 1 - r]]) / 4
        J = np.einsum("ka,eai->eki", d, x)
        det = J[:, 0, 0] * J[:, 1, 1] - J[:, 0, 1] * J[:, 1, 0]
        inv = np.stack([np.stack([J[:, 1, 1], -J[:, 0, 1]], -1), np.stack([-J[:, 1, 0], J[:, 0, 0]], -1)], 1) / det[:, None, None]
        g = np.einsum("eik,ka->eia", inv, d)
        B = np.zeros((len(x), 3, 8), x.dtype)
        B[:, 0, 0::2], B[:, 1, 1::2], B[:, 2, 0::2], B[:, 2, 1::2] = g[:, 0], g[:, 1], g[:, 1], g[:, 0]
        K += np.einsum("eki,kl,elj,e->eij", B, D, B, det)
    return K


def compliance(M, X, grad=False):
    c = M.cells["quad4"]
    x = X[c][:, :, :2]
    dof = np.stack([2 * c, 2 * c + 1], -1).reshape(len(c), 8)
    n = 2 * len(X)
    K = sp.csr_matrix((element_k(x).ravel(), (np.repeat(dof, 8, 1).ravel(), np.tile(dof, (1, 8)).ravel())), (n, n))
    f = np.zeros(n)
    for tag, i, s in (("right", 0, SX), ("top", 1, SY)):
        for seg in M.cells_of_tag[tag]:
            f[2 * seg + i] += s * np.linalg.norm(X[seg[1]] - X[seg[0]]) / 2
    fix = np.r_[2 * M.nodes_of("left"), 2 * M.nodes_of("bottom") + 1]
    free = np.setdiff1d(np.unique(dof), fix)
    u = np.zeros(n)
    u[free] = spl.spsolve(K[free][:, free].tocsc(), f[free])
    C = f @ u
    if not grad:
        return C
    g, ue = np.zeros_like(X), u[dof]                 # dC/dX = -u' dK/dX u (the loaded edges do not move)
    for a in range(4):
        for i in range(2):
            z = x.astype(complex)
            z[:, a, i] += 1e-30j
            np.add.at(g[:, i], c[:, a], -np.einsum("ei,eij,ej->e", ue, element_k(z).imag / 1e-30, ue))
    return C, g


def quarter_plate(ratio, size=1.2):
    m = sc.Model(ratio=ratio)
    a, b = sc.sqrt(AREA / np.pi * m["ratio"]), sc.sqrt(AREA / np.pi / m["ratio"])
    s = m.rect(L / 2, L / 2) - m.face(m.ellipse(a, b, (0, 0, 0)))
    for e in s.edges:
        x, y, _ = e.midpoint
        for tag, hit in (("left", x < 1e-9), ("bottom", y < 1e-9), ("right", x > L / 2 - 1e-9), ("top", y > L / 2 - 1e-9), ("hole", e.type == "ellipse")):
            if hit:
                e.tag(tag)
    M = s.mesh(size, element="quad", sizes={"hole": 0.12}, growth=1.25)
    M.cells_of_tag = {t: np.vstack([M.cells_of(e)["line2"] for e in s.edges if t in e.tags]) for t in ("right", "top")}
    return M


if __name__ == "__main__":
    M = quarter_plate(1.2)
    C, g = compliance(M, M.nodes, True)
    ad = M.vjp(g)[0]
    h = 1e-5
    fd = (compliance(M, M.morph(ratio=1.2 + h)) - compliance(M, M.morph(ratio=1.2 - h))) / (2 * h)
    print(f"{M}\ncompliance {C:.8g}, dC/dratio adjoint {ad:.10g}, finite difference {fd:.10g}, relative error {abs(ad / fd - 1):.1e}")
    # Newton-secant iterations on the exact gradient, with a new mesh at each design
    r0, r1 = 1.2, 1.5

    def grad(r):
        M = quarter_plate(r)
        return M.vjp(compliance(M, M.nodes, True)[1])[0]
    g0, g1 = grad(r0), grad(r1)
    for it in range(12):
        r2 = min(4.0, max(1.0, r1 - g1 * (r1 - r0) / (g1 - g0)))
        r0, g0, r1 = r1, g1, r2
        g1 = grad(r1)
        print(f"  iteration {it + 1}: ratio {r1:.5f}  dC/dratio {g1:+.3e}")
        if abs(r1 - r0) < 2e-4:
            break
    print(f"optimal aspect ratio {r1:.4f} (theory for an infinite plate: {SX / SY:.1f})")
