"""Error in the energy norm of bent thin walls against closed solutions with Poisson's ratio 0: a plate with a force at its end (plane stress, cubic displacements) and
half a tube bent by moments at its ends (Golovin's curved bar, [Timoshenko, Goodier, Theory of Elasticity]). Quadratic tetrahedra; arguments: thin = refine, sweep or none."""
import os
import sys
import time
import warnings
from types import SimpleNamespace
import numpy as np
import scipy.sparse.linalg
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(here, "..", "gmsh"), os.path.join(here, "..", "..", "python")]
import structcad as sc
import elastic
elastic.NU, elastic.LAM, elastic.MU = 0., 0., .5
elastic.sl = SimpleNamespace(cg=lambda A, b, **_: (scipy.sparse.linalg.spsolve(A.tocsc(), b, permc_spec="MMD_AT_PLUS_A"), 0))      # iterations fail on thin walls


def plate(h):
    L = 5*h

    def u(X):
        x, z = X[:, 0], X[:, 2] - .5
        return np.column_stack([(L*x - x*x/2)*z + z**3/3, 0*x, -L*x*x/2 + x**3/6 - x/4])

    def s(X):
        S = np.zeros((len(X), 3, 3))
        x, z = X[:, 0], X[:, 2] - .5
        S[:, 0, 0], S[:, 0, 2] = (L - x)*z, (z*z - .25)/2
        S[:, 2, 0] = S[:, 0, 2]
        return S
    return sc.Model().box(L, 3*h, 1), u, s


def tube(h):
    a, b = 1.6*h, 1.6*h + 1
    A, C = np.linalg.solve([[1/a**2, 2], [1/b**2, 2]], [-(1 + 2*np.log(a)), -(1 + 2*np.log(b))])

    def polar(X):
        r = np.hypot(X[:, 0], X[:, 1])
        return r, np.arctan2(X[:, 1], X[:, 0]), X[:, :2]/r[:, None]

    def u(X):
        r, t, n = polar(X)
        p, q = -A/r + 2*r*np.log(r) - r + 2*C*r, 4*r*t
        return np.column_stack([p*n[:, 0] - q*n[:, 1], p*n[:, 1] + q*n[:, 0], 0*r])

    def s(X):
        r, t, n = polar(X)
        N, T = np.column_stack([n, 0*r]), np.column_stack([-n[:, 1], n[:, 0], 0*r])
        return (A/r**2 + 1 + 2*np.log(r) + 2*C)[:, None, None]*N[:, :, None]*N[:, None] + (-A/r**2 + 3 + 2*np.log(r) + 2*C)[:, None, None]*T[:, :, None]*T[:, None]
    m = sc.Model()
    return (m.cylinder(b, 2*h) - m.cylinder(a, 2*h)) & m.box(2*b, 2*b, 2*h, origin=(0, -b, 0)), u, s


for name, f in (("plate", plate), ("half tube", tube)):
    for t in (.05, .1, .2, .5):
        s, u, stress = f(1/t)
        for thin in sys.argv[1:] or ["refine"]:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                M = s.mesh(1/t, order=2, thin=None if thin == "none" else thin)
            T = next((c for k, c in M.cells.items() if k == "tet10"), None)
            if T is None:
                continue
            t0 = time.time()
            n, e = elastic.solve(M.nodes, T, u, stress, lambda X: np.repeat(np.abs(X[:, :1]) < 1e-9, 3, 1))
            print(f"{name:9s} wall/size {t:4g} thin={thin:6s} {len(T):6d} elements {n:6d} unknowns, error {100*e:7.3f} %, solved in {time.time() - t0:.1f} s", flush=True)
