"""Faces that leave a common edge at the angle zero to the same side: opposite triangulations (src/oppose.inl). Checked with the coordinates only."""
import os
import sys
import warnings

import numpy as np
import pytest

R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path[:0] = [os.path.join(R, "python"), os.path.join(R, "verification", "robust")]
import structcad as sc
from fresh_solids import problems
from solid_meshes import solid


@pytest.mark.parametrize("seed", [50061, 50162, 50240, 50301, 50330, 50533])
def test_chains(seed):
    """All were refused at one of these sizes at least. 50330: a line of contact named by one face only; the others: cusps."""
    A, s, why = solid(seed)
    for h in (.5, .15):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            M = A.mesh(h * s)
        assert not problems(M, A, 1)[0]


def cusp(R, r):
    m = sc.Model()
    a, b = m.param("R", R), m.param("r", r)
    return m.cylinder(b, 1.5, origin=(a, 0, 0), axis=(0, 1, 0)) - m.torus(a, b)


@pytest.mark.parametrize("order", [1, 2])
def test_cylinder_and_torus(order):
    A = cusp(3., .5)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        M = A.mesh(.3, order=order)
    bad, d = problems(M, A, order)
    assert not bad and abs(d["err"]) < .03
    # nodes on the surface: derivatives against moved nodes, and moved nodes on the rebuilt surfaces (distance to the cylinder, or to the torus)
    J, X, e = np.asarray(M.jacobian()), np.array(M.nodes), 1e-5
    names = ["R", "r"]
    for k, n in enumerate(names):
        v = dict(R=3., r=.5)
        D = [np.array(M.morph(**{n: v[n] + z})) for z in (e, -e)]
        assert np.abs((D[0] - D[1]) / (2 * e) - J[:, :, k]).max() < 1e-6 * (1 + np.abs(J).max())
    Y = np.array(M.morph(R=3.1, r=.52))
    on = np.unique(np.concatenate([c[:, :3].ravel() for c in M.surface_cells.values()]))
    y = Y[on]
    f = np.stack([np.hypot(y[:, 0] - 3.1, y[:, 2]) - .52, np.hypot(np.hypot(y[:, 0], y[:, 1]) - 3.1, y[:, 2]) - .52, y[:, 1] - 1.5, y[:, 1]])
    assert np.abs(f).min(0).max() < 1e-9
