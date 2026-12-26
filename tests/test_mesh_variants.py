"""The limits of the quality hold for 50 variants whose dimensions differ by random parts of 1e-13: they do not follow the rounding of the arithmetic."""
import warnings
import numpy as np
import pytest
import structcad as sc
from structcad.mesh import swept_parts

VARIANTS = 50
CORNERS = {"quad4": ((0, 1, 3), (1, 2, 0), (2, 3, 1), (3, 0, 2)), "tri3": ((0, 1, 2), (1, 2, 0), (2, 0, 1)), "pyramid5": ((0, 1, 3, 4), (1, 2, 0, 4), (2, 3, 1, 4), (3, 0, 2, 4)),
           "hex8": ((0, 1, 3, 4), (1, 2, 0, 5), (2, 3, 1, 6), (3, 0, 2, 7), (4, 7, 5, 0), (5, 4, 6, 1), (6, 5, 7, 2), (7, 6, 4, 3))}


def quality(M, kind):
    """Smallest sine (faces), triple product of unit edges (hexahedra, pyramids) or dihedral angle in degrees (tetrahedra) of every element."""
    X, T = M.nodes, M.cells[kind]
    if kind == "tet4":
        n = []
        for a, b, c in ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)):
            q = np.cross(X[T[:, b]] - X[T[:, a]], X[T[:, c]] - X[T[:, a]])
            n.append(q / np.linalg.norm(q, axis=1)[:, None])
        return np.min([np.degrees(np.arccos(np.clip(-(n[i] * n[j]).sum(1), -1, 1))) for i in range(4) for j in range(i)], 0)
    out = []
    for i, *q in CORNERS[kind]:
        e = [X[T[:, k]] - X[T[:, i]] for k in q]
        e = [v / np.linalg.norm(v, axis=1)[:, None] for v in e]
        w = np.cross(e[0], e[1])
        out.append((w * e[2]).sum(1) if len(e) == 3 else w[:, 2])
    return np.min(out, 0)


def plate(w, m):
    return m.rect(w(4), w(3)) - m.disk((w(1.5), w(1.5), 0), w(.5)) - m.disk((w(3.1), w(.9), 0), w(.3))


def blade(w, m):
    """Aerofoil with a trailing edge of 0.04, far thinner than the elements."""
    x, y = np.array([10, 8, 5.5, 3, 1, 0, 0]), np.array([.02, .23, .41, .48, .36, .17, 0])

    def section(z, c):
        up, lo = [(w(c * a), w(c * b), z) for a, b in zip(x, y)], [(w(c * a), -w(c * b), z) for a, b in zip(x[::-1], y[::-1])]
        lo[0] = up[-1]
        return m.wire(m.bspline(up), m.bspline(lo), m.line(lo[-1], up[0]))
    return m.loft([section(0, 1), section(w(8), .8)])


def flange(w, m):
    s = m.cylinder(w(1), w(3)) + m.cylinder(w(2), w(.3)) - m.cylinder(w(.6), w(3))
    for a in (.3, 1.87, 3.44, 5.01):
        s = s - m.cylinder(w(.15), 3, origin=(w(1.5 * np.cos(a)), w(1.5 * np.sin(a)), -1))
    return s


def block(w, m):
    return m.box(w(3), w(2), w(1)) - m.cylinder(w(.4), 3, origin=(w(1), w(1), -1)) - m.cylinder(w(.2), 5, origin=(w(2.2), -1, w(.5)), axis=(0, 1, 0))


def stack(w, m):
    return m.fragment([m.box(w(2), w(2), w(.5)), m.box(w(2), w(2), w(1), origin=(0, 0, w(.5)))])


def rows(s, w):
    return s.mesh(w(.25), element="quad", rows={e: (3, w(.05)) for e in s.edges if abs(np.hypot(e.midpoint[0] - 1.5, e.midpoint[1] - 1.5) - .5) < 1e-6})


CASES = {                                                  # shape, mesh, kind: (worst, mean)
    "quads": (plate, lambda s, w: s.mesh(w(.2), element="quad"), {"quad4": (.55, .94)}),
    "rows": (plate, rows, {"quad4": (.6, .93)}),
    "flange": (flange, lambda s, w: swept_parts(s).mesh(w(.25), element="hex"), {"hex8": (.5, .87)}),
    "pyramids": (stack, lambda s, w: s.mesh(w(.3), element={0: "hex", 1: "tet"}), {"hex8": (.9, .95), "pyramid5": (.4, .48), "tet4": (18, 46)}),
    "block": (block, lambda s, w: s.mesh(w(.3)), {"tet4": (18, 44)}),
    "blade": (blade, lambda s, w: s.mesh(w(1.)), {"tet4": (9.5, 41)}),
}


def variants(name, n=VARIANTS):
    make, mesh, limits = CASES[name]
    r, out = np.random.default_rng(3), []
    for k in range(n):
        w = (lambda v: v) if k == 0 else (lambda v: v * (1 + 1e-13 * r.uniform(-1, 1)))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = make(w, sc.Model())
            M = mesh(s, w)
        assert set(limits) == {c for c in M.cells if not c.startswith("line")}
        out.append({c: (q.min(), q.mean(), len(q)) for c in limits for q in [quality(M, c)]})
    return out


@pytest.mark.parametrize("name", CASES)
def test_variants(name):
    R = variants(name)
    for kind, (worst, mean) in CASES[name][2].items():
        q = np.array([r[kind] for r in R])
        assert q[:, 0].min() > worst and q[:, 1].min() > mean
        assert np.ptp(q[:, 2]) <= .15 * q[:, 2].mean()          # the numbers of elements stay alike


@pytest.mark.parametrize("element", ["tet", "quad"])
def test_second_order_variants(element):
    """No curved element turns inside out in any variant."""
    r = np.random.default_rng(5)
    for k in range(VARIANTS):
        w = lambda v: v * (1 + 1e-13 * r.uniform(-1, 1))
        s = (block if element == "tet" else plate)(w, sc.Model())
        assert s.mesh(w(.45), order=2, element=element).n_inverted() == 0
