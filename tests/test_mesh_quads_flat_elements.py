"""Sheets divided by ribs that end inside of them: no quadrilateral or triangle without area where one element fits between the end of a rib and the next border."""
import numpy as np
import pytest
import structcad as sc


def ribbed(m, ys, xs, high, c=1.):
    """Sheet 300 x 120 with ribs along the whole length at ys and ribs from y = 0 at x up to b for (x, b) in xs. high: their height, or that of both kinds."""
    u, v = high if isinstance(high, tuple) else (high, high)
    p = [((0, y), (300, y), u) for y in ys] + [((x, 0), (x, b), v) for x, b in xs]
    return m.rect(300 * c, 120 * c).fragment(*(m.line((a[0] * c, a[1] * c, 0), (b[0] * c, b[1] * c, 0)).extrude((0, 0, d * c)) for a, b, d in p))


def least_sine(M, h):
    """Smallest area over h^2, and the smallest sine at a corner against the normal of the element; written without the mesher."""
    area, sine = [], []
    for k in ("tri3", "quad4"):
        if k in M.cells:
            X = M.nodes[M.cells[k]]
            n = X.shape[1]
            d = np.cross(X[:, 2] - X[:, 0], X[:, -1] - X[:, 1]) if n == 4 else np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])
            area.append(np.linalg.norm(d, axis=1) / 2 / h**2)
            d = d / np.maximum(np.linalg.norm(d, axis=1), 1e-300)[:, None]
            for i in range(n):
                a, b = X[:, (i + 1) % n] - X[:, i], X[:, i - 1] - X[:, i]
                sine.append(np.einsum("ij,ij->i", np.cross(a, b), d) / np.linalg.norm(a, axis=1) / np.linalg.norm(b, axis=1))
    return np.concatenate(area).min(), np.concatenate(sine).min()


CASES = {"reported": ([37.9, 39.7, 86.3], [(86.2, 96.1), (239.3, 80.1), (115.9, 25.9)], (15., 8.), 19.3),
         "neck of 3": ([62.6, 24.4], [(215., 117.)], 50., 13.7), "neck of 2.2": ([63.1, 101.6, 86.8], [(241.8, 84.6), (162.9, 96.5), (131.9, 87.7), (7.5, 115.8)], 10., 20.7),
         "neck of 2": ([84.8, 44.3], [(237.5, 48.9), (269.1, 82.8)], 5., 18.7), "two ribs side by side": ([14.1, 53.3], [(294.4, 41.8), (111.9, 52.2), (115.8, 96.5)], 10., 18.3),
         "three ribs side by side": ([16.8], [(233.0, 55.4), (237.5, 31.4), (236.4, 15.3), (159.2, 10.9)], 50., 11.9)}


@pytest.mark.parametrize("name", CASES)
@pytest.mark.parametrize("c", [1e-3, 1., 1e3])
def test_ribs_that_end_near_a_border(name, c):
    ys, xs, high, h = CASES[name]
    s = ribbed(sc.Model(), ys, xs, high, c)
    M = s.mesh(h * c, element="quad")
    area, sine = least_sine(M, h * c)
    assert M.n_inverted == 0 and area > 1e-5 and sine > 1e-3
    assert M.measure() == pytest.approx(s.area, rel=1e-9)


@pytest.mark.parametrize("part", range(4))
def test_random_ribs(part):
    """500 sheets with random ribs."""
    for i in range(part, 500, 4):
        g = np.random.default_rng(10000 + i)
        ys = [float(v) for v in g.uniform(3, 117, g.integers(1, 5)).round(1)]
        xs = [(float(a), float(b)) for a, b in zip(g.uniform(5, 295, g.integers(1, 5)).round(1), g.uniform(10, 120, 4).round(1))]
        high, h = float(g.choice([5., 10., 20., 30., 50.])), round(float(g.uniform(6, 26)), 1)
        s = ribbed(sc.Model(), ys, xs, high)
        M = s.mesh(h, element="quad")
        assert M.n_inverted == 0 and least_sine(M, h)[0] > 1e-6 and abs(M.measure() / s.area - 1) < 1e-9, (i, ys, xs, high, h)
