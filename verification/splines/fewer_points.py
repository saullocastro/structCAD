"""Rules with fewer points on trimmed elements against the present ones in a shell code: number of points, time, stiffness, mass, results and their derivatives.

    python fewer_points.py [PATH]          # PATH: the shell code structiga (not part of structCAD), default ~/structiga; only read

Reference: the present rule of degree 30. Two models of the tests of structiga: a plate with a hole that moves (one patch), a wing box of 2424 unknowns. Checked
are matrices of the assembled model, so the integrands are the real ones, which are rational and not polynomials.
KT ms, M ms: time for the tangent stiffness of the loaded shell and for the mass matrix.
K, M: largest difference of x' K x and x' M x for the first eigenvectors, relative; df: that of the derivative of the first frequency for the parameter that changes most; work: compliance."""
import os
import sys
import time

import numpy as np
code = os.path.expanduser(sys.argv[1] if len(sys.argv) > 1 else "~/structiga")
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(here, "..", "..", "python"), os.path.join(code, "tests")]
import structcad  # noqa: E402
import test_trimmed_gradients as models  # noqa: E402
from structiga import cad  # noqa: E402
assert os.path.realpath(structcad.__file__).startswith(os.path.realpath(os.path.join(here, "..", "..")))
present, spent = cad._rule, [0.0, 0]


def rule(degree, fewer):
    """In the place of structiga.cad._rule; the derivatives of the weights enter as rates at the points themselves."""
    def make(spline, grid, p, q):
        t = time.perf_counter()
        r = spline.trimmed_quadrature(degree(p, q), *grid, fewer=fewer)
        spent[0] += time.perf_counter() - t
        spent[1] += len(r.weights)
        return (r.points, r.weights), (r.points, r.d_weights) if fewer else (r.outline_points, r.outline_rates), r.status
    return make


def clock(f):
    t = time.perf_counter()
    f()
    return time.perf_counter() - t


def timed_present(*a):
    t = time.perf_counter()
    r = present(*a)
    spent[0] += time.perf_counter() - t
    spent[1] += len(r[0][1])
    return r


RULES = [("degree 30", rule(lambda p, q: 30, False)), ("present, 4p - 2", timed_present), ("fewer, 4p - 2", rule(lambda p, q: 4 * max(p, q) - 2, True)),
         ("fewer, (2p, 2q)", rule(lambda p, q: (2 * p, 2 * q), True)), ("fewer, 2p", rule(lambda p, q: 2 * max(p, q), True))]
for name, build in (("plate", models.plate), ("wing", models.wing)):
    print(f"{name}\n{'rule':18s}{'points':>8s}{'rule ms':>9s}{'KT ms':>8s}{'M ms':>8s}{'K':>10s}{'M':>10s}{'frequency':>11s}{'df':>10s}{'work':>10s}")
    ref = None
    for title, make in RULES:
        cad._rule, spent[:] = make, [0.0, 0]
        s = build()
        d = s.static().d
        best = [min(clock(f) for _ in range(3)) for f in (lambda: s.calc_KT(d), s.calc_M)]
        K, M = s.calc_K0(), s.calc_M()
        f = s.frequencies(3)
        g = f.gradient(0).parameters
        if ref is None:
            X = f.vectors if hasattr(f, "vectors") else f.modes
            X = X if X.shape[0] == K.shape[0] else X.T
            big = max(g, key=lambda k: abs(g[k]))
        form = lambda A: np.array([x @ A @ x for x in X.T])
        v = [form(K), form(M), f.values[:1], np.array([g[big]]), np.array([s.static().compliance])]
        ref = ref or v
        e = [np.abs(a / b - 1).max() for a, b in zip(v, ref)]
        print(f"{title:18s}{spent[1]:8d}{1e3 * spent[0]:9.1f}{1e3 * best[0]:8.1f}{1e3 * best[1]:8.1f}" + "".join(f"{x:{w}.1e}" for x, w in zip(e, (10, 10, 11, 10, 10))), flush=True)
