"""Splines revolved up to their axis, in random places and directions, against pi * integral of r^2 dz computed with SciPy from the control points."""
import os
import sys
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import BSpline
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import structcad as sc  # noqa: E402
n = int(sys.argv[1]) if len(sys.argv) > 1 else 300
g, bad, worst, area = np.random.default_rng(1), 0, 0, 0
for k in range(n):
    c = g.integers(2, 6)                                    # control points between the two on the axis; heights increase, so the profile is simple
    r, z = np.r_[0, g.uniform(.2, 1.5, c), 0], np.cumsum(np.r_[0, g.uniform(.1, .8, c + 1)])
    p = min(3, len(r) - 1)
    t = np.r_[[0.] * p, np.linspace(0, 1, len(r) - p + 1), [1.] * p]
    s = BSpline(t, np.c_[r, z], p)
    d = s.derivative()
    K = np.unique(t)
    I = lambda f: sum(quad(f, a, b, epsabs=1e-13, epsrel=1e-13)[0] for a, b in zip(K, K[1:]))
    V, A = np.pi * I(lambda u: s(u)[0]**2 * d(u)[1]), 2 * np.pi * I(lambda u: s(u)[0] * np.hypot(*d(u)))
    ax = g.normal(size=3)
    ax /= np.linalg.norm(ax)
    x = np.cross(ax, g.normal(size=3))
    x /= np.linalg.norm(x)
    o = g.uniform(-5, 5, 3)
    P = lambda u, v: tuple(o + u * x + v * ax)
    m = sc.Model()
    angle = None if k % 3 else g.uniform(.3, 6)
    try:
        q = m.revolve(m.face(m.wire(m.bspline([P(u, v) for u, v in zip(r, z)], degree=p), m.line(P(0, z[-1]), P(0, 0)))), angle=angle, axis=tuple(ax), origin=tuple(o))
        f = 1 if angle is None else angle / 2 / np.pi
        e = q.volume / (V * f) - 1
        ea = sum(w.area for w in q.faces if w.type == "nurbs") / (A * f) - 1
    except Exception as x:
        print(k, f"{type(x).__name__}: {str(x)[:140]}")
        bad += 1
        continue
    worst, area = max(worst, abs(e)), max(area, abs(ea))
    if abs(e) > 1e-9 or abs(ea) > 1e-8:
        bad += 1
        print(k, f"V {e:.1e} A {ea:.1e}")
print(f"{n - bad} of {n} domes agree; worst volume {worst:.1e}, area {area:.1e}")
sys.exit(bad > 0)
