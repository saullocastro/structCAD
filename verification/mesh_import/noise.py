"""How much noise the recognition of surfaces stands: meshes of known parts with normally distributed errors of the points, several seeds each.

    python noise.py [part ...]      parts: boss plate panel bracket rounded

For each standard deviation (part of the size) with tol = 4.5 times it: how often the kinds and numbers of faces are right, how often a sound solid comes out of them,
the largest error of the volume among these, and the root mean square of (radius - true radius) / stated standard deviation, which should be near 1.
"""
import sys
import warnings
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(R / "python"), str(R / "tests")]
import structcad as sc
import test_mesh_import as parts
from structcad import mesh_in

warnings.simplefilter("ignore")
RADII = dict(boss=(12, 15, 3), plate=(2, 3, 4, 6), panel=(3,), bracket=(8,), rounded=(2,))
SEEDS = 10
for name in sys.argv[1:] or RADII:
    s = getattr(parts, name)(sc.Model())
    a = parts.size(s)
    X, T = parts.skin(s, a / 40)
    kinds = mesh_in.recognise(mesh_in.Triangles(X, T)).counts()
    print(f"{name}: size {a:.4g}, {len(T)} triangles, smallest radius {min(RADII[name])}")
    for noise in (2e-5, 5e-5, 1e-4, 2e-4, 4e-4):
        right, sound, dv, e = 0, 0, 0.0, []
        for seed in range(SEEDS):
            q = mesh_in.Triangles(X + np.random.default_rng(seed).normal(size=X.shape) * noise * a, T)
            r = mesh_in.recognise(q, 4.5 * noise * a)
            if r.counts() != kinds:
                continue
            right += 1
            e += [min(abs(f.radius - x) for x in RADII[name]) / f.radius_error for f in r.faces if f.radius is not None]
            m = sc.Model()
            try:
                b = sc.Shape(m, mesh_in._solid(m._m, r)[0])
            except (ValueError, RuntimeError):
                continue
            sound += 1
            dv = max(dv, abs(b.volume / s.volume - 1))
        print(f"   noise {noise:.0e} (tol = radius / {min(RADII[name]) / (4.5 * noise * a):.0f}): right {right}/{SEEDS}, sound {sound}/{SEEDS}, volume within {dv:.1e}, error / sd {np.sqrt(np.mean(np.square(e))) if e else 0:.2f}", flush=True)
