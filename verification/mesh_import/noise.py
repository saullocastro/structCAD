"""How much noise the recognition of surfaces stands: meshes of known parts with random errors of the points, many seeds each.

    python noise.py [part ...] [--noise 1e-4,2e-4] [--seeds 30] [--uniform] [--density 40] [--jobs 3]

parts: boss plate panel rounded cone rib flange inclined (see tests/test_mesh_import.py). The noise is the standard deviation of each coordinate as a part of the size; tol is 4.5 times
that, or 3.2 times for uniform noise. The triangles have the length size / density. For each noise the number of meshes that gave

    right     the faces of the part, volume within 20 standard deviations / size
    kept      surfaces that do not form a sound shape: the triangles, with a message
    said      other faces, with a message or a doubt about the faces concerned
    silent    other faces without a word: must be 0

then the root mean square and the largest value of (radius - true radius) / stated standard deviation of cylinders and spheres in the right ones, the median time, and the seeds of the others.
After the first noise at which none is right the higher ones are left out.
"""
import argparse
import sys
import time
import warnings
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(R / "python"), str(R / "tests")]
import structcad as sc
import test_mesh_import as parts

warnings.simplefilter("ignore")
cache = {}


def one(case):
    name, h, noise, uniform, seed = case
    make = getattr(parts, name)
    if (name, h) not in cache:
        s = make(sc.Model())
        cache[name, h] = s, parts.size(s), *parts.skin(s, parts.size(s) / h)
    s, a, N, T = cache[name, h]
    X, t = parts.noisy(N, noise * a, seed, uniform), time.perf_counter()
    q = parts.quiet(sc.Model().from_triangles, X, T, tol=(3.2 if uniform else 4.5) * noise * a)
    t, v = time.perf_counter() - t, parts.verdict(make, s, q, noise * a)
    e = [min(abs(f.radius - x) for x in parts.RADII[make]) / f.radius_error for f in q.info["recognition"].faces if f.kind in ("cylinder", "sphere")] if v == "right" else []
    return v, e, t, a, len(T)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("parts", nargs="*")
    p.add_argument("--noise", default="2e-5,5e-5,1e-4,2e-4,4e-4,8e-4")
    p.add_argument("--seeds", type=int, default=30)
    p.add_argument("--uniform", action="store_true")
    p.add_argument("--density", type=int, default=40)
    p.add_argument("--jobs", type=int, default=3)
    o = p.parse_args()
    silent = 0
    with Pool(o.jobs) as pool:
        for name in o.parts or [f.__name__ for f in parts.FACES]:
            r = min(parts.RADII[getattr(parts, name)])
            for z in map(float, o.noise.split(",")):
                q = pool.map(one, [(name, o.density, z, o.uniform, k) for k in range(o.seeds)], chunksize=2)
                n, e, a = Counter(x[0] for x in q), np.concatenate([x[1] for x in q]), q[0][3]
                silent += n["silent"]
                print(f"{name:9s} {q[0][4]:6d} triangles, noise {z:.0e} of the size, 1/{r / (z * a):.0f} of the radius {r}: " + ", ".join(f"{k} {n[k]}" for k in ("right", "kept", "said", "silent")) +
                      (f"; radii {np.sqrt(np.mean(e**2)):.2f}, {e.max():.1f}" if len(e) else "") + f"; {np.median([x[2] for x in q]):.2f} s" +
                      (f"; not right: {[k for k, x in enumerate(q) if x[0] != 'right'][:12]}" if n["right"] < o.seeds else ""), flush=True)
                if not n["right"]:
                    break                                   # more noise only costs time
    sys.exit(silent > 0)
