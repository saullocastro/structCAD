"""Reads the files of make_occ.py: number of solids, volume, area; then a Boolean and a mesh on every imported shape (--deep).
With --iges the files of make_iges.py, against the same confirmed values.

Four shapes are written wrongly by OpenCASCADE 8.0.1, which was checked on the numbers in the files:
  LOST        the outer face with two holes is replaced by the two pieces cut out: the file holds the plug, whose volume plus the confirmed volume
              of the drilled shape is the volume of the undrilled one
  INACCURATE  the closed section of a cone is written as a spline that leaves the cone by more than 1e-3 of the size; structCAD has to refuse it or warn"""
import json
import math
import multiprocessing
import os
import sys
import time
import warnings
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc  # noqa: E402
LOST = {"revolved-to-axis-hole": "revolved-to-axis", "nurbs-sphere-drilled-x": 4 / 3 * math.pi}
INACCURATE = {"bool-random-10-cone-common", "bool-random-22-cone-common"}


def miss(path):
    """Largest distance of the closed spline nearest to a cone in an IGES file from that cone: with scipy, from the numbers in the file."""
    import numpy as np
    from scipy.interpolate import BSpline
    from structcad.iges_in import Iges
    with open(path) as f:
        s = Iges(f.read())
    X, cones = [], []
    for i, d in s.D.items():
        a = s.e(i)[1]
        if d["t"] == 126 and s.i(a, 3):                       # closed; those in the parameter plane are far from the cone
            n, p = s.i(a, 0) + 1, s.i(a, 1)
            w = s.f(a[7 + n + p:7 + 2 * n + p])
            H = BSpline(s.f(a[6:7 + n + p]), np.c_[s.f(a[7 + 2 * n + p:7 + 5 * n + p]).reshape(-1, 3) * w[:, None], w], p)(np.linspace(*s.f(a[7 + 5 * n + p:9 + 5 * n + p]), 400))
            X.append(H[:, :3] / H[:, 3:])
        if d["t"] == 120:                                   # axis and generatrix, both lines
            T = s.matrix(d["m"])
            cones.append([s.f(s.e(a[k])[1][:6]).reshape(2, 3) @ T[:3, :3].T + T[:3, 3] for k in (0, 1)])
        if d["t"] == 194:
            o, z = (s.f(s.e(a[k])[1][:3]) for k in (0, 1))
            cones.append((o, z / np.linalg.norm(z), s.f(a[2:4])))
    best = math.inf
    for c in cones:
        if len(c) == 2:
            (o, e), (g, h) = c
            z = (e - o) / np.linalg.norm(e - o)
            t = [(q - o) @ z for q in (g, h)]
            r = [np.linalg.norm(q - o - y * z) for q, y in zip((g, h), t)]
            f = (r[1] - r[0]) / (t[1] - t[0])
            r0 = r[0] - f * t[0]
        else:
            o, z, (r0, angle) = c
            f = math.tan(math.radians(angle))
        for x in X:
            y = (x - o) @ z
            best = min(best, (abs(np.linalg.norm(x - o - np.outer(y, z), axis=1) - r0 - f * y) / math.sqrt(1 + f * f)).max())
    return best * s.L


def run(a):
    k, r, deep, mode = a
    name = k if mode is None else f"{k}-{mode}"
    t = time.time()
    try:
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter("always")
            m = sc.Model()
            if mode is not None and k in INACCURATE:
                far = miss(f"{here}/out/iges/{name}.igs")
                try:
                    v = m.read_iges(f"{here}/out/iges/{name}.igs").volume
                    said = " ".join(str(q.message) for q in W)
                except (ValueError, RuntimeError) as e:
                    v, said = None, str(e) + " ".join(str(q.message) for q in W)
                return name, 1e-3 < far < 0.1 and "inaccurate" in said, f"wrong in the file: spline {far:.1e} off its cone; structCAD says: {said[:90]}"
            s = m.read_step(f"{here}/out/{k}.step") if mode is None else m.read_iges(f"{here}/out/iges/{name}.igs")
            if mode is not None and k in LOST:
                w = LOST[k] if isinstance(LOST[k], float) else r["whole"]
                e = (s.volume + r["v"]) / w - 1
                return name, abs(e) < 1e-6, f"wrong in the file: it holds the plug, {s.volume:.6g}; with the drilled shape {e:+.1e} from the whole"
            dv, da = s.volume / r["v"] - 1, sum(f.area for f in s.faces) / r["a"] - 1 if r["a"] else 0
            out = f"solids {len(s.solids)}/{r['n']} faces {len(s.faces)}/{r['f']} dV {dv:+.1e} dA {da:+.1e}"
            ok = len(s.solids) == r["n"] and abs(dv) < 1e-6 and abs(da) < 1e-6
            if deep and ok:
                lo, hi = s.bbox
                d = [b - a for a, b in zip(lo, hi)]
                h = m.box(d[0], d[1], d[2], origin=[a + .437 * q for a, q in zip(lo, d)])
                x, y = (s - h).volume, (s & h).volume
                out += f" split {(x + y) / s.volume - 1:+.1e}"
                ok = abs((x + y) / s.volume - 1) < 1e-6
                for n in (8, 16):                           # thin walls may need the smaller size; a refusal or inverted elements at both is a failure
                    try:
                        W.clear()
                        M = s.mesh(max(d) / n, order=2)
                    except RuntimeError as e:
                        if n == 16:
                            raise
                        continue
                    if not M.n_inverted():
                        break
                e = M.measure() / s.volume - 1
                out += f" mesh L/{n} {len(M.nodes)} nodes {e:+.1e}"
                ok = ok and abs(e) < 2e-2 and M.n_inverted() == 0
            w = [str(q.message)[:70] for q in W]
        return name, ok, out + f" {time.time() - t:.2f}s " + "; ".join(w)
    except Exception as e:
        return name, False, f"{type(e).__name__}: {str(e)[:140]}"


if __name__ == "__main__":
    ref = json.load(open(f"{here}/out/confirmed.json"))      # made by independent.py
    want = [a for a in sys.argv[1:] if a[0] != "-"]
    for k, w in LOST.items():
        if isinstance(w, str):
            ref[k]["whole"] = ref[w]["v"]
    jobs = [(k, r, "--deep" in sys.argv, mode) for k, r in ref.items() for mode in ((0, 1) if "--iges" in sys.argv else (None,)) if not want or any(w in k for w in want)]
    bad = 0
    with multiprocessing.Pool(4) as p:
        for k, ok, s in p.imap_unordered(run, jobs):
            bad += not ok
            if not ok or "-v" in sys.argv:
                print("ok  " if ok else "FAIL", f"{k:26s}", s, flush=True)
    print(f"{len(jobs) - bad} of {len(jobs)} files agree; reference not confirmed for: {', '.join(sorted({j[0] for j in jobs if j[1]['how'] == 'OCCT only'})) or 'none'}")
    sys.exit(bad > 0)
