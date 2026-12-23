"""Reads the files of make_occ.py: number of solids, volume, area; then a Boolean and a mesh on every imported shape (--deep)."""
import json
import multiprocessing
import os
import sys
import time
import warnings
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc  # noqa: E402


def run(a):
    k, r, deep = a
    t = time.time()
    try:
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter("always")
            m = sc.Model()
            s = m.read_step(f"{here}/out/{k}.step")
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
        return k, ok, out + f" {time.time() - t:.2f}s " + "; ".join(w)
    except Exception as e:
        return k, False, f"{type(e).__name__}: {str(e)[:140]}"


if __name__ == "__main__":
    ref = json.load(open(f"{here}/out/confirmed.json"))      # made by independent.py
    want = [a for a in sys.argv[1:] if a[0] != "-"]
    jobs = [(k, r, "--deep" in sys.argv) for k, r in ref.items() if not want or any(w in k for w in want)]
    bad = 0
    with multiprocessing.Pool(4) as p:
        for k, ok, s in p.imap_unordered(run, jobs):
            bad += not ok
            if not ok or "-v" in sys.argv:
                print("ok  " if ok else "FAIL", f"{k:26s}", s, flush=True)
    print(f"{len(jobs) - bad} of {len(jobs)} files agree; reference not confirmed for: {', '.join(k for k, r, _ in jobs if not r['how']) or 'none'}")
    sys.exit(bad > 0)
