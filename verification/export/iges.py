"""IGES export of the 142 shapes of ../import (their STEP files and out/confirmed.json are needed): each is read, written as solids (186), trimmed (144)
and bounded (143) surfaces, and read back by structCAD; volume and area against the confirmed values. Then occt_iges.py reads the files with OCCT.
iges.py [names] [-v]"""
import json
import multiprocessing
import os
import sys
import time
import warnings
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc  # noqa: E402
SRC, OUT = os.path.join(here, "..", "import", "out"), os.path.join(here, "out", "iges")


def run(a):
    k, r = a
    out = []
    warnings.simplefilter("ignore")
    try:
        s = sc.Model().read_step(f"{SRC}/{k}.step")
    except Exception as e:
        return [(k, 0, False, f"the source: {e}", 0.0)]
    for kind in (186, 144, 143):
        p = f"{OUT}/{k}-{kind}.igs"
        t = time.time()
        try:
            s.export(p, solids=kind, sheets=min(kind, 144))
            t = time.time() - t
            q = sc.Model().read_iges(p)
            dv, da = q.volume / r["v"] - 1, sum(f.area for f in q.faces) / r["a"] - 1 if r["a"] else 0
            out.append((k, kind, len(q.solids) == r["n"] and abs(dv) < 1e-6 and abs(da) < 1e-6, f"solids {len(q.solids)}/{r['n']} dV {dv:+.1e} dA {da:+.1e} wrote in {t:.2f}s", t))
        except Exception as e:
            out.append((k, kind, False, f"{type(e).__name__}: {str(e)[:200]}", 0.0))
    return out


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    ref = json.load(open(f"{SRC}/confirmed.json"))
    want = [a for a in sys.argv[1:] if a[0] != "-"]
    jobs = [(k, r) for k, r in ref.items() if not want or any(w in k for w in want)]
    n = bad = 0
    total = 0.0
    with multiprocessing.Pool(3) as p:
        for res in p.imap_unordered(run, jobs):
            for k, kind, ok, t, dt in res:
                n, bad, total = n + 1, bad + (not ok), total + dt
                if not ok or "-v" in sys.argv:
                    print("ok  " if ok else "FAIL", f"{k:28s} {kind}", t, flush=True)
    print(f"{n - bad} of {n} files come back unchanged; writing took {total:.1f} s")
    sys.exit(bad > 0)
