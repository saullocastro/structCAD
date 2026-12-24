"""structCAD reads the STEP and IGES files of write.py back: number of solids, volume and area against the values before the export."""
import json
import multiprocessing
import os
import sys
import warnings
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc  # noqa: E402


def run(a):
    k, r, end = a
    try:
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter("always")
            s = getattr(sc.Model(), "read_step" if end == ".step" else "read_iges")(f"{here}/out/{k}{end}")
            v, a = (s.volume / r["v"] - 1 if r["v"] else 0), sum(f.area for f in s.faces) / r["a"] - 1
        return k + end, len(s.solids) == r["solids"] and max(abs(v), abs(a)) < 1e-6, f"dV {v:+.1e} dA {a:+.1e} " + "; ".join(str(w.message)[:90] for w in W)
    except Exception as e:
        return k + end, False, f"{type(e).__name__}: {str(e)[:140]}"


if __name__ == "__main__":
    ref, bad = json.load(open(f"{here}/out/ref.json"))["shapes"], 0
    jobs = [(k, r, end) for k, r in ref.items() for end in (".step", "-186.igs", "-144.igs", "-143.igs")]
    with multiprocessing.Pool(3) as p:
        for k, ok, t in p.imap_unordered(run, jobs):
            bad += not ok
            if not ok or "-v" in sys.argv:
                print("ok  " if ok else "FAIL", f"{k:27s}", t, flush=True)
    print(f"{len(jobs) - bad} of {len(jobs)} exports come back unchanged")
    sys.exit(bad > 0)
