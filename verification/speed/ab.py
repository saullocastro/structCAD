"""Two versions of structCAD, or structCAD and OCCT, case by case: one process for each, on one core, that take turns. So a change of the load or of the clock meets both.

    python ab.py OLD [words] [--spend S] [--core N] [--all]     # OLD: another working copy with its built library, or the word occt; words: only the cases with one of these names, or with one of them in the name

Printed are the best and the median times, the quotient of the best times, and the largest relative difference of the results: volume and area of solids, all values
of the other cases. S (default 2): seconds for each case. --all: with the cases that OCCT cannot do; two versions of structCAD
are compared with these anyway, but for the moved meshes.
OCCT runs with the python of the environment OCCT_ENV (default ~/miniconda3/envs/structcad_ref); its results are not compared here (bench.py does that)."""
import json
import os
import shutil
import subprocess
import sys
import tempfile
here = os.path.dirname(os.path.abspath(__file__))
OCCT = "occt"


def worker(root):
    """Answers every line on the input: a list with the name of a case gives a time in seconds, with "v" behind it the values. By name, as the two versions can have different cases."""
    sys.path.insert(0, here if root == OCCT else os.path.join(root, "verification", "speed"))
    import gc

    import numpy as np
    import bench
    out = os.fdopen(os.dup(1), "w")
    os.dup2(2, 1)                                           # what the kernel prints must not disturb the answers
    with tempfile.TemporaryDirectory() as bench.tmp:
        C, k = {c.key: c for c in bench.cases()}, bench.occ() if root == OCCT else bench.sc()
        assert root == OCCT or os.path.realpath(sys.modules["structcad"].__file__).startswith(os.path.realpath(root) + os.sep)
        gc.collect()
        gc.freeze()
        for line in sys.stdin:
            q = json.loads(line)
            try:
                c = C[q[0]]
                k.fresh()
                a = c.prep(k)
                s, t, _ = bench.clock(lambda: c.run(k, a))
                if len(q) > 1 and root == OCCT:
                    if c.kind == "file":                    # the file for the reading cases
                        shutil.copy(s, bench.out)
                    r = []
                elif len(q) > 1:
                    if c.kind == "file":
                        k.fresh()
                        s = k.read(s)
                    r = ([k.volume(s), k.area(s)] if c.kind in ("solid", "file") else [k.area(s)] if c.kind == "area" else np.asarray(s[0]).ravel().tolist() if c.kind == "measures"
                         else [float(x) for x in k.facet_volume(s)] if c.kind == "triangles" else [float(x) for x in np.ravel(k.mesh_error(s))] if c.kind == "mesh" else np.ravel(c.after(k, s) if c.after else s).tolist())
                else:
                    r = t / c.inner
            except Exception as x:
                r = f"{type(x).__name__}: {x}"
            print(json.dumps(r), file=out, flush=True)


def main(old, words, spend, core, every):
    os.sched_setaffinity(0, {core})
    exact, there = (os.path.join(r, "out", "exact.json") for r in (here, os.path.join(os.path.abspath(old), "verification", "speed")))
    if old != OCCT and os.path.exists(exact) and not os.path.exists(there):  # made by exact.py and not versioned: a fresh copy lacks it
        os.makedirs(os.path.dirname(there), exist_ok=True)
        shutil.copy(exact, there)
    sys.path.insert(0, here)
    import bench
    env = os.path.expanduser(os.environ.get("OCCT_ENV", "~/miniconda3/envs/structcad_ref"))
    W = [subprocess.Popen([p, os.path.abspath(__file__), "--worker", r], stdin=subprocess.PIPE, stdout=subprocess.PIPE, universal_newlines=True)
         for p, r in ((f"{env}/bin/python", OCCT) if old == OCCT else (sys.executable, os.path.abspath(old)), (sys.executable, os.path.join(here, "..", "..")))]

    def ask(w, *q):
        print(json.dumps(q), file=w.stdin, flush=True)
        return json.loads(w.stdout.readline())
    print(f"{'ms':50s}{'old':>10s}{'new':>10s}{'median':>10s}{'median':>10s}{'old/new':>9s}{'runs':>6s}  difference")
    keys = {c.key for c in bench.cases()}
    for c in bench.cases():
        if words and not any(w == c.key if w in keys else w in c.key for w in words) or c.only and not every and (old == OCCT or c.kind == "mesh"):
            continue
        v = [ask(w, c.key, "v") for w in W]
        T = [[], []]
        while sum(map(sum, T)) * c.inner < spend and len(T[0]) < 400 or len(T[0]) < 3:
            r = [ask(w, c.key) for w in (W if len(T[0]) % 2 else W[::-1])]
            r = r if len(T[0]) % 2 else r[::-1]
            if any(isinstance(x, str) for x in r):
                break
            for t, x in zip(T, r):
                t.append(x)
        if not T[0]:
            print(f"{c.key:50s}", v, flush=True)
            continue
        d = "" if old == OCCT else "different length" if len(v[0]) != len(v[1]) else f"{max((abs(a - b) / max(abs(a), 1e-3 * max(map(abs, v[0])), 1e-300) for a, b in zip(*v)), default=0):.1e}"
        b, m = [min(t) * 1e3 for t in T], [sorted(t)[len(t) // 2] * 1e3 for t in T]
        print(f"{c.key:50s}{b[0]:10.4f}{b[1]:10.4f}{m[0]:10.4f}{m[1]:10.4f}{b[0] / b[1]:9.2f}{len(T[0]):6d}  {d}", flush=True)
    for w in W:
        w.stdin.close()
        w.wait()


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        worker(sys.argv[2])
    else:
        a, opt = sys.argv[1:], {"--spend": "2", "--core": str(max(os.sched_getaffinity(0)))}
        every = "--all" in a
        a = [x for x in a if x != "--all"]
        for o in opt:
            if o in a:
                i = a.index(o)
                opt[o] = a[i + 1]
                del a[i:i + 2]
        if not a:
            sys.exit(__doc__)
        main(a[0], a[1:], float(opt["--spend"]), int(opt["--core"]), every)
