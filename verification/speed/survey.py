"""Time and memory of ordinary parts and calls over the whole public interface, each at two or three sizes. To run before each publication: does anything take 1.5 times as long as before?

    python survey.py [words]                    # one version: time, memory, growth with the size, the slowest
    python survey.py [words] --old OLD          # OLD: another working copy with its built library; the exit code is 1 if something got slower, needs more memory, or fails now
    python survey.py --missing                  # methods of Model, Shape and FEMesh that no case calls

Options: --jobs N (6 processes), --limit S (10: seconds for one call), --spend S (0.2: a call is repeated until its runs took so long together), --over Q (1.5),
--sizes K (only the K smallest sizes of each case), --json FILE (all numbers). words: only cases whose topic or name contains one of them.

bench.py measures few tasks well and compares them with OCCT; this survey is wide and coarse. Each run is a fork of a process that has the prepared parts, so it starts
from nothing, and its peak memory is that of the call alone. The time is processor time on one thread, the best of the runs; both versions take turns. What exceeds the limit is
measured again with more runs before it is reported. Also compared are the results: volume, numbers of faces and edges, nodes and cells of meshes."""
import argparse
import json
import math
import os
import queue
import re
import select
import subprocess
import sys
import tempfile
import threading
import time
here = os.path.dirname(os.path.abspath(__file__))
FLOOR_T, FLOOR_M = 1e-3, 16.                                 # seconds and MB: smaller differences are noise of a fork


def survey_cases():
    import survey_parts                                     # imports structcad, so only after the path is set
    return survey_parts.CASES


# ---- the process that calculates
def digest(r):
    """Numbers that describe a result, and how closely two versions must agree in them."""
    import numpy as np
    from structcad.api import Shape
    if r is None or isinstance(r, str):
        return [os.path.getsize(r)] if r and os.path.exists(r) else [], .02
    if isinstance(r, Shape):
        return [r.dim, len(r.solids), len(r.faces), len(r.edges), float(r.measure()["measure"])], 1e-9
    if hasattr(r, "nodes") and hasattr(r, "cells"):
        return [len(r.nodes), *(len(c) for c in r.cells.values()), float(np.abs(r.nodes).sum())], 1e-9
    if isinstance(r, dict):
        r = list(r.values())
    if isinstance(r, (list, tuple)):
        v = [x for q in r[:50] for x in digest(q)[0]]
        return [len(r), *v], 1e-9
    try:
        a = np.asarray(r, float)
        return [a.size, float(np.nansum(np.abs(a)))], 1e-9
    except (TypeError, ValueError):
        return [], 1e-9


def worker(root):
    sys.path[:0] = [os.path.join(root, "python"), here]
    out, src = os.fdopen(os.dup(1), "w"), os.fdopen(os.dup(0), "r")
    os.dup2(2, 1)
    import gc
    import warnings
    warnings.simplefilter("ignore")
    import numpy                                            # noqa: F401
    import structcad
    C = survey_cases()
    assert os.path.realpath(structcad.__file__).startswith(os.path.realpath(root) + os.sep)

    def say(**k):
        print(json.dumps(k), file=out, flush=True)

    def attempt(f):
        try:
            return f(), None
        except Exception as x:
            return None, f"{type(x).__name__}: {x}"[:300]

    def split(f):                                           # f() in a fork; the answer is printed by the fork
        p = os.fork()
        if not p:
            try:
                f()
            finally:
                out.flush()
                os._exit(0)
        return os.waitpid(p, 0)[1]

    def run(g):
        import resource                                      # not on Windows, as the forks

        def once():
            peak = lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024   # begins at the present size in a new fork
            m, t = peak(), time.process_time()
            r, error = attempt(lambda: next(g, None))
            t, m = time.process_time() - t, peak() - m
            (v, tol), late = attempt(lambda: digest(r)) if not error else (([], 0), None) or (([], 0), None)
            say(t=t, m=m, v=v, tol=tol, error=error or late)
        return once

    def hold(key, n):
        g = C[key][1](structcad.Model(), n)
        _, error = attempt(lambda: next(g))
        gc.collect()
        gc.freeze()
        say(error=error)
        for line in src:
            if json.loads(line) is None:
                return say()                                # every line has its answer: two lines at once would both be read by this fork
            if split(run(g)):
                say(error="the process died")
    for line in src:
        q = json.loads(line)
        if q is not None and split(lambda: hold(*q)):
            say(error="the process died in the preparation")


class Slot:
    """One process of one version; started again after a call that took too long."""

    def __init__(self, root):
        self.root, self.p = root, None

    def ask(self, q, limit):
        if self.p is None:
            self.p = subprocess.Popen([sys.executable, os.path.abspath(__file__), "--worker", self.root], stdin=subprocess.PIPE, stdout=subprocess.PIPE, start_new_session=True,
                                      env={**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}, stderr=subprocess.DEVNULL)
            limit += 20                                     # the start itself
        self.p.stdin.write((json.dumps(q) + "\n").encode())
        self.p.stdin.flush()
        if not select.select([self.p.stdout], [], [], limit)[0]:
            self.stop()
            return {"error": f"over {limit:g} s", "late": True}
        s = self.p.stdout.readline()
        if not s:
            self.stop()
            return {"error": "the process died"}
        return json.loads(s)

    def stop(self):
        if self.p:
            os.killpg(self.p.pid, 9)
            self.p.wait()
            self.p = None


def measure(slots, key, n, limit, spend, least=2):
    """For each version {t, m, v, error}: best time, smallest peak."""
    R = [dict(t=None, m=None, v=None, tol=0, error=None) for _ in slots]
    ready = []
    for s, r in zip(slots, R):
        a = s.ask([key, n], 3 * limit)
        r["error"] = a.get("error") and "preparation: " + a["error"]
        ready.append(not a.get("late"))
    used, count = [0.] * len(slots), 0
    while count < least or max(used) < spend and count < 40:
        for i in range(len(slots))[::-1 if count % 2 else 1]:
            r = R[i]
            if r["error"]:
                continue
            a = slots[i].ask(1, 3 * limit if len(slots) > 1 else limit)
            ready[i] = not a.get("late")
            if a.get("error"):
                r["error"] = a["error"]
                r["t"] = a.get("t")
                continue
            used[i] += a["t"]
            r.update(t=min(a["t"], r["t"] or 1e9), m=min(a["m"], r["m"] if r["m"] is not None else 1e9), v=a["v"], tol=a["tol"])
        count += 1
        if all(r["error"] for r in R) or max(used) > 2 * spend and count >= 1 and least == 2:
            break
    for s, k in zip(slots, ready):
        if k and s.p:
            s.ask(None, 5)
    return R


def verdicts(r, over):
    """What is worse in the second of two results."""
    a, b = r
    if a["error"] or b["error"]:
        return ["fails now"] if b["error"] and not a["error"] else []
    w = []
    if b["t"] > over * a["t"] and b["t"] - a["t"] > FLOOR_T:
        w.append("time")
    if b["m"] > over * a["m"] and b["m"] - a["m"] > FLOOR_M:
        w.append("memory")
    if len(a["v"]) != len(b["v"]) or any(abs(x - y) > b["tol"] * max(abs(x), abs(y), 1e-9) for x, y in zip(a["v"], b["v"])):
        w.append("result")
    return w


def main(o):
    T0 = time.time()
    roots = ([os.path.abspath(o.old)] if o.old else []) + [os.path.abspath(os.path.join(here, "..", ".."))]
    sys.path[:0] = [os.path.join(roots[-1], "python"), here]
    C = {k: c for k, c in survey_cases().items() if not o.words or any(w.lower() in f"{c[0]} {k}".lower() for w in o.words)}
    jobs, res = queue.Queue(), {}
    # the large sizes first, so that no long one is left at the end
    for k, n in sorted(((k, n) for k, c in C.items() for n in c[2][:o.sizes]), key=lambda q: -C[q[0]][2].index(q[1])):
        jobs.put((k, n))

    def work():
        slots = [Slot(r) for r in roots]
        try:
            while True:
                k, n = jobs.get_nowait()
                r = measure(slots, k, n, o.limit, o.spend)
                if len(r) == 2 and set(verdicts(r, .85 * o.over)) & {"time", "memory"}:
                    q = measure(slots, k, n, o.limit, 6 * o.spend, 5)
                    r = [{**x, "t": min(x["t"], y["t"]), "m": min(x["m"], y["m"])} if not x["error"] and not y["error"] else y for x, y in zip(r, q)]
                res[k, n] = r
        except queue.Empty:
            pass
        finally:
            for s in slots:
                s.stop()
    W = [threading.Thread(target=work) for _ in range(o.jobs)]
    for w in W:
        w.start()
    for w in W:
        w.join()
    two = len(roots) == 2
    show = lambda r: "failed" if r["error"] else f"{r['t'] * 1e3:.1f}"
    print(f"{'':52s}{'size':>7s}" + (f"{'old ms':>10s}" if two else "") + f"{'ms':>10s}" + (f"{'new/old':>9s}{'old MB':>8s}" if two else "") + f"{'MB':>8s}{'growth':>8s}")
    topic, table = None, []
    for k, c in C.items():
        if c[0] != topic:
            topic = c[0]
            print(topic)
        last = None
        for n in c[2][:o.sizes]:
            r = res[k, n]
            a, b = r[0], r[-1]
            g = math.log(b["t"] / last[1]) / math.log(n / last[0]) if last and not b["error"] and b["t"] > 2e-3 else None
            last = (n, max(b["t"], 1e-4)) if not b["error"] else None
            bad = verdicts(r, o.over) if two else []
            q = f"{b['t'] / a['t']:9.2f}{a['m']:8.0f}" if two and not a["error"] and not b["error"] else " " * 17 if two else ""
            print(f"  {k[:50]:50s}{n:7g}" + (f"{show(a):>10s}" if two else "") + f"{show(b):>10s}{q}" + (" " * 8 if b["error"] else f"{b['m']:8.0f}") + (f"{g:8.2f}" if g else " " * 8)
                  + ("  << " + ", ".join(bad) if bad else "") + (f"  {b['error'][:150]}" if b["error"] else ""))
            table.append(dict(topic=topic, case=k, n=n, growth=g, new=b, old=a if two else None, bad=bad))
    if o.json:
        with open(o.json, "w") as f:
            json.dump(table, f, indent=0)
    ok = [t for t in table if not t["new"]["error"]]
    print(f"\n{len(C)} cases, {len(table)} runs, {time.time() - T0:.0f} s")
    print("\nSlowest: " + "; ".join(f"{t['case']} | {t['n']:g}: {t['new']['t']:.2f} s" for t in sorted(ok, key=lambda t: -t["new"]["t"])[:12] if t["new"]["t"] > .3))
    print("\nGrowing faster than n^1.3 (over 20 ms): " + "; ".join(f"{t['case']} | {t['n']:g}: {t['growth']:.1f}" for t in ok if t["growth"] and t["growth"] > 1.3 and t["new"]["t"] > .02))
    failed = [t for t in table if t["new"]["error"]]
    if failed:
        print("\nFailed: " + "; ".join(f"{t['case']} | {t['n']:g}" for t in failed))
    if two:
        worse = [t for t in table if set(t["bad"]) - {"result"}]
        print(f"\nOver {o.over:g} times the time or memory, or failing now: {len(worse) or 'none'}")
        for t in worse:
            a, b = t["old"], t["new"]
            print(f"  {t['case']} | {t['n']:g}: " + (b["error"] if b["error"] else f"{a['t'] * 1e3:.1f} -> {b['t'] * 1e3:.1f} ms, {a['m']:.0f} -> {b['m']:.0f} MB"))
        other = [t for t in table if "result" in t["bad"]]
        print("Other results (to be explained, no failure by itself): " + ("; ".join(f"{t['case']} | {t['n']:g}" for t in other) or "none"))
        return bool(worse)
    return 0


def missing():
    import inspect
    sys.path[:0] = [os.path.join(here, "..", "..", "python")]
    from structcad import api, mesh
    with open(os.path.join(here, "survey_parts.py"), encoding="utf-8") as f:
        s = f.read()
    for c in (api.Model, api.Shape, mesh.FEMesh):
        print(c.__name__ + ":", ", ".join(k for k, f in vars(c).items() if k[0] != "_" and (inspect.isfunction(f) or isinstance(f, property)) and not re.search(rf"\.{k}\b", s)) or "none")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        there = os.path.abspath(sys.argv[2])
        with tempfile.TemporaryDirectory() as d:            # the files that the cases write
            os.chdir(d)
            worker(there)
        sys.exit()
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("words", nargs="*")
    p.add_argument("--old")
    p.add_argument("--jobs", type=int, default=6)
    p.add_argument("--limit", type=float, default=10.)
    p.add_argument("--spend", type=float, default=.2)
    p.add_argument("--over", type=float, default=1.5)
    p.add_argument("--sizes", type=int, default=3)
    p.add_argument("--json")
    p.add_argument("--missing", action="store_true")
    o = p.parse_args()
    sys.exit(missing() if o.missing else main(o))
