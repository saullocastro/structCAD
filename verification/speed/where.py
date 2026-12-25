"""Where the time of one structCAD case of bench.py goes: instructions of its timed step alone, by kernel function, with callgrind.

    python where.py "name of the case" [lines]        # e.g. "hole rims rounded | 10"; about 50 times slower than the case

The share is inclusive: a function counts together with those that it calls. The reading cases need a file of OCCT in out/; if it is missing it is written first, by the python of the
environment OCCT_ENV (default ~/miniconda3/envs/structcad_ref)."""
import gc
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
if len(sys.argv) > 2 and sys.argv[1] == "--inside":
    import bench
    bench.tmp = os.getcwd()
    c = next(c for c in bench.cases() if c.key == sys.argv[2] and c.only in (None, "sc"))
    k = bench.sc()
    k.fresh()
    a = c.prep(k)
    gc.collect()
    gc.disable()
    switch = lambda s: subprocess.run(["callgrind_control", "-i", s, str(os.getpid())], stdout=subprocess.DEVNULL, check=True)
    switch("on")
    t = time.perf_counter()
    c.run(k, a)
    switch("off")
    os._exit(0)
if len(sys.argv) > 2 and sys.argv[1] == "--write":           # python with pythonocc: the file for a reading case
    import bench
    bench.tmp = os.getcwd()
    c = next(c for c in bench.cases() if c.key == sys.argv[2])
    k = bench.occ()
    os.makedirs(bench.out, exist_ok=True)
    p = c.run(k, c.prep(k))
    shutil.copy(p, os.path.join(bench.out, os.path.basename(p)))
    os._exit(0)
name, lines = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 25
with tempfile.TemporaryDirectory() as d:
    run = lambda *a: subprocess.run([*a, name], cwd=d, stderr=open(f"{d}/log", "w")).returncode
    inside = lambda: run("valgrind", "--tool=callgrind", "--instr-atstart=no", "--callgrind-out-file=o.cg", sys.executable, os.path.abspath(__file__), "--inside")
    bad = inside()
    if bad and "FileNotFoundError" in open(f"{d}/log").read() and ", read" in name:
        env = os.path.expanduser(os.environ.get("OCCT_ENV", "~/miniconda3/envs/structcad_ref"))
        bad = subprocess.run([f"{env}/bin/python", os.path.abspath(__file__), "--write", name.replace(", read", ", write")], cwd=d, stderr=open(f"{d}/log", "w")).returncode or inside()
    if bad:
        sys.exit(f"{name}: the run failed\n" + "".join(open(f"{d}/log").readlines()[-12:]))
    r = subprocess.run(["callgrind_annotate", "--inclusive=yes", "--threshold=100", "o.cg"], cwd=d, stdout=subprocess.PIPE, universal_newlines=True).stdout
rows, seen = [], set()
total = next(int(m[1].replace(",", "")) for m in (re.match(r"\s*([\d,]+).*PROGRAM TOTALS", x) for x in r.splitlines()) if m)
for x in r.splitlines():
    m = re.match(r"\s*([\d,]+)\s+(?:\([^)]*\)\s+)?\S*?:(.*)", x)
    if m and "PROGRAM" not in x:
        f = re.sub(r"\[.*|std::allocator<[^>]*>|\(anonymous namespace\)::|'\d+", "", m[2])
        f = re.sub(r"\(.*", "", f).strip()                 # without the arguments
        if f not in seen and "sc::" in f and "pybind11" not in f:
            seen.add(f)
            rows.append((int(m[1].replace(",", "")) / total, f))
print(f"{name}: {total / 1e6:.0f} million instructions")
for s, f in rows[:lines]:
    print(f"{100 * s:6.1f} %  {f[:110]}")
