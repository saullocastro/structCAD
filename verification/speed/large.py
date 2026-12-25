"""Time and memory of large models: large.py OUT.json [model ...] [--only=task,...] [--max=N]. One process per model and size; see large_occ.py for OCCT and large_table.py."""
import json
import os
import resource
import subprocess
import sys
import tempfile
import time
import warnings
import numpy as np

SIZES = {"holes": (10, 100, 1000, 3000), "stiffeners": (10, 30, 100, 300), "boxes": (3, 6, 12, 24), "lattice": (2, 3, 5, 8)}


def holes(m, n):
    k = int(np.ceil(np.sqrt(n)))
    return m.box(10*k, 10*(-(-n // k)), 4) - m.collect([m.cylinder(m["r"], 6, origin=(10*(i % k) + 5, 10*(i // k) + 5, -1)) for i in range(n)])


def stiffeners(m, n):
    return m.fuse([m.box(10*n, 60, 1)] + [m.box(m["r"]/3, 60, 6, origin=(10*i + 4.5, 0, 1)) for i in range(n)])


def boxes(m, n):
    return m.fuse([m.box(m["r"]/3*1.2, 1.2, 1, origin=(i, j, 0)) for i in range(n) for j in range(n)])


def lattice(m, n):
    a, w = 10*n, m["r"]/3*2
    return m.fuse([m.box(*[(a + 2 if q == d else w) for q in range(3)], origin=tuple(-1 if q == d else 10*p[(q - d) % 3 - 1] + 4 for q in range(3)))
                   for d in range(3) for p in np.ndindex(n, n)])


def one(model, n, only):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
    import structcad as sc
    warnings.simplefilter("ignore")
    m, R, s = sc.Model(r=3.), {}, None

    def run(name, f):
        if only and name not in only and name != "build":
            return
        t = time.perf_counter()
        f()
        R[name] = time.perf_counter() - t
        print(json.dumps([model, n, name, R[name], resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024]), flush=True)

    def build():
        nonlocal s
        s = globals()[model](m, n)
    path = tempfile.mktemp(suffix=".step")
    h = {"holes": 5, "stiffeners": 5, "boxes": .5, "lattice": 3}[model]
    run("build", build)
    print(json.dumps([model, n, "faces", len(s.faces), 0]), json.dumps([model, n, "volume", s.volume, 0]), sep="\n")
    s = globals()[model](sc.Model(r=3.), n) if not only else s
    run("properties", lambda: s.measure())
    run("tessellate", lambda: s.tessellate())
    run("write", lambda: s.export(path))
    if os.path.exists(path):
        run("read", lambda: sc.Model().read_step(path))
        os.remove(path)
    run("rebuild", lambda: s.rebuild(r=3.1))
    run("surface mesh", lambda: s._surface(h) if hasattr(s, "_surface") else sc._core.make_mesh(s.model._m, s._b, options(sc, h)))
    run("solid mesh", lambda: s.mesh(h))


def options(sc, h):
    o = sc._core.MeshOpts()
    o.size, o.angle, o.growth, o.inner, o.min_size, o.surface_only, o.sweep = float(h), .35, 1.35, 1.25, -1., True, False
    return o


if __name__ == "__main__":
    a, o = [x for x in sys.argv[1:] if x[:2] != "--"], dict(x[2:].split("=") for x in sys.argv[1:] if x[:2] == "--" and "=" in x)
    only = o["only"].split(",") if "only" in o else None
    if a[0] == "one":
        one(a[1], int(a[2]), only)
        sys.exit()
    R = []
    for model in a[1:] or SIZES:
        for n in SIZES[model]:
            if n > int(o.get("max", 10**9)):
                continue
            p = subprocess.Popen([sys.executable, __file__, "one", model, str(n)] + [x for x in sys.argv if x.startswith("--only")], stdout=subprocess.PIPE, text=True)
            try:
                out = p.communicate(timeout=float(o.get("limit", 60)))[0]
            except subprocess.TimeoutExpired:
                p.kill()
                out = p.communicate()[0]
                print(f"{model} {n}: stopped after {o.get('limit', 60)} s", flush=True)
            R += [json.loads(x) for x in out.splitlines() if x[:1] == "["]
            json.dump(R, open(a[0], "w"))
