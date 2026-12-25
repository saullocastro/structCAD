"""The tasks of large.py by OCCT 8.0.1 (pythonocc), one processor: large_occ.py OUT.json [model ...] [--max=N] [--limit=s] [--parallel]. --parallel: Boolean and triangles on several threads. General fuse with several arguments and tools."""
import json
import os
import resource
import subprocess
import sys
import tempfile
import time
import numpy as np
from OCC.Core.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.BRepMesh import BRepMesh_IncrementalMesh
from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCC.Core.GProp import GProp_GProps
from OCC.Core.gp import gp_Ax2, gp_Dir, gp_Pnt
from OCC.Core.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer
from OCC.Core.TopTools import TopTools_ListOfShape
from large import SIZES

PARALLEL = "--parallel" in sys.argv
box = lambda a, b, c, o=(0, 0, 0): BRepPrimAPI_MakeBox(gp_Pnt(*map(float, o)), float(a), float(b), float(c)).Shape()


def boolean(op, a, b):
    f, A, B = op(), TopTools_ListOfShape(), TopTools_ListOfShape()
    A.Append(a)
    for x in b:
        B.Append(x)
    f.SetArguments(A)
    f.SetTools(B)
    f.SetRunParallel(PARALLEL)
    f.Build()
    return f.Shape()


def make(model, n, r=3.):
    if model == "holes":
        k = int(np.ceil(np.sqrt(n)))
        return boolean(BRepAlgoAPI_Cut, box(10*k, 10*(-(-n // k)), 4), [BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(10.*(i % k) + 5, 10.*(i // k) + 5, -1.), gp_Dir(0, 0, 1)), r, 6.).Shape() for i in range(n)])
    if model == "stiffeners":
        P = [box(10*n, 60, 1)] + [box(r/3, 60, 6, (10*i + 4.5, 0, 1)) for i in range(n)]
    elif model == "boxes":
        P = [box(r/3*1.2, 1.2, 1, (i, j, 0)) for i in range(n) for j in range(n)]
    else:
        a, w = 10*n, r/3*2
        P = [box(*[(a + 2 if q == d else w) for q in range(3)], tuple(-1 if q == d else 10*p[(q - d) % 3 - 1] + 4 for q in range(3))) for d in range(3) for p in np.ndindex(n, n)]
    return boolean(BRepAlgoAPI_Fuse, P[0], P[1:])


def one(model, n):
    def run(name, f):
        t = time.perf_counter()
        r = f()
        print(json.dumps([model, n, name, time.perf_counter() - t, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024]), flush=True)
        return r
    s = run("build", lambda: make(model, n))
    G = GProp_GProps()
    run("properties", lambda: [brepgprop.VolumeProperties(s, G, 1e-10), brepgprop.SurfaceProperties(s, GProp_GProps(), 1e-10)])
    print(json.dumps([model, n, "volume", G.Mass(), 0]))
    run("tessellate", lambda: BRepMesh_IncrementalMesh(s, .01 if model == "boxes" else .05, False, .35, PARALLEL))
    path = tempfile.mktemp(suffix=".step")
    sys.stdout.flush()
    keep, null = os.dup(1), os.open(os.devnull, os.O_WRONLY)

    def quiet(f):
        def g():
            os.dup2(null, 1)
            f()
            os.dup2(keep, 1)
        return g

    def write():
        w = STEPControl_Writer()
        w.Transfer(s, STEPControl_AsIs)
        w.Write(path)

    def read():
        r = STEPControl_Reader()
        r.ReadFile(path)
        r.TransferRoots()
        r.OneShape()
    run("write", quiet(write))
    run("read", quiet(read))
    os.remove(path)
    run("rebuild", lambda: make(model, n, 3.1))


if __name__ == "__main__":
    a, o = [x for x in sys.argv[1:] if x[:2] != "--"], dict(x[2:].split("=") for x in sys.argv[1:] if x[:2] == "--" and "=" in x)
    if a[0] == "one":
        one(a[1], int(a[2]))
        sys.exit()
    R = []
    for model in a[1:] or SIZES:
        for n in SIZES[model]:
            if n > int(o.get("max", 10**9)):
                continue
            p = subprocess.Popen([sys.executable, __file__, "one", model, str(n)] + ["--parallel"] * PARALLEL, stdout=subprocess.PIPE, text=True)
            try:
                out = p.communicate(timeout=float(o.get("limit", 60)))[0]
            except subprocess.TimeoutExpired:
                p.kill()
                out = p.communicate()[0]
                print(f"{model} {n}: stopped after {o.get('limit', 60)} s", flush=True)
            R += [json.loads(x) for x in out.splitlines() if x[:1] == "["]
            json.dump(R, open(a[0], "w"))
