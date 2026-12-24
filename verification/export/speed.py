"""Time of the writers for shapes of ../import, structCAD or OpenCASCADE, whichever this Python has: STEP, IGES (186) and triangles with glTF. Reading the
source is not counted. speed.py"""
import os
import sys
import time
import warnings
here = os.path.dirname(os.path.abspath(__file__))
SRC, OUT = os.path.join(here, "..", "import", "out"), os.path.join(here, "out")
NAMES = ["sphere-drilled", "torus", "fillet-box", "bool-box+cyl-boss", "bool-torusandsphere", "nurbs-sphere", "hollow-loft", "loft-hollow"]
NAMES = [n for n in NAMES if os.path.exists(f"{SRC}/{n}.step")]
os.makedirs(OUT, exist_ok=True)
warnings.simplefilter("ignore")


def best(f, n=3):
    """Shortest of n runs, each on fresh data; ms."""
    r = []
    for _ in range(n):
        s, size = load(k)
        t = time.perf_counter()
        f(s, size)
        r.append(time.perf_counter() - t)
    return 1e3 * min(r)


try:
    from OCC.Core.IGESControl import IGESControl_Writer
    from OCC.Core.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer
    from OCC.Core.BRepMesh import BRepMesh_IncrementalMesh
    from OCC.Core.Bnd import Bnd_Box
    from OCC.Core.BRepBndLib import brepbndlib
    who = "OCCT"

    def load(k):
        r = STEPControl_Reader()
        r.ReadFile(f"{SRC}/{k}.step")
        r.TransferRoots()
        s, b = r.OneShape(), Bnd_Box()
        brepbndlib.Add(s, b)
        return s, b.SquareExtent()**.5

    def step(s, size):
        w = STEPControl_Writer()
        w.Transfer(s, STEPControl_AsIs)
        w.Write(f"{OUT}/speed.step")

    def iges(s, size):
        w = IGESControl_Writer("MM", 1)
        w.AddShape(s)
        w.ComputeModel()
        w.Write(f"{OUT}/speed.igs")

    def triangles(s, size):
        BRepMesh_IncrementalMesh(s, size / 500, False, 0.35, False)
except ImportError:
    sys.path.insert(0, os.path.join(here, "..", "..", "python"))
    import numpy as np
    import structcad as sc
    from structcad.gltf import tessellate
    who = "structCAD"

    def load(k):
        s = sc.Model().read_step(f"{SRC}/{k}.step")
        return s, float(np.linalg.norm(np.subtract(*s.bbox)))

    def step(s, size):
        s.export(f"{OUT}/speed.step")

    def iges(s, size):
        s.export(f"{OUT}/speed.igs")

    def triangles(s, size):
        tessellate(s, size / 500, 0.35)
print(f"{who:28s}   STEP   IGES  triangles  [ms]")
for k in NAMES:
    print(f"{k:28s} {best(step):6.1f} {best(iges):6.1f} {best(triangles):6.1f}", flush=True)
