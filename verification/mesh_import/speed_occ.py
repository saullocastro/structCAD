"""The same files read by OCCT (Python of the reference environment): python speed_occ.py folder"""
import sys
import time
from pathlib import Path

from OCC.Core.RWGltf import RWGltf_CafReader
from OCC.Core.RWStl import rwstl
from OCC.Core.StlAPI import StlAPI_Reader
from OCC.Core.Message import Message_ProgressRange
from OCC.Core.TCollection import TCollection_AsciiString, TCollection_ExtendedString
from OCC.Core.TDocStd import TDocStd_Document
from OCC.Core.TopoDS import TopoDS_Shape

d = Path(sys.argv[1])


def run(name, f):
    t = time.perf_counter()
    try:
        r = f()
    except Exception as e:
        r = repr(e)[:120]
    print(f"{name}: {time.perf_counter() - t:.2f} s, {r}", flush=True)


def stl_shape(p):
    s = TopoDS_Shape()
    return StlAPI_Reader().Read(s, str(p))


def tri(p):
    q = rwstl.ReadFile(str(p))
    return f"{q.NbTriangles()} triangles, {q.NbNodes()} points"


def gltf(p):
    r = RWGltf_CafReader()
    r.SetDocument(TDocStd_Document(TCollection_ExtendedString("x")))
    return r.Perform(TCollection_AsciiString(str(p)), Message_ProgressRange())


run("RWStl binary (one triangulation)", lambda: tri(d / "big.stl"))
run("RWStl ASCII (one triangulation)", lambda: tri(d / "big_ascii.stl"))
run("RWGltf GLB", lambda: gltf(d / "big.glb"))
if len(sys.argv) > 2:
    run("StlAPI_Reader binary (a face per triangle)", lambda: stl_shape(d / "big.stl"))
