"""Rewrites the STEP files of make_occ.py as IGES with OpenCASCADE: <name>-0.igs with trimmed surfaces (144), <name>-1.igs with solids (186)."""
import glob
import os
from OCC.Core.IGESControl import IGESControl_Controller, IGESControl_Writer
from OCC.Core.STEPControl import STEPControl_Reader

d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
os.makedirs(d + "/iges", exist_ok=True)
IGESControl_Controller.Init()
n = 0
for p in sorted(glob.glob(d + "/*.step")):
    r = STEPControl_Reader()
    r.ReadFile(p)
    r.TransferRoots()
    s = r.OneShape()
    for mode in (0, 1):
        w = IGESControl_Writer("MM", mode)
        w.AddShape(s)
        w.ComputeModel()
        n += w.Write(f"{d}/iges/{os.path.basename(p)[:-5]}-{mode}.igs")
print(n, "files")
