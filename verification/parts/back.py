"""Reads the STEP files that OpenCASCADE wrote from those of structCAD: number of solids, volume and area against the values before the export."""
import glob
import json
import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
try:
    import structcad as sc
except ImportError:
    sys.path.insert(0, os.path.join(here, "..", "..", "python"))
    import structcad as sc

files, bad = sorted(glob.glob(here + "/out/*_occ.step")), 0
for f in files:
    with open(f.replace("_occ.step", ".json")) as g:
        V, A = json.load(g)
    s = sc.Model().read_step(f)
    good = len(s.solids) == 1 and not s.check() and abs(s.volume/V - 1) < 1e-7 and abs(s.area/A - 1) < 1e-7
    bad += not good
    if not good:
        print(f"differs {os.path.basename(f)}: solids {len(s.solids)}, volume {s.volume/V - 1:.1e}, area {s.area/A - 1:.1e}, {s.check()[:1]}")
print(len(files) - bad, "of", len(files), "come back")
sys.exit(bad > 0)
