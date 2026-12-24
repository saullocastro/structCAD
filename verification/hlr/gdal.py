"""DXF files read by GDAL (`ogrinfo`), which knows nothing of structCAD: length of the visible sharp lines and outlines against the projection."""
import os
import re
import subprocess
import sys
import numpy as np
from shapes import VIEWS, shapes
part, parts = map(int, sys.argv[1].split("/")) if len(sys.argv) > 1 else (1, 1)
here = os.path.dirname(os.path.abspath(__file__))
bad = n = 0
for j, (name, f) in enumerate(shapes()):
    if j % (6 * parts) != 6 * (part - 1):
        continue
    s = f()
    for v in ("front", "iso"):
        p = s.project(*VIEWS[v])
        path = p.export(os.path.join(here, "out", f"p{part}.dxf"))
        r = subprocess.run(["ogrinfo", "-ro", "-al", path], stdout=subprocess.PIPE, check=True).stdout.decode()
        L = {}
        for layer, w in re.findall(r"Layer \(String\) = (\w+)\n.*?LINESTRING (?:Z )?\((.*?)\)", r, re.S):
            q = np.array([[float(x) for x in t.split()[:2]] for t in w.split(",")])
            L[layer] = L.get(layer, 0) + np.linalg.norm(np.diff(q, axis=0), axis=1).sum()
        for layer, want in (("VISIBLE", p.length("sharp")), ("OUTLINE", p.length("outline")), ("HIDDEN", p.length(("sharp", "outline"), False))):
            n += 1
            if abs(L.get(layer, 0) - want) > 1e-3 * p._d.size + 2e-3 * want:          # GDAL divides arcs into chords of 4 degrees
                bad += 1
                print("DIFFERS", name, v, layer, L.get(layer, 0), want)
print(f"{n - bad} of {n} lengths agree")
