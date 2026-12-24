"""structCAD side of the checks of colours, names, layers, assemblies and shaded models: writes out/models/* and ref.json, read by occt_models.py."""
import json
import os
import sys
from math import pi
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc  # noqa: E402
from structcad.tess import tessellate  # noqa: E402
out = os.path.join(here, "out", "models")
os.makedirs(out, exist_ok=True)

m = sc.Model()
plate = (m.box(40, 20, 5).tag("plate").tag("layer=structure") - m.cylinder(2, 5, origin=(10, 10, 0)).tag("hole").tag("color=#c03020"))
bolt = m.cylinder(2, 20).tag("bolt").tag("color=#2060c0").tag("layer=fasteners")
sheet = m.rect(10, 5).tag("flag")
sub = sc.Assembly("pair").add(bolt, "left", at=(0, 0, 0)).add(bolt, "right", at=(10, 0, 0), angle=pi / 3, axis=(1, 1, 0))
A = sc.Assembly("frame").add(plate, "plate").add(sub, "pair", at=(5, 5, 5), angle=pi / 2, axis=(0, 0, 1)).add(sheet, "Fl\u00e4che", at=(0, 0, 30))
ref = {}
for u in ("mm", "in", "m"):
    A.export(f"{out}/frame-{u}.step", units=u)
    A.export(f"{out}/frame-{u}.igs", units=u)
ref["frame"] = dict(v=plate.volume + 2 * bolt.volume, a=sum(f.area for s in (plate, bolt, bolt, sheet) for f in s.faces), solids=3, bolts=[(M @ [0, 0, 10, 1])[:3].tolist() for s, _, M in A.placed() if s is bolt],
                    colors={"hole": "#c03020", "bolt": "#2060c0"}, layers=["structure", "fasteners"], products=["frame", "pair", "plate", "left", "Fl\u00e4che"])
bump = m.nurbs_face([[(x, y, 1 if 0 < x < 3 and 0 < y < 3 else 0) for y in range(4)] for x in range(4)])
S = {"box": m.box(3, 2, 1), "ball": m.sphere(1.5), "cone": m.cone(1, 0, 3), "torus": m.torus(3, 1), "fillet": m.box(4, 3, 1).fillet(.2), "T": m.cylinder(1, 6, origin=(0, 0, -3)) + m.cylinder(.6, 3, axis=(1, 0, 0)),
     "bump": bump, "plate": plate, "small": m.sphere(1.5e-3), "large": m.torus(3e3, 1e3), "assembly": A}
ref["shaded"] = {}
for k, s in S.items():
    P = s.placed() if isinstance(s, sc.Assembly) else [(s, k, np.eye(4))]
    size = np.linalg.norm(np.subtract(*s.bbox))
    for ext in ("glb", "gltf", "obj", "wrl"):
        s.export(f"{out}/{k}.{ext}", deflection=size / 1000)
    F = [tessellate(q, size / 1000) for q, _, _ in P]
    ref["shaded"][k] = dict(size=float(size), triangles=sum(len(t) for f in F for _, t, _, _ in f.faces), v=0.0 if k == 'assembly' else sum(q.volume for q, _, _ in P if q.solids), a=sum(f.area for q, _, _ in P for f in q.faces),
                            deviation=max(f.deviation for f in F), box=[np.concatenate([f.nodes @ M[:3, :3].T + M[:3, 3] for f, (_, _, M) in zip(F, P)]).__getattribute__(q)(0).tolist() for q in ('min', 'max')])
json.dump(ref, open(f"{out}/ref.json", "w"), indent=1)
print({k: (r["triangles"], f"{r['deviation'] / r['size']:.1e}") for k, r in ref["shaded"].items()})
