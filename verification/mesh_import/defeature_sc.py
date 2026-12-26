"""Removal of features by structCAD; writes the parts as STEP files, with the volumes, for defeature_occ.py: python defeature_sc.py folder"""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))
import structcad as sc

out = Path(sys.argv[1])
out.mkdir(exist_ok=True)
m = sc.Model()
slab = m.box(40, 30, 10)
grid = m.box(200, 200, 10)
for i in range(10):
    for j in range(10):
        grid = grid - m.cylinder(4, 10, origin=(10 + 20 * i, 10 + 20 * j, 0))
rib = (slab + m.box(4, 30, 20, origin=(10, 0, 10))).unify()
boss = slab + m.cylinder(6, 8, origin=(20, 15, 10))
# name: part, faces that stay, volume without the features
cases = {
    "hole": (slab - m.cylinder(4, 10, origin=(20, 15, 0)), lambda f: f.type == "plane", 12000),
    "round top": (slab.fillet(2, lambda e: e.midpoint[2] > 9.9), lambda f: f.type == "plane", 12000),
    "all rounded": (slab.fillet(2), lambda f: f.type == "plane", 12000),
    "all chamfered": (slab.chamfer(2), lambda f: f.area > 110, 12000),
    "rib rounded": (rib.fillet(1.5), lambda f: f.type == "plane", rib.volume),
    "boss": (boss, lambda f: f.centroid[2] < 10.1 and f.type == "plane", 12000),
    "100 holes": (grid, lambda f: f.type == "plane", 400000),
}
todo = {}
for name, (s, stays, V) in cases.items():
    file = name.replace(" ", "_") + ".step"
    s.export(str(out / file))
    t = min_t = 1e9
    for _ in range(3):
        t = time.perf_counter()
        r = s.defeature(lambda f: not stays(f))
        min_t = min(min_t, time.perf_counter() - t)
    todo[name] = dict(file=file, volume=V, points=[f.centroid for f in s.faces if not stays(f)])
    print(f"{name:14s} {1e3 * min_t:8.1f} ms, volume / exact - 1 = {r.volume / V - 1:.1e}, {len(s.faces)} -> {len(r.faces)} faces, defects {len(r.check())}")
(out / "cases.json").write_text(json.dumps(todo))
