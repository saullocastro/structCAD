"""Parts read back from triangles are written as STEP files, with the volumes and areas of the exact originals, for step_occ.py: python step_sc.py folder"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))
import structcad as sc

out = Path(sys.argv[1])
out.mkdir(exist_ok=True)


def plate(m):
    s = m.box(100, 60, 8).fillet(10, lambda e: e.type == "line" and abs(e.midpoint[2] - 4) < 1)
    for x in (20, 50, 80):
        s = s - m.cylinder(6, 8, origin=(x, 30, 0))
    return s.fillet(2, lambda e: e.midpoint[2] > 7.9 and (abs(e.midpoint[0] - 50) > 38 or abs(e.midpoint[1] - 30) > 18))


def bracket(m):
    p = m.polyline([(0, 0, 0), (60, 0, 0), (60, 0, 8), (8, 0, 8), (8, 0, 50), (0, 0, 50)], closed=True)
    s = m.face(p).extrude((0, 40, 0)).fillet(8, lambda e: abs(e.midpoint[0] - 8) + abs(e.midpoint[2] - 8) < .1)
    return s - m.cylinder(5, 20, origin=(40, 20, -5)) - m.cylinder(5, 20, origin=(-5, 20, 35), axis=(1, 0, 0))


def panel(m):
    s = m.box(200, 120, 2)
    for y in (20, 60, 100):
        s = s + m.box(200, 2, 20, origin=(0, y - 1, 2))
    return s.unify().fillet(4, lambda e: abs(e.midpoint[2] - 2) < 1e-6 and abs(e.midpoint[0] - 100) < 1 and 1 < e.midpoint[1] < 119)


def boss(m):
    s = m.box(80, 40, 10) + m.cylinder(12, 25, origin=(40, 20, 0)) - m.cylinder(6, 25, origin=(40, 20, 0))
    return s.unify().fillet(3, lambda e: e.type != "line" and abs(e.midpoint[2] - 10) < 1e-6)


todo = {}
for name, make in dict(plate=plate, bracket=bracket, panel=panel, boss=boss).items():
    for fine in (200, 2000):
        m = sc.Model()
        s = make(m)
        file = out / f"{name}_{fine}"
        size = sum((b - a)**2 for a, b in zip(*s.bbox))**.5
        s.export(str(file) + ".stl", deflection=size / fine)
        r = sc.Model().read_stl(str(file) + ".stl")
        r.export(str(file) + ".step")
        todo[file.name] = dict(volume=s.volume, area=s.area, faces=len(s.faces))
        print(f"{file.name:14s} volume {r.volume / s.volume - 1:9.1e}, area {r.area / s.area - 1:9.1e}, faces {len(s.faces)} -> {len(r.faces)}, defects {len(r.check())}", flush=True)
(out / "parts.json").write_text(json.dumps(todo))
