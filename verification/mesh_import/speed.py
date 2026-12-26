"""Time of reading and recognising a large triangle mesh written by make_big.py: python speed.py folder [recognise]"""
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))
import structcad as sc
from structcad import mesh_in

warnings.simplefilter("ignore")
d = Path(sys.argv[1])
for name in ("big.stl", "big_ascii.stl", "big.obj", "big.glb"):
    t = time.perf_counter()
    q = mesh_in.read_triangles(d / name)
    print(f"{name:14s} read, joined and checked: {time.perf_counter() - t:.2f} s, {len(q.triangles)} triangles, {len(q.nodes)} points", flush=True)
if len(sys.argv) > 2:
    t = time.perf_counter()
    r = mesh_in.recognize(q)
    t1 = time.perf_counter()
    print(f"recognised in {t1 - t:.2f} s: {r}, tol / size {r.tol / q.size:.1e}", flush=True)
    b, more = mesh_in._solid(sc.Model()._m, r)
    print(f"shape in {time.perf_counter() - t1:.2f} s, {b.n_solids} solid", more)
