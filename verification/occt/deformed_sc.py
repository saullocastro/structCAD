"""Deformed shapes for the check with OCCT: writes out/deformed_*.step and out/deformed_sc.json with volumes, areas and times. The displacements are given once
as a function and once by a mesh. Then run deformed_occ.py with the reference python."""
import json
import os
import sys
import time
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc  # noqa: E402


def sway(X):
    x, y, z = X.T
    return np.c_[0.05 * np.sin(z + 0.3 * y), 0.06 * np.cos(x - 0.2 * z), 0.04 * x * x - 0.03 * y * z]


def blade(m):
    """Skin with two blade stiffeners."""
    web = lambda y: m.face(m.polyline([(0, y, 0), (3, y, 0), (3, y, 0.3), (0, y, 0.3)], closed=True))
    return m.rect(3, 2) + web(0.5) + web(1.5)


CASES = {
    "box": lambda m: m.box(1, 2, 1),
    "drilled": lambda m: m.box(2, 2, 0.5) - m.cylinder(0.4, 3, origin=(1, 1, -1)),
    "cone": lambda m: m.cone(0.6, 0.3, 1),
    "tip": lambda m: m.cone(0.6, 0, 1),
    "sphere": lambda m: m.sphere(1.0),
    "torus": lambda m: m.torus(1, 0.3),
    "fillets": lambda m: m.box(1, 2, 1).fillet(0.2),
    "cross": lambda m: m.cylinder(0.5, 3, origin=(0, 0, -1.5)) + m.cylinder(0.3, 2, axis=(1, 0, 0)),
    "shell": lambda m: m.box(2, 2, 1).shell(0.1, lambda f: f.centroid[2] > 0.99),
    "panel": blade,
}

if __name__ == "__main__":
    os.makedirs(here + "/out", exist_ok=True)
    r = {}
    for k, make in CASES.items():
        if len(sys.argv) > 1 and k not in sys.argv[1:]:
            continue
        s = make(sc.Model())
        for how in ("function", "mesh"):
            M = s.mesh(0.3, order=2) if how == "mesh" else None
            f = M.field(sway(M.nodes)) if M else sway
            t = time.time()
            d = s.deformed(f)
            t1 = time.time()
            d.export(f"{here}/out/deformed_{k}_{how}.step")
            t2 = time.time()
            v, a = (d.volume if s.dim == 3 else 0.0), d.area
            r[f"{k}_{how}"] = dict(v=v, a=a, faces=len(d.faces), solids=len(d.solids), time=t1 - t, step=t2 - t1, props=time.time() - t2, gap=d.info["edge_gap"], points=d.info["control_points"])
            print(k, how, {n: float(f"{q:.4g}") for n, q in r[f"{k}_{how}"].items()}, flush=True)
    json.dump(r, open(here + "/out/deformed_sc.json", "w"))
