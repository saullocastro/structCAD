"""Free-form shapes and distances of points for the check with OCCT: writes out/design_*.step and out/design_sc.json. Then run design_occ.py with the reference python."""
import json
import os
import sys
import time
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc  # noqa: E402
from structcad.near import near  # noqa: E402
from deformed_sc import CASES  # noqa: E402

if __name__ == "__main__":
    os.makedirs(here + "/out", exist_ok=True)
    r, rng = {}, np.random.default_rng(6)
    for k in ("box", "drilled", "cone", "tip", "sphere", "torus", "fillets", "shell", "panel"):
        s = CASES[k](sc.Model())
        c = s.control_points((4, 3, 2))
        q = 0.06 * c.size.min() * rng.normal(size=(len(c), 3))
        t = time.time()
        f = s.free_form(c, q)
        t1 = time.time() - t
        f.export(f"{here}/out/design_{k}.step")
        X = c.origin + rng.random((300, 3)) * c.size
        t = time.time()
        d = near(f).feet(X, False)[0][:, 0]
        t2 = time.time() - t
        r[k] = dict(v=float(f.volume) if s.dim == 3 else 0.0, a=float(f.area), faces=len(f.faces), solids=len(f.solids), time=t1, X=X.tolist(), d=d.tolist(), points=t2)
        print(f"{k:8s} free_form {t1:.2f} s, 300 distances {t2:.3f} s", flush=True)
    json.dump(r, open(here + "/out/design_sc.json", "w"))
