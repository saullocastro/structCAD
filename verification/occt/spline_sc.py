"""Faces as spline patches for the check with OCCT: writes out/spline_*.step and out/spline_sc.json with the patches, places inside the faces, areas from the trimmed
quadrature, and times. Then run spline_occ.py with the reference python. The models are those of tests/test_splines.py."""
import json
import os
import sys
import time
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(here, "..", "..", d) for d in ("python", "tests")]
import structcad as sc  # noqa: E402
from structcad.splines import splines  # noqa: E402
from test_splines import CASES, fine  # noqa: E402

if __name__ == "__main__":
    os.makedirs(here + "/out", exist_ok=True)
    out = {}
    for k, (f, p) in CASES.items():
        s = f(sc.Model(**p))
        s.area                                                 # evaluated once: the times below are those of the patches alone
        t = time.perf_counter()
        S = splines(s)
        t = time.perf_counter() - t
        F, area = [], 0.0
        for x in S:
            g = fine(x, 6)
            area += x.measure(20, *g)[0][0]
            uv = x.trimmed_quadrature(2, *g).points
            F.append(dict(degrees=x.degrees, knots=[q.tolist() for q in x.knots], points=x.points.tolist(), weights=x.weights.tolist(), uv=uv[::max(1, len(uv) // 6)].tolist()))
        s.export(f"{here}/out/spline_{k}.step")
        out[k] = dict(area=area, time=t, error=max(x.error for x in S), faces=F)
        print(f"{k:18s} {len(S):3d} faces  {t * 1e3:7.1f} ms", flush=True)
    json.dump(out, open(here + "/out/spline_sc.json", "w"))
