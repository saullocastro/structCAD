"""Configuration sensitivities of structCAD against Engineering Sketch Pad, at ESP's own tessellation points.

Compared are the components that do not depend on a parametrisation: normal velocity on faces, velocity perpendicular
to the edge on edges, full velocity at nodes."""
import glob
import json
import os
import sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc
from structcad import tan, rad


def boss(m, A, B, C, RB, HB, XB, YB): return m.box(A, B, C) + m.cylinder(RB, C / 2 + HB, origin=(XB, YB, C / 2))
def box(m, L, W, H): return m.box(L, W, H)
def cylinder(m, R, H): return m.cylinder(R, H)
def fillet_box(m, L, W, H, RF): return m.box(L, W, H).fillet(RF)
def frustum(m, R1, R2, H): return m.cone(R1, R2, H)
def plate_hole(m, L, W, T, R, XC, YC): return m.box(L, W, T) - m.cylinder(R, 3, origin=(XC, YC, -1))
def sphere(m, R): return m.sphere(R)
def torus(m, RMAJ, RMIN): return m.torus(RMAJ, RMIN)


def tjunction(m, R1, L1, R2, H2, XO, YO):
    return m.cylinder(R1, L1, origin=(-L1 / 2, 0, 0), axis=(1, 0, 0)) + m.cylinder(R2, H2, origin=(XO, YO, 0))


def section(m, x, y, c, h):
    return m.polyline([(x, y, -h), (x + c, y, -h), (x + c, y, h), (x, y, h)], closed=True)


def wingbox_rule(m, SPAN, CR, CT, SWEEP, TC):
    return m.loft([section(m, 0, 0, CR, TC * CR / 2), section(m, SPAN * tan(rad(SWEEP)), SPAN, CT, TC * CT / 2)], ruled=True)


def wingbox_blend(m, SPAN, CR, CT, SWEEP, TC):
    S = []
    for i in range(4):
        e = i / 3
        c = CR + (CT - CR) * (e * e)
        S.append(section(m, SPAN * e * tan(rad(SWEEP)), SPAN * e, c, TC * c / 2))
    return m.loft(S)


worst, fail = 0, 0
SKIP = {"wingbox_blend": "both surfaces pass through the 4 sections, but the splines between them differ by up to 2e-2 (see tests/test_mesh.py for this loft)"}
print(f"{'model':14s} {'param':6s} {'method':10s} {'distance':>9s} {'faces':>9s} {'edges':>9s} {'nodes':>9s}   (largest difference / largest velocity)")
for path in sorted(glob.glob(f"{here}/results/*.json")):
    name = os.path.splitext(os.path.basename(path))[0]
    if name in SKIP:
        print(f"{name:14s} not comparable: {SKIP[name]}")
        continue
    if name not in globals():
        continue
    d = json.load(open(path))
    m = sc.Model(**{p["name"]: p["value"] for p in d["params"]})
    s = globals()[name](m, **{p["name"]: m[p["name"]] for p in d["params"]})
    B = d["bodies"][-1]
    vol = abs(s.volume / B["volume"] - 1)
    res = {k: {} for k in ("faces", "edges", "nodes")}
    dist, big = 0, {}
    cov = {k: [0, 0] for k in res}                   # ESP points compared, all ESP points
    for key, dim, dk in (("faces", 2, "normal"), ("edges", 1, "tangent"), ("nodes", 0, None)):
        for ent in B[key]:
            X = np.array(ent["xyz"], float).reshape(-1, 3)
            D = np.array(ent[dk], float).reshape(-1, 3) if dk else np.zeros_like(X)
            keep = np.isfinite(D).all(1)
            if key == "faces" and ent.get("singular"):
                keep[ent["singular"]] = False
            cov[key][1] += len(X)
            if not keep.any():
                continue
            ds, v = s.model._m.velocities(s._b, dim, X[keep], D[keep])
            on = ds < 1e-6 * np.ptp(np.array(s.bbox), axis=0).max()
            dist = max(dist, ds[ds < 1e200].max() if key == "faces" and (ds < 1e200).any() else 0)
            cov[key][0] += int((on & (ds < 1e-6) if key != "faces" else on).sum())
            for k, p in enumerate(d["params"]):
                g = next(b for b in p["bodies"] if b["ibody"] == B["ibody"])[key]
                g = np.array(next(q for q in g if q["id"] == ent["id"])["geomvel"], float).reshape(-1, 3)[keep]
                w = v[:, m.names.index(p["name"])]
                if key == "faces":
                    n = D[keep]
                    g, w = (g * n).sum(1)[:, None], (w * n).sum(1)[:, None]
                ok = on & np.isfinite(g).all(1)
                if key != "faces":                       # ESP has seams and split edges that structCAD does not have
                    ok &= ds < 1e-6
                if ok.any():
                    res[key][p["name"]] = max(res[key].get(p["name"], 0), np.abs(g - w)[ok].max())
                    big[p["name"]] = max(big.get(p["name"], 0), np.abs(w[ok]).max())
    print(f"{name:14s} points compared: " + ", ".join(f"{k} {a}/{b}" for k, (a, b) in cov.items()))
    for p in d["params"]:
        n = p["name"]
        r = [res[k].get(n, np.nan) / max(big.get(n, 0), 1e-300) for k in ("faces", "edges", "nodes")]
        # ESP's points on spheres, tori and intersections are off the exact surface by up to 7e-6: no better agreement is possible
        lim = max(1e-6, 100 * dist)
        mark = "" if np.nanmax(r) < lim else "   <--"
        fail += bool(mark)
        worst = max(worst, np.nanmax(r)) if not mark else worst
        print(f"{name:14s} {n:6s} {p['method'][:10]:10s} {dist:9.1e} " + " ".join(f"{x:9.1e}" for x in r) + f"{mark}   dV {vol:.0e}")
print(f"{fail} parameter(s) differ; worst difference among the others {worst:.1e}")
