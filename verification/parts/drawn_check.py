"""Checks the thirty parts of drawn.py: python drawn_check.py [names or i/n] [--table=file.md]

1. volume (area for sheets), centroid and inertia against weighted points that no CAD kernel made, also after `rebuild` with other values;
2. derivatives of the volume for every dimension against differences of the same points;
3. the mesh for finite elements: volume, no inverted element, smallest angle, and the resultant of a unit load on the faces `load`;
4. derivatives of the nodes for every dimension: nodes of the boundary, moved by h dX/dp, must lie on the part that is built again with p + h."""
import os
import sys
import time
import traceback
import warnings
from types import SimpleNamespace

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc  # noqa: E402
from structcad.structural import nodal_loads  # noqa: E402
from drawn import PARTS  # noqa: E402
from integrals import body  # noqa: E402


def compare(s, P, values):
    """Largest relative error of volume, area, centroid and inertia."""
    p = SimpleNamespace(**values)
    b = body(*P["truth"](p))
    solid = bool(s.solids)
    size = np.ptp(np.array(s.bbox), axis=0).max()
    err = {"volume": abs((s.volume if solid else s.area)/b["volume"] - 1), "centroid": np.abs(np.array(s.centroid) - b["centroid"]).max()/size}
    if solid:
        err["inertia"] = np.abs(np.array(s.inertia) - b["inertia"]).max()/np.abs(b["inertia"]).max()
    if P["area"]:
        err["area"] = abs(s.area/P["area"](p) - 1)
    return err


def moved_nodes(s, M, name, value, k=40, h=2e-4):
    """Largest distance of moved boundary nodes from the part made again, divided by the step. The curvature drops out: half the difference of p + h and p - h."""
    d = h*value
    nodes = np.unique(np.concatenate([M.nodes_of(f) for f in s.faces]))
    nodes = np.random.default_rng(0).choice(nodes, min(k, len(nodes)), replace=False)
    dX = M.sensitivity(name)[nodes]
    if s.solids:
        a, b = (s.rebuild(**{name: value + q}).distances(M.nodes[nodes] + q*dX).value for q in (d, -d))
        return np.abs(a - b).max()/(2*d)
    a, b = (s.rebuild(**{name: value + q}).distances(M.nodes[nodes] + q*dX).value/q for q in (d, d/2))       # no sign: a part of the order h is taken away
    return np.abs(2*b - a).max()


def check(name):
    P, bad, t0, row = PARTS[name], [], time.time(), dict(name=name)
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        s = P["build"](sc.Model(**P["values"]))
        solid = bool(s.solids)
        if solid and len(s.solids) != P["bodies"]:
            bad.append(f"{len(s.solids)} solids")
        if s.check():
            bad.append(f"check: {s.check()[0]}")
        err = compare(s, P, P["values"])
        for o in ([P["other"]] if P["other"] else []):
            b = s.rebuild(**o)
            err.update({f"{k} at {o}": v for k, v in compare(b, P, {**P["values"], **o}).items()})
        bad += [f"{k}: {v:.1e}" for k, v in err.items() if not v < P["tol"]]
        row["values"] = max(err.values())
        V, dV = (s.volume if solid else s.area), s.measure()["d_measure"]
        fixed = ("n",) if name == "corrugated_core" else ()               # a number of cells is no dimension
        worst = 0
        for i, (k, v) in enumerate(P["values"].items()):
            if k in fixed:
                continue
            h = 1e-3*v
            f = [body(*P["truth"](SimpleNamespace(**{**P["values"], k: v + q*h})))["volume"] for q in (-2, -1, 1, 2)]
            worst = max(worst, abs((f[0] - 8*f[1] + 8*f[2] - f[3])/(12*h) - dV[i])*v/V)
        row["dV"] = worst
        if not worst < 1e-7:
            bad.append(f"derivatives of the volume: {worst:.1e}")
        t1 = time.time()
        M = s.mesh(P["size"], order=2, **P["mesh"])
        row["time"] = time.time() - t1
        q = M.quality()
        row["elements"] = " ".join(f"{len(c)} {k}" for k, c in M.cells.items())
        row["mesh"] = abs(M.measure()/V - 1)
        row["angle"] = min((v[k] for v in q.values() for k in v if k in ("min_dihedral", "min_angle")), default=float("nan"))
        if M.n_inverted() or not row["mesh"] < 2e-3:
            bad.append(f"mesh: {M.n_inverted()} inverted, volume {row['mesh']:.1e}")
        A = sum(f.area for f in s.faces_with("load"))
        F = nodal_loads(M, on="load", force=(0, 0, 1.)).sum(0)
        if not (A > 0 and abs(F[2]/A - 1) < 5e-3 and sum(len(M.nodes_of(f)) for f in s.faces_with("support"))):
            bad.append(f"supports and loads: resultant {F}, area {A}")
        e = {k: moved_nodes(s, M, k, v) for k, v in P["values"].items() if k not in fixed}
        row["dX"] = max(e.values())
        bad += [f"nodes, {k}: {v:.1e}" for k, v in e.items() if not v < 1e-4]
    row["note"] = "; ".join(sorted({str(w.message)[:220] for w in W}))
    row["total"] = time.time() - t0
    return bad, row


def table(rows):
    out = ["| part | volume, centroid, inertia | dV/dp | elements | smallest angle | mesh volume | nodes against rebuilds | s |", "|---|---|---|---|---|---|---|---|"]
    return "\n".join(out + [f"| {r['name']} | {r['values']:.0e} | {r['dV']:.0e} | {r['elements']} | {r['angle']:.0f} | {r['mesh']:.0e} | {r['dX']:.0e} | {r['total']:.0f} |" for r in rows]) + "\n"


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    names = list(PARTS)
    if a and "/" in a[0]:
        i, n = map(int, a[0].split("/"))
        names = names[i - 1::n]
    elif a:
        names = a
    wrong, rows = 0, []
    for n in names:
        try:
            bad, row = check(n)
            rows.append(row)
        except Exception:
            bad, row = [traceback.format_exc()[-900:]], {}
        wrong += bool(bad)
        print("FAIL" if bad else "ok  ", n, " ".join(f"{k}={v:.2g}" if isinstance(v, float) else f"{k}={v}" for k, v in row.items() if k != "name" and v != ""), *("\n      " + b for b in bad), flush=True)
    for x in sys.argv[1:]:
        if x.startswith("--table="):
            with open(x[8:], "w") as f:
                f.write(table(rows))
    print(len(names) - wrong, "of", len(names))
    sys.exit(wrong > 0)
