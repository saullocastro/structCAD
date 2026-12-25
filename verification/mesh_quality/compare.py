"""python compare.py NAME=FILE[,FILE...][:KEY] ...: worst elements of several sets of meshes, for each family of solids.

KEY takes one of the two results of run_gmsh.py. Columns: smallest shape and smallest and largest dihedral angle over the family, median over the solids in
brackets; largest ratio of Jacobians in an element; elements with a shape below 0.1; solids with inverted elements; largest error of the volume; time."""
import json
import sys
import numpy as np

sets = {}
for a in sys.argv[1:]:
    name, files = a.split("=")
    files, _, key = files.partition(":")
    R = {k: v[key] if key else v for f in files.split(",") for k, v in json.load(open(f)).items()}
    sets[name] = {k: v for k, v in R.items() if "failed" not in v}
    if len(sets[name]) < len(R):
        print(name, "failed:", *(k for k in R if k not in sets[name]), sep=" ")
common = [k for k in next(iter(sets.values())) if all(k in s for s in sets.values())]
print(f"{'family':12s} {'solids':>6s} {'meshes':12s} {'tets':>7s} {'shape':>14s} {'smallest angle':>15s} {'largest':>14s} {'Jacobians':>18s} {'<0.1':>6s} {'inverted':>8s} {'volume':>8s} {'time':>7s}")
for f in [*dict.fromkeys(k.split()[0] for k in common), "all"]:
    K = [k for k in common if f in (k.split()[0], "all")]
    for name, s in sets.items():
        g = {c: np.array([s[k][c] for k in K], float) for c in ("n", "shape", "low", "high", "ratio", "below", "inverted", "time")}
        v = max(abs(s[k]["volume"]/s[k]["exact"] - 1) for k in K)
        two = lambda c, w, n, d: f"{w(g[c]):{n}.{d}f} ({np.median(g[c]):.{d}f})"
        print(f"{f:12s} {len(K):6d} {name:12s} {g['n'].sum():7.0f} {two('shape', np.min, 6, 3):>14s} {two('low', np.min, 6, 1):>15s} {two('high', np.max, 6, 1):>14s} {g['ratio'].max():9.3g} ({np.median(g['ratio']):.2f}) {g['below'].sum():6.0f} {(g['inverted'] > 0).sum():8d} {v:8.1e} {g['time'].sum():6.1f}s")
