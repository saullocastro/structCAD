"""structCAD and OCCT against the values of pairs.py: python compare.py independent.json sc.json occ.json"""
import json
import sys
import numpy as np
from pairs import pairs
ref, sc, occ = (json.load(open(f)) for f in sys.argv[1:4])
P = pairs(len(ref))
worst = {"structCAD": 0.0, "OCCT": 0.0}
for i, (r, s, o) in enumerate(zip(ref, sc, occ)):
    for n, q in (("structCAD", s["d"]), ("OCCT", o["d"])):
        e = abs(q - r) if q is not None else np.inf
        if e > 1e-7:
            print(f"pair {i:3d} {P[i][0][0]:8s} {P[i][1][0]:8s} {n:9s} {q} instead of {r:.12g} ({'larger' if q is None or q > r else 'smaller'})")
        else:
            worst[n] = max(worst[n], e)
print("largest difference of the others:", {k: f"{v:.1e}" for k, v in worst.items()}, f"; {sum(r < 1e-9 for r in ref)} of {len(ref)} pairs intersect")
print(f"structCAD: point pairs reach the distance within {max(s['gap'] for s in sc):.1e}, lie on the shapes within {max(s['on'] for s in sc):.1e}; proven lower bound within {max(s['d'] - s['bound'] for s in sc):.1e}")
for n, t in (("structCAD", [s["t"] for s in sc]), ("structCAD, all solutions", [s["t_all"] for s in sc]), ("OCCT", [o["t"] for o in occ])):
    print(f"{n:26s} median {np.median(t) * 1e3:7.2f} ms, mean {np.mean(t) * 1e3:7.2f} ms, longest {np.max(t) * 1e3:7.1f} ms")
