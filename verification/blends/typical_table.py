"""Checks the results of typical_sc.py and typical_occ.py and writes the table: python typical_table.py SC.json OCC.json [table.md].

1. Volume: a closed formula (typical.exact) where there is one. Otherwise `balls`, which knows no CAD kernel.
2. balls: the faces of the original part are known as unbounded surfaces (typical.surfaces, plain numbers). Every sampled point of a result with its outward normal
   must lie on one of them, or on a ball of one of the radii of the request that touches two of them, or an earlier blend. The share of points that do neither is printed: corners
   closed by a patch have some, everything else must have none.
3. The two programs against each other.
Status: "right" (volume confirmed), "agree" (both programs, no formula), "wrong", "refused"."""
import glob
import json
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import typical  # noqa: E402


def load(name):
    r = {}
    for f in sorted(glob.glob(name)) or sorted(glob.glob(name + ".[0-9]")):
        r.update(json.load(open(f)))
    return r


if __name__ == "__main__":
    A, B = load(sys.argv[1]), load(sys.argv[2])
    for n, c in typical.CASES.items():
        a, b = A.get(n, {}), B.get(n, {})
        v = typical.exact[n](**c["p"]) if n in typical.exact else None
        f = lambda q: "refused" if "refused" in q else "-" if not q else f"{q['volume']:.6f}" + (f" ({q['volume'] / v - 1:+.0e})" if v else "") + ("" if q.get("valid", True) else " INVALID")
        g = [x for x in a.get("gradient", []) if not isinstance(x, (int, float)) or x > 1e-6]
        d = "" if "volume" not in a or "volume" not in b else f"{a['volume'] / b['volume'] - 1:+.0e}"
        print(f"{n:28s} {v or 0:16.6f} | {f(a):32s} | {f(b):32s} | {d} {g or ''} {a.get('defects') or ''} {a.get('accidental') or ''}")
