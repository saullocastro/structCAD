"""Checks the results of typical_sc.py and typical_occ.py and writes the table: python typical_table.py SC.json OCC.json [typical.md].

A result is judged by the first of these that applies:
    formula   the volume of typical.exact, to 1e-9
    rays      the volume of roof_rays.py (sums over a grid, no kernel), to 2e-8
    balls     typical_balls.py: every sampled point lies on a face of the part before the blends, or on a ball that touches two of them, to 1e-5 mm
    other     both programs have the same volume to 1e-6
Otherwise the result is "own shape": patches at corners, which every program closes in its own way, and results that only one program has. "invalid": the check of OCCT, or check() of structCAD, finds defects."""
import glob
import json
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import typical  # noqa: E402
import typical_balls  # noqa: E402

RAYS = dict(corner_four_one=191966.8363, corner_four_two_adjacent=191934.9852, corner_four_two_opposite=191936.5021, corner_four_three=191904.8783, corner_five_three=188599.8923)


def load(name):
    r = {}
    for f in sorted(glob.glob(name)) or sorted(glob.glob(name + ".[0-9]")):
        r.update(json.load(open(f)))
    return r


def judged(name, q, points, other):
    if "refused" in q:
        return "refused"
    bad = "invalid, " if not q.get("valid", True) or q.get("defects") or q.get("solids") == 0 else ""
    free = (typical_balls.classes(name, points)[0] == 3).mean() if points else 1
    for what, V, tol in (("formula", typical.exact[name](**typical.CASES[name]["p"]) if name in typical.exact else None, 1e-9), ("rays", RAYS.get(name), 2e-8)):
        e = q["volume"] / V - 1 if V else 0
        if V and abs(e) < tol:
            return bad + what
        if V and (what == "formula" or not free):                      # with free points it is a patch, made on purpose
            return bad + f"wrong: {e:+.0e} to the {what}"
    if bad or free == 0:
        return bad + ("wrong" if free else "balls")
    return "other" if "volume" in other and abs(q["volume"] / other["volume"] - 1) < 1e-6 else f"own shape ({100 * free:.0f} % free)"


if __name__ == "__main__":
    A, B, rows, count = load(sys.argv[1]), load(sys.argv[2]), [], {}
    for n, c in typical.CASES.items():
        a, b = A[n], B[n]
        s, o = judged(n, a, b.get("structcad", {}).get("points"), b), judged(n, b, b.get("points"), a)
        if o == "balls" and "volume" in a and abs(b["volume"] / a["volume"] - 1) > 1e-6:
            o = "own shape, balls to 1e-5"
        for k, w in enumerate((s, o)):
            w = "invalid or wrong" if "wrong" in w or "invalid" in w else w.split(" (")[0].split(",")[0]
            count.setdefault(w, [0, 0])[k] += 1
        g = max((x for x in a.get("gradient", []) if not isinstance(x, str)), default=None)
        cell = lambda q, w: f"{q['volume']:.4f} | {w} | {1e3 * q['time']:.0f}" if "volume" in q else f"- | {w} | -"
        rows.append(f"| {c['group']} | `{n}` | {cell(a, s)} | {'-' if g is None else f'{g:.0e}'} | {cell(b, o)} |")
    text = [f"| {w} | {p} | {q} |" for w, (p, q) in sorted(count.items(), key=lambda q: -q[1][0])]
    T = [(A[n]["time"], B[n]["time"]) for n in typical.CASES if "time" in A[n] and "time" in B[n]]
    out = "\n".join(["# Typical requests in structCAD and OCCT", "", "Written by `typical_table.py`, where the words of the columns \"checked by\" are explained. Volumes in mm^3, times in ms for the blends, shells, offsets, "
                     "thickenings and drafts alone. Gradient: the largest relative difference of the exact derivatives of the volume to rebuilt parts.", "",
                     f"Over the {len(T)} requests that both programs make, structCAD takes {sum(t[0] for t in T):.2f} s and OCCT {sum(t[1] for t in T):.2f} s.", "",
                     "| checked by | structCAD | OCCT |", "|---|---|---|", *text, "", "| group | request | structCAD | checked by | ms | gradient | OCCT | checked by | ms |", "|---|---|---|---|---|---|---|---|---|", *rows, ""])
    if len(sys.argv) > 3:
        open(sys.argv[3], "w").write(out)
    print(out)
