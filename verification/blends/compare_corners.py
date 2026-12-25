"""Compares the output of corners.py: python compare_corners.py SC.json [SC.json ...] OCC.json. The volumes of a part and its complement must add up to the
box (24). A patch is a choice of the kernel, so the volumes of two kernels may differ by a fraction of r^3 at a corner without a common ball."""
import json
import sys


def read(paths):
    return {q["seed"]: q for p in paths for q in (json.loads(line) for line in open(p) if line.startswith("{"))}


A, B = read(sys.argv[1:-1]), read(sys.argv[-1:])
made, refused, wrong, worst = {"sc": 0, "occ": 0}, {"sc": 0, "occ": 0}, {"sc": 0, "occ": 0}, {"sc": 0, "occ": 0}
angle, apart = 0, 0
for seed, a in sorted(A.items()):
    good, text = {}, []
    for name, q in (("sc", a), ("occ", B.get(seed))):
        if q is None:
            continue
        why = [q[k].get("error") or ("" if q[k].get("valid", True) else "invalid") for k in ("low", "high")]
        if any(why):
            refused[name] += 1
            text.append(f"{name}: {why[0] or why[1]}")
            continue
        made[name] += 1
        good[name] = q
        e = abs(q["low"]["v"] + q["high"]["v"] - 24)
        worst[name] = max(worst[name], e)
        if e > 1e-8:
            wrong[name] += 1
            text.append(f"{name}: part and complement miss the box by {e:.1e}")
    if "sc" in good:
        angle = max(angle, *(a[k].get("angle", 0) for k in ("low", "high")))
    if len(good) == 2 and not text:
        apart = max(apart, *(abs(a[k]["v"] - B[seed][k]["v"]) / a["r"]**3 for k in ("low", "high")))
    if text:
        print(f"{seed:4d} {a['n']} edges, {a['op']:7s} " + "; ".join(text))
for name in ("sc", "occ"):
    print(f"{name:3s} {made[name]} made, {refused[name]} refused or invalid, {wrong[name]} do not add up to the box, largest error {worst[name]:.1e}")
print(f"largest angle between normals along the borders of the patches {angle:.1e} rad; volumes of the kernels differ by up to {apart:.2f} r^3 where both add up")
