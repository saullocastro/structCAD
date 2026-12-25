"""Compare the results of cases_sc.py and cases_occ.py: python compare.py NEW.json OCC.json [OLD.json: another checkout]. Files written in parts are found
as NEW.json.1 and so on. Volumes and areas are compared relative to the material that the blends can move, derivatives relative to the largest one."""
import glob
import json
import sys


def load(name):
    r = {}
    for f in sorted(glob.glob(name)) or sorted(glob.glob(name + ".[0-9]")):
        r.update(json.load(open(f)))
    return r


def off(a, b, k):
    """Difference of volume and area relative to the size of the part, and of the derivatives of the volume."""
    v = max(abs(a["volume"] - b["volume"]) / k**3, abs(a["area"] - b["area"]) / k**2) / max(1, a["volume"] / k**3)
    if "dvolume" not in b:
        return v, 0.
    return v, max(abs(x - y) for x, y in zip(a["dvolume"], b["dvolume"])) / max(1e-300, max(map(abs, b["dvolume"])))


if __name__ == "__main__":
    new, bad = load(sys.argv[1]), 0
    print(len(new), "parts,", sum(q["result"].get("in_place", False) for q in new.values()), "in place,", sum("refused" in q["result"] for q in new.values()), "refused")
    for title, other in [("general method", {n: dict(result=q["general"]) for n, q in new.items() if q["general"]})] + list(zip(("OCCT", "other checkout"), map(load, sys.argv[2:]))):
        # general blends are splines close to 1e-9; OCCT approximates the ends of blends at mitres, which changes the volume by 1e-7 or less in most parts
        lim, dlim = {"general method": (1e-9, 1e-6), "OCCT": (1e-6, 0), "other checkout": (1e-12, 1e-9)}[title]
        worst, n, only = [0., 0.], 0, [0, 0]
        for name, q in new.items():
            a, b = q["result"], other.get(name, {}).get("result")
            if b is None:
                continue
            if "refused" in a or "refused" in b:
                if ("refused" in a) != ("refused" in b):
                    only["refused" in b] += 1
                    if "refused" in a or "-v" in sys.argv:
                        print("  ", name, q["op"], "refused only", "here: " + a["refused"] if "refused" in a else "there: " + b["refused"])
                continue
            n += 1
            v, d = off(a, b, q["k"])
            same = "types" not in b or title != "other checkout" or a["types"] == b["types"]
            if v > lim or d > dlim or not same:
                bad += 1
                print("  ", name, q["op"], f"k={q['k']:g} volume, area {v:.1e} derivatives {d:.1e} faces {len(a['types'])} {len(b.get('types', []))}", "in place" if a["in_place"] else "", "" if b.get("valid", True) else "(not valid there)")
            else:
                worst = [max(worst[0], v), max(worst[1], d)]
        print(f"{title}: {n} compared, worst agreeing {worst[0]:.1e}, derivatives {worst[1]:.1e}; refused only here {only[0]}, only there {only[1]}")
    # needs no other result: a part scaled together with its blends keeps its shape, so k dV/dk + r dV/dr = 3 V
    scaled = {n: abs((q["k"] * b["dvolume"][0] + q["r"] * q["k"] * b["dvolume"][1]) / b["volume"] - 3) for n, q in new.items() for b in [q["result"]] if "refused" not in b}
    for n, e in scaled.items():
        if e > 1e-7:
            bad += 1
            print("  ", n, f"derivatives violate the scaling by {e:.1e}")
    print(f"scaling of the derivatives: worst {max(scaled.values()):.1e}")
    print(bad, "differ")
