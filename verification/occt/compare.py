import json
import sys
a, b = (json.load(open(f)) for f in sys.argv[1:3])
bad, ta, tb, worst = 0, 0, 0, 0
for k in b:
    x, y = a[k], b[k]
    if "err" in x:
        print(f"{k:30s} ERROR {x['err']}")
        bad += 1
        continue
    s = max(abs(y["v"]), 1e-9)
    ev, ea = abs(x["v"] - y["v"]) / s, abs(x["a"] - y["a"]) / max(y["a"], 1e-9)
    ec = max(abs(p - q) for p, q in zip(x["c"], y["c"])) if y["v"] > 1e-9 else 0
    ok = ev < 1e-6 and ea < 1e-6 and ec < 1e-6 and x["n"] == y["n"]
    bad += not ok
    ta, tb, worst = ta + x["t"], tb + y["t"], max(worst, ev, ea) if ok else worst
    if not ok or "-v" in sys.argv:
        print(f"{k:30s} {'ok ' if ok else 'BAD'} V {x['v']:.9g} / {y['v']:.9g} ({ev:.1e})  A ({ea:.1e}) c ({ec:.1e}) solids {x['n']}/{y['n']} faces {x['f']}/{y['f']}")
print(f"{len(b) - bad}/{len(b)} agree with OCCT; worst relative difference among them {worst:.1e}; time structCAD {ta:.2f} s, OCCT {tb:.2f} s")
sys.exit(bad > 0)
