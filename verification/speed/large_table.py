"""large_table.py A.json [B.json ...]: times of large.py or large_occ.py side by side, with the exponent p of time ~ n^p between the two largest sizes above 1 ms (n: faces)."""
import json
import sys
from math import log
D = []
for f in sys.argv[1:]:
    d = {}
    for model, n, task, t, mb in json.load(open(f)):
        d.setdefault((model, task), {})[n] = (t, mb)
    D.append(d)
for key in dict.fromkeys(k for d in D for k in d):
    if key[1] in ("faces", "volume"):
        continue
    line = f"{key[0]:10s} {key[1]:12s}"
    for d in D:
        q, faces = d.get(key, {}), {n: x[0] for n, x in D[0].get((key[0], "faces"), {}).items()}
        big = [n for n in sorted(q) if q[n][0] > 1e-3 and n in faces][-2:]
        p = f"{log(q[big[1]][0]/q[big[0]][0])/log(faces[big[1]]/faces[big[0]]):4.2f}" if len(big) == 2 else "  - "
        line += " | " + " ".join(f"{n}:{x[0]:.3g}" for n, x in sorted(q.items())) + f" s, p {p}, {max((x[1] for x in q.values()), default=0):.0f} MB"
    print(line)
