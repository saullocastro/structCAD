"""Dimensions and tolerances of STEP files as read by structCAD and by OCCT (occt_pmi): numbers of each and the lists of their values.

python compare.py PROGRAM FILE ..        PROGRAM: occt_pmi, built from occt_pmi.cpp
"""
import math
import os
import re
import subprocess
import sys
import time
import warnings
from collections import Counter
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../python"))
import structcad as sc

for path in sys.argv[2:]:
    t = time.time()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            s = sc.Model().read_step(path)
        except ValueError as e:
            print(f"{os.path.basename(path)}: {e}")
            continue
    t = time.time() - t
    p, v = s.info.get("pmi"), s.info.get("validation")
    u = time.time()
    out = subprocess.run([sys.argv[1], path], capture_output=True, text=True, timeout=100).stdout
    u = time.time() - u
    dim, tol = (re.findall(rf"^{k} type=\d+ value=(\S+)", out, re.M) for k in ("dimension", "tolerance"))
    items = p.items if p else []
    letters = {i.kind for i in items}
    mine = Counter(f"{math.degrees(i.value) if 'angle' in i.kind else i.value:.4g}" for i in items if i.value is not None and (i.kind in ("distance", "angle", "cone angle", "curve length", "thickness") or "diameter" in i.kind or "radius" in i.kind))
    form = Counter(f"{i.value:.4g}" for i in items if i.kind not in ("datum", "note", "distance", "angle", "cone angle", "curve length", "thickness") and "diameter" not in i.kind and "radius" not in i.kind and i.value is not None)
    theirs, theirt = Counter(f"{float(x):.4g}" for x in dim), Counter(f"{float(x):.4g}" for x in tol)
    off = [i for i in items if i.measured is not None and i.value is not None and abs(float(i.measured) - i.value) > 1e-3 * max(1, abs(i.value))]
    empty = sum(1 for i in items if any(not f for f in i.features))
    print(f"{os.path.basename(path)}: dimensions {sum(mine.values())} / {len(dim)}, tolerances {sum(form.values())} / {len(tol)}, datums {sum(i.kind == 'datum' for i in items)}, notes {sum(i.kind == 'note' for i in items)}; "
          f"only here {dict(mine - theirs)} {dict(form - theirt)}, only OCCT {dict(theirs - mine)} {dict(theirt - form)}; features without faces {empty}; measured {sum(i.measured is not None for i in items)}, differ {off[:4]}; "
          f"validation {({k: f'{e:.1e}' for k, e in v['error'].items()}) if v else None}; {t:.2f} s / {u:.2f} s")
    for x in w:
        print("   ", str(x.message)[:200])
