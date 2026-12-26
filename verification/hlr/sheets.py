"""Drawings read back by other programs: DXF by ezdxf, PDF by pypdf, SVG by an XML parser.

python sheets.py        needs ezdxf and pypdf

A plate with many kinds of dimensions is drawn for three sets of parameters. ezdxf must find no error, and its own measurement of every DIMENSION object, from the definition points, must give
the size of the model. The texts of the three files must be the same.
"""
import math
import os
import re
import sys
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter
from ezdxf import recover
from pypdf import PdfReader
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../python"))
import structcad as sc


def sheet(**p):
    m = sc.Model(**p)
    L, d, w = m["L"], m["d"], m["w"]
    s = m.box(L, 60, 20) - m.box(L, 100, 100, origin=(L, -10, 10)).rotate(-w, (0, 1, 0), (L, 0, 10))
    s = s.hole(d / 2, (20, 15, 20)).hole(d / 2, (20, 45, 20)).hole(6, (50, 30, 20), depth=12)
    D = sc.Drawing(s, title="Check", general="m").standard()
    f, t = D.views["front"], D.views["top"]
    want = Counter()
    for x in (f.linear((0, 0, 0), (L, 0, 0), along="x"), f.linear((0, 0, 0), (0, 0, 20), along="y", tol=(0.1, -0.2)), *t.chain([(0, 0, 20), (20, 15, 20), (50, 30, 20)], along="x"),
              *t.baseline([(0, 0, 20), (0, 15, 20), (0, 45, 20), (0, 60, 20)], along="y")):
        want[f"{x.value:.6f}"] += 1
    rim = next(e for e in s.edges if e.type != "line" and abs(e.point_at(.5)[2] - 20) < 1e-9 and math.hypot(e.point_at(.5)[0] - 20, e.point_at(.5)[1] - 15) < p["d"])
    want[f"{t.diameter(rim).value:.6f}"] += 1
    D.section(((0, 15, 0), (0, -1, 0)), "A")
    return D, want


bad = 0
folder = tempfile.mkdtemp()
clean = lambda x: re.sub(r"\s+", "", x)
for p in (dict(L=100.0, d=9.0, w=.3), dict(L=130.0, d=11.0, w=.2), dict(L=82.5, d=6.4, w=.5)):
    D, want = sheet(**p)
    dxf, pdf, svg = (D.export(os.path.join(folder, "sheet." + k), associative=k == "dxf") and os.path.join(folder, "sheet." + k) for k in ("dxf", "pdf", "svg"))
    doc, audit = recover.readfile(dxf)
    space, found = doc.modelspace(), Counter()
    for q in space.query("DIMENSION"):
        found[f"{q.get_measurement() * doc.dimstyles.get(q.dxf.dimstyle).dxf.dimlfac:.6f}"] += 1
    texts = [clean("".join(e.itertext())) for e in ET.parse(svg).iter() if e.tag.endswith("text")]
    page = clean(PdfReader(pdf).pages[0].extract_text())
    lost = [x for x in texts if x not in page]
    ok = not audit.errors and not audit.fixes and found == want and not lost and len(texts) > 20
    bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {p}: DXF {len(space)} entities, {len(audit.errors)} errors, {sum(found.values())} dimensions, differences {dict(found - want)} {dict(want - found)}; {len(texts)} texts in SVG, missing in PDF {lost}")
sys.exit(bad > 0)
