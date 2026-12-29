"""Files for the browser tests: python web/tests/make_files.py folder. Written with structCAD, among them one with hostile names and one of a million triangles."""
import os
import struct
import sys
import numpy as np
import structcad as sc

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
at = lambda n: os.path.join(out, n)
EVIL = "<img src=x onerror=\"globalThis.hacked=1\"><script>globalThis.hacked=1</script>"
m = sc.Model(a=30.0, r=5.0)
part = m.box(m["a"], 20, 10) - m.cylinder(m["r"], 10, origin=(15, 10, 0)).tag("hole")
for n in ("part.step", "part.iges", "part.stl", "part.glb"):
    part.export(at(n))
bad = (m.box(m["a"], 20, 10) - m.cylinder(m["r"], 10, origin=(15, 10, 0)).tag(EVIL)).show(name=EVIL, units="mm", script="print('never')")
bad.export(at("evil.scview"))
part.show(name="Part", units="mm").export(at("page.html"))
part.translate(1e6 + 0.25, -2e6, 3e5).show(name="Far", units="mm").export(at("far.scview"))
for n, s in dict(plain=part, turned=part.rotate(0.7, axis=(1, 2, 3)), small=part.scale(1e-3), large=part.scale(1e3)).items():
    s.show(name=n).export(at(f"cut_{n}.scview"))
q = part.mesh(6.0, order=2)
same = np.full(len(q.nodes), 3.5)
q.show(field=same, name="constant", fields={"narrow": 1e5 + q.nodes[:, 0] / 30}, title="Fields").export(at("fields.scview"))
n = 708                                                     # a wavy closed block with 2 n^2 triangles on the top
g = np.linspace(0, 10, n + 1)
x, y = np.meshgrid(g, g, indexing="ij")
z = 2 + 0.3 * np.sin(3 * x) * np.cos(2 * y)
p = np.stack([x, y, z], -1)
a, b, c, d = p[:-1, :-1], p[1:, :-1], p[1:, 1:], p[:-1, 1:]
t = np.concatenate([np.stack([a, b, c], 2).reshape(-1, 9), np.stack([a, c, d], 2).reshape(-1, 9)]).astype("<f4")
rec = np.zeros(len(t), dtype=[("n", "<f4", 3), ("v", "<f4", 9), ("k", "<u2")])
rec["v"] = t
with open(at("large.stl"), "wb") as f:
    f.write(b"\0" * 80 + struct.pack("<I", len(t)) + rec.tobytes())
