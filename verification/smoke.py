"""Short check of an installed package: Boolean, fillet, meshes, gradients, STEP and IGES. Used for every wheel."""
import os
import tempfile

import numpy as np

import structcad as sc

assert "site-packages" in sc.__file__, sc.__file__
m = sc.Model(L=100.0, W=60.0, t=8.0, r=10.0)
hole = m.cylinder(m["r"], m["t"], origin=(m["L"] / 2, m["W"] / 2, 0))
plate = m.box(m["L"], m["W"], m["t"]) - hole
assert abs(plate.volume - (48000 - 800 * np.pi)) < 1e-8
part = plate.fillet(2.0, lambda e: e.type == "line" and abs(e.midpoint[2] - 8) < 1e-9)
for shape, kw in ((plate, dict(element="hex")), (part, dict(order=2))):
    M = shape.mesh(6.0, **kw)
    assert M.n_inverted() == 0 and abs(M.measure() / shape.volume - 1) < 2e-3
    h = 1e-5
    fd = (M.morph(r=10 + h) - M.morph(r=10 - h)) / (2 * h)
    assert np.abs(M.sensitivity("r") - fd).max() < 1e-6
with tempfile.TemporaryDirectory() as d:
    for name in ("part.step", "part.igs"):
        part.export(os.path.join(d, name))
        read = sc.Model().read_step if name.endswith("step") else sc.Model().read_iges
        back = read(os.path.join(d, name))
        assert abs(back.volume / part.volume - 1) < 1e-8, name
print("structCAD", sc.__version__, "ok")
