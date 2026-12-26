"""Two flanges DN 100 PN 16 of parts.py with a gasket and eight bolts M16, put together by constraints: positions, interference, mass and its derivatives."""
import os
import sys
from math import cos, pi, sin

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
try:
    import structcad as sc
except ImportError:
    sys.path.insert(0, os.path.join(here, "..", "..", "python"))
    import structcad as sc
from parts import PARTS  # noqa: E402

P = PARTS["plate_flange"]["values"]


def joint(grip=2., C=P["C"], d=16.):
    m = sc.Model(**{**P, "C": C}, g=grip, d=d)
    flange = PARTS["plate_flange"]["build"](m)
    gasket = (m.cylinder(81, m["g"]) - m.cylinder(m["B"]/2, m["g"]))
    R = 24/sc.sqrt(3)
    bolt = m.cylinder(m["d"]/2, 70, origin=(0, 0, -70)) + m.polygon([(R*sc.cos(sc.rad(60*i)), R*sc.sin(sc.rad(60*i)), 0) for i in range(6)]).extrude((0, 0, 10))
    a = sc.Assembly("joint").add(flange, "low").add(gasket, "gasket", at=(300, 0, 0)).add(flange, "up", at=(0, 300, 50))
    axis, up = ((0, 0, 0), (0, 0, 1)), (1, 0, 0)
    a.coaxial(("low", axis), ("gasket", axis)).mate(("low", "end"), ("gasket", "start"))
    a.coaxial(("low", axis), ("up", axis)).mate(("gasket", "end"), ("up", "start"))
    for i in range(8):
        t = pi/180*(22.5 + 45*i)
        a.add(bolt, f"bolt{i}", at=(400, 60*i, 0))
        a.coaxial(("low", ((90*cos(t), 90*sin(t), 0), (0, 0, 1))), (f"bolt{i}", axis)).mate(("up", "end"), (f"bolt{i}", ((0, 0, 0), (0, 0, -1))))
    return m, a


m, a = joint()
a.solve()
z = [float(np.asarray(p[2])[2, 3]) for p in a.parts]
q = a.mass(7.85e-6)["total"]
flange, gasket = pi/4*(220**2 - 115**2 - 8*18**2)*20, pi*(81**2 - 57.5**2)*2
bolts = 8*(pi*64*70 + 24**2*np.sqrt(3)/2*10)
print("heights of gasket, upper flange and bolt", z[1:4])
print("mass %.6f kg, formula %.6f" % (q["mass"], 7.85e-6*(2*flange + gasket + bolts)))
clash = [c for c in a.interference() if "overlap" in repr(c)]                  # parts that only touch are listed as well
big = joint(d=20.)[1]
big.solve()
over = [c for c in big.interference() if "overlap" in repr(c)]
print("interference with M16:", len(clash), " with 20 mm bolts in 18 mm holes:", len(over))
sys.exit(not (np.allclose(z[1:4], [20, 22, 42]) and abs(q["mass"]/(7.85e-6*(2*flange + gasket + bolts)) - 1) < 1e-9 and not clash and len(over) == 24))                  # each thick bolt cuts both flanges and, as 90 - 10 < 81, the gasket
