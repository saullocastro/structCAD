"""Values of standards: rolled sections (I-beams and a hot finished square hollow section) in mm,
content of a torispherical head (DIN 28011)."""
import os
import sys
from math import pi

here = os.path.dirname(os.path.abspath(__file__))
try:
    import structcad as sc
except ImportError:
    sys.path.insert(0, os.path.join(here, "..", "..", "python"))
    import structcad as sc
from parts import PARTS, rolled_i  # noqa: E402

bad = 0


def row(name, value, table, tol):
    global bad
    e = value/table - 1
    bad += abs(e) > tol
    print(f"{'ok  ' if abs(e) <= tol else 'FAIL'} {name:34s} {value:12.5g} table {table:10.5g} {100*e:+.2f} %")


# h, b, tw, tf, r; area, Iyy, Izz (both to the last digit of the table), IT and Iw from approximate formulas,
# which differ from the solution of the equations by up to 3 %
for name, q, T in (("IPE 300", (300, 150, 7.1, 10.7, 15), (5381, 8356e4, 603.8e4, 20.12e4, 125.9e9)), ("HEA 200", (190, 200, 6.5, 10, 18), (5383, 3692e4, 1336e4, 20.98e4, 108.0e9)),
                   ("IPE 600", (600, 220, 12, 19, 24), (15600, 92080e4, 3387e4, 165.4e4, 2846e9))):
    p = sc.structural.section_properties(rolled_i(sc.Model(), *map(float, q)), normal=(0, 1, 0))
    for k, t, tol in zip(("area", "I1", "I2", "J", "Cw"), T, (6e-4, 6e-4, 6e-4, .06, .03)):
        row(f"{name} {k}", p[k], t, tol)
m = sc.Model()


def R(b, r, o=0.):
    return m.face(m.rect(b, b, origin=(o, o, 0)).outline().fillet_corners(r))
p = sc.structural.section_properties(R(100., 7.5) - R(90., 5., 5.))
row("SHS 100x5 hot finished area", p["area"], 1870, 4e-3)
row("SHS 100x5 I", p["I1"], 279e4, 4e-3)
row("SHS 100x5 J", p["J"], 439e4, 2.5e-2)
P = PARTS["torispherical_head"]
m = sc.Model(**P["values"])
s = P["build"](m)
D, t = P["values"]["D"], P["values"]["s"]
inner = m.cylinder(D/2 - t, 3*D, origin=(0, 0, -3.5*t))
content = (inner - s).solids
row("DIN 28011 content above the skirt", min(q.volume for q in content) - pi*(D/2 - t)**2*3.5*t, .1*(D - 2*t)**3, .02)
sys.exit(bad > 0)
