# A hinge as an assembly: two leaves and a pin. Pull the parts apart with "Explode" in the panel.
import structcad as sc
from math import pi

m = sc.Model(w=40.0, b=60.0, t=4.0, d=8.0)
w, b, t, d = (m[k] for k in "wbtd")

def leaf(gaps, color):
    s = m.box(w, b, t, origin=(d * 0.5, 0, -d)) + m.box(d * 1.5, b, t, origin=(0, 0, -d)) + m.cylinder(d, b, axis=(0, 1, 0))
    s = s - m.cylinder(d / 2, b, axis=(0, 1, 0)).tag("eye")
    s = s.cut(*[m.box(3 * d, b / 3, 3 * d, origin=(-1.5 * d, b * g / 3, -1.5 * d)) for g in gaps])
    holes = [m.cylinder(d / 3, t, origin=(w * 0.7, b * q, -d)).tag("screw") for q in (0.2, 0.8)]
    return s.cut(*holes).tag("color=" + color)

pin = m.cylinder(d / 2, b * 1.1, axis=(0, 1, 0)).tag("color=#b0b4ba")
hinge = sc.Assembly("hinge").add(leaf([1], "#6aabf1"), "outer leaf").add(pin, "pin")
hinge.add(leaf([0, 2], "#e0a458"), "inner leaf", angle=pi, axis=(0, 1, 0))
hinge.show(units="mm")
