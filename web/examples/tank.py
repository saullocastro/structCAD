# Launcher tank with elliptical domes and skirt, one eighth, for a given volume.
# From the notebook show_tank, which also has the analysis: https://saullocastro.github.io/structCAD/main/notebooks/show_tank.html
import numpy as np
import structcad as sc

volume = 30.0                              # m3
m = sc.Model(flat=1.5, R=1.4)
R, H = m['R'], m['R']/m['flat']
length = (volume - 4/3*np.pi*R**2*H)/(np.pi*R**2)
skirt = 0.25


def eighth():
    """One eighth of tank and skirt: dome, cylinder and skirt in the quarter x, y > 0, above the middle of the tank."""
    rim = length/2
    dome = m.bspline([(R, 0, rim), (R, 0, rim + H), (0, 0, rim + H)], degree=2, weights=(1, 0.5**0.5, 1))       # exactly a quarter of an ellipse
    dome = dome.revolve(np.pi/2, axis=(0, 0, 1)).tag('dome')
    low = m.box(3*R, 3*R, rim + 0.66*H, origin=(-R, -R, 0))                       # the rim may have smaller elements
    parts = [dome - low, (dome & low).tag('rim')]
    for a, b, name in ((0*rim, rim, 'wall'), (rim, rim + H + skirt, 'skirt')):
        parts.append(m.line((R, 0, a), (R, 0, b)).revolve(np.pi/2, axis=(0, 0, 1)).tag(name))
    return parts[0].fragment(*parts[1:])


sheet = eighth()

sheet.show(name="Tank, one eighth", units="m", ranges={"flat": (1.1, 2.0), "R": (1.2, 1.6)}, colors={"dome": "#6aabf1", "rim": "#f2a27c", "wall": "#bfc6d1", "skirt": "#8a8f98"})
