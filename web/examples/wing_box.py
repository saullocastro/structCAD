# Wing box of a transport aircraft as sheets: skins, spars, 12 ribs with holes, stringers.
# From the notebook show_wing_box, which also has the analysis: https://saullocastro.github.io/structCAD/main/notebooks/show_wing_box.html
import numpy as np
import structcad as sc

m = sc.Model(front=0.15, rear=0.60, height=0.075)
S, root, tip, sweep = 14.0, 4.6, 1.7, np.radians(26)
n_ribs, n_stringers = 12, 5


def station(eta, shrink=0.0):
    """Section of the box: the part of the aerofoil between the spars; `shrink` moves both skins inwards by this distance."""
    chord, x0, thick, twist = root + (tip - root)*eta, S*eta*np.tan(sweep), 0.14 - 0.03*eta, np.radians(-3*eta)

    def point(s, side):
        half = 5*thick*(0.2969*sc.sqrt(s) - 0.126*s - 0.3516*s**2 + 0.2843*s**3 - 0.1036*s**4)
        x, z = (s - 0.25)*chord, (0.07*s*(1 - s) + side*half)*chord - side*shrink*(1 - 0.5*eta)
        return (x0 + 0.25*chord + x*np.cos(twist) + z*np.sin(twist), S*eta, z*np.cos(twist) - x*np.sin(twist))
    along = [m['front'] + (m['rear'] - m['front'])*(i/6) for i in range(7)]
    up, low = [point(s, 1) for s in along], [point(s, -1) for s in along]
    return m.wire(m.spline(low), m.line(low[-1], up[-1]), m.spline(up[::-1]), m.line(up[0], low[0]))


box = m.loft([station(0.0), station(1.0)], ruled=True)
core = m.loft([station(0.0, m['height']), station(1.0, m['height'])], ruled=True)       # the space between the stringers


def spanwise(f):
    """Vertical plane through the fraction f of the width of the box, at root and tip: a point and a normal."""
    s = m['front'] + (m['rear'] - m['front'])*f
    a, b = s*root, S*np.tan(sweep) + s*tip
    return (a, 0, 0), (S, a - b, 0)


def height_of(s):
    """Half the thickness of the aerofoil at the fraction s of the chord, for a relative thickness of 1."""
    return 5*(0.2969*sc.sqrt(s) - 0.126*s - 0.3516*s**2 + 0.2843*s**3 - 0.1036*s**4)


sheets = [m.loft([station(0.0), station(1.0)], ruled=True, solid=False).tag('shell')]
for i in range(n_stringers):                                       # the plane section of the box without the core: one blade on each skin
    plane = spanwise((i + 1)/(n_stringers + 1))
    sheets.append((box.section(plane) - core).tag('stringer'))
for i in range(1, n_ribs + 1):
    eta = i/n_ribs
    rib = box.section(((0, S*eta, 0), (0, 1, 0))) if i < n_ribs else m.face(station(1.0))
    chord = root + (tip - root)*eta
    for f in (0.18, 0.5, 0.82):                                    # lightening holes
        s = m['front'] + (m['rear'] - m['front'])*f
        z = 0.07*s*(1 - s)*chord - np.radians(-3*eta)*(s - 0.25)*chord
        rib = rib - m.disk(0.36*height_of(s)*(0.14 - 0.03*eta)*chord, (S*eta*np.tan(sweep) + s*chord, S*eta, z), normal=(0, 1, 0))
    sheets.append(rib.tag('rib').tag('rib:%d' % i))
wing = m.fragment(sheets)
for f in wing.faces:
    if 'shell' in f.tags:
        x, y, z = f.centroid
        f.tag('spar' if abs(f.normal[2]) < 0.5 else 'upper' if z > np.radians(3*y/S)*0.1 + 0.03 else 'lower')

wing.show(name="Wing box", units="m", ranges={"front": (0.12, 0.2), "rear": (0.55, 0.65), "height": (0.05, 0.1)}, colors={"upper": "#9db7d5", "lower": "#9db7d5", "spar": "#e0b36a", "stringer": "#d98a6a", "rib": "#bfc6d1"})
