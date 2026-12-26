# Cast bracket: ribs with draft, one rolling-ball fillet over all inner edges.
# From the notebook show_bracket, which also has the analysis: https://saullocastro.github.io/structCAD/main/notebooks/show_bracket.html
import numpy as np
import structcad as sc

m = sc.Model(plate=14.0, rib=14.0, boss=25.0, fillet=4.0, rise=52.0, draft=3.0)
seat, height, slope = 13.0, 80.0, sc.rad(m['draft'])


def rib(reach, along):
    """A plate through the axis with sloping ends, then drafted from the base plate."""
    half, z, end = m['rib']/2, m['plate'], m['plate'] + 1.8*m['fillet']
    side = [(-reach, z - 2), (reach, z - 2), (reach, end), (14, m['rise']), (-14, m['rise']), (-reach, end)]
    if along == 'x':
        s = m.polygon([(p, -half, q) for p, q in side]).extrude((0, m['rib'], 0))
    else:
        s = m.polygon([(half, p, q) for p, q in side]).extrude((-m['rib'], 0, 0))
    return s.draft(slope, lambda f: abs(f.normal[2]) < 1e-6 and f.area > 550, ((0, 0, z), (0, 0, 1)))


base = m.box(150, 100, m['plate'], origin=(-75, -50, 0)).fillet(14, lambda e: abs(e.tangent[2]) > 0.9)
boss = m.cone(m['boss'] + height*sc.tan(slope), m['boss'], height)
rough = base + boss + rib(62, 'x') + rib(42, 'y')


def inner(e):
    """All edges of ribs and boss, but not the rim of the plate, the top of the boss and its seams, where nothing is sharp."""
    x, y, z = e.midpoint
    seam = min(abs(x), abs(y)) < 1e-6 and abs(e.tangent[2]) > 0.9
    return 5 < z < height - 1 and abs(x) < 68 and abs(y) < 47 and np.hypot(x, y) < 66 and not seam


part = rough.fillet(m['fillet'], inner)
for x, y in ((-60, -35), (60, -35), (60, 35), (-60, 35)):
    part = part.hole(5.5, (x, y, m['plate']), counterbore=(9.0, 3.0))
part = part - m.cylinder(seat, 100, origin=(0, 0, -5)).tag('seat')

part.show(name="Cast bracket", units="mm", ranges={"plate": (12, 16), "rib": (12, 18), "boss": (23, 28), "fillet": (3, 5), "rise": (45, 60), "draft": (2, 4)}, colors={"fillet": "#6aabf1"})
