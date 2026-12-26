# Rocker arm of the notebook on imported parts, here with its parameters.
# From the notebook show_import, which also has the analysis: https://saullocastro.github.io/structCAD/main/notebooks/show_import.html
import numpy as np
import structcad as sc

def hull(m, r, za, zb):
    """Plate around three circles, with the tangents that touch them on the outside."""
    C = [((0, -18), 34), ((130, 10), 20), ((-75, 55), 20)]
    pts = []
    for (a, ra), (b, rb) in ((C[0], C[1]), (C[1], C[2]), (C[2], C[0])):
        a, b = np.array(a, float), np.array(b, float)
        d = b - a
        L = np.hypot(*d)
        t = np.arctan2(d[1], d[0]) - np.pi/2 + np.arcsin((ra - rb)/L)*1
        n = (np.cos(t), np.sin(t))
        pts.append([tuple(c[i] + (q - r)*n[i] for i in (0, 1)) + (za,) for c, q in ((a, ra), (b, rb))])
    pieces = []
    for k in range(3):
        p, q = pts[k]
        nxt = pts[(k + 1) % 3][0]
        (c, rc) = C[(k + 1) % 3]
        mid = np.array([float(u + v)/2 for u, v in zip(q[:2], nxt[:2])]) - c
        # the arc runs around the outside of the circle
        out = np.array(c) - np.mean([x[0] for x in C], 0)
        out = out/np.hypot(*out)
        pieces += [m.line(p, q), m.arc3(q, (c[0] + out[0]*(rc - r), c[1] + out[1]*(rc - r), za), nxt)]
    return m.face(m.wire(*pieces)).extrude((0, 0, zb - za))


def supplier(m, details=True):
    top = m['height']/2
    pocket = hull(m, 9.0, m['web']/2, 20)
    arm = hull(m, 0, -top, top) - pocket - pocket.mirror((0, 0, 1))
    for (x, y), r, h in (((0, 0), m['boss'], 22), ((130, 10), 17, 18), ((-75, 55), 17, 18)):
        arm = arm + m.cylinder(r, 2*h, origin=(x, y, -h))
    if details:
        arm = arm.fillet(1.0, lambda e: e.type == 'circle' and abs(abs(e.midpoint[2]) - 22) < 1e-6)
        for x, y in ((55, 12), (75, 11), (95, 10), (-30, 30), (30, -20)):
            arm = arm - m.cylinder(2.0, 40, origin=(x, y, -20))
    for (x, y), r in (((0, 0), 15), ((130, 10), 9), ((-75, 55), 9)):
        arm = arm - m.cylinder(r, 60, origin=(x, y, -30))
    return arm


supplier(sc.Model(web=8.0, height=28.0, boss=27.0)).show(name="Rocker arm", units="mm", ranges={"web": (5, 12), "height": (24, 32), "boss": (24, 30)})
