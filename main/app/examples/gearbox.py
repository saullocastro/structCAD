# Planetary gearbox: involute teeth, 15 parts.
# From the notebook show_gearbox, which also has the analysis: https://saullocastro.github.io/structCAD/main/notebooks/show_gearbox.html
import numpy as np
import structcad as sc

sun_teeth, planet_teeth, ring_teeth = 24, 18, 60
width = 30.0


def outline(m, z, tip, foot, space=False):
    """Closed outline of a gear with z teeth, the first one along x; `space`: outline of the hole of a ring gear, thinner teeth make it wider."""
    alpha = sc.rad(m['alpha'])
    pitch = m['module']*z/2
    base, outer, inner = pitch*sc.cos(alpha), pitch + tip*m['module'], pitch - foot*m['module']
    half = np.pi/2/z + sc.tan(alpha) - alpha + (m['thin'] if space else -m['thin'])/base    # half the angle of a tooth on the base circle
    deep = float(base) > float(inner)                                           # a radial line leads from the base circle to the foot
    a, b = 0.0 if deep else sc.sqrt((inner/base)**2 - 1), sc.sqrt((outer/base)**2 - 1)
    roll = [a + (b - a)*(1 - np.cos(np.pi*i/14))/2 for i in range(15)]

    def polar(r, angle):
        return r*sc.cos(angle), r*sc.sin(angle), 0
    flank = [(base*sc.sqrt(1 + q*q), half - q + sc.atan2(q, 1)) for q in roll]     # radius and angle from the middle of the tooth
    if deep:
        flank.insert(0, (inner, half))
    pieces = []
    for k in range(z):
        c = 2*np.pi*k/z
        up, down = [polar(r, c - g) for r, g in flank], [polar(r, c + g) for r, g in flank[::-1]]
        if deep:
            pieces.append(m.line(*up[:2]))
        pieces += [m.spline(up[deep:]), m.arc3(up[-1], polar(outer, c), down[0]), m.spline(down[:-1] if deep else down)]
        if deep:
            pieces.append(m.line(*down[-2:]))
        pieces.append(m.arc3(down[-1], polar(inner, c + np.pi/z), polar(flank[0][0], c + 2*np.pi/z - flank[0][1])))
    return m.wire(*pieces)


def gears(m, ring_height=0.9):
    """Sun, planet and ring about the z axis; a space of the planet meets a tooth of the sun and of the ring."""
    sun, planet = (m.face(outline(m, z, 1, 1.25)).extrude((0, 0, width)) for z in (sun_teeth, planet_teeth))
    hole = m.face(outline(m, ring_teeth, 1.25, ring_height, space=True)).extrude((0, 0, width))
    return sun, planet.rotate(np.pi/planet_teeth), m.cylinder(145, width) - hole.rotate(np.pi/ring_teeth)


def parameters(**values):
    return sc.Model(**{**dict(module=4.0, alpha=20.0, thin=0.05, dx=0.0, dy=0.0, turn=0.0), **values})


m = parameters()
centre = m['module']*(sun_teeth + planet_teeth)/2                             # distance of the axes
sun_gear, planet_gear, ring_gear = gears(m)

pin, bore = 13.0, 19.0


def gearbox(planets=4):
    """All parts in place."""
    sun = sun_gear - m.cylinder(16, width) - m.box(8, 20, width, origin=(-4, 0, 0))
    planet = planet_gear - m.cylinder(bore, width)
    ring = ring_gear
    for i in range(12):
        t = 2*np.pi*(i + 0.5)/12
        ring = ring.hole(4.5, (135*np.cos(t), 135*np.sin(t), width))
    spots = [2*np.pi*i/planets for i in range(planets)]
    parts = {'sun': sun, 'ring': ring}
    disc = m.cylinder(108, 10) - m.cylinder(30, 10)
    for i, t in enumerate(spots):
        s = t + np.pi/planets
        disc = disc - m.cylinder(pin, 10, origin=(centre*np.cos(t), centre*np.sin(t), 0)) - m.cylinder(17, 10, origin=(80*np.cos(s), 80*np.sin(s), 0))
        parts['planet %d' % (i + 1)] = planet.translate(centre + m['dx'], m['dy'], 0).rotate(t)
        parts['pin %d' % (i + 1)] = m.cylinder(pin, width + 24, origin=(centre, 0, -12)).chamfer(1, lambda e: e.type == 'circle').rotate(t)
        rollers = [m.cylinder(2.9, width - 4, origin=(centre + 16*np.cos(q), 16*np.sin(q), 2)) for q in 2*np.pi*np.arange(15)/15]
        parts['rollers %d' % (i + 1)] = m.collect(rollers).rotate(t)
    disc = disc.fillet(2, lambda e: abs(np.hypot(*e.midpoint[:2]) - 108) < 1e-6 and e.type != 'line')
    parts['carrier below'], parts['carrier above'] = disc.translate(0, 0, -11), disc.translate(0, 0, width + 1)
    return parts


box = sc.Assembly("gearbox")
colours = dict(sun="#d8a441", ring="#5d6b7a", carrier="#8fa3b8", planet="#c3cedb", pin="#dfe4ea", rollers="#8f6b2f")
for name, s in gearbox().items():
    if name != "carrier above":
        box.add(s.tag("color=" + colours[name.split()[0]]), name)
box.show(units="mm", ranges={"alpha": (18, 24), "thin": (0, 0.2), "module": (3.8, 4.2)})
