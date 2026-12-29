# Fan blade with a dovetail root. Lean and sweep move the tip in proportion to the height.
# From the notebook show_fan_blade, which also has the analysis: https://saullocastro.github.io/structCAD/main/notebooks/show_fan_blade.html
import numpy as np
import structcad as sc

m = sc.Model(lean=0.0, sweep=0.0, fillet=4.0, R=150.0, span=110.0, chord=60.0)
R = m['R']
across = [0, 0, .10, .32, .60, .86, 1, 1]                  # control points along the chord ...
half = [0, .30, .71, .69, .50, .36, .26, 0]              # ... and their distance from the camber line, times the thickness


def aerofoil(eta):
    chord, angle, thick, camber = m['chord']*(1 - 0.2*eta), sc.rad(18 + 38*eta), 0.12 - 0.05*eta, 0.09 - 0.05*eta

    def point(s, h):
        a, b = (s - 0.45)*chord, (4*camber*s*(1 - s) + h*thick)*chord
        return (a*sc.cos(angle) - b*sc.sin(angle) + m['sweep']*eta, b*sc.cos(angle) + a*sc.sin(angle) + m['lean']*eta, R + m['span']*eta)
    upper, lower = ([point(s, k*h) for s, h in zip(across, half)] for k in (1, -1))
    return m.wire(m.bspline(upper), m.bspline(lower[::-1]))


foil = m.loft([aerofoil(eta) for eta in (-0.12, 0.33, 0.67, 1.0)])
foil = foil - m.box(200, 200, 100, origin=(-100, -100, R - 100))                               # cut flush with the platform
platform = m.box(80, 50, 10, origin=(-40, -25, R - 10))
blade = (platform + foil.tag('foil')).fillet(m['fillet'], lambda e: abs(e.midpoint[2] - R.value) < 1e-6 and abs(e.midpoint[0]) < 39 and abs(e.midpoint[1]) < 24)

half_dovetail = [(9, 0), (9, -6), (17, -14), (17, -20), (13, -24)]
outline = half_dovetail + [(-y, z) for y, z in half_dovetail[::-1]]
root = m.polygon([(-40, y, R - 10 + z) for y, z in outline]).extrude((80, 0, 0)).tag('root')
blade = blade + root
blade = blade.fillet(3.5, lambda e: abs(e.tangent[0]) > 0.99 and e.midpoint[2] > R.value - 17 and abs(abs(e.midpoint[1]) - 9) < 1e-6)

blade.show(name="Fan blade", units="mm", ranges={"lean": (-8, 8), "sweep": (-8, 8), "fillet": (3, 5), "R": (100, 300), "span": (60, 160), "chord": (50, 64)}, colors={"foil": "#9db7d5", "root": "#8a8f98"})
