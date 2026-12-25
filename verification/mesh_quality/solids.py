"""Solids whose quadratic meshes are compared: blades, thin trailing edges, cones, needles, blocks with holes and roundings, pipes, lenses.

`cases()` gives (name, function that makes the shape, options of the mesh). The numbers come from a fixed random sequence."""
import numpy as np
import structcad as sc


def fan_blade():
    """The blade of notebooks/show_fan_blade.ipynb."""
    m = sc.Model(lean=0.0, sweep=0.0, fillet=4.0, R=150.0, span=110.0, chord=60.0)
    R = m["R"]
    across, half = [0, 0, .10, .32, .60, .86, 1, 1], [0, .30, .71, .69, .50, .36, .26, 0]

    def aerofoil(eta):
        chord, angle, thick, camber = m["chord"]*(1 - 0.2*eta), sc.rad(18 + 38*eta), 0.12 - 0.05*eta, 0.09 - 0.05*eta

        def point(s, h):
            a, b = (s - 0.45)*chord, (4*camber*s*(1 - s) + h*thick)*chord
            return (a*sc.cos(angle) - b*sc.sin(angle) + m["sweep"]*eta, b*sc.cos(angle) + a*sc.sin(angle) + m["lean"]*eta, R + m["span"]*eta)
        upper, lower = ([point(s, k*h) for s, h in zip(across, half)] for k in (1, -1))
        return m.wire(m.bspline(upper), m.bspline(lower[::-1]))
    foil = m.loft([aerofoil(eta) for eta in (-0.12, 0.33, 0.67, 1.0)]) - m.box(200, 200, 100, origin=(-100, -100, R - 100))
    blade = (m.box(80, 50, 10, origin=(-40, -25, R - 10)) + foil).fillet(m["fillet"], lambda e: abs(e.midpoint[2] - 150) < 1e-6 and abs(e.midpoint[0]) < 39 and abs(e.midpoint[1]) < 24)
    half_dovetail = [(9, 0), (9, -6), (17, -14), (17, -20), (13, -24)]
    outline = half_dovetail + [(-y, z) for y, z in half_dovetail[::-1]]
    blade = blade + m.polygon([(-40, y, R - 10 + z) for y, z in outline]).extrude((80, 0, 0))
    return blade.fillet(3.5, lambda e: abs(e.tangent()[0]) > 0.99 and e.midpoint[2] > 133 and abs(abs(e.midpoint[1]) - 9) < 1e-6)


def foil(chord, thick, edge, span, taper, twist):
    """Lofted aerofoil; the trailing edge is `edge` times the chord thick, with sharp corners, or sharp if edge = 0."""
    m = sc.Model()
    s = np.array([1, .8, .55, .3, .1, 0, 0])
    y = thick*np.array([0, .45, .85, 1, .75, .35, 0]) + edge/2*np.array([1, .8, .5, .2, 0, 0, 0])

    def section(eta):
        c, a = chord*(1 - (1 - taper)*eta), twist*eta

        def at(x, h):
            return ((x - .4)*c*np.cos(a) - h*c*np.sin(a), (x - .4)*c*np.sin(a) + h*c*np.cos(a), span*eta)
        up, lo = [at(x, h) for x, h in zip(s, y)], [at(x, -h) for x, h in zip(s[::-1], y[::-1])]
        return m.wire(*([m.bspline(up), m.bspline(lo)] + ([m.line(lo[-1], up[0])] if edge else [])))
    return m.loft([section(0), section(.5), section(1)])


def cases():
    r, out = np.random.default_rng(7), []

    def add(name, make, size, angle=.9, min_size=None):
        out.append((name, make, dict(size=size, order=2, angle=angle, min_size=min_size, thin=None)))
    for k in range(16):                                    # the seeds of the notebook's evidence: all differ by 1e-3 only; the rest vary
        q = np.random.default_rng([4, 5, 18, 19, 22, 0, 1, 2][k] if k < 8 else 100 + k).standard_normal(3)*(1e-3 if k < 8 else 1.)
        add(f"blade {k}", lambda q=q: fan_blade().rebuild(lean=3.989 + q[0], sweep=-1.85 + q[1], fillet=4.51 + .4*np.tanh(q[2]) if abs(q[2]) > .02 else 4.51 + q[2]), 8., .9, 1.6)
    for k in range(22):
        c, t, e, a = 10., r.uniform(.03, .08), [0, .004, .01, .02][k % 4], r.uniform(0, .5)
        add(f"trailing edge {k}", lambda c=c, t=t, e=e, a=a, l=r.uniform(6, 20), z=r.uniform(.5, 1): foil(c, t, e, l, z, a), r.uniform(.6, 1.5), .7, .15)
    for k in range(14):
        a, b, h = r.uniform(.5, 2), r.uniform(.05, .9)*(k % 2), r.uniform(.5, 5)
        add(f"cone {k}", lambda a=a, b=b, h=h: sc.Model().cone(a, a*b, h), a*r.uniform(.2, .6), .6)
    for k in range(18):
        n = [10, 20, 30][k % 3]
        add(f"needle 1:{n} {k}", lambda n=n: sc.Model().cone(1, 0, n), r.uniform(.3, 1.2), .6)
    for k in range(20):
        a, b, c, d = r.uniform(3, 5), r.uniform(2, 4), r.uniform(.6, 2), r.uniform(.2, .6)

        def block(a=a, b=b, c=c, d=d, f=r.uniform(.08, .25)*c, k=k):
            m = sc.Model()
            s = m.box(a, b, c)
            if k % 4 > 1:
                s = s.fillet(f, lambda e: np.hypot(*e.tangent()[:2]) < 1e-9 or k % 4 == 3)
            s = s - m.cylinder(d, 3*c, origin=(.3*a, .5*b, -c)) - m.cylinder(.6*d, 3*b, origin=(.75*a, -b, .5*c) if .6*d < .35*c else (.75*a, -b, 5*c), axis=(0, 1, 0))
            return s
        add(f"block {k}", block, r.uniform(.25, .6), .7)
    for k in range(8):
        add(f"pipe {k}", lambda a=r.uniform(.4, .95), t=r.uniform(.3, .8): (lambda m: m.cylinder(1, 5, origin=(0, 0, -2.5)) + m.cylinder(a, 3, axis=(1, 0, np.tan(t - .5))))(sc.Model()), r.uniform(.2, .5), .7)
    for k in range(6):
        add(f"lens {k}", lambda d=r.uniform(.6, 1.7): (lambda m: m.sphere(1) & m.sphere(1, center=(d, 0, 0)))(sc.Model()), r.uniform(.1, .3), .7)
    for k in range(6):
        add(f"shell {k}", lambda t=r.uniform(.05, .2): (lambda m: m.cylinder(1, 2) - m.cylinder(1 - t, 2) - m.box(3, 3, 3, origin=(0, 0, -.5)))(sc.Model()), r.uniform(.15, .4), .6)
    for k in range(4):
        add(f"torus {k}", lambda b=r.uniform(.3, .9): sc.Model().torus(1, b), r.uniform(.2, .4), .7)
    return out
