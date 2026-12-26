"""Real parts, built with the public interface only. Every part is a function of the model that returns the shape; the decorator holds the design
parameters, other values for `rebuild`, and the volume by a formula that uses no CAD kernel, where there is one."""
from math import pi, sqrt, tan

import numpy as np

import structcad as sc

PARTS = {}


def part(values, others=(), volume=None, size=None, tol=1e-9):
    def add(f):
        PARTS[f.__name__] = dict(build=f, values=values, others=others, volume=volume, size=size, tol=tol)
        return f
    return add


def upright(e):
    return e.type == "line" and abs(e.tangent()[2]) > .999 * e.length


# ---- machined ----
@part(dict(a=60., b=80., t=8., r=10., d=9.), [dict(a=40., t=5.), dict(b=200., r=30.), dict(t=20., r=2.), dict(d=20.)], lambda p: 50*(p.t*(p.a + p.b - p.t) + p.r**2*(1 - pi/4)) - 4*pi*p.d**2/4*p.t, 8)
def angle_bracket(m):
    a, b, t, r, d = (m[k] for k in "abtrd")
    s = m.face(m.wire(m.line((0, 0, 0), (a, 0, 0)), m.line((a, 0, 0), (a, 0, t)), m.line((a, 0, t), (t + r, 0, t)), m.arc((t + r, 0, t + r), r, -sc.rad(90), -sc.rad(180), normal=(0, -1, 0), xdir=(1, 0, 0)),
                      m.line((t, 0, t + r), (t, 0, b)), m.line((t, 0, b), (0, 0, b)), m.line((0, 0, b), (0, 0, 0)))).extrude((0, 50, 0))
    return s.cut(*[m.cylinder(d/2, t, origin=(a - 12, y, 0)) for y in (12, 38)], *[m.cylinder(d/2, t, origin=(0, y, b - 12), axis=(1, 0, 0)) for y in (12, 38)])


@part(dict(R=25., d=20., t=12., h=60.), [dict(d=5.), dict(d=45.), dict(t=40.), dict(h=26., R=18.)], lambda p: p.t*(2*p.R*p.h + pi*p.R**2/2 - pi*p.d**2/4) + 90*90*10, 7)
def lug(m):
    R, d, t, h = (m[k] for k in "Rdth")
    eye = m.box(2*R, t, h, origin=(-R, -t/2, 0)) + m.cylinder(R, t, origin=(0, -t/2, h), axis=(0, 1, 0))
    return m.box(90, 90, 10, origin=(-45, -45, -10)) + (eye - m.cylinder(d/2, t, origin=(0, -t/2, h), axis=(0, 1, 0)))


@part(dict(R=20., d=16., t=10., gap=14.), [dict(gap=2.), dict(gap=60.), dict(d=36.), dict(t=3.)], lambda p: 2*p.t*(2*p.R*40 + pi*p.R**2/2 - pi*p.d**2/4) + 2*p.R*(2*p.t + p.gap)*15 + pi*15**2*30, 6)
def clevis(m):
    R, d, t, g = m["R"], m["d"], m["t"], m["gap"]
    W = 2*t + g
    o = m.box(2*R, W, 55, origin=(-R, -W/2, 0)) + m.cylinder(R, W, origin=(0, -W/2, 55), axis=(0, 1, 0))
    return m.cylinder(15, 30, origin=(0, 0, -30)) + o.cut(m.box(4*R, g, 60 + R, origin=(-2*R, -g/2, 15)), m.cylinder(d/2, W, origin=(0, -W/2, 55), axis=(0, 1, 0)))


@part(dict(D=220., K=180., L=18., C=20., B=115.), [dict(L=30.), dict(C=5.), dict(B=20.), dict(D=285., K=250., L=22., C=22., B=170.)], lambda p: pi/4*(p.D**2 - p.B**2 - 8*p.L**2)*p.C, 12)
def plate_flange(m):                                                     # EN 1092-1 type 01, DN 100 PN 16; last values: DN 150
    D, K, L, C, B = (m[k] for k in "DKLCB")
    return m.cylinder(D/2, C).cut(m.cylinder(B/2, C), *[m.cylinder(L/2, C, origin=(K/2*sc.cos(sc.rad(22.5 + 45*i)), K/2*sc.sin(sc.rad(22.5 + 45*i)), 0)) for i in range(8)])


def pappus(P):                                                           # volume of a polygon (radius, height) turned about the axis
    (x, y), (u, v) = np.array(P).T, np.roll(np.array(P), -1, 0).T
    return abs(pi/3*np.sum((x + u)*(x*v - u*y)))


@part(dict(D=220., C=20., H=52., N=131., s=3.6), [dict(s=10.), dict(H=120.), dict(N=118.), dict(C=60., H=90.)],
      lambda p: pappus([(57.15 - p.s, 0), (79, 0), (79, 3), (p.D/2, 3), (p.D/2, p.C), (p.N/2, p.C), (57.15, p.H - 12), (57.15, p.H), (57.15 - p.s, p.H)]) - 8*pi*81*(p.C - 3), 10)
def neck_flange(m):                                                      # EN 1092-1 type 11, DN 100 PN 16, without the radius at the neck
    D, C, H, N, s = (m[k] for k in "DCHNs")
    P = [(57.15 - s, 0), (79, 0), (79, 3), (D/2, 3), (D/2, C), (N/2, C), (57.15, H - 12), (57.15, H), (57.15 - s, H)]
    return m.polygon([(x, 0, z) for x, z in P]).revolve().cut(*[m.cylinder(9, C, origin=(90*sc.cos(sc.rad(22.5 + 45*i)), 90*sc.sin(sc.rad(22.5 + 45*i)), 0)) for i in range(8)])


def keyway(r, b, t, L):                                                  # material above the floor of the groove: a straight part and two half round ends
    y = np.polynomial.legendre.leggauss(60)
    h, w = y[0]*b/2, y[1]*b/2
    return np.sum(w*(np.sqrt(r*r - h*h) - (r - t))*(L - b + 2*np.sqrt(b*b/4 - h*h)))


@part(dict(d=40., b=12., t=5., L=70.), [dict(b=24.), dict(t=19.), dict(b=2., t=1.), dict(L=20.), dict(d=58.)],
      lambda p: pi*(p.d/2)**2*100 + pi*(15**2*40 - 15*1.5**2 + 1.5**3/3) - keyway(p.d/2, p.b, p.t, p.L), 6, 1e-7)
def shaft_with_keyway(m):                                                # DIN 6885 form A, chamfer 1.5 x 45 degrees at the end
    d, b, t, L = (m[k] for k in "dbtL")
    s = m.cylinder(d/2, 100) + m.cylinder(15, 40, origin=(0, 0, 100)).chamfer(1.5, lambda e: abs(e.midpoint[2] - 140) < 1e-9)
    ends = [m.cylinder(b/2, d, origin=(d/2 - t, 0, z), axis=(1, 0, 0)) for z in (15 + b/2, 15 + L - b/2)]
    return s - (m.box(d, b, L - b, origin=(d/2 - t, -b/2, 15 + b/2)) + ends[0] + ends[1])


def hexagon(s, k, d):                                                    # hexagonal head: prism minus the material outside the cone of 30 degrees through the inscribed circle at the top
    phi, w = np.polynomial.legendre.leggauss(40)
    phi, w = (phi + 1)*pi/12, w*pi/12
    a, R = s/2, s/2/np.cos(phi)
    # height lost at the radius q > a: (q - a) tan 30; integral of q dq
    return 2*sqrt(3)*a*a*k - 12*np.sum(w*tan(pi/6)*((R**3 - a**3)/3 - a*(R**2 - a**2)/2))


@part(dict(d=16., s=24., k=10., l=60.), [dict(d=20., s=30., k=12.5), dict(l=200.), dict(k=2.5), dict(s=17.)], lambda p: hexagon(p.s, p.k, p.d) + pi*p.d**2/4*p.l, 4)
def hexagon_bolt(m):                                                     # ISO 4014 without the thread; other values: M20
    d, s, k, l = (m[k] for k in "dskl")
    R = s/sc.sqrt(3)
    head = m.polygon([(R*sc.cos(sc.rad(60*i)), R*sc.sin(sc.rad(60*i)), 0) for i in range(6)]).extrude((0, 0, k))
    q = s/2 + k*sc.sqrt(3)
    return (head & m.cone(q, s/2, k)) + m.cylinder(d/2, l, origin=(0, 0, -l))


@part(dict(d=8., D=15., q=10., t=20.), [dict(d=3.), dict(D=19.), dict(q=16.), dict(t=60.)],
      lambda p: 80*60*p.t - 4*pi/4*(p.d**2*p.t + (p.D**2 - p.d**2)*8) - pi*((p.q/2)**2*15 + (p.q/2)**3/3/tan(pi/180*59)) - pi*(4.5**2*p.t + (9**3 - 4.5**3)/3 - 4.5**2*4.5), 7)
def drilled_plate(m):                                                    # counterbores DIN 974, a blind hole with a tip of 118 degrees, a countersink of 90 degrees
    d, D, q, t = (m[k] for k in "dDqt")
    s = m.box(80, 60, t)
    for x, y in ((12, 12), (68, 12), (12, 48), (68, 48)):
        s = s.hole(d/2, (x, y, t), counterbore=(D/2, 8))
    return s.hole(q/2, (30, 30, t), depth=15, tip=sc.rad(118)).hole(4.5, (55, 30, t), countersink=(9, sc.rad(90)))


# ---- rolled and welded ----
def rolled_i(m, h, b, tw, tf, r):
    x, z = tw/2, h/2 - tf
    L = [m.line((b/2, 0, -h/2), (b/2, 0, -z)), m.line((b/2, 0, -z), (x + r, 0, -z)), m.arc((x + r, 0, r - z), r, -pi/2, -pi, normal=(0, -1, 0), xdir=(1, 0, 0)),
         m.line((x, 0, r - z), (x, 0, z - r)), m.arc((x + r, 0, z - r), r, pi, pi/2, normal=(0, -1, 0), xdir=(1, 0, 0)), m.line((x + r, 0, z), (b/2, 0, z)), m.line((b/2, 0, z), (b/2, 0, h/2))]
    M = [m.line((-b/2, 0, h/2), (-b/2, 0, z)), m.line((-b/2, 0, z), (-x - r, 0, z)), m.arc((-x - r, 0, z - r), r, pi/2, 0, normal=(0, -1, 0), xdir=(1, 0, 0)),
         m.line((-x, 0, z - r), (-x, 0, r - z)), m.arc((-x - r, 0, r - z), r, 0, -pi/2, normal=(0, -1, 0), xdir=(1, 0, 0)), m.line((-x - r, 0, -z), (-b/2, 0, -z)), m.line((-b/2, 0, -z), (-b/2, 0, -h/2))]
    return m.face(m.wire(*L, m.line((b/2, 0, h/2), (-b/2, 0, h/2)), *M, m.line((-b/2, 0, -h/2), (b/2, 0, -h/2))))


def area_i(h, b, tw, tf, r):
    return 2*b*tf + (h - 2*tf)*tw + (4 - pi)*r*r


@part(dict(h=300., b=150., tw=7.1, tf=10.7, r=15.), [dict(h=190., b=200., tw=6.5, tf=10., r=18.), dict(r=1.), dict(tw=30.), dict(h=600., b=220., tw=12., tf=19., r=24.)],
      lambda p: area_i(p.h, p.b, p.tw, p.tf, p.r)*400 + (p.h + 60)*(p.b + 40)*20 - 4*pi*121*20, 25)
def beam_with_end_plate(m):                                              # IPE 300, HEA 200, IPE 600
    h, b, tw, tf, r = (m[k] for k in ("h", "b", "tw", "tf", "r"))
    plate = m.box(b + 40, 20, h + 60, origin=(-b/2 - 20, -20, -h/2 - 30))
    bolts = [m.cylinder(11, 20, origin=(i*(b/2 + 2), -20, j*(h/2 + 15)), axis=(0, 1, 0)) for i in (-1, 1) for j in (-1, 1)]
    return rolled_i(m, h, b, tw, tf, r).extrude((0, 400, 0)) + plate.cut(*bolts)


@part(dict(D=200., d=100., t=8., a=0.7853981633974483), [dict(d=60.), dict(a=1.2), dict(d=180., t=6.), dict(a=.6, d=80.)], None, 18, 1e-7)
def tubular_k_joint(m):                                                  # two braces on a chord with a gap, walls of the same thickness, hollow chord
    D, d, t, a = (m[k] for k in ("D", "d", "t", "a"))
    arms = lambda r: [m.cylinder(r, 300, origin=(i*(d/2/sc.sin(a) + 15 - D/2/sc.tan(a)), 0, 0), axis=(i*sc.cos(a), 0, sc.sin(a))) for i in (-1, 1)]
    return (m.cylinder(D/2, 700, origin=(-350, 0, 0), axis=(1, 0, 0)) + arms(d/2)[0] + arms(d/2)[1]).cut(m.cylinder(D/2 - t, 700, origin=(-350, 0, 0), axis=(1, 0, 0)), *arms(d/2 - t))


@part(dict(w=6., t=10., h=80., a=60.), [dict(w=1.), dict(w=20.), dict(t=40.), dict(h=20., a=100.)], lambda p: 200*150*15 + p.t*p.h*150 + (150 - p.t)*p.w**2 + p.t*p.a*p.h, 9)
def welded_gussets(m):                                                   # web on a plate with fillet welds of the leg w and two gussets across it
    w, t, h, a = (m[k] for k in "wtha")
    s = m.box(200, 150, 15, origin=(-100, 0, -15)) + m.box(t, 150, h, origin=(-t/2, 0, 0))
    for i in (-1, 1):
        s = s + m.polygon([(i*t/2, 0, 0), (i*(t/2 + w), 0, 0), (i*t/2, 0, w)]).extrude((0, 150, 0))
    g = [m.polygon([(i*t/2, 75 - t/2, 0), (i*(t/2 + a), 75 - t/2, 0), (i*t/2, 75 - t/2, h)]).extrude((0, t, 0)) for i in (-1, 1)]
    return s.fuse(*g)


# ---- castings ----
def frustum(a, b, h, s):                                                 # block a x b whose four walls lean inwards by s per height
    A = lambda z: (a - 2*s*z)*(b - 2*s*z)
    return h/6*(A(0) + 4*A(h/2) + A(h))


@part(dict(a=.05, h=40., t=6.), [dict(a=.005), dict(a=.07), dict(a=.2, h=12.), dict(t=15.)],
      lambda p: frustum(100, 70, p.h, tan(p.a)) - frustum(100 - 2*p.t, 70 - 2*p.t, p.h - p.t, -tan(p.a)), 8)
def drafted_box(m):                                                      # open box: outer walls lean in from the bottom, inner ones open towards the top
    a, h, t = m["a"], m["h"], m["t"]
    wall = lambda f: abs(f.normal[2]) < .5
    outer = m.box(100, 70, h).draft(a, wall, ((0, 0, 0), (0, 0, 1)))
    core = m.box(100 - 2*t, 70 - 2*t, h - t, origin=(t, t, t)).draft(-a, wall, ((0, 0, t), (0, 0, 1)))
    return outer - core


@part(dict(a=.05, r=4., q=12.), [dict(a=.02), dict(a=.12), dict(r=1.), dict(q=18.), dict(r=6.)], None, 7, 1e-7)
def cast_foot(m):                                                        # drafted block with a round boss, all roundings, a bore
    a, r, q = m["a"], m["r"], m["q"]
    foot = m.box(120, 80, 20).draft(a, lambda f: abs(f.normal[2]) < .5, ((0, 0, 0), (0, 0, 1))).fillet(10, lambda e: abs(e.tangent()[2]) > .5*e.length)
    boss = m.cone(25, 25 - 40*sc.tan(a), 40, origin=(60, 40, 20)).tag("boss")
    s = foot + boss
    low = lambda e: abs(e.midpoint[2] - 20) < 1e-6
    return s.fillet(r, low).hole(q, (60, 40, 60))


@part(dict(R=40., b=50., d=50., r=3.), [dict(d=70.), dict(b=20.), dict(r=.5), dict(R=55.)], None, 9, 1e-7)
def pillow_block(m):
    R, b, d, r = m["R"], m["b"], m["d"], m["r"]
    s = m.box(160, 60, 20, origin=(-80, -30, 0)) + m.cylinder(R, b, origin=(0, -b/2, 65), axis=(0, 1, 0)) + m.box(2*R, b, 45, origin=(-R, -b/2, 20))
    s = s.fillet(r, lambda e: abs(e.midpoint[2] - 20) < 1e-6 and abs(e.midpoint[1]) < 1)
    return s.cut(m.cylinder(d/2, b, origin=(0, -b/2, 65), axis=(0, 1, 0)), *[m.cylinder(7, 20, origin=(x, 0, 0)) for x in (-66, 66)])


# ---- aircraft ----
def naca(m, c, t, n=33):                                                 # symmetric four-digit section, closed trailing edge, as two splines
    x = (1 - np.cos(np.linspace(0, pi, n)))/2
    y = 5*(.2969*np.sqrt(x) - .1260*x - .3516*x**2 + .2843*x**3 - .1036*x**4)
    return m.spline([(c*a, c*t*b, 0) for a, b in zip(np.r_[x[::-1], x[1:]], np.r_[0., y[-2::-1], -y[1:-1], 0.])])


NACA = 10*(.2969/1.5 - .1260/2 - .3516/3 + .2843/4 - .1036/5)            # area of the section over t c^2


@part(dict(c=1000., t=.12, r=35., w=3.), [dict(t=.09, r=15.), dict(t=.3), dict(c=400., r=10.), dict(w=20.)], lambda p: p.w*(NACA*p.t*p.c**2 - 3*pi*p.r**2), 25, 2e-5)
def wing_rib(m):                                                         # NACA 0012 with lightening holes; the spline through 65 points sets the tolerance
    c, t, r, w = (m[k] for k in "ctrw")
    return m.face(naca(m, c, t), *[m.circle((c*x, 0, 0), r) for x in (.2, .35, .5)]).extrude((0, 0, w))


@part(dict(H=120., h=60., b=40., t=4.), [dict(h=120.), dict(h=20.), dict(t=12.), dict(b=90.)],
      lambda p: 1500/6*sum(k*((2*p.b*p.t) + (H - 2*p.t)*p.t) for k, H in ((1, p.H), (4, (p.H + p.h)/2), (1, p.h))), 40)
def tapered_spar(m):                                                     # channel whose height goes from H to h
    H, h, b, t = (m[k] for k in "Hhbt")
    C = lambda q, z: m.polygon([(0, -q/2, z), (b, -q/2, z), (b, t - q/2, z), (t, t - q/2, z), (t, q/2 - t, z), (b, q/2 - t, z), (b, q/2, z), (0, q/2, z)])
    return m.loft([C(H, 0), C(h, 1500)], ruled=True)


@part(dict(h=30., tw=2., ts=2.5), [dict(h=5.), dict(tw=10.), dict(ts=.8), dict(h=60., tw=1.)], lambda p: 500*(400*p.ts + 4*p.h*p.tw), 25)
def blade_panel(m):
    return sc.structural.stiffened_panel(m, 500, 400, m["ts"], 4, h=m["h"], tw=m["tw"])["shape"]


@part(dict(h=35., b=25., f=18., t=2.), [dict(h=80.), dict(b=60.), dict(t=4.), dict(f=40., b=30.)], None, 25)
def hat_panel(m):
    h, b, f, t = (m[k] for k in "hbft")
    return sc.structural.stiffened_panel(m, 500, 480, t, 3, kind="hat", h=h, tw=t, b=b, tb=t, f=f, tf=t, c=50)["shape"]


@part(dict(c=80., a=.6, t=.12), [dict(a=0.), dict(a=1.2), dict(t=.2), dict(c=150.)], None, 14, 1e-7)
def twisted_blade(m):                                                    # sections turned about the axis by up to a, smooth loft, on a root block
    c, a, t = m["c"], m["a"], m["t"]
    S = [naca(m, c*(1 - .3*z), t, 13).translate(-c*(1 - .3*z)/2, 0, 200*z).rotate(a*z) for z in (0, .5, 1.)]
    return m.loft([m.face(w) for w in S]) + m.box(c + 20, 40, 20, origin=(-c/2 - 10, -20, -20))


# ---- pressure vessels and pipes ----
@part(dict(D=1000., s=10.), [dict(s=2.), dict(s=60.), dict(D=600., s=6.)], None, 60, 1e-7)
def torispherical_head(m):                                               # DIN 28011: crown radius D, knuckle radius 0.1 D, both outside, cylindrical part 3.5 s
    return head(m, m["D"], m["s"])


def head(m, D, s):
    def outline(q):                                                      # from the axis to the end of the skirt, moved inwards by q
        R, r = D - q, D/10 - q
        zc = -sc.sqrt((D - D/10)**2 - (D/2 - D/10)**2)                   # centre of the crown below that of the knuckle
        f = 1/(D - D/10)
        px, pz = (D/2 - D/10)*f, -zc*f                                   # direction from one centre through the other: the common point
        return [m.arc3((0, 0, zc + R), (R*sc.sin(.2), 0, zc + R*sc.cos(.2)), (R*px, 0, zc + R*pz)),
                m.arc3((R*px, 0, zc + R*pz), (D/2 - D/10 + r*sc.cos(.5), 0, r*sc.sin(.5)), (D/2 - q, 0, 0)), m.line((D/2 - q, 0, 0), (D/2 - q, 0, -3.5*s))], zc + R
    a, za = outline(0)
    b, zb = outline(s)
    return m.face(m.wire(*a, m.line((D/2, 0, -3.5*s), (D/2 - s, 0, -3.5*s)), *b[::-1], m.line((0, 0, zb), (0, 0, za)))).revolve()


@part(dict(R=500., s=12., d=150., q=8.), [dict(d=60.), dict(s=30.), dict(d=400.), dict(R=300.)], None, 60, 1e-7)
def hemisphere_with_nozzle(m):                                           # radial nozzle in the crown and a second one off the axis, parallel to it
    R, s, d, q = m["R"], m["s"], m["d"], m["q"]
    ball = m.sphere(R) & m.box(4*R, 4*R, 2*R, origin=(-2*R, -2*R, 0))
    out = [m.cylinder(d/2, R + 120), m.cylinder(30, R + 60, origin=(.6*R, 0, 0))]
    inn = [m.cylinder(d/2 - q, R + 120), m.cylinder(25, R + 60, origin=(.6*R, 0, 0))]
    return ball.fuse(*out).cut(m.sphere(R - s), *inn)


@part(dict(a=400., s=10., d=100., p=12.), [dict(d=40.), dict(a=250.), dict(p=30.), dict(d=250.)], None, 50, 1e-7)
def pipe_branch_with_pad(m):                                             # cylinder with a radial nozzle and a reinforcing pad
    a, s, d, p = m["a"], m["s"], m["d"], m["p"]
    shell = m.cylinder(a, 900, origin=(-450, 0, 0), axis=(1, 0, 0)) + (m.cylinder(a + p, 900, origin=(-450, 0, 0), axis=(1, 0, 0)) & m.cylinder(d/2 + 60, a + 2*p)) + m.cylinder(d/2, a + 150)
    return shell.cut(m.cylinder(a - s, 900, origin=(-450, 0, 0), axis=(1, 0, 0)), m.cylinder(d/2 - 8, a + 150))


@part(dict(R=152., D=114.3, s=3.6), [dict(R=60.), dict(s=20.), dict(R=500., D=219.1, s=6.3)], lambda p: pi/4*(p.D**2 - (p.D - 2*p.s)**2)*(pi/2*p.R + 100), 25)
def elbow(m):                                                            # EN 10253-2 type 3D, DN 100, with two straight ends of 50
    R, D, s = m["R"], m["D"], m["s"]
    ring = m.disk((0, 0, 0), D/2) - m.disk((0, 0, 0), D/2 - s)
    path = m.wire(m.line((0, 0, 0), (0, 0, 50)), m.arc((R, 0, 50), R, 0, pi/2, normal=(0, 1, 0), xdir=(-1, 0, 0)), m.line((R, 0, 50 + R), (R + 50, 0, 50 + R)))
    return m.sweep(ring, path)


@part(dict(D=114.3, s=5.), [dict(s=1.), dict(s=20.), dict(D=60.3)], lambda p: tee(p.D/2) - tee(p.D/2 - p.s), 16, 1e-8)
def equal_tee(m):                                                        # two pipes of the same diameter: the curves meet in two points
    D, s = m["D"], m["s"]
    t = lambda r: m.cylinder(r, 300, origin=(-150, 0, 0), axis=(1, 0, 0)) + m.cylinder(r, 150)
    return t(D/2) - t(D/2 - s)


def tee(r):                                                              # half of the common part of two equal cylinders is 8/3 r^3
    return pi*r*r*450 - 8/3*r**3


@part(dict(a=200., d=100., h=150., s=4.), [dict(d=195.), dict(h=30.), dict(s=20.), dict(d=20.)], None, 25, 1e-7)
def hopper(m):                                                           # square to round
    a, d, h, s = m["a"], m["d"], m["h"], m["s"]
    t = lambda q: m.loft([m.rect(a - 2*q, a - 2*q, origin=(q - a/2, q - a/2, 0)), m.disk((0, 0, h), d/2 - q)], ruled=True)
    return t(0) - t(s)


# ---- lattices, springs, others ----
@part(dict(L=10., r=.8, R=1.4), [dict(r=.2, R=.5), dict(R=2.5), dict(r=1.3), dict(L=30.)], None, 1.2, 1e-7)
def bcc_node(m):                                                         # eight struts on a ball, cut by the cell
    L, r, R = m["L"], m["r"], m["R"]
    s = m.sphere(R).fuse(*[m.cylinder(r, 1.2*L, axis=(i, j, k)) for i in (-1, 1) for j in (-1, 1) for k in (-1, 1)])
    return s & m.box(L, L, L, origin=(-L/2, -L/2, -L/2))


@part(dict(D=20., d=3., p=6., n=4.), [dict(p=3.5), dict(d=5.), dict(n=7.5), dict(D=60., p=25.)], lambda p: pi/4*p.d**2*p.n*sqrt((pi*p.D)**2 + p.p**2), 2.2, 1e-8)
def coil_spring(m):                                                      # the disk is normal to the helix
    D, d, p, n = (m[k] for k in "Ddpn")
    return m.sweep(m.disk((D/2, 0, 0), d/2, normal=(0, pi*D, p)), m.helix(D/2, pitch=p, turns=n))


@part(dict(l=12., t=.5, h=20., f=1.), [dict(t=3.), dict(h=5.), dict(f=4.), dict(l=6.)], lambda p: honeycomb(p)*(2*p.f) + (honeycomb(p) - honeycomb(p, p.t))*p.h, 3)
def sandwich_cell(m):                                                    # one hexagonal cell of a honeycomb between two skins
    l, t, h, f = (m[k] for k in "lthf")
    H = lambda q, z, e: m.polygon([((l - q)*sc.cos(sc.rad(60*i)), (l - q)*sc.sin(sc.rad(60*i)), z) for i in range(6)]).extrude((0, 0, e))
    return H(0, 0, 2*f + h) - H(t, f, h)


def honeycomb(p, q=0.):
    return 1.5*sqrt(3)*(p.l - q)**2


@part(dict(R=80., w=10., h=30., r=4.), [dict(w=25.), dict(r=1.), dict(R=120.), dict(h=60.)], None, 11, 1e-7)
def spoked_wheel(m):
    R, w, h, r = (m[k] for k in "Rwhr")
    rim, hub = m.cylinder(R + 10, h) - m.cylinder(R, h), m.cylinder(25, h)
    arms = [m.box(R - 15, w, h/2, origin=(20, -w/2, h/4)).rotate(sc.rad(72*i)) for i in range(5)]
    s = (hub + rim).fuse(*arms)
    return s.fillet(r, lambda e: abs(e.tangent()[2]) > .99*e.length and np.hypot(*e.midpoint[:2]) < 26 and not e.smooth).cut(m.cylinder(15, h))


@part(dict(c=160., R=30., q=18., t=20.), [dict(c=100.), dict(q=12.), dict(t=8.), dict(R=45.)], None, 9, 1e-7)
def connecting_rod(m):
    c, R, q, t = m["c"], m["R"], m["q"], m["t"]
    s = m.cylinder(R, t) + m.cylinder(q, t, origin=(c, 0, 0)) + m.box(c, 16, t, origin=(0, -8, 0))
    s = s.fillet(8, lambda e: abs(e.tangent()[2]) > .99*e.length and not e.smooth)
    slot = m.box(c - 80, 8, 4, origin=(48, -4, 0)).tag("slot")
    return s.cut(m.cylinder(R - 8, t), m.cylinder(q - 6, t, origin=(c, 0, 0)), slot, slot.translate(0, 0, t - 4))
