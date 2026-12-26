"""Thirty structural parts, modelled from the dimensions of a drawing with the public interface. Beside every part stands `truth`: the same body as weighted points
(integrals.py), from which volume, centroid and inertia follow without a CAD kernel, and where it is short a formula of the area. The faces of the support
and of the load are found by the tags `support` and `load`. drawn_check.py checks them and prints the table."""
from math import atan2, comb, hypot, pi

import numpy as np

import structcad as sc
from structcad.mesh import swept_parts
from integrals import about, ball, box, column, cylinder, gauss, less, moved, prism, revolved, strip

PARTS = {}


def part(size, truth, area=None, mesh=None, quick=False, other=None, bodies=1, tol=1e-9, **values):
    def add(f):
        PARTS[f.__name__] = dict(build=f, values=values, truth=truth, area=area, size=size, mesh=mesh or {}, quick=quick, other=other or {}, bodies=bodies, tol=tol)
        return f
    return add


def tagged(s, tag, rule):
    """The shape with a tag on the faces that the rule selects."""
    found = [f for f in s.faces if rule(f)]
    if not found:
        raise ValueError(f"no face for the tag {tag}")
    for f in found:
        f.tag(tag)
    return s


def plane(axis, value, eps=1e-6):
    """Rule: plane faces normal to an axis, at a coordinate given as number or expression."""
    return lambda f: f.type == "plane" and abs(abs(f.normal[axis]) - 1) < 1e-9 and abs(f.centroid[axis] - getattr(value, "value", value)) < eps


def zero(x, y):
    return 0*x


def fillet_ring(R, r, z, up=1):
    """Material of a fillet of the radius r at the foot of a shaft of the radius R on the plane z: square less quarter disk, as a revolved area."""
    q, wq = gauss(0, pi/2, 24)
    a, wa = pi/2*np.sin(q)**2, wq*pi/2*np.sin(2*q)                        # smooth at both ends
    x, w = gauss(0, 1, 6)
    # rays from the corner point (R, z): the region between the corner and the arc
    f = 1/(np.cos(a) + np.sin(a) + np.sqrt(2*np.sin(a)*np.cos(a)))     # distance to the arc, for r = 1
    A, X = np.meshgrid(a, x, indexing="ij")
    rho = r*f[:, None]*X
    W = (wa[:, None]*w*rho*r*f[:, None]).ravel()
    u, v = R + (rho*np.cos(A)).ravel(), z + up*(rho*np.sin(A)).ravel()
    t = 2*pi*np.arange(8)/8
    return (np.concatenate([W*u*pi/4 for _ in t]), np.concatenate([np.column_stack([u*np.cos(q), u*np.sin(q), v]) for q in t]))


def corner_fillet(r, h, o, sx, sy, axis=2):
    """Material of a fillet along a straight inner corner: square less quarter disk, extruded; sx, sy: directions of the walls."""
    q, wq = gauss(0, pi/2, 24)
    a, wa = pi/2*np.sin(q)**2, wq*pi/2*np.sin(2*q)                        # smooth at both ends
    x, w = gauss(0, 1, 6)
    f = 1/(np.cos(a) + np.sin(a) + np.sqrt(2*np.sin(a)*np.cos(a)))
    A, X = np.meshgrid(a, x, indexing="ij")
    rho = r*f[:, None]*X
    W = (wa[:, None]*w*rho*r*f[:, None]).ravel()
    P = np.column_stack([sx*(rho*np.cos(A)).ravel(), sy*(rho*np.sin(A)).ravel()])
    z, wz = gauss(0, h, 2)
    Q = np.concatenate([np.column_stack([P, np.full(len(P), q)]) for q in z])
    Q = Q if axis == 2 else Q[:, [2, 0, 1]] if axis == 0 else Q[:, [1, 2, 0]]
    return np.concatenate([W*q for q in wz]), Q + np.array(o)


# ---- brackets and fittings ----
@part(7, lambda p: [box(p.a, p.b, p.t), box(p.t, p.b, p.h - p.t, (0, 0, p.t)), prism([(p.t, p.t), (p.t, p.a - 10), (p.h - 10, p.t)], p.g, (0, (p.b - p.g)/2, 0), 1)]
      + [less(cylinder(p.d/2, p.t, (p.a - 20, y, 0))) for y in (15, p.b - 15)] + [less(cylinder(p.d/2, p.t, (0, y, p.h - 20), 0)) for y in (15, p.b - 15)],
      quick=True, a=70., b=80., h=90., t=8., g=6., d=11.)
def gusset_bracket(m):
    """Angle bracket with a triangular gusset and four bolts M10."""
    a, b, h, t, g, d = (m[k] for k in "abhtgd")
    s = m.box(a, b, t).tag("base") + m.box(t, b, h) + m.polygon([(t, (b - g)/2, t), (a - 10, (b - g)/2, t), (t, (b - g)/2, h - 10)]).extrude((0, g, 0))
    s = s.cut(*[m.cylinder(d/2, t, origin=(a - 20, y, 0)).tag("load") for y in (15, b - 15)], *[m.cylinder(d/2, t, origin=(0, y, h - 20), axis=(1, 0, 0)).tag("support") for y in (15, b - 15)])
    return s


def lug_outline(R, w, h):
    """Tangent from (w, 0) to the circle of the radius R about (0, h): point of contact."""
    L2 = w*w + h*h
    s = R/L2
    k = (L2 - R*R)**.5
    # contact point: centre + R n, with n the unit normal of the tangent on the right side
    nx, ny = (R*w + h*k)/L2, (w*k - R*h)/L2
    return (R*nx, h + R*ny), s


def lug_truth(p, t, y):
    (x, z), _ = lug_outline(p.R, p.w, p.h)
    e = atan2(z - p.h, x)
    c = cylinder(p.R, t, (0, 0, 0), 2, start=e, end=pi - e)              # sector above the contact points, then x -> x, y -> z
    return [prism([(0, -p.w), (0, p.w), (z, x), (p.h, 0), (z, -x)], t, (0, y, 0), 1), (c[0], np.column_stack([c[1][:, 0], y + c[1][:, 2], p.h + c[1][:, 1]])),
            less(cylinder(p.d/2, t, (0, y, p.h), 1))]


@part(6, lambda p: [box(2*p.w, 2*p.t + p.g, p.b, (-p.w, 0, -p.b))] + lug_truth(p, p.t, 0) + lug_truth(p, p.t, p.t + p.g), quick=True, other=dict(d=26., g=30.),
      w=30., R=18., h=50., t=9., g=14., b=15., d=16.)
def tapered_clevis(m):
    """Clevis with two lugs whose sides are tangent to the eye."""
    w, R, h, t, g, b, d = (m[k] for k in ("w", "R", "h", "t", "g", "b", "d"))
    (x, z), _ = lug_outline(R, w, h)
    lug = m.face(m.wire(m.line((-w, 0, 0), (w, 0, 0)), m.line((w, 0, 0), (x, 0, z)), m.arc3((x, 0, z), (0, 0, h + R), (-x, 0, z)), m.line((-x, 0, z), (-w, 0, 0))),
                 m.wire(m.circle(d/2, (0, 0, h), (0, 1, 0)))).extrude((0, t, 0)).tag("lug")
    s = m.box(2*w, 2*t + g, b, origin=(-w, 0, -b)).fuse(lug, lug.translate(0, t + g, 0))
    s = tagged(s, "support", plane(2, -b))
    return tagged(s, "load", lambda f: f.type == "cylinder" and f.area < pi*d.value*t.value*.75 and abs(f.centroid[2] - h.value) < d.value/2 + 1e-9)


@part(9, lambda p: [cylinder(p.D/2, p.C), cylinder(p.F/2, p.f, (0, 0, p.C)), less(cylinder(p.B/2, p.C + p.f))]
      + [less(cylinder(p.L/2, p.C, (p.K/2*np.cos(a), p.K/2*np.sin(a), 0))) for a in 2*pi*(np.arange(8) + .5)/8],
      area=lambda p: pi*(p.D*p.C + p.F*p.f + p.B*(p.C + p.f)) + 2*pi/4*(p.D**2 - p.B**2) + 8*pi*p.L*p.C - 16*pi/4*p.L**2, quick=True, other=dict(L=21., D=230.),
      D=220., K=180., L=18., C=20., F=158., f=3., B=90.)
def raised_face_flange(m):
    """Flange with a raised face and eight bolts on a circle."""
    D, K, L, C, F, f, B = (m[k] for k in "DKLCFfB")
    bolts = [m.cylinder(diameter=L, height=C, origin=(K/2*sc.cos(a), K/2*sc.sin(a), 0)).tag("support") for a in 2*pi*(np.arange(8) + .5)/8]
    s = (m.cylinder(diameter=D, height=C) + m.cylinder(diameter=F, height=f, origin=(0, 0, C))).cut(m.cylinder(diameter=B, height=C + f), *bolts)
    return tagged(s, "load", plane(2, C + f))


def rib_truth(p):
    """Triangular rib from the wall of the hub (x^2 + y^2 = R^2) to the radius E, falling linearly to zero."""
    return strip(lambda y: np.sqrt(p.R**2 - y*y), lambda y: 0*y + p.E, -p.t/2, p.t/2, zero, lambda x, y: p.h*(p.E - x)/(p.E - p.R*.9))


@part(8, lambda p: [cylinder(p.D/2, p.C, (0, 0, -p.C)), cylinder(p.R, p.H), less(cylinder(p.B/2, p.C + p.H, (0, 0, -p.C)))]
      + [moved(rib_truth(p), A=about(2, a)) for a in pi/3*np.arange(6)] + [less(cylinder(9, p.C, (80*np.cos(a), 80*np.sin(a), -p.C))) for a in pi/3*(np.arange(6) + .5)], other=dict(t=16.),
      D=200., C=15., R=40., H=70., B=60., E=92., h=50., t=8.)
def ribbed_hub(m):
    """Hub on a base flange with six triangular ribs between the bolts."""
    D, C, R, H, B, E, h, t = (m[k] for k in "DCRHBEht")
    q = .9*R                                                              # the rib starts inside of the wall of the hub
    rib = m.polygon([(q, -t/2, 0), (E, -t/2, 0), (q, -t/2, h)]).extrude((0, t, 0))
    s = m.cylinder(D/2, C, origin=(0, 0, -C)).tag("flange").fuse(m.cylinder(R, H), *[rib.rotate(a) for a in pi/3*np.arange(6)])
    s = s.cut(m.cylinder(B/2, C + H, origin=(0, 0, -C)).tag("load"), *[m.cylinder(9, C, origin=(80*np.cos(a), 80*np.sin(a), -C)) for a in pi/3*(np.arange(6) + .5)])
    return tagged(s, "support", plane(2, -C))


@part(5, lambda p: [box(p.L, p.W, p.H), less(box(p.L - 2*p.t, p.W, p.H - p.c, (p.t, 0, p.c)))]
      + [less(cylinder(p.d/2, p.t, (x, p.W/2, p.H*.6), 0)) for x in (0, p.L - p.t)] + [less(box(p.s, p.d, p.c, (p.L/2 - p.s/2, p.W/2 - p.d/2, 0)))]
      + [less(cylinder(p.d/2, p.c, (p.L/2 + s*p.s/2, p.W/2, 0), 2, start=-pi/2 + (s < 0)*pi, end=pi/2 + (s < 0)*pi)) for s in (-1, 1)], quick=True, other=dict(s=3.),
      L=80., W=30., H=40., t=6., c=8., d=10., s=20.)
def slotted_fork(m):
    """Milled fork with a slotted hole for the adjustment."""
    L, W, H, t, c, d, s = (m[k] for k in "LWHtcds")
    r = d/2
    slot = m.face(m.wire(m.line((L/2 - s/2, W/2 - r, 0), (L/2 + s/2, W/2 - r, 0)), m.arc3((L/2 + s/2, W/2 - r, 0), (L/2 + s/2 + r, W/2, 0), (L/2 + s/2, W/2 + r, 0)),
                         m.line((L/2 + s/2, W/2 + r, 0), (L/2 - s/2, W/2 + r, 0)), m.arc3((L/2 - s/2, W/2 + r, 0), (L/2 - s/2 - r, W/2, 0), (L/2 - s/2, W/2 - r, 0))))
    pins = [m.cylinder(r, t, origin=(x, W/2, .6*H), axis=(1, 0, 0)).tag("load") for x in (0, L - t)]
    return (m.box(L, W, H) - m.box(L - 2*t, W, H - c, origin=(t, 0, c))).cut(slot.extrude((0, 0, c)).tag("support"), *pins)


@part(8, lambda p: [box(p.L, p.a, p.T, (0, -p.a/2, 0)), less(cylinder(p.d/2, p.T, (p.a/2, 0, 0)))] + [less(cylinder(7, p.T, (p.L - 25, y, 0))) for y in (-p.a/4, p.a/4)]
      + [less(moved(_countersink(p), (p.a/2, 0, p.T)))], quick=True, L=140., a=60., T=16., d=20., k=30.)
def countersunk_strap(m):
    """Strap with a countersunk pin hole and two bolt holes."""
    L, a, T, d, k = m["L"], m["a"], m["T"], m["d"], m["k"]
    s = m.box(L, a, T, origin=(0, -a/2, 0)).hole(diameter=d, origin=(a/2, 0, T), countersink=(k, pi/2))
    s = s.cut(*[m.cylinder(7, T, origin=(L - 25, y, 0)).tag("support") for y in (-a/4, a/4)])
    return tagged(s, "load", lambda f: f.type == "cylinder" and abs(f.centroid[0] - a.value/2) < d.value)


def _countersink(p):
    h = (p.k - p.d)/2
    return revolved([(p.d/2, -h), (p.k/2, 0), (p.d/2, 0)])


# ---- tubes ----
def branch_truth(R, T, r, t, L, angle):
    """Branch tube on a chord (axis x) at the angle to its axis, in the plane x-z: outside the chord, and the hole in the wall of the chord."""
    s, c = np.sin(angle), np.cos(angle)
    A = np.array([[s, 0, c], [0, 1, 0], [-c, 0, s]])                      # local z along the branch

    def out(q):                                                          # height along the branch where it leaves the cylinder y^2 + z^2 = q^2
        return lambda x, y: (np.sqrt(q*q - y*y) + c*x)/s
    end = lambda x, y: 0*x + L                                            # noqa: E731
    return [moved(column(r, out(R), end, r - t), A=A), less(moved(column(r - t, out(R - T), out(R)), A=A))]


@part(9, lambda p: [cylinder(p.R, p.L, (-p.L/2, 0, 0), 0, inner=p.R - p.T)] + branch_truth(p.R, p.T, p.r, p.t, p.H, pi/2), other=dict(r=38.), quick=True, R=45., T=6., L=240., r=30., t=4., H=110.)
def tee_joint(m):
    """T-joint of two tubes, bored through."""
    return _joint(m, m["H"], pi/2)


@part(9, lambda p: [cylinder(p.R, p.L, (-p.L/2, 0, 0), 0, inner=p.R - p.T)] + branch_truth(p.R, p.T, p.r, p.t, p.H, p.q), other=dict(q=pi/3), R=45., T=6., L=280., r=28., t=4., H=140., q=pi/4)
def y_joint(m):
    """Y-joint of two tubes at 45 degrees; the angle is a parameter."""
    return _joint(m, m["H"], m["q"])


def _joint(m, H, q):
    R, T, L, r, t = (m[k] for k in "RTLrt")
    axis = (sc.cos(q), 0, sc.sin(q)) if isinstance(q, sc.Expr) else (0, 0, 1)
    s = (m.cylinder(R, L, origin=(-L/2, 0, 0), axis=(1, 0, 0)).tag("chord") + m.cylinder(r, H, axis=axis).tag("branch"))
    s = s.cut(m.cylinder(R - T, L, origin=(-L/2, 0, 0), axis=(1, 0, 0)), m.cylinder(r - t, H, axis=axis))
    s = tagged(s, "support", lambda f: f.type == "plane" and abs(abs(f.normal[0]) - 1) < 1e-9 and "chord" in f.tags)
    return tagged(s, "load", lambda f: f.type == "plane" and "branch" in f.tags)


@part(8, lambda p: [_elbow(p), moved(cylinder(p.F/2, p.C, inner=p.r - p.t), (p.R, 0, -p.C)), cylinder(p.F/2, p.C, (-p.C, 0, p.R), 0, inner=p.r - p.t)]
      + [less(cylinder(5, p.C, (p.R + 42*np.cos(a), 42*np.sin(a), -p.C))) for a in pi/2*np.arange(4) + pi/4] + [less(cylinder(5, p.C, (-p.C, 42*np.cos(a), p.R + 42*np.sin(a)), 0)) for a in pi/2*np.arange(4) + pi/4],
      R=80., r=30., t=5., F=104., C=12.)
def flanged_elbow(m):
    """Pipe bend of 90 degrees with two drilled flanges."""
    R, r, t, F, C = (m[k] for k in "RrtFC")
    ring = m.disk(r, (R, 0, 0)) - m.disk(r - t, (R, 0, 0))
    bend = ring.revolve(pi/2, axis=(0, -1, 0))
    one = (m.cylinder(F/2, C, origin=(R, 0, -C)) - m.cylinder(r - t, C, origin=(R, 0, -C))).cut(*[m.cylinder(5, C, origin=(R + 42*np.cos(a), 42*np.sin(a), -C)).tag("support") for a in pi/2*np.arange(4) + pi/4])
    two = (m.cylinder(F/2, C, origin=(-C, 0, R), axis=(1, 0, 0)) - m.cylinder(r - t, C, origin=(-C, 0, R), axis=(1, 0, 0))).cut(*[m.cylinder(5, C, origin=(-C, 42*np.cos(a), R + 42*np.sin(a)), axis=(1, 0, 0)).tag("load") for a in pi/2*np.arange(4) + pi/4])
    return bend.fuse(one, two)


def _elbow(p):
    t = 2*pi*np.arange(16)/16
    s, ws = gauss(p.r - p.t, p.r, 4)
    q, wq = gauss(0, pi/2, 24)
    S, T, Q = (a.ravel() for a in np.meshgrid(s, t, q, indexing="ij"))
    x = p.R + S*np.cos(T)
    return (np.multiply.outer(np.multiply.outer(ws*s, np.full(16, pi/8)), wq).ravel()*x, np.column_stack([x*np.cos(Q), S*np.sin(T), x*np.sin(Q)]))


@part(5, lambda p: [ball(p.R)] + [_strut(p, ax, s) for ax in range(3) for s in (0, 1)], other=dict(R=16., r=9.), quick=True, L=40., R=12., r=6.)
def lattice_node(m):
    """Node of a cubic lattice: ball with six struts."""
    L, R, r = m["L"], m["R"], m["r"]
    s = m.sphere(R).fuse(*[m.cylinder(r, 2*L, center=(0, 0, 0), axis=a) for a in ((1, 0, 0), (0, 1, 0), (0, 0, 1))])
    s = tagged(s, "support", plane(2, -L))
    return tagged(s, "load", plane(2, L))


def _strut(p, ax, s):
    w, X = column(p.r, lambda x, y: np.sqrt(p.R**2 - x*x - y*y), lambda x, y: 0*x + p.L)
    X = X*[1, 1, 1 - 2*s]
    return w, X if ax == 2 else X[:, [2, 0, 1]] if ax == 0 else X[:, [1, 2, 0]]


@part(6, lambda p: [cylinder(p.r, p.L, (0, 0, -p.L - p.R)), _eye(p), less(_eye_cap(p))], quick=True, R=30., r=7., q=10., L=70.)
def eye_bolt(m):
    """Eye of round bar on a shank."""
    R, r, q, L = m["R"], m["r"], m["q"], m["L"]
    s = m.torus(R, q, axis=(0, 1, 0)).tag("load") + m.cylinder(r, L, origin=(0, 0, -L - R)).tag("shank")
    return tagged(s, "support", lambda f: f.type == "plane")


def _eye(p):
    t, S = 2*pi*np.arange(16)/16, gauss(0, p.q, 4)
    a = 2*pi*np.arange(16)/16
    s, T, A = (b.ravel() for b in np.meshgrid(S[0], t, a, indexing="ij"))
    x = p.R + s*np.cos(T)
    return np.repeat(S[1]*S[0], 256)*(pi/8)**2*x, np.column_stack([x*np.cos(A), s*np.sin(T), x*np.sin(A)])


def _eye_cap(p):
    """Part of the shank inside of the torus: from its lower side up to z = -R."""
    return column(p.r, lambda x, y: -np.sqrt((p.R + np.sqrt(p.q**2 - y*y))**2 - x*x), lambda x, y: 0*x - p.R)


# ---- airframe ----
@part(6, lambda p: [box(p.L, p.t, p.H, (0, 0, 0)), box(p.L, p.w - p.t, p.t, (0, p.t, 0)), box(p.L, p.w - p.t, p.t, (0, p.t, p.H - p.t))]
      + [B for x, r in zip((.18, .5, .82), (p.r, p.r*1.2, p.r)) for B in (less(cylinder(r, p.t, (x*p.L, 0, p.H/2), 1)), cylinder(r + p.t, p.c, (x*p.L, p.t, p.H/2), 1, inner=r))],
      quick=True, other=dict(r=26.), L=300., H=90., t=2.5, w=20., r=22., c=8.)
def rib_lightening_holes(m):
    """Wing rib: web, two flanges and three lightening holes with a collar."""
    L, H, t, w, r, c = (m[k] for k in "LHtwrc")
    s = m.box(L, t, H).tag("web").fuse(m.box(L, w, t).tag("lower"), m.box(L, w, t, origin=(0, 0, H - t)).tag("upper"),
                                       *[m.cylinder(R + t, t + c, origin=(x*L, 0, H/2), axis=(0, 1, 0)) for x, R in ((.18, r), (.5, 1.2*r), (.82, r))])
    s = s.cut(*[m.cylinder(R, t + c, origin=(x*L, 0, H/2), axis=(0, 1, 0)) for x, R in ((.18, r), (.5, 1.2*r), (.82, r))])
    s = tagged(s, "support", plane(0, 0))
    return tagged(s, "load", plane(2, H))


@part(8, lambda p: [box(p.L, p.b, p.t, (0, -p.b/2, 0)), box(p.L, p.f, p.tf, (0, -p.f/2, p.t)),
                    _upright([(0, 0), (p.L, 0), (p.L, p.e), (p.L - p.run, p.h), (0, p.h)], p.tw, (0, -p.tw/2, p.t + p.tf)),
                    box(p.L - p.run, p.c, p.tc, (0, -p.c/2, p.t + p.tf + p.h))],
      quick=True, other=dict(run=150.), L=250., b=80., t=3., f=40., tf=2.5, tw=3., h=30., e=3., run=90., c=20., tc=3.)
def stringer_runout(m):
    """I-stringer on a strip of skin; at the run-out the cap ends and the web falls to a small height."""
    L, b, t, f, tf, tw, h, e, run, c, tc = (m[k] for k in ("L", "b", "t", "f", "tf", "tw", "h", "e", "run", "c", "tc"))
    z = t + tf
    web = m.polygon([(0, -tw/2, z), (L, -tw/2, z), (L, -tw/2, z + e), (L - run, -tw/2, z + h), (0, -tw/2, z + h)]).extrude((0, tw, 0)).tag("web")
    s = m.box(L, b, t, origin=(0, -b/2, 0)).fuse(m.box(L, f, tf, origin=(0, -f/2, t)), web, m.box(L - run, c, tc, origin=(0, -c/2, z + h)).tag("cap"))
    s = tagged(s, "support", plane(0, 0))
    return tagged(s, "load", plane(0, L))


def _upright(P, t, o):
    """Polygon (x, z) extruded along y."""
    return prism([(z, x) for x, z in P], t, o, 1)


def pocket(a, b, h, R, r, o):
    """Pocket with the corner radius R and the radius r < R at the floor, open at the top."""
    out = []
    q, wq = gauss(0, pi/2, 24)
    z, wz = gauss(r, h, 2)
    for zi, wi, d in [*zip(r*(1 - np.sin(q)), wq*r*np.cos(q), r*(1 - np.cos(q))), *zip(z, wz, 0*z)]:
        k = R - d
        flat = [box(a - 2*R, b - 2*d, 1, (R, d, 0)), box(k, b - 2*R, 1, (d, R, 0)), box(k, b - 2*R, 1, (a - R, R, 0))]
        flat += [cylinder(k, 1, (x, y, 0), start=s, end=s + pi/2) for x, y, s in ((R, R, pi), (a - R, R, 1.5*pi), (a - R, b - R, 0), (R, b - R, pi/2))]
        out += [(w*wi, X*[1, 1, 0] + [0, 0, zi] + np.array(o)) for w, X in flat]
    return out


@part(12, lambda p: [box(p.L, p.W, p.h)] + [less(B) for i in range(3) for j in range(2) for B in
      pocket((p.L - 4*p.w)/3, (p.W - 3*p.w)/2, p.h - p.t, p.R, p.r, (p.w + i*(p.L - p.w)/3, p.w + j*(p.W - p.w)/2, p.t))],
      mesh=dict(min_size=5.), other=dict(r=7., w=8.), L=300., W=160., h=25., t=4., w=6., R=10., r=4.)
def pocketed_panel(m):
    """Integrally stiffened panel milled from plate: six pockets with rounded corners and floors."""
    L, W, h, t, w, R, r = (m[k] for k in "LWhtwRr")
    a, b = (L - 4*w)/3, (W - 3*w)/2
    tools = []
    for i in range(3):
        for j in range(2):
            o = (w + i*(a + w), w + j*(b + w), t)
            B = m.box(a, b, h - t, origin=o)
            B = B.fillet(R, lambda e: abs(e.tangent[2]) > .999)
            tools.append(B.fillet(r, "zmin").tag("pocket"))
    s = m.box(L, W, h).cut(*tools)
    s = tagged(s, "support", plane(0, 0))
    return tagged(s, "load", plane(2, 0))


def tapered(lo, hi, z0, z1):
    """Between the corners lo(z) and hi(z) of a rectangle that change linearly with z."""
    z, wz = gauss(z0, z1, 4)
    out = []
    for q, w in zip(z, wz):
        (a, b), (c, d) = lo(q), hi(q)
        W, X = box(c - a, d - b, 1, (a, b, 0))
        out.append((W*w, X*[1, 1, 0] + [0, 0, q]))
    return np.concatenate([o[0] for o in out]), np.concatenate([o[1] for o in out])


def _box_truth(p):
    f = lambda a, b: (lambda z: a + (b - a)*z/p.S)                        # noqa: E731
    x, c, h = f(0, p.sweep), f(p.c1, p.c2), f(p.h1, p.h2)
    whole = tapered(lambda z: (x(z), -h(z)/2), lambda z: (x(z) + c(z), h(z)/2), 0, p.S)
    cuts = [0, *(p.S*k/3 - p.tr/2 for k in (1, 2)), p.S], [0, *(p.S*k/3 + p.tr/2 for k in (1, 2)), p.S]
    return [whole] + [less(tapered(lambda z: (x(z) + p.ts, -h(z)/2 + p.tk), lambda z: (x(z) + c(z) - p.ts, h(z)/2 - p.tk), a, b)) for a, b in zip(cuts[1][:3], cuts[0][1:])]


@part(25, lambda p: _box_truth(p), quick=True, other=dict(sweep=300.), S=900., c1=300., c2=180., h1=90., h2=50., sweep=120., ts=5., tk=4., tr=5.)
def swept_wing_box(m):
    """Swept and tapered wing box with two spars, two skins and two ribs inside, open at both ends."""
    S, c1, c2, h1, h2, sw, ts, tk, tr = (m[k] for k in ("S", "c1", "c2", "h1", "h2", "sweep", "ts", "tk", "tr"))
    outer = m.loft([m.rect(c1, h1, origin=(0, -h1/2, 0)), m.rect(c2, h2, origin=(sw, -h2/2, S))], ruled=True).tag("outside")
    inner = m.loft([m.rect(c1 - 2*ts, h1 - 2*tk, origin=(ts, tk - h1/2, 0)), m.rect(c2 - 2*ts, h2 - 2*tk, origin=(sw + ts, tk - h2/2, S))], ruled=True)
    ribs = [m.box(2*c1 + 2*sw, 2*h1, tr, origin=(-c1/2, -h1, S*k/3 - tr/2)) for k in (1, 2)]
    s = outer - inner.cut(*ribs)
    s = tagged(s, "support", plane(2, 0))
    return tagged(s, "load", plane(2, S))


UPPER = np.array([(0, 0), (-.02, .16), (.25, .30), (.65, .14), (1, 0)])   # Bezier points of the profile, chord 1
LOWER = np.array([(0, 0), (.03, -.05), (.35, .06), (.7, .05), (1, 0)])


def _section(P, c, q, f):
    """Control points scaled to the chord, turned about 40 % of the chord by the angle q; f: module with sin and cos."""
    x, y = c*(P[:, 0] - .4), c*P[:, 1]
    return x*f.cos(q) - y*f.sin(q), x*f.sin(q) + y*f.cos(q)


def _blade_truth(p):
    s, ws = gauss(0, 1, 10)
    N = np.array([comb(4, k)*s**k*(1 - s)**(4 - k) for k in range(5)]).T
    D = np.array([comb(4, k)*(k*s**(k - 1)*(1 - s)**(4 - k) if k else 0) - comb(4, k)*((4 - k)*s**k*(1 - s)**(3 - k) if k < 4 else 0) for k in range(5)]).T
    out = []
    for z, wz in zip(*gauss(0, 1, 6)):
        U, L = (np.column_stack(_section(P, p.c1, 0, np))*(1 - z) + np.column_stack(_section(P, p.c2, p.twist, np))*z for P in (UPPER, LOWER))
        for e, we in zip(*gauss(0, 1, 4)):
            X, Xs, Xe = N @ (L*(1 - e) + U*e), D @ (L*(1 - e) + U*e), N @ (U - L)
            out.append((wz*p.H*we*ws*(Xs[:, 0]*Xe[:, 1] - Xs[:, 1]*Xe[:, 0]), np.column_stack([X, np.full(len(X), z*p.H)])))
    return np.concatenate([o[0] for o in out]), np.concatenate([o[1] for o in out])


@part(4, lambda p: [_blade_truth(p), box(60, 34, p.tp, (-28, -14, -p.tp)), _root(p)], other=dict(twist=.8), H=90., c1=42., c2=30., twist=.5, tp=5., n=9., k=15., hr=16.)
def turbine_blade(m):
    """Twisted blade between Bezier profiles, with platform and dovetail root."""
    H, c1, c2, tw, tp, n, k, hr = (m[q] for q in ("H", "c1", "c2", "twist", "tp", "n", "k", "hr"))

    def profile(c, q, z):
        return m.face(m.wire(*[m.bspline([(x, y, z) for x, y in zip(*_section(P, c, q, sc))][::d], degree=4) for P, d in ((LOWER, 1), (UPPER, -1))]))
    blade = m.loft([profile(c1, 0*c1, 0*H), profile(c2, tw, H)], ruled=True).tag("blade")
    root = m.polygon([(-28, 3 - n/2, -tp), (-28, 3 - k/2, -tp - hr), (-28, 3 + k/2, -tp - hr), (-28, 3 + n/2, -tp)]).extrude((60, 0, 0)).tag("root")
    s = m.box(60, 34, tp, origin=(-28, -14, -tp)).fuse(blade, root)
    s = tagged(s, "support", lambda f: "root" in f.tags and abs(f.normal[0]) < 1e-9 and abs(f.normal[2]) < .9)
    return tagged(s, "load", plane(2, H))


def _root(p):
    return prism([(3 - p.n/2, -p.tp), (3 - p.k/2, -p.tp - p.hr), (3 + p.k/2, -p.tp - p.hr), (3 + p.n/2, -p.tp)], 60, (-28, 0, 0), 0)


def _panel_truth(p):
    R, i, out = p.R, p.R - p.ts, []
    a = p.q
    out += [cylinder(R, p.L, (0, 0, 0), inner=i, start=-a/2, end=a/2), cylinder(i, p.tf, (0, 0, p.L/2 - p.tf/2), inner=R - p.hf, start=-a/2, end=a/2)]
    for k in (-1, 0, 1):
        w, X = strip(lambda y: 0*y + R - p.h, lambda y: np.sqrt(i*i - y*y), -p.tw/2, p.tw/2, zero, lambda x, y: 0*x + 1)
        for z0 in (0, p.L/2 + p.tf/2):
            out.append(moved((w*(p.L - p.tf)/2, X*[1, 1, (p.L - p.tf)/2] + [0, 0, z0]), A=about(2, k*a/4)))
    return out


@part(14, lambda p: _panel_truth(p), other=dict(h=20.), quick=True, R=600., L=300., q=.5, ts=3., h=30., tw=4., hf=60., tf=5.)
def fuselage_panel(m):
    """Curved panel with three stringers and a frame."""
    R, L, q, ts, h, tw, hf, tf = (m[k] for k in ("R", "L", "q", "ts", "h", "tw", "hf", "tf"))
    sector = lambda r1, r2, z, l: m.rect(r2 - r1, l, origin=(r1, 0, z), normal=(0, -1, 0), xdir=(1, 0, 0)).revolve(q).rotate(-q/2)   # noqa: E731
    stringers = [m.box(h - ts/2, tw, L, origin=(R - h, -tw/2, 0)).rotate(k*q/4) for k in (-1, 0, 1)]
    s = sector(R - ts, R, 0*L, L).tag("skin").fuse(sector(R - hf, R - ts/2, L/2 - tf/2, tf).tag("frame"), *stringers)
    s = tagged(s, "support", plane(2, 0))
    return tagged(s, "load", plane(2, L))


# ---- vessels, castings, machine parts ----
@part(14, lambda p: [cylinder(p.R, p.L, (0, 0, 0), 0, inner=p.R - p.t)] + [B for s, x in ((-1, 0), (1, p.L)) for B in (_cap(p.R, s, x), less(_cap(p.R - p.t, s, x)))]
      + [moved(B, (p.L/2, 0, 0)) for B in branch_truth(p.R, p.t, p.r, p.tn, p.H, pi/2)], other=dict(r=35.), R=100., t=8., L=220., r=25., tn=6., H=150.)
def vessel_with_nozzle(m):
    """Cylindrical pressure vessel with hemispherical ends and a radial nozzle, on a radius of the drawing without the weld."""
    R, t, L, r, tn, H = (m[k] for k in ("R", "t", "L", "r", "tn", "H"))
    solid = lambda a: m.cylinder(a, L, axis=(1, 0, 0)).fuse(m.sphere(a), m.sphere(a, (L, 0, 0)))       # noqa: E731
    s = (solid(R) + m.cylinder(r, H, origin=(L/2, 0, 0)).tag("nozzle")).cut(solid(R - t).tag("load"), m.cylinder(r - tn, H, origin=(L/2, 0, 0)).tag("load"))
    return tagged(s, "support", plane(2, H))


def _cap(R, s, x):
    w, X = ball(R, low=0, high=R)
    return w, np.column_stack([x + s*X[:, 2], X[:, 0], s*X[:, 1]])


@part(8, lambda p: [tapered(lambda z: (z*np.tan(p.q), z*np.tan(p.q)), lambda z: (p.L - z*np.tan(p.q), p.W - z*np.tan(p.q)), 0, p.T)]
      + [moved(B, (x, y, 0)) for x, y in ((25, 25), (p.L - 25, 25), (p.L/2, p.W - 25))
         for B in (revolved([(0, p.T), (p.R - p.T*np.tan(p.q), p.T), (p.R - p.H*np.tan(p.q), p.H), (0, p.H)]), less(cylinder(p.d/2, p.H)))],
      other=dict(q=.09), quick=True, L=140., W=90., T=12., H=35., R=14., d=10., q=.05)
def casting_with_bosses(m):
    """Cast plate with three bosses; all walls have the draft q, the holes are drilled."""
    L, W, T, H, R, d, q = (m[k] for k in "LWTHRdq")
    at = [(25, 25), (L - 25, 25), (L/2, W - 25)]
    s = m.box(L, W, T).fuse(*[m.cylinder(R, H - T, origin=(x, y, T)).tag("boss") for x, y in at])
    walls = lambda f: abs(f.normal[2]) < 1e-9                             # noqa: E731
    s = s.draft(q, walls, ((0, 0, 0), (0, 0, 1)))
    s = s.cut(*[m.cylinder(d/2, H, origin=(x, y, 0)).tag("support") for x, y in at])
    return tagged(s, "load", plane(2, H))


def path_truth(P, r, t, width):
    """Sheet of the thickness t about a path of lines in the plane (x, z) with the bend radius r of its middle, from y = 0 to width."""
    P = np.array(P, float)
    out, at = [], P[0]
    for k in range(1, len(P)):
        u = (P[k] - P[k - 1])/np.linalg.norm(P[k] - P[k - 1])
        cut = 0
        if k < len(P) - 1:
            v = (P[k + 1] - P[k])/np.linalg.norm(P[k + 1] - P[k])
            q = np.arctan2(u[0]*v[1] - u[1]*v[0], u @ v)
            cut = r*np.tan(abs(q)/2)
        end = P[k] - cut*u
        n = np.array([-u[1], u[0]])
        out.append(_upright([at - t/2*n, end - t/2*n, end + t/2*n, at + t/2*n], width, (0, 0, 0)))
        if cut:
            C = end + np.sign(q)*r*n
            a = np.arctan2(*(end - C)[::-1])
            w, X = cylinder(r + t/2, width, inner=r - t/2, start=min(a, a + q), end=max(a, a + q))
            out.append((w, np.column_stack([C[0] + X[:, 0], X[:, 2], C[1] + X[:, 1]])))
            at = P[k] + cut*v
    return out


@part(6, lambda p: path_truth([(0, p.h), (0, 0), (p.b, 0), (p.b, p.h)], p.r, p.t, p.L) + [less(cylinder(p.d/2, p.t, (p.b/2, y, -p.t/2))) for y in (20, p.L - 20)], quick=True, other=dict(r=9.),
      b=60., h=35., L=120., t=2., r=5., d=9.)
def bent_channel(m):
    """Channel of bent sheet metal with two holes in the web; the bend radius belongs to the middle surface."""
    b, h, L, t, r, d = (m[k] for k in "bhLtrd")
    w = m.polyline([(0, 0, h), (0, 0, 0), (b, 0, 0), (b, 0, h)]).fillet_corners(r)
    s = w.extrude((0, L, 0)).thicken(t).cut(*[m.cylinder(d/2, t, center=(b/2, y, 0)).tag("support") for y in (20, L - 20)])
    return tagged(s, "load", plane(2, h))


@part(5, lambda p: path_truth(_joggle(p), p.r, p.t, p.w), quick=True, other=dict(j=14.), a=50., b=40., c=45., j=8., s=20., t=2., r=6., w=30.)
def joggled_clip(m):
    """Clip of sheet metal with a joggle and a flange at 60 degrees."""
    p = type("P", (), {k: m[k] for k in m.names})
    s = m.polyline([(x, 0, z) for x, z in _joggle(p)]).fillet_corners(p.r).extrude((0, p.w, 0)).thicken(p.t)
    s = tagged(s, "support", plane(0, 0))
    e = np.array([.5, 0, 3**.5/2])
    return tagged(s, "load", lambda f: f.type == "plane" and abs(f.normal @ e - 1) < 1e-9)


def _joggle(p):
    x = p.a + p.s + p.b
    return [(0*p.a, 0*p.a), (p.a, 0*p.a), (p.a + p.s, p.j), (x, p.j), (x + p.c*.5, p.j + p.c*3**.5/2)]


@part(5, lambda p: [cylinder(p.d1/2, p.a), cylinder(p.d2/2, p.b, (0, 0, p.a)), cylinder(p.d3/2, p.c, (0, 0, p.a + p.b)), fillet_ring(p.d1/2, p.r, p.a, -1),
                    fillet_ring(p.d3/2, p.r, p.a + p.b)] + [less(revolved([(p.d1/2 - p.e, 0), (p.d1/2, 0), (p.d1/2, p.e)]))], quick=True, other=dict(r=4.), mesh=dict(min_size=1.5),
      d1=30., d2=45., d3=35., a=40., b=30., c=50., r=2.5, e=1.5)
def stepped_shaft(m):
    """Shaft with two shoulders, fillets and a chamfered end."""
    d1, d2, d3, a, b, c, r, e = (m[k] for k in ("d1", "d2", "d3", "a", "b", "c", "r", "e"))
    s = m.cylinder(d1/2, a).fuse(m.cylinder(d2/2, b, origin=(0, 0, a)), m.cylinder(d3/2, c, origin=(0, 0, a + b)))
    s = s.fillet(r, lambda q: e_at(q, a, d1) or e_at(q, a + b, d3)).chamfer(e, lambda q: e_at(q, 0*a, d1))
    s = tagged(s, "support", plane(2, 0))
    return tagged(s, "load", plane(2, a + b + c))


def e_at(e, z, d):
    """The edge lies on the circle of the diameter d at the height z."""
    q = e.midpoint
    return abs(q[2] - z.value) < 1e-6 and abs(hypot(q[0], q[1]) - d.value/2) < 1e-6


def _pulley(p):
    k, z = (p.w - 2*p.g)/3, []
    for i in (0, 1):
        q = k + i*(p.g + k)
        z += [(p.R, q), (p.R - p.h, q + p.g/2 - 1), (p.R - p.h, q + p.g/2 + 1), (p.R, q + p.g)]
    return [(p.B, 0), (p.R, 0), *z, (p.R, p.w), (p.R - p.rim, p.w), (p.R - p.rim, p.w/2 + p.t/2), (p.H, p.w/2 + p.t/2), (p.H, p.w), (p.B, p.w)]


@part(8, lambda p: [revolved(_pulley(p))] + [less(cylinder(12, p.t, (68*np.cos(a), 68*np.sin(a), p.w/2 - p.t/2)))  for a in pi/2.5*np.arange(5)]
      + [less(revolved([(p.H, 0), (p.R - p.rim, 0), (p.R - p.rim, p.w/2 - p.t/2), (p.H, p.w/2 - p.t/2)]))], quick=True,
      R=110., w=50., g=14., h=12., rim=20., t=12., H=35., B=18.)
def vbelt_pulley(m):
    """Pulley with two V-grooves and five holes in the web."""
    p = type("P", (), {k: m[k] for k in m.names})
    s = m.polygon([(x, 0, z) for x, z in _pulley(p)]).revolve()
    s = tagged(s, "bore", lambda f: f.type == "cylinder" and abs(hypot(*f.edges[0].midpoint[:2]) - p.B.value) < 1e-6)
    s = s - m.polygon([(x, 0, z) for x, z in ((p.H, 0), (p.R - p.rim, 0), (p.R - p.rim, p.w/2 - p.t/2), (p.H, p.w/2 - p.t/2))]).revolve()
    s = s.cut(*[m.cylinder(12, p.t, origin=(68*np.cos(a), 68*np.sin(a), p.w/2 - p.t/2)) for a in pi/2.5*np.arange(5)])
    s = tagged(s, "support", lambda f: f.type == "cylinder" and "bore" in f.tags)
    return tagged(s, "load", lambda f: f.type == "cone")


@part(8, lambda p: [box(p.L, p.b, p.t, (-p.L/2, 0, -p.c)), box(2*p.R, p.b, p.c - p.t, (-p.R, 0, p.t - p.c)), cylinder(p.R, p.b, axis=1, start=-pi/2, end=pi/2), less(cylinder(p.r, p.b, axis=1))]
      + [less(cylinder(7, p.t, (x, p.b/2, -p.c))) for x in (-p.L/2 + 18, p.L/2 - 18)] + _oil(p), other=dict(o=8.), L=170., b=40., t=15., c=45., R=36., r=22., o=4.)
def bearing_block(m):
    """Plummer block with a bore and an oil hole that meets it."""
    L, b, t, c, R, r, o = (m[k] for k in "LbtcRro")
    s = m.box(L, b, t, origin=(-L/2, 0, -c)).fuse(m.box(2*R, b, c, origin=(-R, 0, -c)), m.cylinder(R, b, axis=(0, 1, 0)))
    return s.cut(m.cylinder(r, b, axis=(0, 1, 0)).tag("load"), m.cylinder(o, R, origin=(0, b/2, 0)), *[m.cylinder(7, t, origin=(x, b/2, -c)).tag("support") for x in (-L/2 + 18, L/2 - 18)])


def _oil(p):
    w, X = column(p.o, lambda x, y: np.sqrt(p.r**2 - x*x), lambda x, y: np.sqrt(p.R**2 - x*x))
    return [less((w, X + [0, p.b/2, 0]))]


# ---- structures ----
@part(14, lambda p: [box(p.L, p.b, p.tf, (0, -p.b/2, 0)), box(p.L, p.tw, p.H - 2*p.tf, (0, -p.tw/2, p.tf)), box(p.L, p.b, p.tf, (0, -p.b/2, p.H - p.tf))]
      + [corner_fillet(p.r, p.L, (0, s*p.tw/2, z), s, u, 0) for s in (-1, 1) for z, u in ((p.tf, 1), (p.H - p.tf, -1))]
      + [less(B) for B in (box(p.c, p.b, p.tf, (0, -p.b/2, p.H - p.tf)), box(p.c, p.tw, p.k - p.tf, (0, -p.tw/2, p.H - p.k)),
                           *[corner_fillet(p.r, p.c, (0, s*p.tw/2, p.H - p.tf), s, -1, 0) for s in (-1, 1)])]
      + [less(cylinder(p.d/2, p.tw, (35, -p.tw/2, z), 1)) for z in (60, 110)], quick=True, H=200., b=100., tw=5.6, tf=8.5, r=12., L=400., c=80., k=35., d=18.)
def coped_beam(m):
    """IPE 200 with a cope of the upper flange and two bolt holes in the web."""
    H, b, tw, tf, r, L, c, k, d = (m[q] for q in ("H", "b", "tw", "tf", "r", "L", "c", "k", "d"))
    y, z = [b/2, b/2, tw/2, tw/2, b/2, b/2], [0*H, tf, tf, H - tf, H - tf, H]
    P = [(0, u, v) for u, v in zip(y, z)] + [(0, -u, v) for u, v in zip(y[::-1], z[::-1])]
    s = m.polygon(P).extrude((L, 0, 0)).fillet(r, lambda e: abs(e.tangent[0]) > .999 and abs(abs(e.midpoint[1]) - tw.value/2) < 1e-6)
    s = s.cut(m.box(c, 2*b, 2*k, origin=(0, -b, H - k)), *[m.cylinder(d/2, tw, origin=(35, -tw/2, v), axis=(0, 1, 0)).tag("support") for v in (60, 110)])
    return tagged(s, "load", plane(2, H))


@part(9, lambda p: [box(p.n*2*(p.a + p.s), p.W, p.t, (0, 0, z)) for z in (0, p.t + p.h)]
      + [_upright([(x, 0), (x + p.w, 0), (x + d*p.s + p.w, p.h), (x + d*p.s, p.h)], p.W, (0, 0, p.t)) for i in range(4) for x, d in ((2*i*(p.a + p.s) + p.a/2, 1), (2*i*(p.a + p.s) + 1.5*p.a + 2*p.s, -1))],
      quick=True, n=4., a=22., s=14., h=28., t=2., w=3., W=60.)
def corrugated_core(m):
    """Sandwich with a trapezoidal core, extruded; n is only a number of cells and stays 4."""
    a, s, h, t, w, W = (m[k] for k in ("a", "s", "h", "t", "w", "W"))
    L = 2*m["n"]*(a + s)
    webs = [m.polygon([(x, 0, t), (x + w, 0, t), (x + d*s + w, 0, t + h), (x + d*s, 0, t + h)]).extrude((0, W, 0)).tag("web") for i in range(4) for x, d in ((2*i*(a + s) + a/2, 1), (2*i*(a + s) + 1.5*a + 2*s, -1))]
    p = m.box(L, W, t).fuse(m.box(L, W, t, origin=(0, 0, t + h)), *webs)
    p = tagged(p, "support", plane(2, 0))
    return tagged(p, "load", plane(2, 2*t + h))


@part(8, lambda p: [box(p.L, p.W, p.t, (x, 0, 0)) for x in (-p.L - p.gap/2, p.gap/2)] + [box(2*p.l + p.gap, p.W, p.s, (-p.l - p.gap/2, 0, z)) for z in (-p.s, p.t)]
      + [less(cylinder(p.d/2, p.t + 2*p.s, (x*(p.gap + p.l)/2, y, -p.s))) for x in (-1, 1) for y in (15, p.W - 15)], bodies=10, quick=True, mesh=dict(element="hex"),
      L=100., W=60., t=8., s=5., l=45., gap=2., d=11.)
def bolted_splice(m):
    """Butt joint of two plates with two straps and four holes: solids with common faces, divided at the edges of the straps for hexahedra."""
    L, W, t, s, l, gap, d = (m[k] for k in ("L", "W", "t", "s", "l", "gap", "d"))
    holes = [m.cylinder(d/2, t + 2*s, origin=(x*(gap + l)/2, y, -s)).tag("bolt") for x in (-1, 1) for y in (15, W - 15)]
    parts = [m.box(L, W, t, origin=(x, 0, 0)).tag(n) for x, n in ((-L - gap/2, "support"), (gap/2, "load"))] + [m.box(2*l + gap, W, s, origin=(-l - gap/2, 0, z)).tag("strap") for z in (-s, t)]
    return swept_parts(m.fragment([q.cut(*holes) for q in parts]))


@part(12, lambda p: [_dome(p), _skirt(p)], area=lambda p: pi*(p.a**2 + p.h**2) + 2*pi*p.a*p.H, mesh=dict(element="quad"), quick=True, other=dict(h=80.), a=120., h=40., H=30.)
def dome_bulkhead(m):
    """Pressure bulkhead as a sheet: spherical cap on a cylindrical skirt."""
    a, h, H = m["a"], m["h"], m["H"]
    R = (a*a + h*h)/(2*h)
    s = m.wire(m.line((a, 0, -H), (a, 0, 0)), m.arc3((a, 0, 0), (R*(a/(2*R)), 0, h - R + R*sc.sqrt(1 - (a/(2*R))**2)), (0*a, 0, h))).revolve()
    s = tagged(s, "load", lambda f: f.type == "sphere")
    return tagged(s, "support", lambda f: f.type == "cylinder")


def _dome(p):
    R = (p.a**2 + p.h**2)/(2*p.h)
    z, w = gauss(R - p.h, R, 6)
    t = 2*pi*np.arange(8)/8
    q = np.sqrt(R*R - z*z)
    return np.repeat(w*R*pi/4, 8), np.column_stack([np.outer(q, np.cos(t)).ravel(), np.outer(q, np.sin(t)).ravel(), np.repeat(z + p.h - R, 8)])


def _skirt(p):
    z, w = gauss(-p.H, 0, 2)
    t = 2*pi*np.arange(8)/8
    return np.repeat(w*p.a*pi/4, 8), np.column_stack([np.tile(p.a*np.cos(t), 2), np.tile(p.a*np.sin(t), 2), np.repeat(z, 8)])


def _plate(a, b, o, u, v):
    """Rectangle with the sides a u and b v as weighted points."""
    x, wx = gauss(0, a, 2)
    y, wy = gauss(0, b, 2)
    return np.outer(wx, wy).ravel(), np.array([np.array(o) + p*np.array(u) + q*np.array(v) for p in x for q in y])


@part(20, lambda p: [_plate(p.L, p.W, (0, 0, 0), (1, 0, 0), (0, 1, 0))] + [_plate(p.L, p.h, (0, p.W*(k + .5)/3, 0), (1, 0, 0), (0, 0, 1)) for k in range(3)]
      + [_plate(p.L, p.f, (0, p.W*(k + .5)/3 - p.f/2, p.h), (1, 0, 0), (0, 1, 0)) for k in range(3)], area=lambda p: p.L*(p.W + 3*(p.h + p.f)), mesh=dict(element="quad"), quick=True,
      L=400., W=300., h=35., f=20.)
def tee_stiffened_sheets(m):
    """Panel with three T-stiffeners as a model of sheets."""
    L, W, h, f = (m[k] for k in "LWhf")
    webs = [(m.rect(L, h, origin=(0, W*(k + .5)/3, 0), normal=(0, -1, 0), xdir=(1, 0, 0)).tag("support"), m.rect(L, f, origin=(0, W*(k + .5)/3 - f/2, h)).tag("flange")) for k in range(3)]
    return m.fragment([m.rect(L, W).tag("load"), *[q for pair in webs for q in pair]])


@part(4, lambda p: [box(p.L, p.W, p.t, (-p.L/2, -p.W/2, 0)), less(cylinder(p.d/2, p.t))], mesh=dict(element="hex", layers={0: [.5, .25, .25, .5, .5]}), quick=True, other=dict(d=12.),
      L=60., W=36., t=2., d=6.)
def open_hole_coupon(m):
    """Laminate coupon with an open hole, hexahedra with one layer for each ply."""
    L, W, t, d = (m[k] for k in "LWtd")
    s = m.box(L, W, t, origin=(-L/2, -W/2, 0)) - m.cylinder(d/2, t).tag("hole")
    s = tagged(s, "support", plane(0, -L/2))
    return tagged(s, "load", plane(0, L/2))
