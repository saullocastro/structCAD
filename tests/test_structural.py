"""Structural tools: sections against closed formulas, published tables and rebuilds; mid-surfaces; stiffened structures; loads."""
from math import pi, tanh
import numpy as np
import pytest
import structcad as sc
from structcad.structural import cut_section, midsurface, section_properties, thin_walled_properties, wall_thickness

VALUES = ["area", "centroid", "Iyy", "Izz", "Iyz", "I1", "I2", "angle", "Wy", "Wz", "W1", "W2", "Zy", "Zz", "Z1", "Z2", "J", "Cw", "shear_centre", "shear_flexibility", "ky", "kz"]


def rectangle_J(b, h):
    """Saint-Venant's series for a rectangle with sides b >= h."""
    return b * h**3 * (1 / 3 - 64 / pi**5 * h / b * sum(tanh(n * pi * b / (2 * h)) / n**5 for n in range(1, 60, 2)))


def differences(f, p, names, h=1e-3):
    """Largest difference of the derivatives of f(model) and Richardson extrapolated differences of new models, relative to the size of the value."""
    q, worst = f(sc.Model(**p)), {}
    for i, (n, x) in enumerate(p.items()):
        D = []
        for s in (h * x, h * x / 2):
            a, b = f(sc.Model(**{**p, n: x + s})), f(sc.Model(**{**p, n: x - s}))
            D.append({k: (np.asarray(a[k]) - b[k]) / (2 * s) for k in names})
        for k in names:
            e = np.abs(q["d_" + k][..., i] - (4 * D[1][k] - D[0][k]) / 3).max() * x / max(np.abs(q[k]).max(), 1e-3 * q["area"]**(q_power(k) / 2))
            worst[k] = max(worst.get(k, 0), e)
    return worst


def q_power(k):
    return {"area": 2, "centroid": 1, "shear_centre": 1, "angle": 0, "J": 4, "Cw": 6}.get(k, 4 if k[0] == "I" else 3 if k[0] in "WZ" else 0)


@pytest.mark.parametrize("hb", [1.0, .25])
def test_rectangle(hb):
    """Torsion constant from the series; the factors of Gruttmann and Wagner (2001), table 2."""
    m = sc.Model(b=1.0, h=hb)
    for nu, k in ((0, 5 / 6), (.25, {1.0: .8295, .25: .6308}[hb]), (.5, {1.0: .8228, .25: .4404}[hb])):
        q = section_properties(m.rect(m["b"], m["h"]), nu=nu)
        assert abs(q["kz"] - k) < 1.2e-4
        lo, hi = q["J_bounds"]
        J = rectangle_J(1, hb)
        assert lo < J < hi and abs(q["J"] / J - 1) < 1e-5
    assert abs(q["d_J"] @ [1, hb] / (4 * J) - 1) < 1e-5                  # J has the dimension length**4
    assert np.allclose([q["Iyy"], q["Izz"], q["Wy"], q["Zy"], q["Zz"]], [hb**3 / 12, hb / 12, hb**2 / 6, hb**2 / 4, hb / 4], rtol=1e-12)
    assert np.allclose(q["d_Zy"], [hb**2 / 4, hb / 2], rtol=1e-10) and np.allclose(q["d_Wy"], [hb**2 / 6, hb / 3], rtol=1e-10)
    if hb == 1:
        assert np.isnan(q["d_I1"]).all()                                # every axis is principal


def test_circle_and_tube():
    m, nu = sc.Model(R=2.0, r=1.2), .3
    q = section_properties(m.disk((1, 0, 0), m["R"]), nu=nu)
    assert abs(q["J"] / (8 * pi) - 1) < 5e-5 and abs(q["Zy"] / (32 / 3) - 1) < 1e-12 and abs(q["Wy"] / (2 * pi) - 1) < 1e-12
    # stresses of Timoshenko and Goodier's solution of the bent circular bar, integrated here from their definition
    g, w = np.polynomial.legendre.leggauss(12)
    r, a = (g + 1), np.linspace(0, 2 * pi, 40, endpoint=False)
    y, z = np.outer(r, np.cos(a)), np.outer(r, np.sin(a))
    I = 4 * pi
    tz = (3 + 2 * nu) / (8 * (1 + nu) * I) * (4 - z**2 - (1 - 2 * nu) / (3 + 2 * nu) * y**2)
    ty = -(1 + 2 * nu) / (4 * (1 + nu) * I) * y * z
    dA = (w * r)[:, None] * 2 * pi / 40
    assert abs((tz * dA).sum() - 1) < 1e-12
    assert abs(q["kz"] * 4 * pi * ((tz**2 + ty**2) * dA).sum() - 1) < 1e-4
    q = section_properties(m.disk((0, 0, 0), m["R"]) - m.disk((0, 0, 0), m["r"]))
    assert abs(q["J"] / (pi / 2 * (2**4 - 1.2**4)) - 1) < 1e-4
    assert np.allclose(q["d_J"], [2 * pi * 8, -2 * pi * 1.2**3], rtol=1e-4)
    assert abs(q["Zy"] / (4 / 3 * (8 - 1.2**3)) - 1) < 1e-11 and np.linalg.norm(q["shear_offset"]) < 1e-5


def test_varying_width():
    """Section of Gruttmann and Wagner (2001), figure 6 and table 3."""
    m = sc.Model(a=1.0)
    a = m["a"]
    f = m.polygon([(0, 0, 0), (4 * a, 0, 0), (4 * a, 2 * a, 0), (3 * a, 2 * a, 0), (3 * a, 4 * a, 0), (a, 4 * a, 0), (a, 2 * a, 0), (0, 2 * a, 0)])
    q = section_properties(f, nu=.25)
    assert abs(q["centroid"][1] - 5 / 3) < 1e-12 and abs(q["shear_centre"][1] - 1.4457) < 4e-4
    assert abs(q["ky"] - .7355) < 4e-4 and abs(q["kz"] - .6753) < 4e-4


def channel(m, b="b", h="h", t="t"):
    """Channel with the web on the left; b and h are the lengths of the midlines."""
    b, h, t = m[b], m[h], m[t]
    e = t / 2
    return m.polygon([(-e, -e, 0), (b, -e, 0), (b, e, 0), (e, e, 0), (e, h - e, 0), (b, h - e, 0), (b, h + e, 0), (-e, h + e, 0)])


def test_channel_becomes_thin():
    """The difference from the thin-walled theory vanishes with the thickness; the latter agrees with the textbook formulas."""
    b, h = 2.0, 4.0
    last = None
    for t in (.2, .1, .05):
        m = sc.Model(b=b, h=h, t=t)
        w = thin_walled_properties([(m["b"], 0), (0, 0), (0, m["h"]), (m["b"], m["h"])], [(0, 1, m["t"]), (1, 2, m["t"]), (2, 3, m["t"])])
        assert np.allclose(w["shear_centre"], [-3 * b * b / (6 * b + h), h / 2], atol=1e-12)
        assert np.isclose(w["Cw"], t * b**3 * h**2 / 12 * (3 * b + 2 * h) / (6 * b + h)) and np.isclose(w["J"], (2 * b + h) * t**3 / 3)
        assert np.isclose(w["Iyy"], t * h**3 / 12 + 2 * b * t * h**2 / 4) and np.isclose(w["Zy"], t * h**2 / 4 + b * t * h)
        q = section_properties(channel(m), tol=1e-3)
        e = np.array([abs(q["Cw"] / w["Cw"] - 1), abs(q["J"] / w["J"] - 1), abs(q["shear_centre"][0] - w["shear_centre"][0]), abs(q["kz"] / w["kz"] - 1), abs(q["Iyy"] / w["Iyy"] - 1)])
        assert last is None or (e < .62 * last).all()
        last = e
    assert (last < .02).all()


def test_closed_cells():
    """Bredt for one and two cells, and the solid section with holes next to it."""
    a, b, t = 3.0, 2.0, .05
    P, W = [(0, 0), (a, 0), (a, b), (0, b)], [(0, 1, t), (1, 2, t), (2, 3, t), (3, 0, t)]
    q = thin_walled_properties(P, W)
    assert np.isclose(q["J"], 4 * (a * b)**2 / (2 * (a + b) / t) + 2 * (a + b) * t**3 / 3)
    assert np.allclose(q["shear_offset"], 0, atol=1e-12)
    # two unequal cells: circulations q1, q2 per unit twist from the compatibility of both cells
    c = 1.2
    two = thin_walled_properties([(0, 0), (c, 0), (a, 0), (a, b), (c, b), (0, b)], [(0, 1, t), (1, 2, 2 * t), (2, 3, t), (3, 4, t), (4, 5, t), (5, 0, t), (4, 1, t)])
    A = np.array([[2 * (c + b) / t, -b / t], [-b / t, (a - c) / t * 1.5 + 2 * b / t]])
    s = np.linalg.solve(A, 2 * np.array([c * b, (a - c) * b]))
    assert np.isclose(two["J"], 2 * s @ [c * b, (a - c) * b] + (2 * a + 3 * b - (a - c)) * t**3 / 3 + (a - c) * (2 * t)**3 / 3)
    gap = []
    for t in (.2, .1):                                               # corners add about 0.16 t / side: half the thickness, half the difference
        m, e = sc.Model(), t / 2
        r = section_properties(m.rect(a + t, b + t, origin=(-e, -e, 0)) - m.rect(a - t, b - t, origin=(e, e, 0)), tol=1e-2)
        w = thin_walled_properties(P, [(i, j, t) for i, j, _ in W])
        gap.append([r["J"] / w["J"] - 1, r["ky"] / w["ky"] - 1])
        assert r["J_bounds"][0] < r["J_bounds"][1]
    assert .4 < gap[1][0] / gap[0][0] < .6 and abs(gap[1][0]) < .02 and abs(gap[1][1]) < min(abs(gap[0][1]), .03)


def test_warping_of_i_section():
    b, h, t = 2.0, 3.0, .1
    q = thin_walled_properties([(-b / 2, 0), (0, 0), (b / 2, 0), (-b / 2, h), (0, h), (b / 2, h)], [(0, 1, t), (1, 2, t), (3, 4, t), (4, 5, t), (1, 4, t)])
    assert np.isclose(q["Cw"], q["Izz"] * h**2 / 4) and np.allclose(q["shear_offset"], 0, atol=1e-12)


SECTIONS = {
    "angle": (lambda m: m.polygon([(0, 0, 0), (m["a"], 0, 0), (m["a"], m["t"], 0), (m["t"], m["t"], 0), (m["t"], m["b"], 0), (0, m["b"], 0)]), {}, .1, dict(a=1.5, b=1.0, t=.2)),
    "hole": (lambda m: m.rect(m["a"], 1) - m.disk((.6, .4, 0), m["r"]), dict(y=(1, .3, 0)), .16, dict(a=1.5, r=.2)),
    "cut": (lambda m: cut_section(m.cylinder(1, 4, origin=(0, 0, -2)) - m.box(1, 1, 5, origin=(.2, -m["h"], -2.5)), (0, 0, 0), (m["n"], 0, 1)), {}, .2, dict(h=.4, n=.3)),
}


@pytest.mark.parametrize("name", SECTIONS)
def test_section_derivatives(name):
    """Against rebuilt sections; those of the finite element results differ by the change of the mesh."""
    f, o, size, p = SECTIONS[name]
    exact = [k for k in VALUES if k[0] in "acIWZ"]
    w = differences(lambda m: section_properties(f(m), warping=False, **o), p, exact)
    assert max(w.values()) < 2e-6, w
    w = differences(lambda m: section_properties(f(m), size=size, tol=1, **o), p, ["J", "Cw", "shear_centre", "shear_flexibility"], h=.04)
    assert max(w.values()) < 3e-2, w


def test_finite_element_derivatives_are_those_of_the_mesh():
    """The derivative of the computed values with the mesh moved by morph(), which is what is claimed."""
    from structcad import structural as S
    m = sc.Model(a=1.5, t=.2)
    f = m.polygon([(0, 0, 0), (m["a"], 0, 0), (m["a"], m["t"], 0), (m["t"], m["t"], 0), (m["t"], 1, 0), (0, 1, 0)])
    fe = S._SectionFE(f, .1, None)
    T = np.eye(3)[:2]
    q = fe.run(T, np.zeros((2, 3, 2)), .3, True)
    X = fe.mesh.nodes
    for i, n in enumerate(("a", "t")):
        r = []
        for s in (1e-5, -1e-5):
            fe.mesh.nodes = fe.mesh.morph(**{n: dict(a=1.5, t=.2)[n] + s})
            r.append(fe.run(T, None, .3, False))
        fe.mesh.nodes = X
        for k in ("J", "J_bounds", "Cw", "shear_offset", "shear_flexibility"):
            assert np.allclose(q["d_" + k][..., i], (r[0][k] - r[1][k]) / 2e-5, atol=1e-6 * np.abs(q[k]).max() + 1e-9)


def test_thin_walled_derivatives():
    def f(m):
        P = [(m["a"], 0), (0, 0), (0, 2), (1, 2 + m["c"]), (1.5, .8)]
        return thin_walled_properties(P, [(0, 1, m["t"]), (1, 2, .1), (2, 3, m["t"]), (3, 1, .2), (3, 4, .1)])
    w = differences(f, dict(a=1.0, c=.3, t=.1), VALUES)
    assert max(w.values()) < 1e-6, w


@pytest.mark.parametrize("s", [1e-3, 1e3])
def test_section_scale(s):
    p = dict(b=.5, h=1.0, t=.1)
    a, b = (section_properties(channel(sc.Model(**{k: v * f for k, v in p.items()})), tol=1e-3) for f in (1.0, s))
    for k in VALUES:
        f = s**q_power(k)
        assert np.allclose(b[k] / f, a[k], rtol=1e-3, atol=1e-6 * a["area"]**(q_power(k) / 2) + 1e-3 * np.abs(a[k]).max()), k


def test_section_refusals():
    m = sc.Model()
    with pytest.raises(ValueError, match="needs plane faces"):
        section_properties(m.box(1, 1, 1))
    with pytest.raises(ValueError, match="2 separate parts"):
        section_properties(m.collect([m.rect(1, 1), m.rect(1, 1, origin=(3, 0, 0))]))
    with pytest.raises(ValueError, match="not in the plane"):
        section_properties(m.collect([m.rect(1, 1), m.rect(1, 1, origin=(3, 0, 1))]))
    with pytest.raises(ValueError, match="does not cut"):
        cut_section(m.box(1, 1, 1), (5, 0, 0))
    with pytest.raises(ValueError, match="walls 0 and 1 meet"):
        thin_walled_properties([(0, 0), (1, 1), (0, 1), (1, 0), (2, 0)], [(0, 1, .1), (2, 3, .1), (3, 4, .1), (4, 1, .1)])
    with pytest.raises(ValueError, match="not connected"):
        thin_walled_properties([(0, 0), (1, 0), (0, 1), (1, 1)], [(0, 1, .1), (2, 3, .1)])


# ------------------------------------------------------------------------------------------------ mid-surfaces
def tee(m, r=None):
    t = m["t"]
    s = m.box(10, 4, t) + m.box(10, t, 2, origin=(0, 2 - t / 2, 0))
    return s if r is None else s.fillet(r, lambda e: abs(e.midpoint[2] - .2) < 5e-3 and abs(abs(e.midpoint[1] - 2) - .1) < 5e-3)


def i_beam(m):
    t, w = m["t"], m["w"]
    return m.box(10, 3, t) + m.box(10, 3, t, origin=(0, 0, 2 - t)) + m.box(10, w, 2, origin=(0, 1.5 - w / 2, 0))


def bend(m):
    t, r = m["t"], m["r"]
    return m.wire(m.line((0, 0, 0), (3, 0, 0)), m.arc((3, r, 0), r, -pi / 2, 0), m.line((3 + r, r, 0), (3 + r, 3, 0))).extrude(5).thicken(t)


def ring_stiffened(m):
    return m.cylinder(1, 4) - m.cylinder(1 - m["t"], 4) + (m.cylinder(1.5, .1, origin=(0, 0, 2)) - m.cylinder(.95, .1, origin=(0, 0, 2)))


# shape, parameters, exact area of the midlines times length, number of faces, {parameter: derivative of the area}
THIN = {
    "plate-hole": (lambda m: m.box(4, 3, m["t"]) - m.cylinder(.5, 1, origin=(2, 1.5, 0)), dict(t=.2), 12 - pi / 4, 1, 0),
    "box": (lambda m: m.box(10, 3, 2) - m.box(10, 3 - 2 * m["t"], 2 - 2 * m["t"], origin=(0, m["t"], m["t"])), dict(t=.1), 20 * (2.9 + 1.9), 4, -40),
    "tee": (tee, dict(t=.2), 40 + 10 * 1.9, 3, -5),
    "tee-fillets": (lambda m: tee(m, .15), dict(t=.2), 40 + 10 * 1.9, 3, -5),
    "web-shorter": (lambda m: m.box(10, 4, m["t"]) + m.box(6, m["t"], 2, origin=(2, 2 - m["t"] / 2, 0)), dict(t=.2), 40 + 6 * 1.9, 2, -3),
    "cross": (lambda m: m.box(10, 4, m["t"], origin=(0, -2, -m["t"] / 2)) + m.box(10, m["t"], 4, origin=(0, -m["t"] / 2, -2)), dict(t=.2), 80, 4, 0),
    "I": (i_beam, dict(t=.2, w=.1), 60 + 18, 5, -10),
    "bend": (bend, dict(t=.2, r=.5), 5 * (3 + pi / 4 + 2.5), 3, 0),
    "tube": (lambda m: m.cylinder(1, 4) - m.cylinder(1 - m["t"], 4), dict(t=.1), 2 * pi * .95 * 4, 2, -4 * pi),
    "ring": (ring_stiffened, dict(t=.1), 2 * pi * .95 * 4 + pi * (1.5**2 - .95**2), 5, -4 * pi + pi * .95),
    "tray": (lambda m: m.box(4, 3, 1).shell(m["t"], open="zmax"), dict(t=.1), 3.9 * 2.9 + 2 * (3.9 + 2.9) * .95, 5, -6.8 - 4 * .95 - 6.8),
    "tray-rounded": (lambda m: m.box(4, 3, 1).fillet(.4, lambda e: abs(e.midpoint[2] - .5) < 1e-9).shell(m["t"], open="zmax"), dict(t=.1),
                     3.9 * 2.9 - (4 - pi) * .35**2 + (2 * (3.2 + 2.2) + 2 * pi * .35) * .95, 9, None),
    "dome": (lambda m: m.sphere(1).shell(m["t"]) - m.box(3, 3, 3, origin=(-1.5, -1.5, -3)), dict(t=.1), 2 * pi * .95**2, None, -2 * pi * .95),
}


@pytest.mark.parametrize("name", THIN)
def test_midsurface(name):
    f, p, area, n, dA = THIN[name]
    s = f(sc.Model(**p))
    q = midsurface(s)
    assert abs(q.area / area - 1) < 1e-12 and (n is None or len(q.faces) == n)
    if dA is not None:
        assert abs(q.measure()["d_measure"][0] - dA) < 1e-8 * area
    mesh = q.mesh(.5, element="quad")
    for t, dt in wall_thickness(mesh).values():                       # constant, and it follows the parameters
        assert np.allclose(t, .1, atol=1e-9) or np.allclose(np.where(t < .15, .1, .2), t, atol=1e-9)
    free = {}                                                         # conforming: no edge of the mesh lies within another face
    for c in mesh._q.values():
        for e in np.sort(c[:, [0, 1, 1, 2, 2, 3, 3, 0]].reshape(-1, 2), 1):
            free[tuple(e)] = free.get(tuple(e), 0) + 1
    edge = {tuple(e) for e, k in free.items() if k == 1}
    seen = {}
    for f_ in q.faces:
        for e in f_.edges:
            seen[e.index] = seen.get(e.index, 0) + 1
    on = {tuple(x) for e, k in seen.items() if k == 1 for x in np.sort(mesh._e[e][:, :2], 1)}
    assert edge == on


def angle_bar(m, r, corner):
    t = m["t"]
    s = m.polygon([(0, 0, 0), (3, 0, 0), (3, t, 0), (t, t, 0), (t, 2, 0), (0, 2, 0)]).extrude((0, 0, 5))
    return s.fillet(r, lambda e: abs(e.midpoint[0] - corner) + abs(e.midpoint[1] - corner) < 2e-3)


def crossed(m, low):
    """Plate with crossing webs of the heights 1 and ``low``."""
    t = m["t"]
    return m.box(6, 4, t) + m.box(6, t, 1, origin=(0, 2 - t / 2, 0)) + m.box(t, 4, low, origin=(3 - t / 2, 0, 0))


def curved_panel(m):
    t = m["t"]
    s = m.cylinder(5, 4) - m.cylinder(5 - t, 4) + m.box(.8, t, 4, origin=(4.1, -t / 2, 0))
    return s & m.box(9, 4, 9, origin=(0, -2, -1))


def oblique_web(m):
    t = m["t"]
    return m.box(10, 4, t) + (m.box(20, t, 2, origin=(-6, 2 - t / 2, 0)).rotate(.4, origin=(5, 2, 0)) & m.box(10, 4, 9))


def leaning_web(m):
    return m.box(10, 4, m["t"]) + (m.box(10, m["t"], 3, origin=(0, 2, -1)).rotate(.3, axis=(1, 0, 0), origin=(0, 2, 0)) & m.box(10, 4, 9))


# shape, thickness, area as a function of the thickness
HARD = {
    "webs-on-both-sides": (lambda m: tee(m) + m.box(10, m["t"], 2, origin=(0, 2 - m["t"] / 2, m["t"] - 2)), .2, lambda t: 40 + 20 * (2 - t / 2)),
    "crossed": (lambda m: crossed(m, 1), .1, lambda t: 24 + 10 * (1 - t / 2)),
    "crossed-lower": (lambda m: crossed(m, .6), .1, lambda t: 24 + 6 * (1 - t / 2) + 4 * (.6 - t / 2)),
    "crossed-much-lower": (lambda m: crossed(m, .35), .1, lambda t: 24 + 6 * (1 - t / 2) + 4 * (.35 - t / 2)),
    "angle-round-inside": (lambda m: angle_bar(m, .3, .2), .2, lambda t: 5 * (5 - t)),
    "angle-round-outside": (lambda m: angle_bar(m, .1, 0), .2, lambda t: 5 * (5 - t)),
    "hole-in-web": (lambda m: tee(m) - m.cylinder(.4, 2, origin=(5, 1, 1.2), axis=(0, 1, 0)), .2, lambda t: 40 + 10 * (2 - t / 2) - pi * .16),
    "oblique-web": (oblique_web, .2, lambda t: 40 + 4 / np.sin(.4) * (2 - t / 2)),
    "leaning-web": (leaning_web, .2, lambda t: 40 + 10 * (2 - (t / 2 - t / 2 * np.sin(.3)) / np.cos(.3))),
    "curved-panel": (curved_panel, .1, lambda t: 8 * (5 - t / 2) * np.arcsin(2 / (5 - t / 2)) + 4 * (.9 - t / 2)),
}


@pytest.mark.parametrize("name", HARD)
def test_midsurface_hard_cases(name):
    """Joints with fillets, holes, webs that cross or lean: area and its derivative against closed formulas."""
    f, t, area = HARD[name]
    q = midsurface(f(sc.Model(t=t)))
    assert abs(q.area / area(t) - 1) < 1e-12
    assert abs(q.measure()["d_measure"][0] - area(t + 1e-30j).imag / 1e-30) < 1e-8 * area(t)


def test_crossing_webs_share_their_nodes():
    q = midsurface(crossed(sc.Model(t=.1), .6))
    mesh = q.mesh(.15, element="quad")
    of = [set(np.concatenate([mesh.nodes_of(f) for f in q.faces if abs(f.normal[k]) > .9])) for k in (0, 1)]
    x, y, z = mesh.nodes.T
    line = np.flatnonzero((abs(x - 3) < 1e-9) & (abs(y - 2) < 1e-9) & (z < .6 + 1e-9))
    assert len(line) >= 4 and of[0].issuperset(line) and of[1].issuperset(line)


def test_midsurface_of_tapered_walls():
    """Plane walls of varying thickness: nodes at equal distances from both sides; thickness and derivative by hand."""
    m = sc.Model(t=.3)
    s = m.polygon([(0, 0, 0), (5, 0, 0), (5, 0, m["t"]), (0, 0, .1)]).extrude((0, 3, 0))
    q = midsurface(s)
    mesh = q.mesh(.7)
    a = np.arctan(.2 / 5)
    x, y, z = mesh.nodes.T
    assert np.abs(z + (z * np.cos(a) - x * np.sin(a) - .1 * np.cos(a))).max() < 1e-12      # distances to z = 0 and to the top
    (t, dt), = wall_thickness(mesh).values()
    c = mesh.surface_cells["tri3"]
    apex = -.1 / (.2 / 5)                                              # both sides meet at x = apex; along the normal of the bisector the thickness is 2 r tan(a / 2)
    r = np.hypot(x - apex, z)
    assert np.allclose(t, 2 * r[c] * np.tan(a / 2), rtol=1e-12)
    h = 1e-6
    X = [mesh.morph(t=.3 + s) for s in (h, -h)]
    T = []
    for s_, Y in zip((h, -h), X):
        a_ = np.arctan((.2 + s_) / 5)
        T.append(2 * np.hypot(Y[:, 0] + .1 / ((.2 + s_) / 5), Y[:, 2])[c] * np.tan(a_ / 2))
    assert np.allclose(dt[..., 0], (T[0] - T[1]) / (2 * h), atol=1e-8)


def test_midsurface_keeps_the_mass():
    """Area times thickness of the box beam and of the volume differ by the corners, which are counted exactly by the midlines."""
    m = sc.Model(t=.1)
    s = THIN["box"][0](m)
    assert abs(midsurface(s).area * .1 - s.volume) < 1e-12


def test_midsurface_refusals():
    m = sc.Model(t=.2)
    step = m.box(4, 3, m["t"]) + m.box(2, 3, .35)
    with pytest.raises(ValueError, match="parallel and do not meet, near"):
        midsurface(step)
    assert abs(midsurface(step, steps="open").area - 12) < 1e-12
    blank = m.box(2, 3, .1) + m.box(4, 3, .2, origin=(2, 0, 0))         # the thick part got the thickness of the thin one
    with pytest.raises(ValueError, match="parallel and do not meet, near"):
        midsurface(blank)
    apart = m.box(10, 4, m["t"]) + m.box(10, m["t"], 2, origin=(0, 1, 0)) + m.box(10, m["t"], 2, origin=(0, 3, m["t"] - 2))
    assert abs(midsurface(apart).area - (40 + 2 * 10 * 1.9)) < 1e-10    # webs at different places of the two sides; this was refused before
    with pytest.raises(ValueError, match="rounded end that its mid-surface does not meet, near"):      # a rib as high as thick is no wall
        midsurface(crossed(sc.Model(t=.1), .2))
    with pytest.raises(ValueError, match="no wall found"):
        midsurface(m.box(1, 1, 1))
    with pytest.raises(ValueError, match="needs a solid"):
        midsurface(m.rect(1, 1))
    with pytest.raises(ValueError, match="was not made by midsurface"):
        wall_thickness(m.rect(1, 1).mesh(.5))
    with pytest.warns(UserWarning, match="% of the volume"):
        midsurface(m.box(4, 3, .1) + m.box(1, 1, 1, origin=(1, 1, 0)))


@pytest.mark.parametrize("s", [1e-3, 1e3])
def test_midsurface_scale(s):
    m = sc.Model(t=.2 * s)
    q = midsurface(m.box(10 * s, 4 * s, m["t"]) + m.box(10 * s, m["t"], 2 * s, origin=(0, 1.9 * s, 0)))
    assert abs(q.area / (59 * s * s) - 1) < 1e-12


def test_farthest_fibre_beside_a_joint_of_two_pieces():
    """The largest distance of a circle made of arcs, with joints close to the farthest point on either side."""
    for w in (-.02, -.004, 0., .004, .02):
        m = sc.Model()
        r = section_properties(m.disk((0, 0, 0), 1., xdir=(np.sin(w), np.cos(w), 0)) - m.rect(.2, .1, origin=(-.1, -.05, 0)), warping=False, y=(1, 0, 0))
        assert abs(r["Wz"] - r["Izz"]) < 1e-11 and abs(r["Wy"] - r["Iyy"]) < 1e-11
