"""Stiffened panels, wing grids, loads, material directions, sets and mass properties."""
from math import cos, pi, sin
import numpy as np
import pytest
import structcad as sc
from structcad.structural import (mass_properties, material_directions, mesh_sets, midsurface, nodal_loads, rib_spar_grid, section_properties,
                                  stiffened_panel)

DIMS = {"blade": dict(h=30., tw=3.), "T": dict(h=30., tw=3., b=20., tb=4.), "I": dict(h=30., tw=3., b=20., tb=4., f=24., tf=2.),
        "Z": dict(h=30., tw=3., b=16., tb=4., f=18., tf=2.), "hat": dict(h=30., tw=2., b=20., tb=4., f=12., tf=3., c=36.)}


def profile_area(k, d):
    h, tw = d["h"], d["tw"]
    if k == "blade":
        return h * tw
    if k == "T":
        return tw * (h - d["tb"]) + d["b"] * d["tb"]
    if k in "IZ":
        return tw * (h - d["tb"] - d["tf"]) + d["b"] * d["tb"] + d["f"] * d["tf"]
    m = (d["c"] - d["b"]) / 2 / h                                      # webs along their slope; the cap ends at the webs; the feet beside the webs
    return 2 * tw * np.hypot(1, m) * (h - d["tb"]) + (d["b"] + m * d["tb"]) * d["tb"] + 2 * d["tf"] * (d["f"] - m * d["tf"] / 2)


def panel(k, idealisation="solid", runout=None, stiffeners=3, **change):
    d = {**DIMS[k], **change}
    m = sc.Model(t=2.0, **d)
    return stiffened_panel(m, 500, 300, m["t"], stiffeners, kind=k, idealisation=idealisation, runout=runout, **{n: m[n] for n in d})


def free_edges_match(q, mesh):
    """No edge of an element lies inside a face or on a neighbour without sharing its nodes."""
    n, seen = {}, {}
    for d in (mesh._t, mesh._q):
        for c in d.values():
            k = 3 if mesh._name(2, c)[0] == "t" else 4
            for i in range(k):
                for e in np.sort(c[:, [i, (i + 1) % k]], 1):
                    n[tuple(e)] = n.get(tuple(e), 0) + 1
    for f in q.faces:
        for e in f.edges:
            seen[e.index] = seen.get(e.index, 0) + 1
    on = {tuple(x) for e, k in seen.items() if k == 1 for x in np.sort(mesh._e[e][:, [0, 1]], 1)}
    return {e for e, k in n.items() if k == 1} == on


@pytest.mark.parametrize("k", DIMS)
def test_panel_solid(k):
    s = panel(k)["shape"]
    A = profile_area(k, DIMS[k])
    assert len(s.solids) == 1 and abs(s.volume / (500 * (600 + 3 * A)) - 1) < 1e-12
    d = s.measure()["d_measure"]
    assert abs(d[0] - 150000) < 1e-6
    for i, n in enumerate(DIMS[k], 1):                                # derivatives against the formula
        h = 1e-5
        fd = (profile_area(k, {**DIMS[k], n: DIMS[k][n] + h}) - profile_area(k, {**DIMS[k], n: DIMS[k][n] - h})) / (2 * h) * 1500
        assert abs(d[i] - fd) < 1e-4


@pytest.mark.parametrize("k", DIMS)
def test_panel_shell(k):
    """Areas of the parts, a conforming mesh, and for sections without a foot the same model from the solid by midsurface()."""
    p = panel(k, "shell")
    q, d = p["shape"], DIMS[k]
    area = {t: sum(f.area for f in q.faces_with(t)) for t in p["thickness"]}
    top = d["h"] - d.get("tb", 0) / 2
    m = (d["c"] - d["b"]) / 2 / d["h"] if k == "hat" else 0
    n = 2 if k == "hat" else 1
    assert abs(area["web"] / (3 * n * 500 * (top + 1) * np.hypot(1, m)) - 1) < 1e-12
    s = d["tw"] * np.hypot(1, m)
    if k == "hat":
        assert abs(area["cap"] / (1500 * 2 * (d["c"] / 2 - m * top - s / 2)) - 1) < 1e-12
        assert abs(area["foot"] / (3000 * (d["f"] - m * d["tf"] + s / 2)) - 1) < .06      # up to the web in the middle of the skin
    elif k != "blade":
        assert abs(area["cap"] / (1500 * (d["b"] - (d["tw"] / 2 if k == "Z" else 0))) - 1) < 1e-12
    if k in ("I", "Z"):
        assert abs(area["foot"] / (1500 * (d["f"] - (d["tw"] / 2 if k == "Z" else 0))) - 1) < 1e-12
    assert abs(sum(f.area for f in q.faces if {"skin", "foot"} & set(f.tags)) - 150000) < 1e-6
    assert free_edges_match(q, q.mesh(25., element="quad"))
    if k in ("blade", "T"):
        assert abs(midsurface(panel(k)["shape"]).area - q.area) < 1e-8 * q.area
    if k != "hat":                                                     # mass: the webs overlap with half the skin and the foot
        extra = 1500 * d["tw"] * (1 + d.get("tf", 0) + d.get("tb", 0) / 2) - (1500 * d["tw"] / 2 * d["tb"] if k == "Z" else 0) - (1500 * d["tw"] / 2 * d["tf"] if k == "Z" else 0)
        M = mass_properties(q, 1.0, p["thickness"])["total"]["mass"]
        assert abs(M - panel(k)["shape"].volume - extra) < 1e-6 * M


def test_panel_runout_and_positions():
    r = (60., 8.)
    s, q = (panel("T", i, runout=r, stiffeners=[60., 150., 260.])["shape"] for i in ("solid", "shell"))
    d = DIMS["T"]
    # the part above the planes z = 8 + 22 x / 60: web and cap as integrals over the length
    x = lambda z: (z - 8) * 60 / 22                                   # length without material at the height z
    web = d["tw"] * ((26 - 8) * x(26) / 2)
    cap = d["b"] * (4 * (x(26) + x(30)) / 2)
    assert abs(s.volume - (500 * (600 + 3 * profile_area("T", d)) - 6 * (web + cap))) < 1e-6
    assert abs(q.area - (150000 + 1500 * (29 + 20) - 6 * ((28 - 8) * x(28) / 2 + 20 * x(28)))) < 1e-6
    assert free_edges_match(q, q.mesh(20.))


def test_panel_with_beams():
    p = panel("Z", "beam")
    q = p["shape"]
    mesh = q.mesh(30., element="quad")
    e = mesh_sets(mesh)["stiffener"]
    assert e["dim"] == 1 and np.allclose(sorted(set(mesh.nodes[e["nodes"], 1].round(9))), [50, 150, 250]) and np.allclose(mesh.nodes[:, 2], -1)
    assert abs(sum(e_.length for e_ in q.edges if "stiffener" in e_.tags) - 1500) < 1e-9
    r = section_properties(p["section"], y=(0, 1, 0), normal=(1, 0, 0), warping=False)
    d = DIMS["Z"]
    parts = [(-9 + 1.5, 1., 18, 2), (0., 14., 3, 24), (8 - 1.5, 28., 16, 4)]      # centre y, z, widths of foot, web, cap
    A = sum(b * h for _, _, b, h in parts)
    zc, yc = sum(z * b * h for _, z, b, h in parts) / A, sum(y * b * h for y, _, b, h in parts) / A
    assert np.isclose(r["area"], A) and np.allclose(r["centroid"], [0, yc, zc])
    assert np.isclose(r["Iyy"], sum(b * h**3 / 12 + b * h * (z - zc)**2 for _, z, b, h in parts))
    assert np.isclose(r["Iyz"], sum(b * h * (z - zc) * (y - yc) for y, z, b, h in parts)) and d["h"] == 30


def test_panel_refusals():
    with pytest.raises(ValueError, match="overlap"):
        panel("T", stiffeners=[50., 60.])
    with pytest.raises(ValueError, match="over the side"):
        panel("T", stiffeners=[5., 60.])
    with pytest.raises(ValueError, match="needs the dimensions h, tw"):
        stiffened_panel(sc.Model(), 1, 1, .1, 1, h=.1)
    with pytest.raises(ValueError, match="no web between"):
        panel("I", h=6.)
    with pytest.raises(ValueError, match="run-out"):
        panel("I", runout=(60., 1.))
    with pytest.raises(ValueError, match="no constant section"):
        panel("blade", "beam", runout=(60., 8.))


# ------------------------------------------------------------------------------------------------ wing
def aerofoil(m, c, x, y):
    """Closed section with a blunt trailing edge at the span y."""
    P = [(1, .01), (.6, .07), (.2, .08), (0, 0)]
    Q = [(0, 0), (.2, -.05), (.6, -.03), (1, -.01)]
    f = lambda q: tuple((x + c * a, y, c * b) for a, b in q)
    return m.wire(m.spline(f(P), tangents=((-.6 * c, 0, .1 * c), (0, 0, -.25 * c))), m.spline(f(Q), tangents=((0, 0, -.25 * c), (.6 * c, 0, .06 * c))),
                  m.line(f(Q)[-1], f(P)[0]))


def wing_box(m):
    w = m.loft([aerofoil(m, 1.0, 0, 0), aerofoil(m, m["c"], .3, 3)], ruled=True)
    return w, rib_spar_grid(w, ribs=[((0, 1, 0), (0, 1, 0)), ((0, 2, 0), (m["s"], 1, 0))], spars=[((.25, 0, 0), (1, -.1, 0)), ((m["x"], 0, 0), (1, -.02, 0))],
                            holes=[(0, (.5, 1, .02), .03), (1, (.5, 2, .02), .025)])


def test_wing_grid():
    m = sc.Model(c=.6, s=.1, x=.7)
    w, q = wing_box(m)
    assert abs(sum(f.area for f in q.faces_with("skin")) - sum(f.area for f in w.faces if f.type != "plane" or abs(f.normal[1]) < .9)) < 1e-9
    # area of the first rib: chord 1 - (1 - .6) / 3, a similar section, without the hole
    A = m.face(aerofoil(m, 1.0, 0, 0)).area
    assert abs(sum(f.area for f in q.faces_with("rib:0")) - (A * (1 - .4 / 3)**2 - pi * .03**2)) < 1e-9
    mesh = q.mesh(.3, angle=.9)
    assert free_edges_match(q, mesh)
    X, dX, h = mesh.nodes, mesh.jacobian(), 1e-6
    fd = (mesh.morph(x=.7 + h) - mesh.morph(x=.7 - h)) / (2 * h)
    assert np.abs(dX[..., 2] - fd).max() < 1e-7
    n = mesh.nodes_of("spar:1")
    assert np.allclose((dX[n, :, 2] @ [1, -.02, 0]), 1, atol=1e-9)     # the spar moves with its plane
    assert len(X) == len(fd)
    with pytest.raises(ValueError, match="does not lie inside one bay of rib 0"):
        rib_spar_grid(w, ribs=[((0, 1, 0), (0, 1, 0))], holes=[(0, (.5, 1, .02), .3)])


# ------------------------------------------------------------------------------------------------ loads
def solid_for(element, m):
    return (m.box(1, m["a"], .7) - m.cylinder(.2, 2, origin=(.5, .5, -.5))) if element != "tet" else m.box(1, m["a"], .7) + m.sphere(.3, (.5, .5, .7))


@pytest.mark.parametrize("lumped", [False, True])
@pytest.mark.parametrize("element, order, centre", [("tet", 1, False), ("tet", 2, False), ("hex", 1, False), ("hex", 2, False), ("wedge", 1, False), ("wedge", 2, False)])
def test_loads_on_solids(element, order, centre, lumped):
    """Resultants against measures of the solid: weight, closed pressure, and buoyancy with its derivative."""
    m = sc.Model(a=1.2)
    s = solid_for(element, m)
    mesh = s.mesh(.25, element=element, order=order)
    V = mesh.measure()
    F = nodal_loads(mesh, force=(0, 2., -3.), lumped=lumped)
    assert np.allclose(F.sum(0), [0, 2 * V, -3 * V])
    assert np.allclose(nodal_loads(mesh, s.faces, pressure=5., lumped=lumped).sum(0), 0, atol=1e-12)
    F, dF = nodal_loads(mesh, s.faces, pressure=lambda x: 4 - 2 * x[:, 2], lumped=lumped, derivatives=True)
    assert np.allclose(F.sum(0), [0, 0, 2 * V], atol=1e-10)
    if not lumped:                                                     # also the moment: it acts at the centre of the volume
        c = nodal_loads(mesh, force=lambda x: x)
        assert np.allclose(np.cross(mesh.nodes, F).sum(0), 2 * np.cross(c.sum(0), [0, 0, 1]), atol=1e-8)      # curved sides: to the accuracy of the rule
    h = 1e-6
    fd = [nodal_loads(Moved(mesh, a=1.2 + z), s.faces, pressure=lambda x: 4 - 2 * x[:, 2], lumped=lumped) for z in (h, -h)]
    assert np.abs(dF[..., 0] - (fd[0] - fd[1]) / (2 * h)).max() < 1e-7
    if order == 2:                                                     # curved faces are meshed well enough
        assert abs(V / s.volume - 1) < 2e-3


class Moved:
    """A mesh with the nodes of morph()."""

    def __init__(self, mesh, **p):
        self._mesh, self.nodes = mesh, mesh.morph(**p)

    def __getattr__(self, n):
        return getattr(self._mesh, n)


@pytest.mark.parametrize("o", [dict(element="tri"), dict(element="tri", order=2), dict(element="quad"), dict(element="quad", order=2), dict(element="quad", order=2, centre=True)])
def test_loads_on_sheets_and_edges(o):
    m = sc.Model(a=2.0)
    s = m.rect(m["a"], 1).tag("plate")
    mesh = s.mesh(.3, **o)
    f = lambda x: 1 + x[:, 0] + 2 * x[:, 1]                           # integral 2 + 2 + 2, moments by hand
    F = nodal_loads(mesh, "plate", pressure=f)
    side = np.sign(s.faces[0].normal[2])
    assert np.allclose(F.sum(0) * -side, [0, 0, 6])
    assert np.allclose((mesh.nodes * -side * F[:, 2:]).sum(0)[:2], [2 + 8 / 3 + 2, 1 + 1 + 4 / 3])
    q = nodal_loads(mesh, force=lambda x: np.stack([x[:, 0], 0 * x[:, 0], x[:, 1]], 1), lumped=True)
    assert np.allclose(q.sum(0), [2, 0, 1])
    e = max(s.edges, key=lambda e: e.midpoint[0])
    G, dG = nodal_loads(mesh, e, force=(3., 0, 0), derivatives=True)
    assert np.allclose(G.sum(0), [3, 0, 0]) and np.allclose((mesh.nodes[:, 1] * G[:, 0]).sum(), 1.5) and np.abs(dG).max() < 1e-12
    w = nodal_loads(mesh, force=(0, 0, 1.), lumped=True)[:, 2]
    assert w.min() > 0
    with pytest.raises(ValueError, match="acts on faces"):
        nodal_loads(mesh, e, pressure=1.)
    with pytest.raises(ValueError, match="either"):
        nodal_loads(mesh)
    with pytest.raises(KeyError, match="no face or edge"):
        nodal_loads(mesh, "nothing", pressure=1.)


def test_pressure_between_solids():
    m = sc.Model()
    s = m.fragment([m.box(1, 1, 1), m.box(1, 1, 1, origin=(1, 0, 0))])
    inner = [f for f in s.faces if abs(f.center[0] - 1) < 1e-9]
    with pytest.raises(ValueError, match="between two solids"):
        nodal_loads(s.mesh(.5), inner, pressure=1.)


# ------------------------------------------------------------------------------------------------ directions, sets, mass
def test_material_directions():
    m = sc.Model()
    s = m.circle((0, 0, 0), 1).extrude(2)
    mesh = s.mesh(.3, element="quad")
    c = mesh.surface_cells["quad4"]
    x = mesh.nodes[c].mean(1)
    r = x * [1, 1, 0] / np.linalg.norm(x[:, :2], axis=1)[:, None]
    axis = material_directions(mesh, (0, 0, 1), angle=.3)["quad4"]
    hoop = material_directions(mesh, "u")["quad4"]
    side = np.sign((axis[:, 2] * r).sum(1))
    assert np.allclose(np.einsum("eij,ekj->eik", axis, axis), np.eye(3), atol=1e-12) and np.allclose(np.linalg.det(axis), 1)
    assert np.allclose(axis[:, 0, 2], cos(.3), atol=2e-3)                         # helix at the angle .3 to the axis, turned about the normal
    assert np.allclose((axis[:, 0] * np.cross(r, [0, 0, 1])).sum(1), side * sin(.3), atol=3e-3)
    assert np.allclose(np.abs((hoop[:, 0] * np.cross([0, 0, 1], r)).sum(1)), 1, atol=3e-3)
    assert np.allclose(np.abs(material_directions(mesh, "v")["quad4"][:, 0, 2]), 1, atol=3e-3)
    rim = [e for e in s.edges if e.type == "circle" and abs(e.midpoint[2]) < 1e-9]
    along = material_directions(mesh, rim)["quad4"]
    assert np.allclose(np.abs((along[:, 0] * hoop[:, 0]).sum(1)), 1, atol=1e-5)
    with pytest.raises(ValueError, match="normal to an element of face"):
        material_directions(m.rect(1, 1).mesh(.5), (0, 0, 1))
    with pytest.raises(ValueError, match="not zero"):
        material_directions(mesh, (0, 0, 0))


def test_sets():
    p = panel("T", "shell")
    mesh = p["shape"].mesh(25., element="quad")
    s = mesh_sets(mesh)
    c = mesh.surface_cells["quad4"]
    n = [len(s[t]["elements"]["quad4"]) for t in ("skin", "web", "cap")]
    assert sum(n) == len(c) and len(np.unique(np.concatenate([s[t]["elements"]["quad4"] for t in ("skin", "web", "cap")]))) == len(c)
    assert np.allclose(mesh.nodes[c[s["cap"]["elements"]["quad4"]]][..., 2], 28) and (s["skin"]["nodes"] == mesh.nodes_of("skin")).all()
    m = sc.Model()
    b = m.fragment([m.box(1, 1, 1), m.box(1, 1, 1, origin=(1, 0, 0))]).mesh(.5)
    s = mesh_sets(b)
    e = b.solid_cells["tet4"][s["part:1"]["elements"]["tet4"]]
    assert b.nodes[e][..., 0].min() == 1 and s["part:0"]["dim"] == 3


def test_mass_properties():
    m = sc.Model(a=2., r=.5, d=3.)
    s = m.collect([m.box(m["a"], 1, 1), m.sphere(m["r"], (5, 0, 0))])
    q = mass_properties(s, [1.0, m["d"]])
    ball = 4 / 3 * pi * .125 * 3
    assert np.isclose(q["part:1"]["mass"], ball) and np.allclose(q["part:1"]["inertia"], np.eye(3) * .4 * ball * .25, atol=1e-12)
    assert np.allclose(q["part:1"]["d_mass"], [0, 3 * ball / .5, ball / 3])
    assert np.allclose(np.diag(q["part:0"]["inertia"]), 2 / 12 * np.array([2, 5, 5]))
    assert np.allclose(q["total"]["centre"], (2 * np.array([1, .5, .5]) + ball * np.array([5, 0, 0])) / (2 + ball))
    h = 1e-5
    f = lambda **p: mass_properties(s.rebuild(**p), [1.0, p.get("d", 3.)])["total"]
    for i, (n, v) in enumerate((("a", 2.), ("r", .5), ("d", 3.))):
        a, b = f(**{n: v + h}), f(**{n: v - h})
        for k in ("mass", "centre", "inertia"):
            assert np.allclose(q["total"]["d_" + k][..., i], (a[k] - b[k]) / (2 * h), atol=1e-7), (n, k)
    sheet = m.rect(2, 1).tag("p")
    w = mass_properties(sheet, 10., {"p": m["r"]})["p"]
    assert np.isclose(w["mass"], 10) and np.allclose(w["d_mass"], [0, 20, 0]) and np.allclose(np.diag(w["inertia"]), 10 / 12 * np.array([1, 4, 5]))
    with pytest.raises(ValueError, match="need a thickness"):
        mass_properties(sheet)
    with pytest.raises(ValueError, match="1 densities for 2 solids"):
        mass_properties(s, [1.])
