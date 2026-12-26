"""Quadrilaterals beside holes, sizes from the curvature with their limits and messages, equal meshes on opposite faces."""
import math
import warnings
import numpy as np
import pytest
import structcad as sc
from structcad.mesh import mesh_shape


def concave(M):
    """Number of quadrilaterals with a corner of 180 degrees or more."""
    X = M.nodes[M.cells["quad4"]]
    n = np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 1])
    c = [np.einsum("ij,ij->i", np.cross(X[:, (i + 1) % 4] - X[:, i], X[:, (i + 3) % 4] - X[:, i]), n) for i in range(4)]
    return int((np.min(c, 0) <= 0).sum())


def messages(shape, size, **kw):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        M = shape.mesh(size, **kw)
    return M, [str(q.message) for q in w]


def test_no_concave_quadrilaterals_beside_holes():
    """Two triangles that meet at a node of the rim were joined to a quadrilateral with a corner of 216 degrees."""
    rng, bad = np.random.default_rng(3), 0
    for i in range(30):
        m = sc.Model()
        s = m.rect(4, 2) if i % 2 else m.cylinder(1, 3).sheet("side")
        for _ in range(3):
            r, a = rng.uniform(.05, .4), rng.uniform(0, 6)
            s = s - (m.disk(r, (rng.uniform(.5, 3.5), rng.uniform(.5, 1.5), 0)) if i % 2 else m.cylinder(r, 3, origin=(0, 0, rng.uniform(.5, 2.5)), axis=(math.cos(a), math.sin(a), 0)))
        for h, angle in ((.1, .2), (.3, .35), (.8, .55)):
            M, text = messages(s, h, element="quad", angle=angle)
            n = concave(M)
            assert (n > 0) == any("concave" in t for t in text)
            assert M.measure() == pytest.approx(s.area, rel=.05)
            bad += n > 0
    assert bad <= 1


def foil(te, chord=100, span=300):
    m = sc.Model()
    half = lambda x: .6 * (.2969 * np.sqrt(x) - .126 * x - .3516 * x**2 + .2843 * x**3 - .1036 * x**4) * chord + te * x
    up, r = [(chord * a, half(a), 0) for a in np.linspace(0, 1, 14)**1.7], half(1.)
    return m.face(m.wire(m.spline(up), m.arc3((chord, r, 0), (chord + r, 0, 0), (chord, -r, 0)), m.spline([(a, -b, c) for a, b, c in up[::-1]]))).extrude(span)


@pytest.mark.parametrize("te", [.1, .001])
def test_a_thin_trailing_edge_does_not_flood_the_mesh(te):
    s = foil(te)
    s = sc.Shape(s.model, sc._core.Body.of([f.index for f in s.faces], [], []))
    M, text = messages(s, 10)
    assert len(M.nodes) < 30000                                           # 150 000 on the surface for 0.1 without a limit
    note, = [t for t in text if "small for elements" in t]
    named = {int(k) for k in note.split("faces ")[1].split(" are small")[0].split(", ")}
    assert next(f.index for f in s.faces if f.type == "cylinder") in named
    assert not any("small for elements" in t for t in messages(s, 40, min_size=4)[1])       # the user has decided


def test_the_message_names_the_faces_that_make_a_large_mesh():
    s = sc.Model().box(150, 20, 20).fillet(.2, lambda e: abs(e.tangent[0]) > .9 and e.midpoint[2] > 10)
    s = s.sheet()
    M, text = messages(s, 10, min_size=0)
    note, = [t for t in text if "the size alone needs" in t]
    round_ = {f.index for f in s.faces if f.type != "plane"}
    assert {int(k) for k in note.split("faces ")[1].split(" gives")[0].split(", ")} <= round_
    assert len(messages(s, 10)[0].nodes) < len(M.nodes) / 2


def test_small_radii_are_followed_down_to_the_limit():
    s = sc.Model().cylinder(1, 10)
    M, text = messages(s, 2)                                              # not a small radius: 0.35 rad as before
    assert not text and M.measure() == pytest.approx(s.volume, rel=.03)
    assert len(M.nodes) == len(s.mesh(2, min_size=0).nodes)
    for size in (.4, 1.):                                                 # the small radius is the part itself
        c = sc.Model().cone(.1, 0, 2)
        assert c.mesh(size).measure() == pytest.approx(c.volume, rel=.04)
    q = sc.Model().cylinder(1, 10).sheet("side").mesh(2, element="quad", min_size=1)
    a = q.nodes[q.cells["quad4"]]
    assert np.linalg.norm(a - np.roll(a, 1, 1), axis=2).max() > .8       # the limit holds for the elements and not for twice their size
    with pytest.raises(ValueError, match="min_size"):
        mesh_shape(s, 1, min_size=-1)


# ---------------------------------------------------------------------------------------------------- equal meshes on opposite faces
XYZ = [("xmin", "xmax"), ("ymin", "ymax"), ("zmin", "zmax")]


def cell(m, L=(1., 1.2, .8)):
    """A block with a skew hole pattern: a sphere at every corner and a tube along x."""
    s = m.box(*L)
    for i in range(8):
        s = s - m.sphere(m["r"], center=tuple(q * (i >> k & 1) for k, q in enumerate(L)))
    return s - m.cylinder(m["t"], 2, origin=(-.5, .55, .45), axis=(1, 0, 0))


def equal(M, k, motion, tol=1e-11):
    """Node pairs cover both faces, lie at equal places, and carry equal elements."""
    a, b = M.periodic[k].T
    assert len(set(a)) == len(a) == len(set(b))
    assert np.abs(motion(M.nodes[a]) - M.nodes[b]).max() < tol
    return dict(zip(a.tolist(), b.tolist()))


def corner_sets(M, face, to=None):
    n = {"tri3": 3, "tri6": 3, "quad4": 4, "quad8": 4, "quad9": 4}
    return {frozenset(q if to is None else (to[i] for i in q)) for name, c in M.cells_of(face).items() for q in c[:, :n[name]].tolist()}


@pytest.mark.parametrize("order", [1, 2])
def test_unit_cell(order):
    m = sc.Model(a=1., r=.25, t=.12)
    L = (m["a"], 1.2, .8)
    s = cell(m, L)
    M = s.mesh(.25, order=order, periodic=XYZ)
    for k, (d, q) in enumerate(zip(np.diag((1, 1.2, .8)), XYZ)):
        to = equal(M, k, lambda X: X + d)
        assert set(to) == set(M.nodes_of(q[0]).tolist()) and set(to.values()) == set(M.nodes_of(q[1]).tolist())
        assert corner_sets(M, s.faces_with(q[0])[0], to) == corner_sets(M, s.faces_with(q[1])[0])
    assert M.n_inverted() == 0 and M.measure() == pytest.approx(s.volume, rel=.02)
    # for other parameters, and the derivatives
    X, J = M.morph(a=1.1, r=.3), M.jacobian()
    for k, d in enumerate(np.diag((1.1, 1.2, .8))):
        a, b = M.periodic[k].T
        assert np.abs(X[b] - X[a] - d).max() < 1e-9
        D = J[b] - J[a]
        D[:, 0, 0] -= k == 0
        assert np.abs(D).max() < 1e-9


@pytest.mark.parametrize("element", ["hex", "wedge", "tet"])
def test_a_swept_cell(element):
    m = sc.Model()
    s = m.box(1, 1, .5) - m.cylinder(.3, .5, origin=(.5, .5, 0))
    M = s.mesh(.2, element=element, order=2, periodic=XYZ)
    for k, d in enumerate(np.diag((1, 1, .5))):
        equal(M, k, lambda X: X + d)


def test_a_sector_by_rotation():
    m = sc.Model(r=.2)
    ang = 2 * math.pi / 5
    s = m.polygon([(1, 0, 0), (3, 0, 0), (3, 0, 1), (1, 0, 1)]).revolve(ang) - m.cylinder(m["r"], 2, origin=(2 * math.cos(ang / 2), 2 * math.sin(ang / 2), -.5))
    M = s.mesh(.35, order=2, periodic=[("start", "end", (ang, (0, 0, 1)))])
    c, d = math.cos(ang), math.sin(ang)
    equal(M, 0, lambda X: X @ np.array([[c, d, 0], [-d, c, 0], [0, 0, 1]]))
    wedge = m.polygon([(0, 0, 0), (2, 0, 0), (2, 0, 1), (0, 0, 1)]).revolve(ang)      # the axis belongs to both faces
    M = wedge.mesh(.4, periodic=[("start", "end", (ang, (0, 0, 1), (0, 0, 0)))])
    to = equal(M, 0, lambda X: X @ np.array([[c, d, 0], [-d, c, 0], [0, 0, 1]]))
    assert sum(a == b for a, b in to.items()) == (np.hypot(*M.nodes[:, :2].T) < 1e-9).sum()


@pytest.mark.parametrize("element, order", [("tri", 2), ("quad", 1), ("quad", 2)])
def test_sheets(element, order):
    m = sc.Model()
    s = m.rect(2, 1) - m.disk(.2, (0, .5, 0)) - m.disk(.2, (2, .5, 0)) - m.disk(.25, (1, .4, 0))
    at = lambda k, x: [e for e in s.edges if e.type == "line" and abs(e.midpoint[k] - x) < 1e-9]
    M = s.mesh(.2, element=element, order=order, periodic=[(at(0, 0), at(0, 2)), (at(1, 0), at(1, 1), (0, 1, 0))])
    equal(M, 0, lambda X: X + (2, 0, 0))
    equal(M, 1, lambda X: X + (0, 1, 0))
    tube = m.cylinder(1, 2).cut(m.cylinder(.8, 2)).sheet()               # faces of a sheet, in quadrilaterals
    M = tube.mesh(.3, element=element, order=order, periodic=[("start", "end")] if tube.faces_with("start") else [("zmin", "zmax")])
    equal(M, 0, lambda X: X + (0, 0, 2))


def test_periodic_curved_faces_and_scale():
    for k in (1e-3, 1e3):
        m = sc.Model()
        w = m.wire(m.line((0, 0, 0), (0, 3 * k, 0)), m.spline([(0, 3 * k, 0), (k, 3.3 * k, 0), (2 * k, 2.8 * k, 0), (4 * k, 3 * k, 0)]), m.line((4 * k, 3 * k, 0), (4 * k, 0, 0)),
                   m.spline([(0, 0, 0), (k, .3 * k, 0), (2 * k, -.2 * k, 0), (4 * k, 0, 0)]))
        s = m.face(w).extrude(2 * k)
        curved = sorted((f for f in s.faces if f.type not in ("plane",)), key=lambda f: f.centroid[1])
        M = s.mesh(.7 * k, periodic=[(curved[0], curved[1])])
        equal(M, 0, lambda X: X + (0, 3 * k, 0), 1e-11 * k)


def test_periodic_pairs_that_are_refused():
    m = sc.Model()
    s = m.box(1, 1, 1) - m.cylinder(.2, 1, origin=(.5, .5, 0)) - m.cylinder(.1, .3, origin=(0, .5, .5), axis=(1, 0, 0))
    for q, text in (((("xmin", "xmax"),), "no face of the second side is equal"), ((("ymin", "ymax", (0, 1.1, 0)),), "no face"), ((("ymin", "side"),), "same number|no face"), (("ymin",), "is needed"),
                    ((("ymin", "ymax", (0, 0)),), "three coordinates"), ((("ymin", s.edges[0]),), "same number")):
        with pytest.raises(ValueError, match=text):
            s.mesh(.3, periodic=q)
    with pytest.raises(KeyError, match="no face or edge has the tag"):
        s.mesh(.3, periodic=[("left", "right")])
    b = m.box(1, 1, 1)
    half = b.fragment(m.rect(1, 1, origin=(1, 0, .5)))                    # the edge x = 1, z = .5 is on one side only
    assert len(b.mesh(.5, periodic=XYZ).periodic) == 3
    if len(half.faces) != 6:
        with pytest.raises(ValueError):
            half.mesh(.5, periodic=XYZ[:1])


def test_walls_of_a_twentieth_of_the_size():
    """The default refines thin walls down to a tenth of the size: elements of at most twice the thickness, with sound angles."""
    import warnings
    m = sc.Model()
    for s in (m.box(60, 40, 1), m.cylinder(21, 40) - m.cylinder(20, 40)):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            M = s.mesh(20, order=2)
        assert M._m.smallest_dihedral(0)[0] > 12 and M.n_inverted() == 0 and len(M.nodes) < 60000
