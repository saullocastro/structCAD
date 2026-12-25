"""Solid meshes: sheets, edges and vertices inside a solid, sweeps of stacks, size inside, thin walls, deep narrow notches, and gradients of all of them."""
import warnings
from collections import Counter
from math import pi
import numpy as np
import pytest
import structcad as sc
from test_mesh import gradcheck

FACES = {"tet": ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)), "wed": ((0, 1, 2), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (0, 2, 5, 3)),
         "hex": ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))}


def element_faces(M):
    """How many solid elements use each face, by its sorted corner nodes."""
    c = Counter()
    for k, a in M.solid_cells.items():
        for f in FACES[k[:3]]:
            c.update(map(tuple, np.sort(a[:, f], 1).tolist()))
    return c


def surface_use(M, face):
    """Number of solid elements at each element of a face of the shape."""
    c, r = element_faces(M), []
    for d, n in ((M._t, 3), (M._q, 4)):
        if face.index in d:
            r += [c.get(t, 0) for t in map(tuple, np.sort(d[face.index][:, :n], 1).tolist())]
    return r


def conforming_solid(M, s, inside=()):
    """Every element face has one or two elements; two on the faces listed, one on the others; the volume is that of the solids."""
    c = element_faces(M)
    assert max(c.values()) <= 2
    n = 0
    for f in s.faces:
        u = surface_use(M, f)
        assert u and set(u) <= ({2} if f.index in inside else {0, 1, 2})
        n += u.count(1)
    assert n == sum(v == 1 for v in c.values())          # nothing free but the surface
    assert all(q["inverted"] == 0 for q in M.quality().values())


def has_edges(M, e):
    """Whether the line elements of an edge are edges of tetrahedra."""
    T = M.solid_cells.get("tet4", M.solid_cells.get("tet10"))[:, :4]
    E = {tuple(x) for i in range(4) for j in range(i) for x in np.sort(T[:, [i, j]], 1).tolist()}
    return all(tuple(sorted(x[:2])) in E for x in M._e[e.index].tolist())


def solid_with(kind):
    """A box, or a cylinder, with something inside. All parts of the box that are inside lie below z = 1."""
    m = sc.Model(L=2.0, z=0.45, a=1.0)
    L, z = m["L"], m["z"]
    box, sheet = m.box(L, 1, 1), m.rect(m["a"], 0.5).translate(0.5, 0.25, z)
    s = {"sheet": lambda: box.fragment(sheet),
         "crossing": lambda: box.fragment(sheet, m.line((1, 0.3, 0.2), (1, 0.6, 0.2)).extrude((0, 0, 0.5))),
         "stiffener": lambda: box.fragment(m.line((0, 0.5, z), (L, 0.5, z)).extrude((0, 0, 1.5))),
         "half stiffener": lambda: box.fragment(m.line((0.5, 0.5, z), (1.5, 0.5, z)).extrude((0, 0, 1.5))),
         "patch": lambda: box.fragment(m.disk((1, 0.5, 1), 0.2)),
         "tube": lambda: box.fragment(m.circle((1, 0.5, 0.25), 0.3).extrude(z)),
         "tilted": lambda: m.cylinder(1, 3).fragment(m.rect(m["a"], 1.2).translate(-0.5, -0.6).rotate(0.7, axis=(1, 0.3, 0)).translate(0, 0, 1.5)),
         "star": lambda: box.fragment(*[m.rect(0.4, 0.5).translate(0, -0.25).rotate(k * pi / 4, axis=(0, 1, 0)).translate(1, 0.5, 0.5) for k in range(8)])}[kind]()
    return s


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("kind", ["sheet", "crossing", "stiffener", "half stiffener", "patch", "tube", "tilted", "star"])
def test_embedded_sheets(kind, order):
    """The triangles of a sheet inside a solid are faces of two tetrahedra, one on each side; gradients of all nodes."""
    s = solid_with(kind)
    M = s.mesh(0.3, order=order)
    inside = {f for f in s._b.free_faces if kind == "tilted" or M.nodes[M._t[f]][:, :, 2].max() < 1 + 1e-9}
    assert bool(inside) == (kind != "patch")
    conforming_solid(M, s, inside)
    if kind != "tilted":
        X, T = M.nodes, next(iter(M.solid_cells.values()))[:, :4]
        assert np.einsum("ij,ij->i", np.cross(X[T[:, 1]] - X[T[:, 0]], X[T[:, 2]] - X[T[:, 0]]), X[T[:, 3]] - X[T[:, 0]]).sum() / 6 == pytest.approx(2, rel=1e-12)
    gradcheck(M)


def test_embedded_edges_and_vertices():
    """Lines inside a solid, ending on its surface, and through a sheet are edges of tetrahedra; points are nodes."""
    m = sc.Model(L=2.0, z=0.45)
    box, sheet = m.box(m["L"], 1, 1), m.rect(1, 0.5).translate(0.5, 0.25, m["z"])
    for s in (box.fragment(m.line((0.5, 0.5, m["z"]), (0.5, 0.5, 1))), box.fragment(m.circle((1, 0.5, m["z"]), 0.3)), box.fragment(sheet, m.line((0.7, 0.5, 0.2), (0.7, 0.5, 0.8))),
              box.fragment(*[m.line((0.2 + 0.3 * k, 0.1, 0.2), (1.7 - 0.2 * k, 0.9, 0.3 + 0.1 * k)) for k in range(4)])):
        for h in (0.3, 0.15):
            M = s.mesh(h)
            assert s._b.free_edges and all(has_edges(M, e) for e in s.edges)
            conforming_solid(M, s, set(s._b.free_faces))
        gradcheck(M)
    s = m.collect([box, m.point((0.5, 0.4, m["z"])), m.point((1.5, 0.5, 1))])          # inside, and on the top face
    M = s.mesh(0.3)
    used = np.unique(M.solid_cells["tet4"])
    for p in ((0.5, 0.4, 0.45), (1.5, 0.5, 1)):
        assert np.linalg.norm(M.nodes[used] - p, axis=1).min() < 1e-12
    gradcheck(M)


def test_sheet_not_joined():
    """A sheet that was only put next to the solid and sticks out of it keeps its own nodes, and a warning says so."""
    m = sc.Model()
    s = m.collect([m.box(2, 1, 1), m.rect(4, 3).translate(-1, -1, 0.5)])
    with pytest.warns(UserWarning, match="fragment"):
        M = s.mesh(0.4)
    assert set(surface_use(M, s.faces[-1])) == {0}


@pytest.mark.parametrize("element,order", [("hex", 1), ("hex", 2), ("wedge", 1)])
@pytest.mark.parametrize("kind", ["upright", "from the side", "tee", "curved", "patch", "line on top", "stack", "stack reversed", "stack with sheet"])
def test_sweeps(kind, element, order):
    """Stacks, loads on a face and upright sheets in swept solids: conforming (three plates were not), exact volume, gradients."""
    m = sc.Model(L=4.0, t=0.6, x=1.0)
    L, t, x = m["L"], m["t"], m["x"]
    box = m.box(L, 3, t)

    def up(a, b):
        return m.line((*a, 0), (*b, 0)).extrude((0, 0, t))
    three = [m.box(L, 3, t, origin=(0, 0, k * t)) for k in range(3)]
    s = {"upright": lambda: box.fragment(up((x, 1), (3, 2))), "from the side": lambda: box.fragment(up((0, 1.5), (x, 1.5))),
         "tee": lambda: box.fragment(up((x, 0.8), (3, 0.8)), up((2, 0.8), (2, 2.2))), "curved": lambda: box.fragment(m.spline([(1.2, 1, 0), (2, 1.8, 0), (2.8, 1, 0)]).extrude(t)),
         "patch": lambda: box.fragment(m.disk((2, 1.5, t), 0.6)), "line on top": lambda: box.fragment(m.line((x, 1, t), (3, 2, t))),
         "stack": lambda: m.fragment(three), "stack reversed": lambda: m.fragment(three[::-1]), "stack with sheet": lambda: m.fragment([*three[:2], up((x, 1), (3, 2))])}[kind]()
    M = s.mesh(0.5, element=element, order=order)
    assert [k[:3] for k in M.cells] == [element[:3]]
    conforming_solid(M, s, set(s._b.free_faces))
    assert M.measure() == pytest.approx(sum(v.volume for v in s.solids), rel=1e-9)
    gradcheck(M)


def test_sweeps_refused():
    """What cannot be swept is refused with the solid and the reason; with other solids beside it, it gets tetrahedra."""
    m = sc.Model()
    box = m.box(4, 3, 0.6)
    for part, why in ((m.rect(1, 1).translate(1, 1, 0.3), "the face .* inside it"), (m.line((1, 1, 0), (3, 2, 0)).extrude((0, 0, 0.3)), "the face .* inside it"), (m.line((1, 1, 0.1), (3, 2, 0.3)), "the edge .* inside")):
        for element in ("hex", "wedge"):
            with pytest.raises(ValueError, match="solid 0 cannot, because .*" + why):
                box.fragment(part).mesh(0.5, element=element)
    s = m.fragment([m.box(4, 3, 0.3), m.box(4, 3, 2, origin=(0, 0, 0.3)) - m.sphere(0.5, (2, 1.5, 1.3))])
    with pytest.warns(UserWarning, match="cavity"):
        M = s.mesh(0.5, element="wedge")
    assert set(M.cells) == {"wedge6", "tet4"} and M.report["solids"][1]["not_swept"] == "it has a cavity"
    conforming_solid(M, s)


def test_size_inside():
    """Larger tetrahedra inside: fewer elements, the same surface, and angles that are not worse than 20 degrees."""
    s = sc.Model().box(4, 1, 1)
    A, B = s.mesh(0.12, inner=1), s.mesh(0.12)
    assert len(B.cells["tet4"]) < 0.7 * len(A.cells["tet4"])
    assert sum(map(len, A._t.values())) == sum(map(len, B._t.values()))
    assert min(M.report["solids"][0]["smallest_dihedral"] for M in (A, B)) > 20
    q = B.quality()["tet4"]["min_dihedral"]
    assert B.report["solids"][0]["smallest_dihedral"] == pytest.approx(q, abs=1e-6)
    with pytest.raises(ValueError, match="inner"):
        s.mesh(0.3, inner=0.5)


@pytest.mark.parametrize("part", ["plate", "tube", "box beam"])
def test_thin_walls(part):
    """A wall five times thinner than the elements: smaller elements by default, wedges on request, and flat tetrahedra if nothing is done."""
    m = sc.Model(t=0.2)
    t = m["t"]
    s = {"plate": lambda: m.box(6, 6, t), "tube": lambda: m.cylinder(3, 6) - m.cylinder(3 - t, 6), "box beam": lambda: m.box(8, 3, 2) - m.box(8, 3 - 2 * t, 2 - 2 * t, origin=(0, t, t))}[part]()
    with pytest.warns(UserWarning, match=r"walls down to 0\.[12].* thick .* get smaller elements"):
        M = s.mesh(1.0)
    assert M.report["solids"][0]["smallest_dihedral"] > 19 and M.report["notes"]
    gradcheck(M)
    assert s.mesh(1.0, thin=None).report["solids"][0]["smallest_dihedral"] < 13
    with pytest.warns(UserWarning, match="swept through the thickness"):
        W = s.mesh(1.0, thin="sweep")
    assert list(W.cells) == ["wedge6"] and W.n_inverted() == 0
    conforming_solid(W, s)
    gradcheck(W)


def test_thin_is_not_a_sharp_edge():
    """Towards a sharp edge the thickness goes to zero whatever the size: no refinement there."""
    m = sc.Model()
    s = m.polygon([(0, 0, 0), (4, 0, 0), (0, 2, 0)]).extrude(2)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert s.mesh(0.5).report["notes"] == []


def test_face_with_two_short_edges():
    """A lens and a hole with two edges, both shorter than an element, had no triangle and vanished."""
    m = sc.Model()
    lens = m.face(m.wire(m.arc3((0, 0, 0), (1, -0.2, 0), (2, 0, 0)), m.arc3((2, 0, 0), (1, 0.2, 0), (0, 0, 0))))
    assert len(lens.edges) == 2
    plate = m.rect(6, 6).translate(-2, -3)
    for s, area in ((lens, 0), (plate - lens, 36)):
        M = s.mesh(5.0)
        assert 0.1 < abs(M.measure() - area) < 0.6 and M.quality()["tri3"]["inverted"] == 0
        gradcheck(M)


NOTCHES = [(1.004, [(0.0643, 0.8318, 2.6984, -0.0148, -0.5756, -0.1701, 2.8017, pi / 2, (0.1783, 0.098, -0.0392))]),
           (1.037, [(0.0623, 1.0757, 1.063, 0.0233, -0.5518, 0.3212, pi, 0, (-0.1576, -0.1329, -0.1471)), (0.002, 0.7403, 1.0989, -0.0008, -0.8887, -0.285, pi, 0, (0.2993, 0.0973, -0.221))])]


@pytest.mark.parametrize("size,cuts", NOTCHES)
def test_deep_narrow_notches(size, cuts):
    """Curved faces so coarse that their triangles cut through the wall of a notch were refused: the mesh is refined at the place of the conflict."""
    m = sc.Model(r=0.7)
    s = m.cylinder(m["r"], 1.4).translate(0, 0, -0.7)
    for w, d, a, b, z, tilt, turn, up, at in cuts:
        s = s - m.polygon([(-w / 2, 0, 0), (w / 2, 0, 0), (b, 0, d)]).extrude((0, a, 0)).translate(0, -a / 2, z).rotate(tilt, axis=(0, 1, 0)).rotate(turn).rotate(up, axis=(1, 0, 0)).translate(*at)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")                     # flat tetrahedra at the tip of a notch
        M = s.mesh(size, angle=0.6)
    conforming_solid(M, s)
    assert M.measure() == pytest.approx(s.volume, rel=0.05)
    gradcheck(M)


def test_slim_tip_at_sizes_next_to_each_other():
    """Elements at the tip that turn inside out by rounding alone: sizes that differ by 1e-13."""
    import structcad as sc
    s = sc.Model().cone(.3, 0, 3)
    assert [s.mesh(3 / 8 * (1 + 1e-13 * i), order=2).n_inverted() for i in range(6)] == [0] * 6


def shapes_of(M):
    """Shape measure 6 sqrt(2) V / l^3 of the tetrahedra, from its definition."""
    P = M.nodes[M.cells["tet10"][:, :4]]
    l2 = np.mean([((P[:, i] - P[:, j])**2).sum(1) for i in range(4) for j in range(i)], axis=0)
    return np.sqrt(2)*np.linalg.det(P[:, 1:] - P[:, :1])/l2**1.5


def quality_solids():
    import os
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "verification", "mesh_quality"))
    import solids
    return solids


@pytest.mark.parametrize("lean,sweep,fillet", [(3.98835, -1.85017, 4.51166), (3.98900, -1.85, 4.51), (3.9, -1.7, 4.4)])
def test_no_flat_quadratic_tetrahedra_in_a_blade(lean, sweep, fillet):
    """The repair of curved elements stopped at a shape of 0.05: angles of 2 degrees, and a stress of 260 instead of 155 MPa at one node."""
    s = quality_solids().fan_blade().rebuild(lean=lean, sweep=sweep, fillet=fillet)
    M = s.mesh(8., order=2, angle=.9, min_size=1.6, thin=None)
    q = M.quality()["tet10"]
    assert q["inverted"] == 0 and q["min_dihedral"] > 10 and q["max_dihedral"] < 165      # were 2.2 and 175
    high = M.nodes[M.cells["tet10"][:, :4]].mean(1)[:, 2] > 160
    assert shapes_of(M)[high].min() > 0.06
    assert M.measure() == pytest.approx(s.volume, rel=1e-4)


def test_quadratic_tetrahedra_at_a_thin_trailing_edge():
    s = quality_solids().foil(10., .05, .01, 6., .8, .2)
    M = s.mesh(1., order=2, angle=.7, min_size=.15)
    q = M.quality()["tet10"]
    assert q["inverted"] == 0 and q["min_dihedral"] > 7 and q["min_jacobian_ratio"] > 0.15      # were 2.5 and 0.013
    conforming_solid(M, s)


@pytest.mark.parametrize("sheet", [False, True])
def test_repair_of_curved_elements_keeps_sheets_and_gradients(sheet):
    """A tube, also with a curved sheet in its wall: elements change on both sides of the sheet, never across it, and the nodes follow the parameters."""
    worst = []
    for k in (*range(-4, 5), 0):                           # the mesh depends on the last digit of the radius, so one mesh says little about others or about other computers
        m = sc.Model(r=1.0 + k*2.0**-52, t=0.25)
        s = m.cylinder(m["r"], 2) - m.cylinder(m["r"] - m["t"], 2)
        if sheet:
            s = s.fragment(m.circle((0, 0, 0.4), m["r"] - m["t"]/2).extrude(1.2))
        M = s.mesh(.5, order=2, angle=.9, thin=None)
        q = M.quality()["tet10"]
        assert q["inverted"] == 0
        worst.append(q["min_jacobian_ratio"])
    assert min(worst) > (0.012 if sheet else 0.12) and np.median(worst) > (0.1 if sheet else 0.17)      # with the sheet 15 of 120 such meshes had an element below 0.01, down to 0.001; now 0.018 is the least of all
    inside = [f.index for f in s.faces if surface_use(M, f) and set(surface_use(M, f)) == {2}]
    assert len(inside) == 2*sheet                          # a cylinder has two faces
    conforming_solid(M, s, inside)
    gradcheck(M)


def test_repair_of_curved_elements_keeps_periodic_faces():
    """The pair of plane faces of a sector with a hole through both: equal nodes and triangles, whatever happens inside."""
    m = sc.Model(r=0.3)
    s = m.box(1, 1, 1) - m.cylinder(m["r"], 3, origin=(-1, .5, .5), axis=(1, 0, 0))
    a, b = (min(s.faces, key=lambda f: abs(f.center[0] - x) + 10*(f.type != "plane")) for x in (0, 1))
    M = s.mesh(.35, order=2, angle=.9, periodic=[(a, b)])
    assert M.quality()["tet10"]["inverted"] == 0
    for X in (M.nodes, M.morph(r=0.33)):
        A, B = (X[M.nodes_of(f)] for f in (a, b))
        d = np.linalg.norm(A[:, None] + [1, 0, 0] - B[None], axis=2)
        assert len(A) == len(B) and d.min(1).max() < 1e-12


def test_needles_at_many_sizes():
    """Sizes at which a needle of 1:30 had inverted elements, and one at which a smaller angle alone changes nothing."""
    s = sc.Model().cone(.1, 0, 3)
    for h in (1.59298, 1.65457, 1.78494, 1.85395):
        q = s.mesh(h, order=2).quality()["tet10"]
        assert q["inverted"] == 0 and q["min_dihedral"] > 2, h
