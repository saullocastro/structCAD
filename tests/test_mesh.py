"""Meshes: conformity, geometry, quality, and gradients against finite differences and against the exact CAD derivatives."""
import numpy as np
import pytest
import structcad as sc
from math import pi


def plate_hole(d3=False):
    """Rectangular plate with an eccentric hole, as a sheet or as a solid."""
    m = sc.Model(L=10.0, W=6.0, r=1.0, x=4.0, t=0.8)
    f = m.rect(m["L"], m["W"]) - m.disk((m["x"], 3.0, 0), m["r"])
    return f.extrude(m["t"]) if d3 else f


def conforming(M):
    """Check that no edge of a surface mesh belongs to more than two elements."""
    from collections import Counter
    for name, c in M.surface_cells.items():
        n = 3 if name.startswith("tri") else 4
        e = Counter(tuple(sorted((a, b))) for t in c for a, b in zip(t[:n], np.roll(t[:n], -1)))
        assert max(e.values()) <= 2


def gradcheck(M, h=1e-6, tol=1e-6):
    """Compare the jacobian with central differences of morph(), and the adjoint product with the jacobian."""
    J = M.jacobian()
    assert J.shape == (len(M.nodes), 3, len(M.names))
    size = np.ptp(M.nodes, axis=0).max()
    assert np.abs(M.morph() - M.nodes).max() < 1e-11 * size
    for k, n in enumerate(M.names):
        p = M.p[k]
        s = h * max(1, abs(p))
        fd = (M.morph(**{n: p + s}) - M.morph(**{n: p - s})) / (2 * s)
        assert np.abs(fd - J[:, :, k]).max() < tol * max(1, np.abs(J[:, :, k]).max()), n
    g = np.random.default_rng(0).normal(size=M.nodes.shape)
    f, a = np.einsum("ni,nik->k", g, J), M.vjp(g)
    assert np.allclose(f, a, rtol=1e-8, atol=1e-8 * np.abs(g).sum() * 1e-2)


@pytest.mark.parametrize("element,order", [("tri", 1), ("tri", 2), ("quad", 1), ("quad", 2)])
def test_plate_with_hole(element, order):
    """Triangles and quadrilaterals, linear and quadratic: conforming, not inverted, smallest angle, area 60 - pi, and gradients."""
    s = plate_hole()
    M = s.mesh(0.5, element=element, order=order)
    conforming(M)
    q = M.quality()
    assert all(v["inverted"] == 0 for v in q.values())
    assert min(v["min_angle"] for v in q.values()) > (25 if element == "tri" else 30)
    assert M.measure() == pytest.approx(60 - pi, rel=2e-3 if order == 1 else 1e-5)
    gradcheck(M)


def test_mapped():
    """Structured grid with the given number of elements, linear and with 9 nodes; exact area and gradients."""
    m = sc.Model(a=3.0, b=2.0)
    s = m.rect(m["a"], m["b"])
    M = s.mesh(0.5, element="quad", mapped=s.faces)
    assert M.cells["quad4"].shape == (24, 4)
    gradcheck(M)
    M = s.mesh(0.5, element="quad", mapped=s.faces, order=2, centre=True)
    assert M.measure() == pytest.approx(6)
    gradcheck(M)


@pytest.mark.parametrize("kind", ["cylinder", "cone", "sphere", "torus", "loft"])
def test_curved_shells(kind):
    """Triangle meshes on every type of surface: angles, area against the exact one, and gradients."""
    m = sc.Model(r=1.0, h=3.0, q=0.6)
    s = {"cylinder": lambda: m.circle((0, 0, 0), m["r"]).extrude(m["h"]), "cone": lambda: m.cone(m["r"], 0, m["h"]),
         "sphere": lambda: m.sphere(m["r"], (m["q"], 0, 0)), "torus": lambda: m.torus(m["h"], m["r"]),
         "loft": lambda: m.loft([m.circle((0, 0, 0), m["r"]), m.circle((0, 0, 1), m["q"]), m.circle((0, 0, m["h"]), 1.2 * m["r"])], solid=False)}[kind]()
    if s.dim == 3:
        s = sc.Shape(m, sc.api._core.Body.of([f.index for f in s.faces], [], []))
    M = s.mesh(0.3)
    conforming(M)
    q = M.quality()["tri3"]
    assert q["min_angle"] > 18 and q["mean_min_angle"] > 42
    assert M.measure() == pytest.approx(s.area, rel=2e-2)
    assert s.mesh(0.3, order=2).measure() == pytest.approx(s.area, rel=2e-4)
    gradcheck(M)


@pytest.mark.parametrize("order", [1, 2])
def test_tets(order):
    """Tetrahedra in a drilled plate: dihedral angles, volume against the exact one, and gradients."""
    s = plate_hole(True)
    M = s.mesh(0.7, order=order)
    q = M.quality()
    v = next(iter(q.values()))
    assert v["inverted"] == 0 and v["min_dihedral"] > 5
    assert M.measure() == pytest.approx(s.volume, rel=2e-3 if order == 1 else 2e-5)
    gradcheck(M)


@pytest.mark.parametrize("element,order", [("hex", 1), ("hex", 2), ("wedge", 1), ("wedge", 2)])
def test_sweep(element, order):
    """Hexahedra and wedges in a drilled plate: element types, no inverted elements, volume, and gradients."""
    s = plate_hole(True)
    M = s.mesh(0.6, element=element, order=order)
    assert list(M.cells) == [{"hex1": "hex8", "hex2": "hex20", "wedge1": "wedge6", "wedge2": "wedge15"}[element + str(order)]]
    assert all(v["inverted"] == 0 for v in M.quality().values())
    assert M.measure() == pytest.approx(s.volume, rel=3e-3 if order == 1 else 2e-5)
    gradcheck(M)


def test_boolean_solid_gradient():
    """Two joined cylinders: gradients, and the derivative of the mesh volume against that of the exact volume."""
    m = sc.Model(R=1.0, r=0.5, x=0.1, a=0.2)
    s = m.cylinder(m["R"], 4) + m.cylinder(m["r"], 2.5, origin=(m["x"], 0, 2), axis=(1, 0, 0)).rotate(m["a"], origin=(0, 0, 2))
    M = s.mesh(0.4)
    assert M.quality()["tet4"]["inverted"] == 0
    gradcheck(M)
    # derivative of the discrete volume of a fine quadratic mesh approaches the exact CAD derivative
    d = s.measure()["d_measure"]
    M = s.mesh(0.3, order=2)
    h = 1e-5
    for k, n in enumerate(M.names):
        fd = (M.measure(M.morph(**{n: M.p[k] + h})) - M.measure(M.morph(**{n: M.p[k] - h}))) / (2 * h)
        assert fd == pytest.approx(d[k], abs=3e-3)


def test_beam_and_stiffened_shell():
    """Line elements along a path, and a plate with a stiffener whose elements share the nodes along the joint."""
    m = sc.Model(L=4.0, h=0.5)
    M = m.polyline([(0, 0, 0), (m["L"], 0, 0), (m["L"], 1, 0)]).mesh(0.5, order=2)
    assert M.measure() == pytest.approx(5)
    gradcheck(M)
    skin = m.rect(m["L"], 2)
    s = skin.fragment(m.line((0, 1, 0), (m["L"], 1, 0)).extrude((0, 0, m["h"])))
    assert len(s.faces) == 3
    M = s.mesh(0.25, element="quad")
    from collections import Counter
    e = Counter(tuple(sorted((a, b))) for t in M.cells["quad4"] for a, b in zip(t, np.roll(t, -1)))
    assert sum(v == 3 for v in e.values()) == 16          # T joint: three elements share each edge of the foot line
    assert M.measure() == pytest.approx(10)
    gradcheck(M)


def test_smooth_loft_gradient():
    """The wing box of verification/esp/models/wingbox_blend.csm, whose spline ESP defines differently."""
    m = sc.Model(SPAN=6.0, CR=2.0, CT=1.0, SWEEP=20.0, TC=0.15)
    S = []
    for i in range(4):
        e = i / 3
        c = m["CR"] + (m["CT"] - m["CR"]) * (e * e)
        x, y, h = m["SPAN"] * e * sc.tan(sc.rad(m["SWEEP"])), m["SPAN"] * e, m["TC"] * c / 2
        S.append(m.polyline([(x, y, -h), (x + c, y, -h), (x + c, y, h), (x, y, h)], closed=True))
    gradcheck(m.loft(S).mesh(0.4))


def test_coarse_sphere_does_not_fold():
    """Long first edges on a sphere were flipped by their angles in space, never became short, and left a mesh folded over itself."""
    import os
    from structcad import _core
    s = sc.Model().read_iges(os.path.join(os.path.dirname(__file__), "data", "sphere_cone.igs"))
    o = _core.MeshOpts()                      # the surface alone: the solid mesher hides a fold behind thousands of points
    o.size, o.surface_only = max(b - a for a, b in zip(*s.bbox)) / 8, True
    M = _core.make_mesh(s.model._m, s._b, o)
    X, T = np.array(M.nodes).reshape(-1, 3), np.concatenate([np.array(c).reshape(-1, 3) for c in M.tri_cells().values()])
    assert max(np.linalg.norm(X[T[:, i]] - X[T[:, (i + 1) % 3]], axis=1).max() for i in range(3)) < 2 * o.size
    area = np.linalg.norm(np.cross(X[T[:, 1]] - X[T[:, 0]], X[T[:, 2]] - X[T[:, 0]]), axis=1).sum() / 2
    assert 0.97 * s.area < area < s.area


@pytest.mark.parametrize("r, n, order", [(0.1, 5, 1), (0.2, 3, 1), (0.3, 5, 2)])
def test_slim_cone(r, n, order):
    """Edges straight through a slim tip met those of the other half, and the solid could not be meshed."""
    s = sc.Model().cone(r, 0, 2)
    M = s.mesh(2 / n, order=order)
    assert M.n_inverted() == 0
    X, c = M.nodes, np.concatenate([q[:, :4] for q in M.cells.values()])
    v = np.einsum("ij,ij->i", np.cross(X[c[:, 1]] - X[c[:, 0]], X[c[:, 2]] - X[c[:, 0]]), X[c[:, 3]] - X[c[:, 0]]) / 6
    assert v.min() > 0 and abs(v.sum() / s.volume - 1) < 0.05


@pytest.mark.parametrize("order", [1, 2])
def test_jacobian_at_other_parameter_values(order):
    """The derivative of morph() away from the values of the mesh, for edges in closed form and nodes inside faces; and the adjoint product."""
    m = sc.Model(L=4., h=1., r=.4, q=.1)
    s = (m.box(m["L"], 2, m["h"]) - m.cylinder(m["r"], 3, origin=(1.5, 1, -1))).fillet(m["q"], lambda e: e.midpoint[2] > .6 and e.type == "line" and abs(e.tangent()[2]) < 1e-9)
    M, p, e = s.mesh(.5, order=order), dict(L=4.4, h=.9, r=.5, q=.13), 1e-5
    J = M.jacobian(**p)
    for i, n in enumerate(M.names):
        fd = (M.morph(**{**p, n: p[n] + e}) - M.morph(**{**p, n: p[n] - e})) / (2 * e)
        assert np.abs(J[:, :, i] - fd).max() < 1e-8
    g = np.random.default_rng(0).normal(size=M.nodes.shape)
    assert np.abs(M.vjp(g, **p) - np.einsum("ni,nip->p", g, J)).max() < 1e-10
