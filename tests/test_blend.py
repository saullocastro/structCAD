"""Exact fillets and chamfers against closed-form volumes and their derivatives."""
import pytest
import structcad as sc
from math import pi
from test_shapes import check


def test_one_edge():
    """One edge of a box: the fillet removes r^2 (1 - pi/4) L, the chamfer r^2 L/2; number and tags of the faces."""
    m = sc.Model(a=2.0, r=0.3)
    s = m.box(m["a"], 2, 2)
    e = [e for e in s.edges if e.midpoint == pytest.approx((2, 2, 1))]
    f = s.fillet(m["r"], e)
    check(f, 8 - 0.09 * (1 - pi / 4) * 2, a=4, r=-2 * 0.3 * (1 - pi / 4) * 2)
    assert len(f.faces_with("fillet")) == 1 and len(f.faces) == 7
    c = s.chamfer(m["r"], e)
    check(c, 8 - 0.09, r=-0.6)


def test_all_edges_of_a_box():
    """All edges rounded: Steiner's formula for the inner box rolled around by a ball; 6 + 12 + 8 faces."""
    m = sc.Model(r=0.3)
    s = m.box(2, 3, 4).fillet(m["r"])
    r, a, b, c = 0.3, 1.4, 2.4, 3.4

    def V(r):
        a, b, c = 2 - 2 * r, 3 - 2 * r, 4 - 2 * r
        return a * b * c + 2 * r * (a * b + b * c + c * a) + pi * r * r * (a + b + c) + 4 / 3 * pi * r**3
    check(s, V(r), r=(V(r + 1e-5) - V(r - 1e-5)) / 2e-5)
    assert len(s.faces) == 26 and len(s.faces_with("fillet")) == 20


def test_oblique_corner():
    """All edges of a triangular prism with corners that are not square: number of faces, and mesh volume against the exact one."""
    m = sc.Model(r=0.2)
    s = m.polygon([(0, 0, 0), (4, 0, 0), (1, 3, 0)]).extrude(2).fillet(m["r"])
    assert len(s.faces) == 5 + 9 + 6
    M = s.mesh(0.4)
    assert M.measure() == pytest.approx(s.volume, rel=1e-2)


def test_concave_and_circular():
    """Fillets at the foot and at the top of a boss, and a chamfer: Pappus's theorem; the recipe can be rebuilt."""
    m = sc.Model(r=0.2, R=1.0)
    s = m.box(4, 4, 1, origin=(-2, -2, 0)) + m.cylinder(m["R"], 2, origin=(0, 0, 1))
    root = s.fillet(m["r"], lambda e: e.type == "circle" and abs(e.midpoint[2] - 1) < 1e-9)
    # Pappus: section area r^2 (1 - pi/4), its centroid at the distance q from each leg
    A = 0.04 * (1 - pi / 4)
    q = 0.2 * (10 - 3 * pi) / (12 - 3 * pi)
    assert root.volume == pytest.approx(16 + 2 * pi + 2 * pi * (1 + q) * A, rel=1e-9)
    top = root.fillet(0.1, lambda e: abs(e.midpoint[2] - 3) < 1e-9)
    A, q = 0.01 * (1 - pi / 4), 0.1 * (10 - 3 * pi) / (12 - 3 * pi)
    assert root.volume - top.volume == pytest.approx(2 * pi * (1 - q) * A, rel=1e-6)
    ch = root.chamfer(0.1, lambda e: abs(e.midpoint[2] - 3) < 1e-9)
    assert root.volume - ch.volume == pytest.approx(2 * pi * (1 - 0.1 / 3) * 0.005, rel=1e-6)
    t = top.rebuild(R=0.8)
    assert len(t.faces) == len(top.faces)


def test_errors():
    """A sphere has no sharp edge, and the radius must be positive."""
    m = sc.Model()
    with pytest.raises(ValueError):
        m.sphere(1).fillet(0.1)
    with pytest.raises(ValueError):
        m.box(1, 1, 1).fillet(-0.1)
