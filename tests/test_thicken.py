import pytest
import structcad as sc
from math import pi, sin, cos, sqrt
from test_shapes import check
from test_mesh import gradcheck


@pytest.mark.parametrize("side", ["mid", "above", "below"])
def test_plate_with_hole(side):
    m = sc.Model(a=4.0, r=0.5, t=0.1)
    s = (m.rect(m["a"], 3) - m.disk((2, 1.5, 0), m["r"])).thicken(m["t"], side)
    check(s, 0.1 * (12 - pi / 4), a=0.3, r=-0.1 * pi, t=12 - pi / 4)
    z = [e.midpoint[2] for e in s.edges]
    assert (min(z), max(z)) == pytest.approx({"mid": (-0.05, 0.05), "above": (0, 0.1), "below": (-0.1, 0)}[side], abs=1e-9)
    assert len(s.faces_with("side")) == 6


def test_tube():
    m = sc.Model(r=1.0, h=3.0, t=0.1)
    c = m.circle((0, 0, 0), m["r"]).extrude(m["h"])
    s = c.thicken(m["t"])
    check(s, 2 * pi * 3 * 0.1, r=2 * pi * 0.3, h=2 * pi * 0.1, t=6 * pi)
    gradcheck(s.mesh(0.5))
    v = sorted(c.thicken(m["t"], k).volume for k in ("above", "below"))
    assert v == pytest.approx([3 * pi * (1 - 0.81), 3 * pi * (1.21 - 1)])


def test_folded_strip():
    """L, Z and oblique folds: constant thickness with sharp mitres."""
    m = sc.Model(a=2.0, b=1.5, t=0.1)
    L = m.polyline([(0, 0, 0), (m["a"], 0, 0), (m["a"], m["b"], 0)]).extrude(3)
    check(L.thicken(m["t"]), 3 * 0.1 * 3.5, a=0.3, b=0.3, t=10.5)
    v = sorted(L.thicken(m["t"], k).volume for k in ("above", "below"))
    assert v == pytest.approx([3 * (0.35 - 0.01), 3 * (0.35 + 0.01)])
    Z = m.polyline([(0, 0, 0), (m["a"], 0, 0), (m["a"], m["b"], 0), (4, m["b"], 0)]).extrude(3)
    s = Z.thicken(m["t"])
    check(s, 3 * 0.1 * 5.5, b=0.3, t=16.5)
    gradcheck(s.mesh(0.5))
    check(s.rebuild(b=1.0, t=0.2), 3 * 0.2 * 5)
    O = m.polyline([(0, 0, 0), (m["a"], 0, 0), (3, m["b"], 0)]).extrude(3)
    check(O.thicken(m["t"]), 3 * 0.1 * (2 + sqrt(1 + 2.25)), t=3 * (2 + sqrt(3.25)))


def test_smooth_profile():
    """Flat, quarter circle, flat: the corners follow the sheet normal."""
    m = sc.Model(r=1.0, t=0.1)
    r = m["r"]
    w = m.wire(m.polyline([(-2, 0, 0), (0, 0, 0)]), m.arc((0, r, 0), r, -pi / 2, 0), m.polyline([(r, r, 0), (r, 3, 0)]))
    s = w.extrude(2)
    check(s.thicken(m["t"]), 0.2 * (2 + pi / 2 + 2), r=0.2 * (pi / 2 - 1), t=2 * (4 + pi / 2))
    gradcheck(s.thicken(m["t"]).mesh(0.4))


def test_box_corner():
    """Three faces of a box without the others: an interior vertex, folds, and free fold ends."""
    m = sc.Model(t=0.1)
    s = m.rect(2, 3) | m.rect(3, 4, normal=(1, 0, 0), xdir=(0, 1, 0)) | m.rect(2, 4, normal=(0, 1, 0), xdir=(-1, 0, 0)).translate(2, 0, 0)
    v = sorted(s.thicken(m["t"], k).volume for k in ("above", "below"))
    assert v == pytest.approx([24 - 1.9 * 2.9 * 3.9, 2.1 * 3.1 * 4.1 - 24])


def test_conical_and_curved():
    m = sc.Model(t=0.1)
    c = m.polyline([(2, 0, 0), (1, 0, 3)]).revolve()       # frustum surface: walls along the normals
    l = sqrt(10)
    s = c.thicken(m["t"])
    check(s, 2 * pi * 1.5 * l * 0.1, t=2 * pi * 1.5 * l)       # Pappus: the centroid of the section stays at r = 1.5
    p = m.face(m.ellipse((0, 0, 0), 2, 1)).thicken(m["t"])
    check(p, 2 * pi * 0.1, t=2 * pi)


def test_refused():
    m = sc.Model()
    T = m.rect(2, 2) | m.rect(2, 1, normal=(0, 1, 0), xdir=(1, 0, 0), origin=(0, 1, 0))
    with pytest.raises(ValueError, match="more than two faces"):
        T.thicken(0.1)
    with pytest.raises(ValueError, match="radius of curvature"):
        m.circle((0, 0, 0), 1).extrude(1).thicken(2.5)
    with pytest.raises(ValueError, match="sheet is needed"):
        m.box(1, 1, 1).thicken(0.1)
    with pytest.raises(ValueError, match="edge vanishes"):      # channel narrower than the wall
        m.polyline([(0, 0, 0), (2, 0, 0), (2, 0.2, 0), (0, 0.2, 0)]).extrude(1).thicken(0.25)
    H = m.polyline([(0, 0, 0), (3, 0, 0), (3, 1, 0), (1, 1, 0), (1, 0.1, 0), (2, 0.1, 0)]).extrude(1)
    assert H.thicken(0.08).volume == pytest.approx(0.08 * 7.9)
    with pytest.raises(ValueError, match="run into"):           # the returning flange is 0.1 away
        H.thicken(0.15)
