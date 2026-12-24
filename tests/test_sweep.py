"""Sweeps along lines, arcs, splines and kinks; derivatives of splines and lofts whose knots move with the design."""
import pytest
import structcad as sc
from math import acos, pi, sqrt
from test_fillet import rebuild_check
from test_mesh import gradcheck

X = (1, 0, 0)


def tube(m, o, r, n=X):
    """Ring with the radii r and r/2 about o."""
    return m.face(m.circle(o, r, normal=n), m.circle(o, r / 2, normal=n))


def square(m, r):
    """Square of side 2 r in the plane x = 0."""
    return m.polygon([(0, -r, -r), (0, r, -r), (0, r, r), (0, -r, r)])


def check(s, V, faces, **d):
    """Compare the volume, all its derivatives and the number of faces with given values."""
    q = s.measure()["d_measure"]
    assert s.volume == pytest.approx(V, rel=1e-12) and len(s.faces) == faces and len(s.solids) == 1
    assert dict(zip(s.model.values, q)) == pytest.approx(d, rel=1e-10)


@pytest.mark.parametrize("name", ["loft", "loft-knee", "spline", "closed", "tangents"])
def test_moving_knots(name):
    """Interpolation parameters follow the distances of the points: their derivative belongs to the gradient."""
    m = sc.Model(x=0.5, y=1.0)
    x, y = m["x"], m["y"]
    line = lambda c: m.face(m.wire(c, m.line((3, 0, 0), (0, 0, 0)))).extrude(1)
    s = {"loft": lambda: m.loft([m.disk((0, 0, 0), 1), m.disk((x, 0, y), 0.6), m.disk((0, 0, 3), 1)]),
         "loft-knee": lambda: m.loft([m.rect(1, 1, origin=(0, 0, 0)), m.rect(x, 1, origin=(0, 0, y)), m.rect(1, y, origin=(0, 0, 2)), m.rect(1, 1, origin=(x, 0, 4))]),
         "spline": lambda: line(m.spline([(0, 0, 0), (x, y, 0), (2, x, 0), (3, 0, 0)])),
         "closed": lambda: m.face(m.spline([(0, 0, 0), (2, -x, 0), (3, y, 0), (0, 2, 0)], closed=True)).extrude(1),
         "tangents": lambda: line(m.spline([(0, 0, 0), (1, y, 0), (2, x, 0), (3, 0, 0)], tangents=((1, 1, 0), (1, -1, 0))))}[name]()
    rebuild_check(s, rel=2e-7)
    gradcheck(s.mesh(0.8))


def test_lines_and_arcs_are_exact():
    """Tube along lines and an arc, and a closed stadium: volume = section area times path length, to 1e-12, with derivatives."""
    m = sc.Model(L=2.0, R=1.0, r=0.3)
    L, R, r = m["L"], m["R"], m["r"]
    path = m.wire(m.line((0, 0, 0), (L, 0, 0)), m.arc((L, R, 0), R, -pi / 2, 0), m.line((L + R, R, 0), (L + R, R + L, 0)))
    A = 0.75 * pi * 0.09
    check(m.sweep(tube(m, (0, 0, 0), r), path), A * (4 + pi / 2), 14, L=2 * A, R=A * pi / 2, r=2 * A / 0.3 * (4 + pi / 2))
    path = m.wire(m.line((0, 0, 0), (L, 0, 0)), m.arc((L, R, 0), R, -pi / 2, pi / 2), m.line((L, 2 * R, 0), (0, 2 * R, 0)), m.arc((0, R, 0), R, pi / 2, 3 * pi / 2))
    A = pi * 0.09
    check(m.sweep(m.disk((0, 0, 0), r, normal=X), path), A * (4 + 2 * pi), 8, L=2 * A, R=2 * pi * A, r=2 * A / 0.3 * (4 + 2 * pi))


def test_mitre():
    """Kinks in a plane, in space and on a closed path: the mitres keep the volume at section area times path length."""
    m = sc.Model(L=3.0, r=0.2)
    L, r = m["L"], m["r"]
    A = 0.75 * pi * 0.04
    s = m.sweep(tube(m, (0, 0, 0), r), m.polyline([(0, 0, 0), (L, 0, 0), (L, L, 0)]))
    check(s, 6 * A, 10, L=2 * A, r=60 * A)
    gradcheck(s.mesh(0.4))
    z = sqrt(18)                                      # path in space; the centroid of the section is on the path
    s = m.sweep(square(m, r), m.polyline([(0, 0, 0), (L, 0, 0), (L, 2, 0), (L + 1, 2, 2), (0, 3, 3)]))
    check(s, 0.16 * (5 + sqrt(5) + z), 18, L=0.16 * (1 + 4 / z), r=1.6 * (5 + sqrt(5) + z))
    s = m.sweep(square(m, r), m.polyline([(0, 0, 0), (L, 0, 0), (L, 2, 0), (0, 2, 0)], closed=True))
    check(s, 1.6, 16, L=0.32, r=16.0)


def dpath(m, R):
    """Closed path of a diameter and half a circle."""
    return m.wire(m.line((-R, 0, 0), (R, 0, 0)), m.arc((0, 0, 0), R, 0, pi))


def test_mitre_next_to_arc():
    """The mitre follows the points of equal distance from the arc and the line, so the outlines of both parts meet."""
    m = sc.Model(R=2.0, a=0.1)
    R, a = m["R"], m["a"]
    s = m.sweep(m.polygon([(-R, -a, -a), (-R, a, -a), (-R, a, a), (-R, -a, a)]), dpath(m, R))
    area = lambda R, a: pi * (R + a)**2 / 2 + 2 * a * (R + a) - (R - a)**2 * acos(a / (R - a)) + a * sqrt((R - a)**2 - a * a)
    V = lambda R, a: 2 * a * area(R, a)
    h = 1e-5
    assert s.volume == pytest.approx(V(2, 0.1), rel=1e-10)
    assert s.measure()["d_measure"] == pytest.approx([(V(2 + h, 0.1) - V(2 - h, 0.1)) / 2 / h, (V(2, 0.1 + h) - V(2, 0.1 - h)) / 2 / h], rel=1e-7)
    t = m.sweep(tube(m, (-R, 0, 0), a), dpath(m, R))
    assert len(t.solids) == 1
    rebuild_check(t)
    gradcheck(t.mesh(0.4))


def test_sheet():
    """Open U profile along a path with one kink: a sheet with the area of the unfolded profile, and its derivatives."""
    m = sc.Model(b=0.3, L=3.0)
    b = m["b"]
    s = m.sweep(m.polyline([(0, -b, 0.4), (0, -b, 0), (0, b, 0), (0, b, 0.4)]), m.polyline([(0, 0, 0), (m["L"], 0, 0), (m["L"], 2, 0)]))
    assert not s.solids and len(s.faces) == 6 and s.area == pytest.approx(5 * 1.4, rel=1e-12)
    assert s.measure()["d_measure"] == pytest.approx([10.0, 1.4], rel=1e-10)


def test_spline_path():
    """Disk along a spline in space: Pappus's theorem with the length of the path; derivatives against complete rebuilds."""
    m = sc.Model(h=0.6, r=0.1)
    path = m.spline([(0, 0, 0), (1, m["h"], 0), (2, 0, 1), (4, 1, 1)], tangents=((5, 0, 0), (5, 0, 0)))
    s = m.sweep(m.disk((0, 0, 0), m["r"], normal=X), path)
    assert s.volume == pytest.approx(pi * 0.01 * path.length, rel=1e-7)       # Pappus: the centroid follows the path
    rebuild_check(s)


def test_refused():
    """Paths that cannot be swept are refused with a message that names the reason."""
    m = sc.Model(L=0.3, r=0.2, y=0.0)
    r = m["r"]
    with pytest.raises(ValueError, match="too short"):
        m.sweep(square(m, r), m.polyline([(0, 0, 0), (2, 0, 0), (2, m["L"], 0), (0, m["L"], 0)]))
    with pytest.raises(ValueError, match="too tight"):
        m.sweep(m.disk((0.1, 0, 0), r, normal=(0, 1, 0)), m.circle((0, 0, 0), 0.1))
    with pytest.raises(ValueError, match="170"):
        m.sweep(square(m, r), m.polyline([(0, 0, 0), (2, 0, 0), (0, 0.05, 0)]))
    with pytest.raises(ValueError, match="current value"):
        m.sweep(square(m, r), m.polyline([(0, 0, 0), (1, 0, 0), (2, m["y"], 0)]))
    with pytest.raises(ValueError, match="crosses itself"):
        m.sweep(square(m, r), m.polyline([(0, 0, 0), (4, 0, 0), (4, 2, 0), (2, 2, 0), (2, -2, 0)]))
    with pytest.raises(ValueError, match="perpendicular"):
        m.sweep(m.disk((-1, 0, 0), 0.1, normal=(1, 0.2, 0)), dpath(m, 1))
    with pytest.raises(ValueError, match="return to its start"):
        m.sweep(square(m, r), m.polyline([(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 1, 2)], closed=True))
