"""Edges in STEP and IGES files: what is exact is written as line, circle, ellipse or iso curve, the rest as a spline with a measured error. Interpolation with
many points against scipy. References are closed formulas and scipy, never the kernel itself."""
from math import cos, pi, sin
import re
import numpy as np
import pytest
from scipy.interpolate import BSpline, CubicSpline
import structcad as sc
from structcad.iges_out import write_iges
from structcad.io import write_step
from structcad.step_in import parse


def tilted(m, k, angle):
    """Half space z < 0, turned about x, as a large box."""
    return m.box(20 * k, 20 * k, 10 * k, origin=(-10 * k, -10 * k, -10 * k)).rotate(angle, (1, 0, 0))


wing = lambda m, k: m.loft([m.wire(m.spline([(x + c * k, .01 * k, z), (x + .6 * c * k, .07 * k, z), (x + .2 * c * k, .08 * k, z), (x, 0, z)]),
                                   m.spline([(x, 0, z), (x + .3 * c * k, -.05 * k, z), (x + c * k, -.01 * k, z)]), m.line((x + c * k, -.01 * k, z), (x + c * k, .01 * k, z)))
                            for c, x, z in ((1, 0, 0), (.9, .1 * k, k), (.6, .4 * k, 3 * k))])
CASES = {       # shape, numbers of lines, circles, ellipses and splines, numbers of fitted ones
    "hole": (lambda m, k: m.box(4 * k, 3 * k, k) - m.cylinder(.5 * k, 3 * k, origin=(2 * k, 1.5 * k, -k)), (14, 4, 0, 0), 0),
    "cylinder, oblique plane": (lambda m, k: m.cylinder(k, 4 * k, origin=(0, 0, -2 * k)) & tilted(m, k, .5), (2, 2, 2, 0), 0),
    "cone, oblique plane": (lambda m, k: m.cone(2 * k, k, 4 * k, origin=(0, 0, -2 * k)) & tilted(m, k, .5), (2, 2, 2, 0), 0),
    "sphere, oblique plane": (lambda m, k: m.sphere(k) & tilted(m, k, .5).translate(0, 0, .3 * k), (0, None, 0, 0), 0),
    "torus, plane across the axis": (lambda m, k: m.torus(3 * k, k) - m.box(9 * k, 9 * k, 9 * k, origin=(-4.5 * k, -4.5 * k, .3 * k)), (0, None, 0, 0), 0),
    "torus, plane through the axis": (lambda m, k: m.torus(3 * k, k) - m.box(9 * k, 9 * k, 9 * k, origin=(-4.5 * k, 0, -4.5 * k)), (0, None, 0, 0), 0),
    "equal cylinders": (lambda m, k: m.cylinder(k, 6 * k, origin=(0, 0, -3 * k)) & m.cylinder(k, 6 * k, origin=(-3 * k, 0, 0), axis=(1, 0, 0)), (2, 0, 8, 0), 0),
    "crossing cylinders": (lambda m, k: m.cylinder(k, 6 * k, origin=(0, 0, -3 * k)) & m.cylinder(.6 * k, 6 * k, origin=(-3 * k, 0, 0), axis=(1, 0, 0)), (None, 0, 0, None), None),
    "loft": (wing, (None, 0, 0, None), 0)}


@pytest.mark.parametrize("k", [1.0, 1e-3, 1e3])
@pytest.mark.parametrize("name", CASES)
def test_edges_are_written_as_what_they_are(tmp_path, name, k):
    make, want, fitted = CASES[name]
    s = make(sc.Model(), k)
    size = np.linalg.norm(np.subtract(*s.bbox))
    for r in (write_step(s, str(tmp_path / "a.step")), write_iges(s, str(tmp_path / "a.igs"))):
        n = r["edges"]
        assert sum(n.values()) == len(s.edges)
        for a, b in zip((n["line"], n["circle"], n["ellipse"], n["spline"]), want):
            assert a == b if b is not None else a > 0 or name == "crossing cylinders"
        assert r["error"] < 2e-9 * size and (r["fitted"] == fitted if fitted is not None else r["fitted"] > 0)
    text = (tmp_path / "a.step").read_text()
    assert ("B_SPLINE_CURVE" in text) == (n["spline"] > 0)
    for q in (sc.Model().read_step(str(tmp_path / "a.step")), sc.Model().read_iges(str(tmp_path / "a.igs"))):
        assert len(q.faces) == len(s.faces) and len(q.edges) == len(s.edges) and q.volume == pytest.approx(s.volume, rel=1e-8)


def test_fitted_edge_lies_on_both_cylinders_within_the_reported_error(tmp_path):
    m = sc.Model()
    s = m.cylinder(1, 6, origin=(0, 0, -3)) & m.cylinder(.6, 6, origin=(-3, 0, 0), axis=(1, 0, 0))
    r = write_step(s, str(tmp_path / "a.step"))
    worst = 0
    for e in s.edges:
        d = sc._core.curve_data(m._m, e.index)
        if d["fitted"]:
            x, y, z = BSpline(np.array(d["k"]), d["cp"], d["p"])(np.linspace(d["t0"], d["t1"], 3001)).T
            worst = max(worst, abs(np.hypot(x, y) - 1).max(), abs(np.hypot(y, z) - .6).max())
    assert 0 < worst < 1.5 * r["error"] and r["error"] < 1e-8


def test_plate_with_many_holes_gives_a_small_file(tmp_path):
    m = sc.Model()
    s = m.box(10, 10, .3).cut(*[m.cylinder(.3, 1, origin=(i + .5, j + .5, -.1)) for i in range(10) for j in range(10)])
    r = write_step(s, str(tmp_path / "a.step"))
    assert r == {"edges": {"line": 212, "circle": 400, "ellipse": 0, "spline": 0}, "fitted": 0, "error": 0.0, "edge": None}
    assert (tmp_path / "a.step").stat().st_size < 3e5           # 3.5 MB with a spline for every circle


# ---------------------------------------------------------------- interpolation
def curve_points(n, a=1.0, closed=False):
    t = np.arange(n) * 2 * pi / n if closed else np.linspace(0, 9, n)
    return np.stack([3 * a * np.cos(t), 2 * np.sin(t), np.cos(2 * t)] if closed else [t, a * np.sin(t), np.cos(1.3 * t)], 1)


def scipy_spline(P, ends):
    """Cubic spline through P with knots at the points, parameters by chord lengths and given derivatives at the ends."""
    u = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    return CubicSpline(u / u[-1], P, bc_type=((1, ends[0]), (1, ends[1])))


@pytest.mark.parametrize("n", [5, 60, 1000])
def test_spline_through_many_points_is_that_of_scipy(n):
    P, ends, x = curve_points(n), ((9, 9, 0), (9, -8, 1)), np.linspace(0, 1, 301)
    e, = sc.Model().spline([tuple(p) for p in P], tangents=ends).edges
    assert abs(np.array([e.point_at(t) for t in x]) - scipy_spline(P, ends)(x)).max() < 1e-11


@pytest.mark.parametrize("n", [6, 60, 1000])
def test_closed_spline_through_many_points(n):
    """Two halves, with the central differences as directions where they meet."""
    P, h, x = curve_points(n, closed=True), n // 2, np.linspace(0, 1, 301)
    dl = lambda i: np.linalg.norm(P[(i + 1) % n] - P[i % n])
    for e, (a, b) in zip(sc.Model().spline([tuple(p) for p in P], closed=True).edges, ((0, h), (h, n))):
        L = sum(dl(i) for i in range(a, b))
        f = scipy_spline(P[np.arange(a, b + 1) % n], [(P[(i + 1) % n] - P[i - 1]) * L / (dl(i) + dl(i - 1)) for i in (a, b % n)])
        assert abs(np.array([e.point_at(t) for t in x]) - f(x)).max() < 1e-11


def test_closed_loft_through_many_sections_is_periodic():
    """Equal sections at equal angles: the curve through their first points is the periodic cubic spline with equal steps."""
    n = 40
    A = np.arange(n) * 2 * pi / n
    m = sc.Model()
    s = m.loft([m.polygon([(r * cos(t), r * sin(t), z) for r, z in ((6, 0), (8, 0), (6, 1))]) for t in A], closed=True)
    B = np.r_[A, 2 * pi]
    Q = np.stack([np.cos(B), np.sin(B)], 1)
    Q[-1] = Q[0]
    unit = CubicSpline(B, Q, bc_type="periodic")            # every corner runs along a multiple of it; the triangle has area 1 and centroid at 20/3
    x, w = np.polynomial.legendre.leggauss(8)
    ring = sum((w * .5 * (b - a) * np.linalg.det(np.stack([unit(t := .5 * (a + b) + .5 * (b - a) * x), unit(t, 1)], 1))).sum() for a, b in zip(B, B[1:]))
    assert s.volume == pytest.approx(ring * 20 / 3, rel=1e-11)


@pytest.mark.parametrize("closed", [False, True])
def test_derivative_of_a_spline_with_moving_knots(closed):
    """Area under a spline through 200 points that move with a: exact derivative against central differences."""
    n, h = 200, 1e-4

    def area(a):
        m = sc.Model(a=a)
        q = [(float(x) * m["a"], y, 0) if closed else (x, 3 + float(y) * m["a"], 0) for x, y, _ in curve_points(n, closed=closed)]
        w = m.spline(q, closed=closed)
        return m.face(w if closed else m.wire(w, m.polyline([q[-1], (9, 0, 0), (0, 0, 0), q[0]]))).measure()
    d = area(1.1)["d_measure"][0]
    A = [area(1.1 + i * h)["measure"] for i in (-2, -1, 1, 2)]
    assert abs(d) > .1 and d == pytest.approx((A[0] - 8 * A[1] + 8 * A[2] - A[3]) / (12 * h), rel=1e-8)


# ---------------------------------------------------------------- reading
@pytest.mark.parametrize("t", [1e-2, 1e-4])
def test_thin_wall_without_flat_faces_points_outwards(tmp_path, t):
    m = sc.Model()
    s = m.loft([m.circle(1), m.circle(.7, (0, 0, 1)), m.circle(1, (0, 0, 3))], solid=False).thicken(t)
    s = s & m.sphere(2.5, (.1, 0, 1.4))                       # the rims are cut by a ball
    assert "plane" not in {f.type for f in s.faces}
    q = sc.Model().read_step(s.export(str(tmp_path / "a.step")))
    assert len(q.solids) == 1 and q.volume == pytest.approx(s.volume, rel=1e-6) and q.volume > 0


def test_step_text_is_read_as_the_standard_says():
    text = ("ISO-10303-21;HEADER;ENDSEC;DATA;#1=A('it''s; /* no comment */ #9',$,*,.T.,(1.,-2.5E-3,#2));/* a\ncomment; */ #2 = (B(3)C('x')D());\n#3=E();ENDSEC;END-ISO-10303-21;")
    q = parse(text)
    assert list(q) == [1, 2, 3] and "it's; /* no comment */ #9" in repr(q[1]) and "-0.0025" in repr(q[1])
    assert [n for n in ("B", "C", "D") if n in repr(q[2])] == ["B", "C", "D"]


@pytest.mark.parametrize("bad, why", [("#1=A(1.,;", "cannot read"), ("1=A(1.);", "entity was expected"), ("#1=A(1.) #2=B();", "not closed")])
def test_step_text_with_errors_is_refused_with_the_place(bad, why):
    with pytest.raises(ValueError, match=why):
        parse(f"ISO-10303-21;DATA;{bad}ENDSEC;")


def test_layers_and_equal_names_of_many_parts(tmp_path):
    m = sc.Model()
    s = m.box(1, 1, 1)
    for i, k in enumerate(("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")):
        s.faces_with(k)[0].tag(f"layer=L{i % 3}")
    A = sc.Assembly()
    for i, name in enumerate(["part", "part (2)", "part", "part"]):
        A.add(sc.Model().box(1, 1, 1 + i), name, at=(3 * i, 0, 0))
    A.add(s, "layers", at=(0, 5, 0))
    path = A.export(str(tmp_path / "a.step"))
    text = open(path).read()
    ids = re.findall(r"=PRODUCT\('([^']*)'", text)
    assert len(ids) == len(set(ids)) >= 5
    q = sc.Model().read_step(path)
    assert sorted(len(q.faces_with(f"layer=L{i}")) for i in range(3)) == [2, 2, 2]
    assert sorted(round(b.volume, 9) for b in q.solids) == [1, 1, 2, 3, 4]


def test_torus_without_a_hole_is_read(tmp_path):
    """A fillet of radius 3 on a rounded corner of radius 6 is a torus with two equal radii."""
    m = sc.Model()
    s = m.box(40, 30, 10).fillet(6, lambda e: abs(e.point_at(0)[2] - e.point_at(1)[2]) > 1).fillet(3, lambda e: min(e.point_at(0)[2], e.point_at(1)[2]) > 9.99)
    s.export(str(tmp_path / "a.step"))
    q = sc.Model().read_step(str(tmp_path / "a.step"))
    assert abs(q.volume / s.volume - 1) < 1e-12 and abs(q.area / s.area - 1) < 1e-12
