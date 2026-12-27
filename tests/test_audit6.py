"""Faults found by the review audit6: each test failed before its repair."""
import itertools
import math
import sys
import warnings
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import structcad as sc


def _shared(r):
    """Length of the edges that two solids have in common."""
    s = [{e.index: e.length for e in q.edges} for q in r.solids]
    return sum(a[i] for a, b in itertools.combinations(s, 2) for i in a.keys() & b.keys())


@pytest.mark.parametrize("gap", [2e-10, 2e-8, 2e-6])
def test_contact_with_a_gap_within_the_tolerance_is_joined(gap):
    """The line of contact lay off the plate by more than rounding: only its two ends became common, and the warning said that the shapes were joined."""
    m = sc.Model()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        r = m.fragment(m.box(20, 20, 2, origin=(-10, 0, -2)), m.cylinder(3, 20, origin=(0, 0, 3 + gap), axis=(0, 1, 0)))
    assert _shared(r) == pytest.approx(20, rel=1e-9) and not r.check()
    assert any("joined there" in str(q.message) for q in w) == (gap > 1e-9)
    assert len(m.rect(20, 20, origin=(-10, 0, 0)).fragment(m.line((0, -3, gap), (0, 23, gap))).faces) == 2


def test_collect_keeps_the_welds():
    m = sc.Model(a=1.0)
    s = (m.box(20, 20, 2) | m.box(2, 20, 10, origin=(9, 0, 2))).fillet_weld(leg=m["a"])
    c = m.collect(m.box(1, 1, 1, origin=(50, 0, 0)), s, m.box(1, 1, 1, origin=(60, 0, 0)))
    assert [float(w["length"]) for w in c.info["welds"]] == [40.0]
    assert float(c.rebuild(a=2.0).info["welds"][0]["throat"]) == pytest.approx(math.sqrt(2))
    assert not m.collect(m.box(1, 1, 1)).info


@pytest.mark.parametrize("deep", [1e-6, 1e-7, 1e-8])
@pytest.mark.parametrize("many", [False, True])
def test_union_as_thin_as_the_tolerance_tells_its_error(deep, many):
    m = sc.Model()
    a, b = m.box(20, 20, 2, origin=(-10, -10, -2)), m.box(10, 10, 2, origin=(-5, -5, -deep))
    with pytest.warns(UserWarning, match="fuse: the shapes overlap by about the tolerance only") as w:
        r = m.fuse(a, b, b) if many else a + b
    bound = float(str(w[0].message).split()[-1])
    assert abs(r.volume - (1000 - 100 * deep)) <= bound < 1000 * deep
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        a + m.box(10, 10, 2, origin=(-5, -5, 0))
        a + m.box(10, 10, 2, origin=(-5, -5, -1e-3))


@pytest.mark.parametrize("d, module, z", [(40, .6, 64), (110, 1.75, 60), (78, 1.25, 60)])
def test_splines_of_the_series_with_a_large_shift(d, module, z):
    """Normal sizes of DIN 5480, refused with the advice to take a number of teeth that is not in the series."""
    m = sc.Model()
    shaft, hub = m.involute_spline(f"W{d}x{module}x{z}"), m.involute_spline(f"N{d}x{module}x{z}")
    r = [math.hypot(*e.midpoint[:2]) for e in shaft.edges]
    assert 2 * max(r) == pytest.approx(d - .2 * module) and 2 * min(r) == pytest.approx(d - 2.2 * module)
    assert not hub.check() and (shaft - hub).area < 1e-9 and shaft.area < hub.area
    # thickness of the teeth on a circle between root and tip, written from the definition; the pitch circle is below the root here
    x, R, base = (d / module - z - 1.1) / 2, d / 2 - .6 * module, module * z / 2 * math.cos(math.pi / 6)
    inv = lambda a: math.tan(a) - a
    half = (math.pi / 2 + 2 * x * math.tan(math.pi / 6)) / z + inv(math.pi / 6) - inv(math.acos(base / R))
    p = [q for q in shaft.common(m.face(m.circle(R))).edges if abs(math.hypot(*q.midpoint[:2]) - R) < 1e-9 and q.type != "line"]
    assert sum(q.length for q in p) == pytest.approx(2 * R * half * z, rel=1e-7)
    with pytest.raises(ValueError, match=f"has {z} or {z + 1} teeth"):
        m.involute_spline(f"W{d}x{module}x{z - 1}")


def test_contacts_are_made_again_after_step(tmp_path):
    m = sc.Model()
    parts = [m.box(20, 20, 2, origin=(-10, 0, -2)), m.cylinder(3, 20, origin=(0, 0, 3), axis=(0, 1, 0)), m.box(20, 20, 2, origin=(-10, 0, 6))]
    parts = [p.rotate(.7, (1, 2, 3)) for p in parts]
    m.fragment(parts).export(str(tmp_path / "a.step"))
    n = sc.Model()
    r = n.read_step(str(tmp_path / "a.step"))
    assert _shared(r) == 0 and _shared(n.fragment(r.solids)) == pytest.approx(40)


# ---- curvature of edges
def _by_points(e, f, h=2e-3):
    """Curvature vector from five points of the edge, by differences of fourth order."""
    x = [np.array(e.point_at(f + k * h)) for k in (-2, -1, 0, 1, 2)]
    a, b = (x[0] - 8 * x[1] + 8 * x[3] - x[4]) / 12, (-x[0] + 16 * x[1] - 30 * x[2] + 16 * x[3] - x[4]) / 12
    return (b - a * (a @ b) / (a @ a)) / (a @ a)


@pytest.mark.parametrize("u", [1e-3, 1, 1e3])
def test_curvature_of_edges(u):
    m = sc.Model()
    pipe = m.cylinder(5 * u, 30 * u, origin=(0, 0, -15 * u)).rotate(.4, (1, 2, 3))
    shapes = [m.spline([(0, 0, 0), (1 * u, 2 * u, 0), (3 * u, 1 * u, 1 * u), (4 * u, -2 * u, 2 * u)]), m.circle(3 * u), pipe & m.sphere(8 * u, center=(3 * u, 0, 0)), pipe - m.cylinder(3 * u, 20 * u, axis=(1, .2, .3)),
              m.torus(8 * u, 3 * u) & m.box(20 * u, 20 * u, 20 * u, origin=(1 * u, 2 * u, .5 * u)), m.cone(4 * u, 1 * u, 6 * u) & m.box(9 * u, 9 * u, 9 * u, origin=(-u, -u, 1 * u)).rotate(.3, (1, 1, 0))]
    n = 0
    for e in (e for s in shapes for e in s.edges):
        for f in (.23, .5, .81):
            k, d = np.array(e.curvature_at(f)), _by_points(e, f)
            assert np.linalg.norm(k - d) < 2e-5 * max(np.linalg.norm(k), .1 / u), (e.type, f)
            assert abs(k @ e.tangent_at(f)) < 1e-9 / u
            n += e.type == "intersection"
        assert e.curvature == pytest.approx(np.linalg.norm(e.curvature_at(.5)))
    assert n > 20


def test_curvature_with_derivatives():
    from scipy.optimize import minimize_scalar
    ring = [(3, 3, 0), (0, 4, 1), (-3, 2, 0), (-4, -1, 0), (0, -3, 1)]
    make = {"spline": lambda m: m.spline([(0, 0, 0), (1, 2 * m["h"], 0), (m["r"], 1, 1), (5, -2, 2)], tangents=((1, 0, 0), (0, 0, 1))), "closed": lambda m: m.spline([(m["r"], 0, m["h"]), *ring], closed=True),
            "circle": lambda m: m.circle(m["r"]), "hole": lambda m: m.box(20, 20, 2, origin=(-10, -10, 0)) - m.cylinder(m["r"], 9, origin=(0, 0, -3))}
    for name, f in make.items():
        m = sc.Model(r=4.0, h=1.0)
        e = [e for e in f(m).edges if e.type != "line"][0]
        k = e.curvature_expr_at(.4)
        d = lambda x: np.array(m.line((0, 0, 0), (x, 0, 0)).measure()["d_measure"])
        assert float(k) == pytest.approx(math.hypot(*e.curvature_at(.4)), rel=1e-9)
        if name in ("circle", "hole"):
            assert d(k) == pytest.approx([-1 / 16, 0], abs=1e-9)
            continue
        x, dx = np.array(e.point_at(.4)), np.array([d(10 + q) for q in e.expr_at(.4)])                     # the place moves as expr_at() says, and is searched on the changed curve
        for i in (0, 1):
            v = []
            for s in (1e-4, -1e-4):
                q, y = f(sc.Model(r=4 + s * (i == 0), h=1 + s * (i == 1))).edges[0], x + s * dx[:, i]
                t = minimize_scalar(lambda t: np.sum((np.array(q.point_at(t)) - y) ** 2), bounds=(.35, .45), method="bounded", options=dict(xatol=1e-13)).x
                v.append(math.hypot(*q.curvature_at(t)))
            assert d(k)[i] == pytest.approx((v[0] - v[1]) / 2e-4, rel=1e-5, abs=1e-6)
    # a circle at the present values only
    m = sc.Model(a=3.0)
    s = m.face(m.ellipse(m["a"], 3)).extrude((0, 0, 10))
    s = [s.edges[0], next(e for e in (s - m.box(20, 20, 20, origin=(-10, -10, 5))).edges if e.type != "line" and abs(e.midpoint[2] - 5) < 1e-9)]
    for e in s:
        assert e.curvature == pytest.approx(1 / 3)
        with pytest.raises(ValueError, match="no derivative"):
            e.curvature_expr_at(.3)


# ---- a contact stays common when one of the parts changes
def _common_nodes(r, size=3.0):
    q = r.mesh(size)
    c = [np.unique(np.concatenate([np.ravel(x) for x in v])) for v in q._v]
    return [len(np.intersect1d(a, b)) for a, b in itertools.combinations(c, 2)]


def _rod_on_plate(m, turned):
    s = m.fragment(m.box(20, 20, 2, origin=(-10, 0, -2)), m.cylinder(3, 20, origin=(0, 0, 3), axis=(0, 1, 0)))
    return s.rotate(.7, (1, 2, 3)) if turned else s


@pytest.mark.parametrize("turned", [False, True])
def test_contact_is_kept_by_cuts_and_chamfers(turned):
    """The line of contact was taken for a seam inside of one face when the part on its other side was cut, and a chamfer made it shorter on one part only."""
    turn = lambda s: s.rotate(.7, (1, 2, 3)) if turned else s
    for z, high in ((-3, 3), (0, 8)):                                                         # the end of the plate, and that of the rod
        m = sc.Model()
        r = _rod_on_plate(m, turned) - turn(m.box(40, 2, high, origin=(-20, 0, z)))
        assert _shared(r) == pytest.approx(18) and _common_nodes(r)[0] >= 7 and not r.check()
    m = sc.Model(d=.5)
    r = _rod_on_plate(m, turned).chamfer(m["d"], lambda e: e.type != "line")
    assert _shared(r) == pytest.approx(19) and _common_nodes(r)[0] >= 7 and not r.check()
    assert _shared(r.rebuild(d=1.0)) == pytest.approx(18)
    assert r.volume == pytest.approx(800 + math.pi * (9 * 19 + 2 * (9 * .5 - 3 * .25 + .5**3 / 3)), rel=1e-10)
    s = turn(m.fragment(m.box(5, 5, 5), m.box(5, 5, 5, origin=(5, 0, 5))))                 # blocks with one common edge
    edge = next(e for e in s.edges if len(e.faces) == 4)
    ends = [v.index for v in edge.vertices]
    q = s.chamfer(.5, [e for e in s.solids[0].edges if e != edge and any(v.index == ends[0] for v in e.vertices)][:1])
    assert _shared(q) in (pytest.approx(4.5), pytest.approx(5)) and not q.check()


def test_contact_is_kept_by_unify_and_made_by_cells():
    m = sc.Model()
    s = _rod_on_plate(m, False)
    for z, high in ((-3, 3), (0, 8)):
        assert _shared(s.cut(m.box(40, 2, high, origin=(-20, 0, z)), seams=True).unify()) == pytest.approx(18)
    for rules in (None, {"plate": (0, ()), "rod": (1, ())}):                               # said to divide as fragment() does, but only the ends of the line were common
        r = m.cells(list(s.solids), rules)
        assert r.info["inside"] == [(0,), (1,)] and _shared(r) == pytest.approx(20)
        r = m.cells([m.box(20, 20, 2, origin=(-10, 0, -2)), m.cylinder(3, 20, origin=(0, 0, 3), axis=(0, 1, 0)), m.box(20, 9, 9, origin=(-10, 0, -4))], rules and {"plate": (0, ()), "rod": (1, ()), "rest": (2, (0, 1))})
        assert _shared(r) > 40 and _common_nodes(r)[0] >= 1


@pytest.mark.parametrize("order", list(itertools.permutations(range(3))))
def test_butt_weld_takes_the_nearest_end(order):
    """Behind a plate shorter than twice its thickness lies the end of the next one: the order of the parts decided which of the two was welded, and one of them was refused."""
    m = sc.Model()
    p = [m.box(30, 20, 6, origin=(-30, 0, 0)), m.box(5, 20, 6), m.box(30, 20, 6, origin=(5, 0, 0))]
    s = m.collect([p[i] for i in order])
    r = s.butt_weld([e for e in s.edges if np.linalg.norm(np.subtract(e.midpoint, (0, 10, 6))) < 1e-9][:1], "V", angle=math.pi / 3)
    assert r.volume == pytest.approx(7800, rel=1e-12) and min(q.volume for q in r.solids) == pytest.approx(5 * 120 - 36 * 20 * math.tan(math.pi / 6) / 2, rel=1e-9)


def test_half_circle_on_one_element_side():
    """A rim smaller than min_size was one side, a chord across the hole that it leaves: nodes of the face lay beyond the rim, up to a tenth of the element size."""
    m = sc.Model()
    r, h, d = 0.3912405259108933, 0.40261674184795737, 0.2843396708953489
    s = (m.box(2, 2, 1, origin=(-1, -1, 0)) + m.cone(r, r / 2, h, origin=(0, 0, 1))).offset(-d, joints="round")
    rims = [e for e in s.edges if e.type == "circle" and abs(e.midpoint[2] - (1 + h - d)) < 1e-6]
    assert len(rims) == 2 and all(e.length < 0.06 for e in rims)
    for order in (1, 2):
        M = s.sheet().mesh(0.4, element="tri", min_size=0.1, order=order)
        assert np.abs(s.distances(M.nodes).value).max() < 1e-9 and M.n_inverted == 0
        assert all(len(M.nodes_of(e)) >= 3 for e in M.shape.edges if e.type == "circle" and e.length < 0.06)


def test_triangles_larger_than_the_radius_are_told():
    """A hole of the radius 0.008 with elements of 0.1: triangles span the half circle of a wall and stand square to it. It was silent."""
    m = sc.Model()
    s = (m.box(1, 1, 1) - m.cylinder(0.008, 3, origin=(0.5, 0.5, -1))).sheet()
    with pytest.warns(UserWarning, match="folded over"):
        s.mesh(0.4, element="tri", min_size=0.1)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert s.mesh(0.4, element="tri", min_size=0.004).n_inverted == 0


def test_draft_keeps_a_line_of_contact():
    m = sc.Model(a=0.05)
    s = m.box(20, 20, 3, origin=(-10, 0, -3)).fragment(m.cylinder(2, 10, origin=(0, 5, 2), axis=(0, 1, 0)))
    q = s.draft(m["a"], [f for f in s.faces if f.type == "plane" and abs(f.centroid[0] - 10) < 1e-9], ((0, 0, -3), (0, 0, 1)))
    assert [round(e.length, 9) for e in q.edges if len(e.faces) > 2] == [10]
    assert q.volume - s.volume == pytest.approx(-90 * math.tan(0.05), abs=1e-9)
    M = q.sheet().mesh(1.0, element="quad")
    on = M.nodes[(np.abs(M.nodes[:, 0]) < 1e-9) & (np.abs(M.nodes[:, 2]) < 1e-9)]
    assert len(np.unique(on.round(8), axis=0)) == len(on) >= 11
