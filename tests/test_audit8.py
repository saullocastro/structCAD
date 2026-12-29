"""Wrong results without a word: last review before the freeze (audit8)."""
import warnings
import numpy as np
import pytest
import structcad as sc
from math import cos, pi, sin
from test_curves import check


def oval(m, z, n=9, turn=.3):
    """Closed spline whose points move unevenly with a and b, and with no symmetry: the parameters of its points and the places of its joints move too."""
    return m.spline([(m["a"] * cos(2 * pi * i / n + turn), m["b"] * sin(2 * pi * i / n + turn), z) for i in range(n)], closed=True)


@pytest.mark.parametrize("case", ["rectangle", "ruled", "triangle", "circles", "open", "part"])
def test_derivative_of_a_loft_that_divides_a_spline(case):
    """The place where a spline was divided kept the knots of today in its derivative: up to 1 % wrong, for splines with points that move unevenly."""
    m = sc.Model(a=1.3, b=.8)
    row = lambda: m.spline([(-1.2, 0, 2), (-.4, m["a"], 2), (.5, m["b"], 2), (.9, .2, 2), (1.4, .1, 2)])
    s = {"rectangle": lambda: m.loft([m.rect(1, .7, center=(0, 0, 0)).outline(), oval(m, 2)]),
         "ruled": lambda: m.loft([m.rect(1, .7, center=(0, 0, 0)).outline(), oval(m, 2)], ruled=True),
         "triangle": lambda: m.loft([m.polyline([(1, 0, 0), (-.5, .8, 0), (-.5, -.8, 0)], closed=True), oval(m, 2)]),
         "circles": lambda: m.loft([m.circle(1), oval(m, 2), m.circle(1, (0, 0, 4))]),
         "open": lambda: m.loft([m.polyline([(-1, 0, 0), (0, .4, 0), (1.5, 0, 0)]), row()], solid=False),
         "part": lambda: m.loft([m.polyline([(-1, 0, 0), (0, .4, 0), (.8, .1, 0), (1.5, 0, 0)]), row().trim(.17, .23)], solid=False)}[case]()
    check(s, 1e-7)


@pytest.mark.parametrize("n", [7, 8])
def test_fill_with_curvature_and_eight_corners(n):
    """8 corners are promised for continuity 2 and always ended in "fill: singular system": 24 conditions for 23 freedoms."""
    m = sc.Model(r=.5)
    a = [2 * pi * (i + .1 * sin(3. * i)) / n for i in range(n)]
    s = (m.sphere(1.1).sheet() - m.polygon([(m["r"] * cos(x), m["r"] * sin(x), 0) for x in a]).extrude(3)).fill_hole(continuity=2)
    assert s.info["position"] < 1e-9 and s.info["angle"] < 1e-7 and s.info["curvature"] < 1e-6 and not s.check()
    assert s.volume == pytest.approx(4 * pi / 3 * 1.1**3, rel=3e-4)
    check(s, 1e-7)


def test_step_keeps_the_poles_of_a_sphere_away_from_its_edges(tmp_path):
    """OCCT fits curves to the edges of a sphere that are neither parallels nor meridians; with an edge 0.05 radii beside a pole it read a volume that was wrong by 7e-5."""
    import re
    m = sc.Model()
    for s in (m.sphere(2) & m.box(3, 3, 3, origin=(.2, -.4, .1)), m.sphere(2) & m.box(3, 3, 3, origin=(-.1, .2, .4))):
        s.export(str(tmp_path / "s.step"))
        T = open(tmp_path / "s.step").read()
        row = lambda k: re.search(rf"^{k}=\w+\('[^']*',(.*)\);", T, re.M).group(1)
        z = np.array([float(x) for x in row(row(re.search(r"SPHERICAL_SURFACE\('[^']*',(#\d+)", T).group(1)).split(",")[1]).strip("()").split(",")])
        ball, = [f for f in s.faces if f.type == "sphere"]
        for e in ball.edges:
            P = np.array([e.point_at(t) for t in np.linspace(0, 1, 33)]) / 2
            assert np.ptp(P @ z) < 1e-9 or np.linalg.norm(np.cross(P, z), axis=1).min() > .3


def test_counterbore_into_an_open_slot_is_no_fault():
    """A counterbore that opens into a slot was said to break out of the side of the part when the slot itself runs out of it."""
    m = sc.Model()
    b = m.box(100, 60, 10) - m.box(100, 12, 20, origin=(50, 24, 5))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        b.hole(3, (48, 30, 10), counterbore=(5.4, 4))
    with pytest.warns(UserWarning, match="breaks out of the side"):
        b.hole(3, (5, 30, 10), counterbore=(5.4, 4))


def test_closed_grids_are_refused_when_they_are_given():
    """A grid that closes or ends in one point gave a sheet, and every later call ended in "cdt: duplicate point in its chart" or wrote an edge without length."""
    m = sc.Model(r=2.)
    a = np.linspace(0, 2 * pi, 25)
    tube = [[(m["r"] * cos(x), m["r"] * sin(x), z) for z in np.linspace(0, 1.5, 5)] for x in a]
    ball = [[(m["r"] * cos(x) * cos(b), m["r"] * sin(x) * cos(b), m["r"] * sin(b)) for b in np.linspace(0, pi / 2, 9)] for x in a[:7]]
    leaf = [[(0, 0, 0), (1, 0, 1), (2, 0, 0)], [(0, 1, 0), (1, 1, 1), (2, 1, 0)], [(0, 2, 0), (1, 1, 3), (0, 0, 0)]]
    for make in (m.surface_through, lambda p: m.approximate_surface(p, tol=1e-3), lambda p: m.nurbs_face(p, 2)):
        for grid, words in ((tube, "first and the last row"), ([list(r) for r in zip(*tube)], "first and the last column"), (ball, "single point"), (leaf, "same place")):
            with pytest.raises(ValueError, match=words):
                make(grid)
    s = m.surface_through(tube[:13]).fuse(m.surface_through(tube[12:]))      # as the message says
    assert s.area == pytest.approx(6 * pi, rel=1e-4) and not s.check() and len(s.outline().edges) == 4


def test_sign_of_a_distance_in_solids_that_touch():
    """A place in the upper of two plates, nearer to their common side than to any other, was "outside": the sign came from the normal of the lower plate."""
    m = sc.Model(t=.05)
    t = m["t"]
    lap = m.collect([m.box(3, 2, t), m.box(3, 2, t * 1.5, origin=(2, 0, t))])
    X = np.array([(x, 1, z) for x in (.5, 2.5, 4) for z in (-.01, .01, .04, .06, .08, .11, .14)])
    q = lap.distances(X, gradient=True)
    assert [v < 0 for v in q.value] == [lap.contains(tuple(x)) > 0 for x in X]
    assert np.abs(q.value) == pytest.approx(np.abs(lap.distances(X, signed=False).value))
    d = (lap.rebuild(t=.05 + 1e-6).distances(X).value - lap.rebuild(t=.05 - 1e-6).distances(X).value) / 2e-6
    assert np.allclose(np.asarray(q.gradient)[:, 0], d, atol=1e-6)


@pytest.mark.parametrize("element,order", [("tri", 1), ("quad", 1), ("tri", 2), ("quad", 2)])
def test_corner_thicknesses_in_a_nastran_file(tmp_path, element, order):
    """CTRIA3 had its thicknesses one field too far to the right: T1 blank, T2 = that of the first corner. Fields: T1 is number 11 of the cards CTRIA3, CTRIA6, CQUAD4 and CQUAD8, counted from the name as 0."""
    from structcad.shellmodel import shell_model
    m = sc.Model(t=.05)
    wedge = m.polygon([(0, 0, 0), (4, 0, 0), (4, 0, 3 * m["t"]), (0, 0, m["t"])]).extrude((0, 2, 0))
    M = shell_model(wedge).mesh(1., element=element, order=order)
    L = open(M.export(tmp_path / "a.bdf")).read().split("\n")
    kind, = M.cells
    n = 3 if element == "tri" else 4
    rows = [L[i].ljust(72) + L[i + 1][8:].ljust(64) for i in range(len(L)) if L[i].startswith(("CTRIA", "CQUAD"))]
    f = [[r[8 * j:8 * j + 8].strip() for j in range(17)] for r in rows]
    T = np.array([[float(v) for v in r[11:11 + n]] for r in f])
    assert np.allclose(T, M.thickness[kind][:, :n], rtol=1e-5) and np.ptp(T, axis=1).max() > .01
    used = {"tri3": 14, "quad4": 15, "tri6": 14, "quad8": 17}[kind]
    assert all(r[used:] == [""] * (17 - used) for r in f)


def test_sweep_refuses_a_section_that_lies_along_the_path():
    # a straight path refused it; a curved one gave a "solid" of volume 0 with walls lying on each other
    m = sc.Model()
    paths = (m.spline([(0, 0, 0), (2, .3, 0), (4, -.3, 0), (6, 0, 0)]), m.arc(3, 0, 1, center=(-3, 0, 0), normal=(0, 0, 1)), m.line((0, 0, 0), (5, 0, 0)))
    for path in paths[:2]:
        for section in (m.disk(.1), m.circle(.1)):
            with pytest.raises(ValueError, match="lies along the path"): m.sweep(section, path)
    with pytest.raises(ValueError): m.sweep(m.disk(.1), paths[2])
    bar = m.sweep(m.disk(.1, normal=(0, 1, 0)), paths[1])      # turned across: Pappus
    assert bar.volume == pytest.approx(pi * .01 * 3, rel=1e-9) and not bar.check()


@pytest.mark.parametrize("name", ["hole", "cylinder", "cone", "tip", "cut ball"])
def test_triangles_of_one_band_and_flat_ends_with_a_tolerance(name):
    # with a tolerance the hole was a sphere through its two rims, a cylinder became a whole ball, and a ball lost its flat end: volumes wrong by 1 to 70 % without a word
    m = sc.Model()
    s = {"hole": lambda: m.box(10, 8, 3) - m.cylinder(2, 3, origin=(5, 4, 0)), "cylinder": lambda: m.cylinder(2, 3), "cone": lambda: m.cone(2, 1.4, .8), "tip": lambda: m.cone(3, 0, .9),
         "cut ball": lambda: m.sphere(3) - m.box(8, 8, 8, origin=(-4, -4, 1.8))}[name]()
    F = sc.tess.tessellate(s, 1e9, .15)
    T, L = np.concatenate([v[t] for _, t, v, _ in F.faces]), np.linalg.norm(np.ptp(F.nodes, axis=0))
    kinds = sorted({f.type for f in s.faces})
    for noise in (0, 1e-4):
        X = F.nodes + np.random.default_rng(1).normal(size=F.nodes.shape) * noise * L
        with warnings.catch_warnings(record=True) as said:
            warnings.simplefilter("always")
            q = sc.Model().from_triangles(X, T, tol=max(1e-4, 4.5 * noise) * L)
        if name == "tip" and noise:                         # one ring and a point: noise leaves the tilt to the directions of the facets, which is said
            assert said and q.volume == pytest.approx(s.volume, rel=.02)
            continue
        assert sorted({f.type for f in q.faces}) == kinds, noise
        assert q.volume == pytest.approx(s.volume, rel=max(1e-6, 60 * noise))


def test_sizes_grow_from_a_vertex_along_a_straight_edge():
    # ten samples along the edge missed the growth: 14 equal elements of 0.088, then one of 0.507; three to six times too many nodes
    m = sc.Model()
    s = m.rect(20, 4)
    e = next(q for q in s.edges if q.midpoint[1] == 0)
    v = next(q for q in e.vertices if q.point[0] == 0)
    M = s.mesh(2., sizes={v: .05})
    d = np.diff(np.sort(M.nodes[M.nodes_of(e)][:, 0]))
    assert d[0] < .07 and (d[1:] / d[:-1]).max() < 1.8 and len(d) == 18          # the integral of ds / h is 17.7


@pytest.mark.parametrize("points", [[(0, 0, 0), (3, 1, 0), (6, 0, 1), (9, 2, 0)], [(0, 0, 0), (5, .1, 0), (6, 2, 0), (6, 8, 1)]])
def test_thin_pipe_along_a_spline_is_not_refused(points):
    # two neighbouring pieces of the path were taken for places far apart: "comes back to 0 from itself"; 145 of 217 random pipes were refused
    m = sc.Model()
    path = m.spline(points)
    e = path.edges[0]
    s = m.sweep(m.disk(.05, points[0], normal=tuple(map(float, e.tangent_at(0)))), path)
    assert s.volume == pytest.approx(pi * .05**2 * e.length, rel=1e-9) and not s.check()


@pytest.mark.parametrize("radius, crosses", [(.07, False), (.08, True), (.1, True)])
def test_end_of_a_path_beside_another_piece(radius, crosses):
    # the start lies 0.15 beside the path: between one and two radii the pipe ran through itself without a word
    m = sc.Model()
    path = m.spline([(0, 0, 0), (2, 2, 0), (4, 0, 0), (2, -2, 0), (0, 0, .15), (-2, 2, .15)])
    disk = m.disk(radius, normal=tuple(map(float, path.edges[0].tangent_at(0))))
    if crosses:
        with pytest.raises(ValueError, match="crosses itself"): m.sweep(disk, path)
    else:
        assert not m.sweep(disk, path).check()


def test_ends_of_a_path_may_face_each_other():
    # an open ring with a gap of 0.02 between its ends was refused for a radius of 0.3
    m = sc.Model()
    ring = m.arc(2, 0, 2 * pi - .01)
    s = m.sweep(m.disk(.3, (2, 0, 0), normal=(0, 1, 0)), ring)
    assert s.volume == pytest.approx(pi * .09 * 2 * (2 * pi - .01), rel=1e-9) and not s.check()


# ---------------------------------------------------------------- arguments that no test used, against formulas
def unit(v):
    return np.array(v, float) / np.linalg.norm(v)


def test_curves_in_a_frame():
    m, C, A = sc.Model(), np.array((3., -2, 1)), unit((1, 2, .5))
    N = unit(np.cross(A, (1, 0, 0)))
    y = np.cross(N, A)
    e = m.hyperbola(2, 1.5, -.8, 1.1, center=tuple(C), axis=tuple(3 * A), normal=tuple(2 * N)).edges[0]
    P = np.array([e.point_at(t) for t in np.linspace(0, 1, 9)]) - C
    assert np.allclose((P @ A / 2)**2 - (P @ y / 1.5)**2, 1) and np.allclose(P @ N, 0) and np.allclose((P @ y)[[0, -1]], [-.8, 1.1])
    for left in (False, True):
        w = m.helix(1.5, .7, 2.3, origin=tuple(C), axis=tuple(2 * A), xdir=tuple(N), left=left)
        X = np.array([g.point_at(t) for g in w.edges for t in np.linspace(0, 1, 7)]) - C
        t = X @ A / .7 * 2 * pi * (-1 if left else 1)
        assert np.allclose(X, 1.5 * (np.outer(np.cos(t), N) + np.outer(np.sin(t), np.cross(A, N))) + np.outer(X @ A, A), atol=1e-7)


@pytest.mark.parametrize("degree", [1, 2, 4, (2, 4), (3, 1)])
def test_degree_of_surfaces_through_points(degree):
    G = [[(a, b, sin(a) * cos(b)) for b in np.linspace(0, 1.5, 9)] for a in np.linspace(0, 2, 12)**1.2]
    s = sc.Model().surface_through(G, degree=degree)
    assert np.abs(s.distances([q for r in G for q in r], signed=False).value).max() < 1e-9
    assert tuple(s.faces[0].spline().degrees) == (degree if isinstance(degree, tuple) else (degree, degree))


def test_scene_of_a_shape_with_options():
    m = sc.Model(r=2., h=3.)
    s = m.box(10, 8, m["h"]).tag("block") - m.cylinder(m["r"], m["h"], origin=(5, 4, 0))
    d = s.show(colors={"block": "#c08030"}, color="#010203", view="-y", motion=True, ranges={"r": (.5, 3.5)}, units="mm", name="T").data
    assert (d["view"], d["name"], d["units"]) == ("-y", "T", "mm") and d["params"][0] == dict(name="r", value=2., min=.5, max=3.5)
    F, k = d["layers"][0], d["radius"]
    X, n = F["x"] * k + np.array(d["bodies"][0]["mid"]), F["n"]
    assert {tuple(c) for c in F["color"]} == {(1, 2, 3), (192, 128, 48)}
    wall = (abs(np.hypot(X[:, 0] - 5, X[:, 1] - 4) - 2) < 1e-4) & (abs(n[:, 2]) < .1)
    dr, dh = (np.einsum("ij,ij->i", F["d"][p] * k, n) for p in "rh")
    assert np.allclose(dr, np.where(wall, -1, 0), atol=1e-5) and np.allclose(dh, n[:, 2] > .9, atol=1e-5)


def test_field_at_points_faces_and_edges():
    m = sc.Model()
    s = m.box(6, 5, 4) - m.cylinder(2, 4, origin=(3, 0, 0))
    M, a = s.mesh(1.2, order=2), np.array([1., 2, 3])
    f, rng = M.field(M.nodes @ a - 4), np.random.default_rng(0)
    X = np.r_[rng.uniform((.2, 3, .2), (5.8, 4.8, 3.8), (20, 3)), [[9, 9, 9.]]]
    i, j, v = f.matrix(X, outside="nan")
    assert 20 not in i and np.allclose(np.bincount(i, v * f.values[j]), X[:20] @ a - 4) and np.isnan(f(X, outside="nan")[20])
    J, U = rng.normal(size=20), rng.normal(size=len(M.nodes))
    assert f.vjp(X[:20], J) @ U == pytest.approx(J @ M.field(U)(X[:20]), rel=1e-12)
    assert np.isnan(f([(6.05, 2, 2)], outside="nan", near=0.)[0]) and f([(6.05, 2, 2)])[0] == pytest.approx(12.05)       # near: the element is continued
    c = next(q for q in s.faces if q.type == "cylinder")
    u0, u1, v0, v1 = f.chart(c)
    uv = np.c_[u0 + (u1 - u0) * rng.uniform(.1, .9, 9), v0 + (v1 - v0) * rng.uniform(.1, .9, 9)]
    P = M.field(M.nodes).on_face(c, uv)
    n = np.c_[(P[:, :2] - [3, 0]) / 2, 0 * uv[:, 0]]
    assert np.allclose(f.on_face(c, uv, gradient=True), a - (n @ a)[:, None] * n, atol=2e-2)


@pytest.mark.parametrize("units, metre", [("mm", 1e-3), ("in", .0254), ("um", 1e-6)])
@pytest.mark.parametrize("up", ["y", "z"])
def test_gltf_with_units_and_axis(tmp_path, units, metre, up):
    m = sc.Model()
    s = m.box(10, 8, 3) - m.cylinder(2, 3, origin=(5, 4, 0))
    s.export(tmp_path / "a.glb", units=units, up=up, name="part")
    q = sc.Model().read_gltf(tmp_path / "a.glb", units="m", up=up)
    assert np.allclose(np.array(q.bbox) / metre, s.bbox, atol=1e-5) and q.volume / metre**3 == pytest.approx(s.volume, rel=1e-6)
    b = (tmp_path / "a.glb").read_bytes()
    assert b'"name":"part"' in b


def test_grooves_and_blank_with_options():
    m = sc.Model(z=12., k=.3)
    g = m.cylinder(10, 40).ring_groove(lambda f: f.type == "cylinder", at=(10, 0, m["z"]), size="DIN 471")
    z = [v.point[2] for f in g.faces if "groove" in f.tags for e in f.edges for v in e.vertices]
    assert (min(z), max(z)) == pytest.approx((11.35, 12.65))                      # 1.3 wide, for a shaft of 20 mm
    b = m.box(100, 100, 20)
    V = [b.volume - b.oring_groove("zmax", "AS568-214", at=(50, 50, 20), medium=q).volume for q in ("liquid", "gas")]
    depth, R = 2.6416, 24.99 / 2 + 3.53                                           # AS568: 0.984 x 0.139 inch
    assert V == pytest.approx([pi * depth * (R**2 - (R - w)**2) for w in (4.6228, 4.0894)], rel=1e-3)
    p = m.rect(40, 25).thicken(2)
    e = next(e for e in p.edges if e.type == "line" and abs(e.midpoint[0] - 40) < 1e-9 and abs(e.midpoint[1] - 12.5) < 1e-9 and e.midpoint[2] > 0)
    u = p.flange([e], 15., 3., 1.1).unfold(neutral=m["k"])
    assert float(u.info["bends"][0]["allowance"]) == pytest.approx(1.1 * (3 + .3 * 2))
    assert dict(zip(m.names, u.measure()["d_measure"]))["k"] == pytest.approx(25 * 2 * 1.1)


def test_pipe_that_passes_crosswise_beside_its_own_start():
    # 201 of 240 of these ran through themselves without a word
    m = sc.Model()
    path = m.spline([(0, 0, 0), (8, 0, 0), (10, 4, 1), (4, 8, 2), (0, 6, .6), (0, 3, .6), (0, 0, .6), (0, -3, .6)])
    t = tuple(map(float, path.edges[0].tangent_at(0)))
    with pytest.raises(ValueError, match="crosses itself"): m.sweep(m.disk(.4, normal=t), path)
    assert not m.sweep(m.disk(.25, normal=t), path).check()
