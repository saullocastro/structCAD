"""Input that was accepted with a wrong result, or that ended in a crash or an obscure message."""
import math
import warnings
import numpy as np
import pytest
import structcad as sc


def refused(match, f, error=ValueError):
    with pytest.raises(error, match=match):
        f()


GRID = [[(i, j, .1 * i * j) for j in range(4)] for i in range(4)]
PTS = [(0, 0, 0), (1, 1, 0), (2, 0, 0), (3, 1, 0)]


# ---------------------------------------------------------------- arrays that reach the kernel
@pytest.mark.parametrize("w", [[[1, 1]], [[1] * 4] * 3 + [[1]], [1] * 16, []])
def test_nurbs_face_needs_a_grid_of_weights(w):
    refused("grid of 4 x 4", lambda: sc.Model().nurbs_face(GRID, weights=w))


def test_arrays_are_checked():
    m = sc.Model()
    nan = float("nan")
    refused("grid", lambda: m.nurbs_face([]))
    refused("rows of equal length", lambda: m.nurbs_face(GRID[:3] + [GRID[0][:2]]))
    refused("must be positive", lambda: m.nurbs_face(GRID, weights=[[-1] * 4] * 4))
    refused("not finite", lambda: m.nurbs_face(GRID, weights=[[nan] * 4] * 4))
    refused("8 entries, here 2", lambda: m.nurbs_face(GRID, knots=([0, 1], None)))
    refused("sorted", lambda: m.nurbs_face(GRID, knots=(None, [1, 1, 1, 1, 0, 0, 0, 0])))
    refused("clamped", lambda: m.nurbs_face(GRID, knots=(range(8), None)))
    refused("coincide", lambda: m.nurbs_face([[(1, 1, 1)] * 4] * 4))
    refused("coincide", lambda: m.bspline([(1, 1, 1)] * 4))
    refused("one weight per control point", lambda: m.bspline(PTS, weights=[1]))
    refused("not finite", lambda: m.spline([(0, 0, 0), (nan, 0, 0), (1, 1, 1)]))
    refused("not finite", lambda: m.box(float("inf"), 1, 1))
    refused("not finite", lambda: m.param("q", nan))
    refused("not finite", lambda: m.box(1, 1, 1).contains((nan, 0, 0)))
    refused("coordinates", lambda: m.polyline([(0, 0), (1, 0)]))
    refused("needed, not str", lambda: m.sphere("a"), TypeError)
    refused("node coordinates", lambda: m.rect(1, 1).mesh(1).measure(np.zeros((2, 3))))
    refused("needs shapes", lambda: m.loft([m.rect(1, 1), m.rect(1, 1, origin=(0, 0, 1))], tangents=((1, 2), None)), TypeError)
    refused("larger than the part", lambda: m.box(1, 1, 1).chamfer(1e10))      # took all the memory


def test_numpy_arguments():
    m = sc.Model()
    k = np.array([0, 0, 0, 0, 1, 1, 1, 1])
    A = m.nurbs_face(GRID).area
    assert m.nurbs_face(np.array(GRID), (np.int64(3), 3), weights=np.ones((4, 4))).area == pytest.approx(A, rel=1e-12)
    assert m.surface_through(GRID, params=(np.linspace(0, 1, 4), None)).area == pytest.approx(A, rel=1e-9)
    assert m.rect(1, 1).extrude(np.array([0, 0, 2.])).volume == pytest.approx(2)
    assert m.box(1, 1, 1).scale(np.array([1, 2, 3])).volume == pytest.approx(6)


# ---------------------------------------------------------------- several models
def test_models_do_not_mix():
    m, k = sc.Model(a=1.), sc.Model(b=2.)
    a, b = m.box(1, 1, 1), k.box(1, 1, 1, origin=(5, 0, 0))
    r, s = m.rect(1, 1), k.rect(1, 1, origin=(0, 0, 1))
    for f in (lambda: a + b, lambda: a - b, lambda: a & b, lambda: a | b, lambda: a.fuse(a, b), lambda: m.fuse([a, b]), lambda: m.fragment([a, b]), lambda: m.collect([a, b]),
              lambda: m.loft([r, s]), lambda: m.extrude(s, 1), lambda: m.revolve(s), lambda: m.sweep(r, k.line((0, 0, 0), (0, 0, 1))), lambda: m.face(k.circle(1)),
              lambda: m.wire(m.line((0, 0, 0), (1, 0, 0)), k.line((1, 0, 0), (1, 1, 0))), lambda: a.until(b), lambda: a.fillet(.1, edges=[b.edges[0]]), lambda: a.shell(.1, open=[b.faces[0]]),
              lambda: a.distance(b), lambda: a.interferes(b), lambda: m.box(k["b"], 1, 1), lambda: m.point((0, 0, k["b"])), lambda: a.mesh(1, sizes={b.edges[0]: .1})):
        refused("model", f)
    refused("needs shapes", lambda: a + 3, TypeError)
    refused("needs shapes", lambda: a.fuse([[a]]), TypeError)
    refused("does not belong", lambda: a.shell(.1, open=[m.box(1, 1, 1, origin=(3, 0, 0)).faces[0]]))
    refused("has no edge", lambda: a.mesh(1, counts={m.line((0, 0, 0), (1, 0, 0)).edges[0]: 2}))


# ---------------------------------------------------------------- outlines
def test_holes_must_lie_in_the_face():
    m = sc.Model()
    sq = lambda x, y=0, z=0, a=1: m.polyline([(x, y, z), (x + a, y, z), (x + a, y + a, z), (x, y + a, z)], closed=True)
    out = sq(0, 0, 0, 4)
    refused("not in the plane", lambda: m.face(out, sq(1, 1, 1)))
    refused("outside", lambda: m.face(out, sq(8)))
    refused("crosses or touches", lambda: m.face(out, sq(3.5, 1)))
    refused("crosses or touches", lambda: m.face(out, sq(1, 1), sq(1.5, 1.5)))
    refused("hole", lambda: m.face(out, sq(1, 1, 0, 2), sq(1.5, 1.5, 0, .5)))
    refused("crosses or touches itself", lambda: m.polygon([(0, 0, 0), (1, 1, 0), (1, 0, 0), (0, 1, 0)]))
    assert m.face(out, sq(1, 1), sq(2.5, 2.5)).area == pytest.approx(14)
    assert m.face(m.circle(2), m.circle(.9, (1, 0, 0))).area == pytest.approx(math.pi * (4 - .81))


def test_wire_with_a_gap():
    m = sc.Model()
    refused(r"gap of 1 at \(1, 0, 0\)", lambda: m.wire(m.line((0, 0, 0), (1, 0, 0)), m.line((2, 0, 0), (3, 0, 0))))
    refused("no curves", lambda: m.wire())
    assert len(m.wire(m.line((1, 0, 0), (0, 0, 0)), m.line((1, 0, 0), (1, 1, 0))).edges) == 2


# ---------------------------------------------------------------- splines
def natural(t0):
    """Cubic through PTS with the slope t0 at the start: at the free end the second derivative vanishes. Chord length parameters."""
    X = np.array(PTS, float)
    h = np.linalg.norm(np.diff(X, axis=0), axis=1)
    n = len(X)
    A, B = np.zeros((n, n)), np.zeros((n, 3))                   # slopes of the C2 spline
    A[0, 0], B[0] = 1, t0
    for i in range(1, n - 1):
        A[i, i - 1:i + 2] = 1 / h[i - 1], 2 / h[i - 1] + 2 / h[i], 1 / h[i]
        B[i] = 3 * ((X[i] - X[i - 1]) / h[i - 1]**2 + (X[i + 1] - X[i]) / h[i]**2)
    A[-1, -2:], B[-1] = (1, 2), 3 * (X[-1] - X[-2]) / h[-1]
    return np.linalg.solve(A, B), h


def slope(e, f):
    """Derivative of the point; Edge.tangent_at has its direction."""
    d = np.array(e.model._m.edge_tangent(e.index, f))
    assert np.allclose(e.tangent_at(f), d / np.linalg.norm(d), atol=1e-15)
    return tuple(d)


def test_spline_with_one_tangent():
    m = sc.Model()
    e = m.spline(PTS, tangents=((2, 6, 0), None)).edges[0]
    assert slope(e, 0) == pytest.approx((2, 6, 0), abs=1e-9)
    D, h = natural(np.array([2, 6, 0]) / (3 * math.sqrt(2)))
    assert slope(e, 1) == pytest.approx(D[-1] * h.sum(), abs=1e-8)
    for i, p in enumerate(PTS[1:3]):
        f = h[:i + 1].sum() / h.sum()
        assert e.point_at(f) == pytest.approx(p, abs=1e-9) and slope(e, f) == pytest.approx(D[i + 1] * h.sum(), abs=1e-8)
    back = m.spline(PTS[::-1], tangents=(None, (-2, -6, 0))).edges[0]
    assert np.allclose([back.point_at(1 - f) for f in (.2, .5, .8)], [e.point_at(f) for f in (.2, .5, .8)], atol=1e-9)
    refused("pair", lambda: m.spline(PTS, tangents=((1, 0, 0),)))


def test_closed_spline_with_tangents():
    m = sc.Model()
    P = [(0, 0, 0), (2, -1, 0), (3, 1, 0), (1, 2, 0), (0, 1, 0)]
    dirs = lambda **k: [np.array(t) / np.linalg.norm(t) for a, b in [m.spline(P, closed=True, **k).edges] for t in (a.tangent_at(0), b.tangent_at(1))]
    a, b = dirs(tangents=((1, -1, 0), None))
    assert np.allclose(a, [.5**.5, -.5**.5, 0], atol=1e-9) and np.allclose(a, b, atol=1e-9)
    a, b = dirs(tangents=((1, 0, 0), (0, -1, 0)))
    assert np.allclose(a, [1, 0, 0], atol=1e-9) and np.allclose(b, [0, -1, 0], atol=1e-9)


# ---------------------------------------------------------------- mesh
def test_folded_surface_elements_are_inverted():
    m = sc.Model(a=1.)
    M = m.face(m.rect(4, 4).outline(), m.circle(m["a"], (2, 2, 0))).mesh(.6)
    assert M.quality()["tri3"]["inverted"] == 0 == M.quality(M.morph(a=1.5))["tri3"]["inverted"]
    X = M.nodes.copy()
    c = M.surface_cells["tri3"]
    inner = next(i for i in np.unique(c) if M._m.owners[i, 0] == 2)
    X[inner] += (3, 0, 0)
    assert M.quality(X)["tri3"]["inverted"] > 0
    q = M.quality(M.morph(a=2.6))["tri3"]                        # the hole is larger than the plate
    assert q["inverted"] > 0


@pytest.mark.parametrize("order, element", [(1, "tri"), (2, "tri"), (1, "quad"), (2, "quad")])
def test_quality_uses_the_surface_after_morph(order, element):
    """A disk that turns by more than a right angle: the normals must be those of the moved surface."""
    m = sc.Model(q=.1)
    M = m.disk(1).rotate(m["q"], axis=(1, 0, 0)).mesh(.4, element=element, order=order)
    X = M.morph(q=3.)
    assert all(v["inverted"] == 0 for v in M.quality(X).values())
    assert all(v["inverted"] == 0 for v in M.quality(X.copy(), q=3.).values())
    refused("do not lie on the faces", lambda: M.quality(X.copy()))
    refused("unknown", lambda: M.quality(X, z=1), KeyError)
    tube = m.circle(1).extrude(2)                     # a curved sheet
    assert tube.mesh(.8, element=element, order=order).n_inverted() == 0


def test_counts_and_wedges_are_kept_or_refused():
    m = sc.Model()
    r = m.rect(4, 3)
    e = r.edges[0]
    assert len(r.mesh(1, element="quad", counts={e: 5}).cells_of(e)["line2"]) == 5                # odd numbers were refused before
    refused("at least one", lambda: r.mesh(1, counts={e: 0}))
    assert len(r.mesh(1, element="quad", counts={e: 6}).cells_of(e)["line2"]) == 6
    assert len(r.mesh(1, counts={e: 5}).cells_of(e)["line2"]) == 5
    refused("opposite edges", lambda: r.mesh(1, mapped=r.faces, counts={e: 5, r.edges[2]: 7}))
    refused("must be positive", lambda: r.mesh(1, sizes={e: -1}))
    refused("can be swept", lambda: m.sphere(1).mesh(.6, element="wedge"))
    with pytest.warns(UserWarning, match=r"\[1\] cannot be swept"):
        assert set(m.collect([m.box(1, 1, 1), m.sphere(1, center=(5, 0, 0))]).mesh(.6, element="wedge").cells) == {"wedge6", "tet4"}


# ---------------------------------------------------------------- points, scale, tags
def test_centroid_of_points():
    m = sc.Model(x=2.)
    assert m.point((m["x"], 2, 3)).centroid == pytest.approx((2, 2, 3))
    q = m.collect([m.point((m["x"], 0, 0)), m.point((0, 4, 0))]).measure()
    assert q["measure"] == 2 and q["centroid"] == pytest.approx((1, 2, 0)) and q["d_centroid"][:, 0] == pytest.approx((.5, 0, 0))
    assert q["moments"][0, 0] == pytest.approx(4) and q["d_moments"][0, 0, 0] == pytest.approx(4)
    refused("empty", lambda: (m.box(1, 1, 1) & m.box(1, 1, 1, origin=(5, 0, 0))).centroid)


def test_scale_by_zero():
    m = sc.Model(s=0.)
    for s in (0, (1, 0, 1), m["s"]):
        refused("scale factor is zero", lambda: m.box(1, 1, 1).scale(s))


def test_tags_of_single_entities_are_rebuilt():
    m = sc.Model(a=2., r=.3)
    b = m.box(m["a"], 1, 1)
    next(f for f in b.faces if f.centroid[0] > 1.9).tag("load")
    next(e for e in b.edges if e.midpoint == pytest.approx((1, 0, 0))).tag("line")
    s = b - m.cylinder(m["r"], 3, origin=(1, .5, -1))
    next(f for f in s.faces if f.type == "cylinder").tag("half")
    for q in (s.rebuild(a=5.), s.rebuild(a=5.).rebuild(a=4., r=.2)):
        f, = q.faces_with("load")
        assert f.centroid[0] == pytest.approx(q.model.values["a"]) and f.area == pytest.approx(1)
        assert [e.midpoint[1:] for e in q.edges if "line" in e.tags] == [pytest.approx((0, 0))]
        assert len(q.faces_with("half")) == 1
    r = b.shell(.1, open="load")                                 # a selection by such a tag can be repeated
    assert r.rebuild(a=3.).volume == pytest.approx(3 - 2.9 * .8 * .8)


def test_shape_tag_leaves_the_original_alone():
    m = sc.Model()
    a = m.box(1, 1, 1)
    b = a.tag("mine")
    assert len(b.faces_with("mine")) == 6 and not a.faces_with("mine") and len(b.rebuild().faces_with("mine")) == 6
    w = m.line((0, 0, 0), (1, 0, 0))
    assert w.tag("w").edges[0].tags == ["w"] and not w.edges[0].tags
    refused("no face or edge", lambda: m.point((0, 0, 0)).tag("p"))


# ---------------------------------------------------------------- messages
def test_messages(tmp_path):
    m = sc.Model(q=1.)
    refused("smaller than", lambda: m.torus(1, 2))
    refused("plane of the face", lambda: m.rect(1, 1).extrude((1, 0, 0)))
    refused("crosses the axis", lambda: m.rect(2, 1, origin=(-1, 0, 0)).revolve(axis=(0, 1, 0)))
    refused("neither solids nor sheets", lambda: m.line((0, 0, 0), (1, 0, 0)).export(tmp_path / "x.stl"))
    refused("no shapes", lambda: m.fuse([]))
    refused("no shapes", lambda: m.fragment([]))
    refused("unknown unit", lambda: m.read_step(tmp_path / "none.step", units="xx"))
    refused("unknown unit", lambda: m.read_iges(tmp_path / "none.igs", units="xx"))
    refused("unknown parameters", lambda: m.box(1, 1, 1).mesh(1).sensitivity("z"), KeyError)
    refused("no exact form", lambda: m.box(1, 1, 1).fillet((.1, .2), between=((0, 0, 0), (1, 0, 0)), edges=lambda e: e.midpoint == (.5, 0, 0), method="exact"))


@pytest.mark.parametrize("ext, element, order, kw", [("bdf", "quad", 2, dict(center=True)), ("bdf", None, 2, {})])
def test_bdf_is_not_written_in_part(tmp_path, ext, element, order, kw):
    m = sc.Model()
    M = m.rect(1, 1).mesh(.5, element=element, order=order, **kw) if element else m.line((0, 0, 0), (1, 0, 0)).mesh(.5, order=order)
    f = tmp_path / ("x." + ext)
    refused("not written", lambda: M.export(f))
    assert not f.exists()


# ---------------------------------------------------------------- size of the model
@pytest.mark.parametrize("s", [1e-7, 1e-6, 1., 1e6])
def test_size_of_the_model(s):
    m = sc.Model()
    assert m.arc3((s, 0, 0), (0, s, 0), (-s, 0, 0)).length == pytest.approx(math.pi * s, rel=1e-12)
    b = m.box(4 * s, 3 * s, 2 * s)
    assert (b - m.cylinder(.5 * s, 2 * s, origin=(2 * s, 1.5 * s, 0))).volume / s**3 == pytest.approx(24 - math.pi / 2, rel=1e-10)
    assert b.fillet(.2 * s).volume / s**3 == pytest.approx(23.70168722955817, rel=1e-9)
    assert b.shell(.1 * s).volume / s**3 == pytest.approx(4.848, rel=1e-10)
    w = m.wire(m.spline([(0, 0, 0), (s, s, 0), (2 * s, .9 * s, 0), (3 * s, 0, 0)]), m.line((3 * s, 0, 0), (0, 0, 0)))
    x = np.array([w.edges[0].point_at(f) for f in np.linspace(0, 1, 2001)]) / s
    assert m.face(w).area / s**2 == pytest.approx(abs(getattr(np, "trapezoid", getattr(np, "trapz", None))(x[:, 1], x[:, 0])), rel=1e-5)


@pytest.mark.parametrize("s", [1e-6, 1., 1e6])
def test_contact_is_relative_to_the_size(s):
    m = sc.Model()
    at = lambda x: m.box(s, s, s, origin=(x * s, 0, 0))
    assert [at(0).interferes(at(1 + d), touching=True) for d in (0, 1e-10, 1e-7, 1e-4)] == [True, True, False, False]
    assert [c.state for c in m.clearance([at(0), at(1), at(2 + 1e-6)], 1e-5 * s)] == ["touch", "near"]


def test_arc3():
    m = sc.Model(h=1.)
    a = m.arc3((1, 0, 0), (0, m["h"], 0), (-1, 0, 0))
    assert a.measure()["d_measure"][0] == pytest.approx((a.rebuild(h=1.0001).length - a.rebuild(h=.9999).length) / 2e-4, abs=1e-6)
    assert m.arc3((1, 0, 0), (0, -1, 0), (0, 1, 0)).length == pytest.approx(1.5 * math.pi)
    assert m.arc3((0, 0, 0), (1, 1e-6, 0), (2, 0, 0)).length == pytest.approx(2, rel=1e-10)
    for q in ((1, 0, 0), (0, 0, 0), (1, 1e-12, 0)):
        refused("collinear", lambda: m.arc3((0, 0, 0), q, (2, 0, 0)))


# ---------------------------------------------------------------- accidental topology
def loft_with_free_inside(a):
    def sec(c, z, h):
        u = m.spline([(c, .01, z), (.6 * c, h, z), (.2 * c, .08, z), (0, 0, z)], tangents=((-.6 * c, .1, 0), (0, -.25, 0)))
        d = m.spline([(0, 0, z), (.2 * c, -.06, z), (.6 * c, -.04, z), (c, -.01, z)], tangents=((0, -.25, 0), (.6 * c, .06, 0)))
        return m.wire(u, d, m.line((c, -.01, z), (c, .01, z)))
    m = sc.Model(a=a)
    return m.loft([sec(1, 0, .07), sec(.8, 1, m["a"]), sec(.5, 3, .06)])


@pytest.mark.parametrize("a", [.06, .07, .08])
def test_rounding_noise_is_not_degenerate(a):
    assert not loft_with_free_inside(a).degenerate_parameters()


@pytest.mark.parametrize("join", [lambda a, b: a + b, lambda a, b: a | b, lambda a, b: a.model.fuse([a, b]), lambda a, b: (b + a).translate(1, 2, 3).fillet(.1, lambda e: e.midpoint[0] < 1.01 and e.midpoint[2] > 3.9)])
def test_contact_is_degenerate(join):
    at = lambda x: (lambda m: join(m.box(1, 1, 1), m.box(1, 1, 1, origin=(m["x"], 0, 0))))(sc.Model(x=x))
    s = at(1.)
    d, p = s.degenerate_parameters()["x"]
    assert d == pytest.approx(1)
    with pytest.warns(sc.DegenerateTopologyWarning):
        s.measure()
    assert not at(.9).degenerate_parameters()


def test_contact_that_moves_together_or_is_cut_away():
    m = sc.Model(x=1.)
    a, b = m.box(m["x"], 1, 1), m.box(1, 1, 1, origin=(m["x"], 0, 0))
    assert not (a + b).degenerate_parameters()
    s = m.box(1, 1, 1) + m.box(1, 1, 1, origin=(m["x"], 0, 0))
    assert not (s & m.box(.5, 1, 1)).degenerate_parameters()
    t = m.box(1, 1, 1) | m.box(1, 1, 1, origin=(m["x"], 0, 0))
    assert all("x" in q.degenerate_parameters() for q in t.solids)


# ---------------------------------------------------------------- radii and walls that do not fit
@pytest.mark.parametrize("r", [.5, .51, .6, .8, 1., 1.2])
def test_blends_that_overlap(r):
    b = sc.Model().box(4, 2, 1)
    for method in (None, "exact", "general"):
        refused("too large", lambda: b.fillet(r, method=method))
    refused("too large", lambda: b.chamfer(r))
    if r > .5:                                                  # two parallel edges, one unit apart
        two = lambda e: e.midpoint[1] == 0 and e.midpoint[0] == 2
        refused("overlap|runs over", lambda: b.fillet(r, two, method="exact")) if r != 1 else None
        refused("too large", lambda: b.chamfer(r, two))


def test_blends_that_just_fit():
    m = sc.Model()
    b, r = m.box(4, 2, 1), .49
    for method in ("exact", "general"):
        x, y, z = 4 - 2 * r, 2 - 2 * r, 1 - 2 * r
        V = x * y * z + 2 * r * (x * y + y * z + x * z) + math.pi * r * r * (x + y + z) + 4 / 3 * math.pi * r**3
        assert b.fillet(r, method=method).volume == pytest.approx(V, rel=1e-9)
    two = lambda e: abs(e.midpoint[0] - 2) < 1e-9 and e.midpoint[1] == 0
    assert b.fillet(.5, two).volume == pytest.approx(8 - 4 * 2 * .25 * (1 - math.pi / 4))        # a full round


def wing(te):
    m = sc.Model()

    def sec(c, t, z):
        return m.wire(m.spline([(c, t / 2, z), (.6 * c, .07 * c, z), (.2 * c, .09 * c, z), (0, 0, z)], tangents=((-.6 * c, .1 * c, 0), (0, -.35 * c, 0))),
                      m.spline([(0, 0, z), (.2 * c, -.09 * c, z), (.6 * c, -.06 * c, z), (c, -t / 2, z)], tangents=((0, -.35 * c, 0), (.6 * c, .06 * c, 0))),
                      m.line((c, -t / 2, z), (c, t / 2, z)))
    return m.loft([sec(1, te[0], 0), sec(.9, te[1], 1), sec(.8, te[2], 2)])


@pytest.mark.parametrize("te, z", [((.02, .006, .02), (.5, 1.5)), ((.02, .014, .004), (1.99, 2.01))])
@pytest.mark.parametrize("closed", [True, False])
def test_shell_thicker_than_the_trailing_edge(te, z, closed):
    w = wing(te)
    ends = None if closed else (lambda f: f.type == "plane" and abs(f.normal[2]) > .9)
    if closed:                                              # the cavity ends in a sharp edge before the thin place: compare with the distance from the surface
        s, g, x, h = w.shell(.0045), np.random.default_rng(0), (.7, .85) if te[2] == .004 else (.75, 1), (1.4, 2) if te[2] == .004 else (.4, 1.6)
        P = np.c_[g.uniform(*x, 800), g.uniform(-.012, .012, 800), g.uniform(*h, 800)]
        P = np.array([p for p in P if w.contains(p) > 0])
        d = np.abs(w.distances(P)[0])
        assert len(P) > 300 and all((s.contains(p) > 0) == (q < .0045) for p, q in zip(P, d) if abs(q - .0045) > 1e-6)      # not on the wall itself
        return
    with pytest.raises(ValueError, match="shell: the thickness 0.0045 is too large, at most about") as e:
        w.shell(.0045, open=ends)
    t = str(e.value)
    most = float(t.split("about ")[1].split()[0])
    at = [float(q) for q in t.rsplit("near (", 1)[1].split(")")[0].split(",")]
    assert min(te) / 2 < most < min(te) and at[0] > .75 and z[0] < at[2] < z[1]
    assert w.shell(.98 * most, open=ends).volume > 0
