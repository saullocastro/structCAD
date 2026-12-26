"""Distances, interference, clearance, wall thickness, defects and healing, against closed forms, independent projections and finite differences."""
import math
import numpy as np
import pytest
import structcad as sc
from math import cos, pi, sin, sqrt
from structcad import _core
from structcad.near import near
from test_mesh import gradcheck
from test_shapes import check


def box(m, h, o=(0, 0, 0)):
    """Cube with the edge 2 h around o."""
    return m.box(2 * h, 2 * h, 2 * h, origin=[x - h for x in o])


# ---------------------------------------------------------------- two shapes
PAIRS = {                                                   # shapes, distance, dimension of the entities (0: vertex, 1: edge, 2: face)
    "faces": (lambda m: (m.box(1, 1, 1), m.box(1, 1, 1, origin=(2, .3, .2))), 1, None),
    "corners": (lambda m: (m.box(1, 1, 1), m.box(1, 1, 1, origin=(2, 2, 2))), sqrt(3), "Vertex Vertex"),
    "edges": (lambda m: (m.line((0, 0, 0), (1, 0, 0)), m.line((.5, -1, 1), (.5, 1, 1))), 1, "Edge Edge"),
    "spheres": (lambda m: (m.sphere(1), m.sphere(.5, (3, 1, 2))), sqrt(14) - 1.5, "Face Face"),
    "sphere, corner": (lambda m: (m.sphere(1, (3, 3, 3)), m.box(1, 1, 1)), sqrt(12) - 1, "Face Vertex"),
    "sphere, edge": (lambda m: (m.sphere(1, (3, 3, .5)), m.box(1, 1, 1)), sqrt(8) - 1, None),
    "skew cylinders": (lambda m: (m.cylinder(1, 10, origin=(0, 0, -5)), m.cylinder(.5, 10, origin=(-5, 3, 0), axis=(1, 0, 0))), 1.5, None),
    "coaxial": (lambda m: (m.cylinder(1, 4) - m.cylinder(.8, 4), m.cylinder(.5, 4)), .3, None),
    "torus": (lambda m: (m.torus(3, 1), m.sphere(.5, (3, 0, 3))), 1.5, None),
    "cone tip": (lambda m: (m.cone(1, 0, 2), m.box(4, 4, 1, origin=(-2, -2, 3))), 1, "Vertex Face"),
    "spline bump": (lambda m: (m.nurbs_face([[(x, y, float(0 < x < 3 and 0 < y < 3)) for y in range(4)] for x in range(4)]), m.rect(4, 4, origin=(-.5, -.5, 2))), 2 - .75**2, "Face Face"),
    "circles": (lambda m: (m.circle(1), m.circle(1, (0, 0, 1))), 1, None),
    "point": (lambda m: (m.point((3, 0, 0)), m.sphere(1, (0, .1, .2))), sqrt(9.05) - 1, "Vertex Face"),
    "small gap": (lambda m: (m.sphere(1), m.sphere(.5, (1.5 + 1e-9, 0, 0))), 1e-9, None),
    "touching": (lambda m: (m.sphere(1), m.sphere(.5, (1.5, 0, 0))), 0, None),
    "crossing": (lambda m: (m.sphere(1), m.sphere(1, (1, 0, 0))), 0, None),
    "inside": (lambda m: (m.sphere(1), m.sphere(.1)), 0, None),
}


@pytest.mark.parametrize("name", PAIRS)
def test_closed_forms(name):
    """Value, bound, points and entities; the same for both orders of the shapes."""
    m = sc.Model()
    f, D, kinds = PAIRS[name]
    a, b = f(m)
    for p, q, k in ((a, b, kinds), (b, a, kinds and " ".join(kinds.split()[::-1]))):
        d = p.distance(q)
        assert d.value == pytest.approx(D, abs=2e-15)
        assert d.bound <= d.value and d.bound == pytest.approx(D, abs=1e-3)
        assert np.linalg.norm(d.points[0] - d.points[1]) == pytest.approx(D, abs=2e-15)
        for s, x in ((p, d.points[0]), (q, d.points[1])):
            assert s.distances([x]).value[0] <= 5e-15
        if k:
            assert " ".join(type(e).__name__ for e in d.entities) == k
        assert float(d) == d.value and repr(d).startswith("<Distance ")


@pytest.mark.parametrize("c", [1e-3, 1.0, 1e3])
def test_scales_and_places(c):
    """Sphere and turned box, also far from the origin: relative accuracy 1e-13 of the largest coordinate."""
    m = sc.Model()
    o = np.array([20, -30, 10]) * c
    a = m.sphere(c, o).rotate(.7, (1, 2, 3), o)
    b = m.box(c, c, c, origin=o + [3 * c, 3 * c, 3 * c]).rotate(.7, (1, 2, 3), o)
    assert a.distance(b).value == pytest.approx(c * (sqrt(27) - 1), abs=1e-13 * 40 * c)


def test_random_primitives():
    """Pairs of rotated primitives against alternating projections, which use no kernel (verification/distance/pairs.py)."""
    import importlib.util
    import os
    spec = importlib.util.spec_from_file_location("pairs", os.path.join(os.path.dirname(__file__), "..", "verification", "distance", "pairs.py"))
    q = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(q)
    rng = np.random.default_rng(3)
    m = sc.Model()
    for _ in range(12):
        R, r = [], []
        for x in ((0, 0, 0), rng.normal(size=3) * 3):       # two boxes: the convex problem is solved by projections alone
            h, w = rng.uniform(.3, 1.2, 3), rng.normal(size=3)
            t = rng.uniform(0, 3)
            R.append(m.box(*(2 * h), origin=-h).rotate(t, w).translate(*x))
            w = w / np.linalg.norm(w)
            K = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
            r.append((h, np.eye(3) + sin(t) * K + (1 - cos(t)) * K @ K, np.array(x)))
        y = np.zeros(3)

        def to(q, y):
            h, Q, x = q
            return x + Q @ np.clip(Q.T @ (y - x), -h, h)
        for _ in range(3000):
            z = to(r[0], y)
            y = to(r[1], z)
        assert R[0].distance(R[1]).value == pytest.approx(np.linalg.norm(y - to(r[0], y)), abs=1e-6)


def test_all_solutions():
    """Isolated solutions are counted, continuous ones are marked."""
    m = sc.Model()
    s = m.sphere(1).distance(m.collect([m.sphere(.5, p) for p in ((3, 0, 0), (0, 3, 0), (0, 0, -3), (0, 4, 0))])).solutions
    assert len(s) == 3 and all(q.unique for q in s)
    assert np.allclose(sorted(np.round(q.points[0], 12) @ (1, 2, 4) for q in s), [-4, 1, 2])
    d = m.box(1, 1, 1).distance(m.box(1, 1, 1, origin=(0, 0, 2)))
    assert d.complete and len(d.solutions) == 1 and not d.solutions[0].unique
    d = m.line((0, 0, 0), (4, 0, 0)).distance(m.collect([m.point((1, 1, 0)), m.point((3, 0, 1))]))
    assert sorted(q.points[0][0] for q in d.solutions) == pytest.approx([1, 3])


def test_gradient():
    """Envelope theorem against closed forms, in the interior, at edges and at vertices."""
    m = sc.Model(r=1.0, x=3.0, y=.2, h=1.0)
    r, x, y, h = (m[k] for k in "rxyh")
    a, b = m.sphere(r), m.box(h, 1, 1, origin=(x, y - .5, -.5))
    assert np.allclose(a.distance(b).gradient, [-1, 1, 0, 0], atol=1e-13)
    c = m.box(h, h, h)
    d = c.distance(m.point((x, x, y)))                      # nearest point on the edge x = y = h
    assert type(d.entities[0]) is sc.Edge
    assert np.allclose(d.gradient, [0, sqrt(2), 0, -sqrt(2)], atol=1e-13)
    d = c.distance((x, x, x))
    assert np.allclose(d.gradient, [0, sqrt(3), 0, -sqrt(3)], atol=1e-13)
    assert not d.not_differentiable
    e = d.rebuild(h=1.5)
    assert e.value == pytest.approx(1.5 * sqrt(3)) and e._a.model["h"].value == 1.5


def test_gradient_general():
    """Fillets, intersection edges and splines against central differences of rebuilt shapes."""
    m = sc.Model(r=.3, w=2.0, x=3.5, c=.5)
    tee = (m.box(m["w"], 2, 1) + m.cylinder(m["c"], 3, origin=(1, 1, 0))).fillet(m["r"], lambda e: abs(e.midpoint[2] - 1) < 1e-9 and np.hypot(e.midpoint[0] - 1, e.midpoint[1] - 1) < .6)
    vase = m.sphere(.4, (m["x"], 1.3, 1.6))
    for a, b in ((tee, vase), (tee, m.spline([(3, -1, 1.3), (2.6, 1, m["x"] / 2), (3, 3, 1.4)]))):
        d = a.distance(b)
        for k, g in zip(m.names, d.gradient):
            s = 1e-4
            v = [d.rebuild(**{k: m[k].value + q * s}).value for q in (1, -1)]
            assert g == pytest.approx((v[0] - v[1]) / (2 * s), abs=1e-6), k


def test_not_differentiable():
    """Two nearest points and contact have one-sided derivatives only; common material has the derivative 0."""
    m = sc.Model(x=0.0, z=2.0)
    two = m.collect([m.sphere(.5, (-2, 0, 0)), m.sphere(.5, (2, 0, 0))])
    d = m.sphere(.5, (m["x"], 0, 0)).distance(two)
    assert d.value == 1 and np.isnan(d.gradient[0]) and d.gradient[1] == 0
    assert "between -1 and 1" in d.not_differentiable["x"]
    a = m.box(1, 1, 1)
    d = a.distance(m.sphere(1, (.5, .5, m["z"])))
    assert d.value == 0 and np.isnan(d.gradient[1]) and "contact" in d.not_differentiable["z"]
    assert d.rebuild(z=2.5).value == .5
    d = a.distance(m.sphere(1, (.5, .5, m["z"] - .5)))
    assert d.value == 0 and np.all(d.gradient == 0) and not d.not_differentiable


def test_refused():
    m = sc.Model()
    a = m.box(1, 1, 1)
    with pytest.raises(ValueError, match="different models"):
        a.distance(sc.Model().box(1, 1, 1))
    with pytest.raises(ValueError, match="need a solid"):
        m.rect(1, 1).distances([(0, 0, 0)], signed=True)
    with pytest.raises(ValueError, match="needs a solid"):
        m.rect(1, 1).thickness([(0, 0, 0)])
    with pytest.raises(ValueError, match="measure"):
        a.thickness([(0, 0, 0)], "roller")
    with pytest.raises(ValueError, match="finite"):
        a.distances([(0, np.nan, 0)])
    with pytest.raises(ValueError, match="negative"):
        m.clearance([a], -1)


def test_bounds_hold():
    """No point of the exact faces and edges is farther from its triangle or segment than the bound used by the search."""
    m = sc.Model()
    P = [[(x, y, sin(2 * x + y) * .4) for y in np.linspace(0, 2, 5)] for x in np.linspace(0, 3, 6)]
    for s in (m.sphere(1), m.torus(2, .7), m.cone(1, 0, 2), m.cylinder(1, 3) - m.cylinder(.6, 4, origin=(0, -2, 1.5), axis=(0, 1, 0)), m.nurbs_face(P), m.box(3, 2, 1).fillet(.3)):
        assert near(s).tightness(4) <= 1


# ---------------------------------------------------------------- contact
CONTACT = {                                                 # 0 apart, 1 touching, 2 common material
    "apart": (lambda m, B: (B, m.box(1, 1, 1, origin=(2, 0, 0))), 0),
    "stacked": (lambda m, B: (B, m.box(1, 1, 1, origin=(.3, .2, 1))), 1),
    "edge": (lambda m, B: (B, m.box(1, 1, 1, origin=(1, 1, 0))), 1),
    "corner": (lambda m, B: (B, m.box(1, 1, 1, origin=(1, 1, 1))), 1),
    "overlap 1e-6": (lambda m, B: (B, m.box(1, 1, 1, origin=(1 - 1e-6, .2, .3))), 2),
    "same": (lambda m, B: (B, m.box(1, 1, 1)), 2),
    "coplanar part": (lambda m, B: (B, m.box(.5, .5, .5)), 2),
    "pin fits": (lambda m, B: (m.box(4, 4, 1, origin=(-2, -2, 0)) - m.cylinder(1, 1), m.cylinder(1, 3, origin=(0, 0, -1))), 1),
    "pin too large": (lambda m, B: (m.box(4, 4, 1, origin=(-2, -2, 0)) - m.cylinder(1, 1), m.cylinder(1.001, 3, origin=(0, 0, -1))), 2),
    "pin loose": (lambda m, B: (m.box(4, 4, 1, origin=(-2, -2, 0)) - m.cylinder(1, 1), m.cylinder(.999, 3, origin=(0, 0, -1))), 0),
    "spheres": (lambda m, B: (m.sphere(1), m.sphere(.5, (1.5, 0, 0))), 1),
    "sphere on plane": (lambda m, B: (m.sphere(1, (0, 0, 1)), m.box(4, 4, 1, origin=(-2, -2, -1))), 1),
    "ball in cavity": (lambda m, B: (box(m, 2) - m.sphere(1), m.sphere(1)), 1),
    "small ball in cavity": (lambda m, B: (box(m, 2) - m.sphere(1), m.sphere(.5, (.5, 0, 0))), 1),
    "cube in sphere": (lambda m, B: (m.sphere(sqrt(3)), box(m, 1)), 2),
    "parallel cylinders": (lambda m, B: (m.cylinder(1, 4), m.cylinder(.5, 3, origin=(1.5, 0, 0))), 1),
    "tangent inside": (lambda m, B: (m.cylinder(1, 4), m.cylinder(.5, 3, origin=(.5, 0, .5))), 2),
    "sheet through": (lambda m, B: (B, m.rect(3, 3, origin=(-1, -1, .5))), 2),
    "sheet on face": (lambda m, B: (B, m.rect(3, 3, origin=(-1, -1, 1))), 1),
    "wire through": (lambda m, B: (B, m.line((-1, .5, .5), (2, .4, .6))), 2),
    "wire along edge": (lambda m, B: (B, m.line((-1, 0, 0), (2, 0, 0))), 1),
    "point in": (lambda m, B: (B, m.point((.5, .5, .5))), 2),
    "point on": (lambda m, B: (B, m.point((.5, .5, 1))), 1),
}


@pytest.mark.parametrize("name", CONTACT)
def test_interferes(name):
    """Contact and common material, for both orders of the shapes."""
    m = sc.Model()
    f, k = CONTACT[name]
    a, b = f(m, m.box(1, 1, 1))
    for p, q in ((a, b), (b, a)):
        assert p.interferes(q) == (k == 2) and p.interferes(q, touching=True) == (k > 0)
        assert (p.distance(q).value == 0) == (k > 0)


def test_interferes_like_boolean():
    """The answer agrees with the volume of the Boolean intersection."""
    m = sc.Model()
    rng = np.random.default_rng(5)
    a = m.box(2, 2, 1) - m.cylinder(.5, 1, origin=(1, 1, 0))
    n = 0
    for _ in range(15):
        b = m.cylinder(.3, 1.5, origin=rng.uniform((-1, -1, -1), (3, 3, 2)), axis=rng.normal(size=3))
        try:
            v = (a & b).volume > 0
        except (RuntimeError, ValueError):                  # an empty intersection
            v = False
        assert a.interferes(b) == v
        n += v
    assert 3 <= n <= 12


def test_clearance():
    """Grid of 216 balls with one large: neighbours touch, are near or overlap as the radii say."""
    m = sc.Model()
    n, r = 6, .45
    X = np.array([(i, j, k) for i in range(n) for j in range(n) for k in range(n)], float)
    R = np.full(len(X), r)
    R[100], R[7] = .55, .6
    S = [m.sphere(q, x) for q, x in zip(R, X)]
    got = {(c.i, c.j): c for c in m.clearance(S, .11)}
    D = np.linalg.norm(X[:, None] - X[None], axis=2) - R[:, None] - R[None]
    want = {(i, j) for i, j in zip(*np.nonzero(np.triu(D <= .11, 1)))}
    assert set(got) == want
    for (i, j), c in got.items():
        assert c.distance.value == pytest.approx(max(D[i, j], 0), abs=1e-13)
        assert c.state == ("overlap" if D[i, j] < -1e-9 else "touch" if D[i, j] < 1e-9 else "near")
    assert {c.state for c in got.values()} == {"near", "touch", "overlap"}


# ---------------------------------------------------------------- points
def test_signed_distances():
    """Box, cylinder and torus at random points."""
    m = sc.Model()
    X = np.random.default_rng(1).uniform(-3, 3, (400, 3))
    q = np.hypot(X[:, 0], X[:, 1])

    def convex(d):
        return np.linalg.norm(np.maximum(d, 0), axis=1) + np.minimum(d.max(1), 0)
    for s, d in ((box(m, 1), convex(np.abs(X) - 1)), (m.cylinder(1, 3, origin=(0, 0, -1.5)), convex(np.c_[q - 1, np.abs(X[:, 2]) - 1.5])), (m.torus(2, .6), np.hypot(q - 2, X[:, 2]) - .6)):
        r = s.distances(X)
        assert np.abs(r.value - d).max() < 1e-14
        assert np.allclose(np.linalg.norm(X - r.foot, axis=1), np.abs(d), atol=1e-14)
        assert np.abs(s.distances(r.foot).value).max() < 1e-14
        assert np.array_equal(s.distances(X, signed=False).value, np.abs(r.value))


def test_point_gradient():
    """Derivatives of signed distances against finite differences, and NaN on the boundary."""
    m = sc.Model(a=2.0, r=.5)
    s = m.box(m["a"], 2, 1) - m.cylinder(m["r"], 1, origin=(1, 1, 0))
    X = np.random.default_rng(2).uniform(-.5, 2.5, (60, 3))
    g = s.distances(X, gradient=True).gradient
    for k, n in enumerate(m.names):
        h = 1e-6
        v = [s.rebuild(**{n: m[n].value + q * h}).distances(X).value for q in (1, -1)]
        assert np.allclose(g[:, k], (v[0] - v[1]) / (2 * h), atol=1e-7)
    assert np.isnan(s.distances([(2, 1, .5)], gradient=True).gradient).any()


# ---------------------------------------------------------------- wall thickness
def test_thickness():
    """Ray and ball in slab, sphere, elliptic cylinder and tube, and next to an edge."""
    m = sc.Model()
    slab = m.box(4, 4, .3)
    for k in ("ray", "ball"):
        assert slab.thickness([(2, 2, .3), (2, 2, 0)], k).value == pytest.approx(.3, abs=1e-12)
        assert m.sphere(1).thickness([(1, 0, 0), (0, .6, .8)], k).value == pytest.approx(2, abs=1e-9)
        t = (m.cylinder(1, 4) - m.cylinder(.8, 4)).thickness([(1, 0, 2), (.8, 0, 2), (0, -1, 1.7)], k)
        assert t.value == pytest.approx(.2, abs=1e-12) and t.facing == pytest.approx(-1)
    e = m.face(m.ellipse(2, 1, (0, 0, 0))).extrude(9)
    X = [(2, 0, 4.5), (0, 1, 4.5)]
    assert e.thickness(X).value == pytest.approx([4, 2])
    assert e.thickness(X, "ball").value == pytest.approx([2 * 1 / 2, 2], abs=1e-6)     # at the end of the long axis twice the radius of curvature b^2 / a
    b = m.box(4, 4, 4)
    assert b.thickness([(4, 3.9, 2)]).value[0] == pytest.approx(4)
    t = b.thickness([(4, 3.9, 2)], "ball")
    assert t.value[0] == pytest.approx(.2) and t.facing[0] == pytest.approx(0, abs=1e-4)


@pytest.mark.parametrize("measure", ["ray", "ball"])
def test_min_thickness(measure):
    """Box with an eccentric hole: the web is a - b - r at its thinnest line, and the mesh finds it from above."""
    m = sc.Model()
    s = m.box(4, 3, 1) - m.cylinder(1, 1, origin=(1.2, 1.5, 0))
    t = s.min_thickness(.2, measure)
    assert .2 <= t.value < .21
    assert t.foot[0] < .25 and abs(t.foot[1] - 1.5) < .2
    assert s.min_thickness(s.mesh(.3, element="tet"), measure).value >= .2 - 1e-12
    with pytest.raises(ValueError, match="another wall"):
        m.sphere(1).min_thickness(.5, facing=-1.1)


# ---------------------------------------------------------------- defects
def kinds(s, tol=None):
    return {d.kind for d in s.check(tol)}


def faces_of_box(m, g=0.0, a=2.0):
    """Faces of an a x 1 x 1 box, each by itself, the lid g too high and with its normal either way."""
    def P(*p):
        return m.polygon(list(p))
    return [P((0, 0, 0), (a, 0, 0), (a, 1, 0), (0, 1, 0)), P((0, 0, 1 + g), (a, 0, 1 + g), (a, 1, 1 + g), (0, 1, 1 + g)), P((0, 0, 0), (a, 0, 0), (a, 0, 1), (0, 0, 1)),
            P((0, 1, 0), (a, 1, 0), (a, 1, 1), (0, 1, 1)), P((0, 0, 0), (0, 1, 0), (0, 1, 1), (0, 0, 1)), P((a, 0, 0), (a, 1, 0), (a, 1, 1), (a, 0, 1))]


def test_sound_shapes():
    """Nothing is found in results of the modelling operations, and healing leaves their volume."""
    m = sc.Model()
    for s in (m.box(1, 2, 3), m.cylinder(1, 2), m.sphere(1), m.torus(2, .5), m.cone(1, 0, 2), m.cylinder(1, 4) + m.cylinder(.5, 3, axis=(1, 0, 0), origin=(0, 0, 2)),
              m.box(3, 2, 1).fillet(.2), box(m, 2) - m.sphere(1), m.box(1e-3, 1e-3, 1e-3), m.box(1e3, 1e3, 1e3), m.box(1, 1, 1).mirror((1, 0, 0))):
        assert s.check() == []
        h = s.heal()
        assert h.volume == pytest.approx(s.volume, rel=1e-13) and h.check() == []
    f = m.box(1, 1, 1) | m.box(1, 1, 1, origin=(1, 0, 0))
    assert f.check() == [] and len(f.heal().solids) == 2


def test_broken_shells():
    """A box without a face, with a face turned round, and with all of them turned round."""
    m = sc.Model()
    b = m.box(1, 1, 1)
    sh = b._b.shells(0)[0]

    def shape(q):
        return sc.Shape(m, _core.body([[q]], [], [], []))
    d = shape(sh[1:]).check()
    assert {q.kind for q in d} == {"open shell"} and len(d) == 4
    d = shape([(sh[0][0], -sh[0][1])] + sh[1:]).check()
    assert {q.kind for q in d} == {"orientation"} and len(d) == 4 and all(sc.Face(m, sh[0][0]) in q.entities for q in d)
    d = shape([(f, -s) for f, s in sh]).check()
    assert [q.kind for q in d] == ["inside out"] and d[0].value == pytest.approx(-1)
    for q in (sh, [(sh[0][0], -sh[0][1])] + sh[1:], [(f, -s) for f, s in sh]):
        h = shape(q).heal()
        assert h.volume == pytest.approx(1) and h.check() == []


def test_defects_of_faces():
    """Tiny edges, slivers, crossing outlines and crossing faces, with their sizes."""
    m = sc.Model()
    d = m.polygon([(0, 0, 0), (2, 0, 0), (2, 1, 0), (1e-7, 1, 0), (0, 1 - 1e-7, 0)]).check(1e-6)
    assert [q.kind for q in d] == ["tiny edge"] and d[0].value == pytest.approx(sqrt(2) * 1e-7)
    d = [q for q in m.polygon([(0, 0, 0), (2, 0, 0), (2, 5e-7, 0), (0, 5e-7, 0)]).check(1e-6) if q.kind == "sliver face"]
    assert d[0].value == pytest.approx(5e-7, rel=1e-3)
    d = m.collect([m.rect(2, 2), m.rect(2, 2, origin=(1, 1, -1), normal=(1, 0, 0), xdir=(0, 1, 0))]).check()
    assert {q.kind for q in d} == {"faces cross"} and d[0].point[0] == pytest.approx(1) and d[0].point[2] == pytest.approx(0, abs=1e-9)


def test_unsewn():
    """Free edges next to each other are found; free edges of a sheet are none."""
    m = sc.Model()
    assert m.rect(1, 1).check() == []
    d = m.collect(faces_of_box(m)).check()
    assert {q.kind for q in d} == {"unsewn edge"} and len(d) == 12
    assert "unsewn edge" not in kinds(m.collect([m.rect(1, 1), m.rect(1, 1, origin=(1.001, 0, 0))]))


# ---------------------------------------------------------------- healing
def test_heal_faces():
    """Six faces become a box with exact derivatives, which can be rebuilt and meshed."""
    m = sc.Model(a=2.0)
    h = m.collect(faces_of_box(m, a=m["a"])).heal()
    check(h, 2, a=1)
    assert h.check() == [] and len(h.edges) == 12 and len(h.vertices) == 8
    check(h.rebuild(a=3.0), 3)
    gradcheck(h.mesh(.4, element="tet"))


@pytest.mark.parametrize("c", [1e-3, 1.0, 1e3])
def test_heal_gap(c):
    """A lid that is too high: the walls are continued to it, exactly."""
    m = sc.Model()
    s = m.collect(faces_of_box(m, 1e-5)).scale(c)
    assert not s.heal(1e-7 * c).solids
    h = s.heal(1e-4 * c)
    assert h.volume == pytest.approx(2 * (1 + 1e-5) * c**3, rel=1e-13) and h.check(1e-9 * c) == []


def test_heal_gap_parameter():
    """The gap is a parameter: the healed box follows it."""
    m = sc.Model(a=2.0, g=0.0)
    h = m.collect(faces_of_box(m, m["g"], m["a"])).heal()
    check(h, 2, a=1, g=2)


def test_heal_partial_edges():
    """Two half lids on one edge, a tiny edge, and a can of three faces."""
    m = sc.Model()
    F = faces_of_box(m)
    h = m.collect([F[0], *F[2:], m.rect(.7, 1, origin=(0, 0, 1), xdir=(1, 0, 0)), m.rect(1.3, 1, origin=(.7, 0, 1), xdir=(1, 0, 0))]).heal()
    assert h.volume == pytest.approx(2) and h.check() == [] and len(h.faces) == 7
    s = m.polygon([(0, 0, 0), (2, 0, 0), (2, 1, 0), (1e-7, 1, 0), (0, 1 - 1e-7, 0)]).extrude(1)
    assert kinds(s, 1e-6) == {"tiny edge", "sliver face"}
    h = s.heal(1e-6)
    assert h.volume == pytest.approx(2, rel=1e-12) and h.check(1e-6) == [] and len(h.faces) == 6
    h = m.collect([m.circle(1).extrude(2), m.disk(1), m.disk(1, (0, 0, 2))]).heal()
    assert h.volume == pytest.approx(2 * pi, rel=1e-11) and h.check() == []


def test_heal_cavity_and_open():
    """A closed shell in another is its cavity; five faces of a box stay a sheet."""
    m = sc.Model()
    out, inn = (q._b.shells(0)[0] for q in (m.sphere(3), m.sphere(1)))
    s = sc.Shape(m, _core.body([], [f for f, _ in out + inn], [], []))
    h = s.heal()
    assert h.volume == pytest.approx(4 / 3 * pi * 26, rel=1e-10) and len(h.solids) == 1
    h = m.collect(faces_of_box(m)[1:]).heal()
    assert not h.solids and len(h.edges) == 12 and "unsewn edge" not in kinds(h)


def test_heal_smooth_gap():
    """Two coplanar plates with a step: the joint misses one of them by the step, and check says so."""
    m = sc.Model()
    h = m.collect([m.rect(1, 1), m.rect(1, 1, origin=(1, 0, 1e-5))]).heal(1e-4)
    assert len(h.edges) == 7
    d = [q for q in h.check(1e-6) if q.kind == "edge off its face"]
    assert d and max(q.value for q in d) == pytest.approx(1e-5, rel=1e-3)


@pytest.mark.parametrize("off", [0, 4e-5, -4e-5, 1e-6, -1e-6, 1e-3, -1e-3])
def test_side_below_a_knife_edge(off):
    """A fillet at the foot of a boss that is a solid of its own runs out to nothing on the plane of the plate: below its rim both faces are equally near."""
    m = sc.Model()
    s = m.box(40, 40, 5).fragment(m.cylinder(6, 8, origin=(20, 20, 5)))
    b = s.fillet(3, [e for e in s.edges if abs(e.midpoint[2] - 5) < 1e-9 and abs(np.hypot(e.midpoint[0] - 20, e.midpoint[1] - 20) - 6) < 1e-9])
    plate, boss = sorted(b.solids, key=lambda t: t.bbox[0][2])
    a = np.random.default_rng(1).uniform(0, 2 * pi, 50)
    x = np.stack([20 + (9 + off) * np.cos(a), 20 + (9 + off) * np.sin(a), np.full(50, 3.5)], 1)
    assert np.allclose(plate.distances(x).value, -1.5, atol=1e-9)
    assert np.allclose(boss.distances(x).value, 1.5, atol=1e-6)


@pytest.mark.parametrize("kind", ["torus", "strip", "revolved"])
def test_neighbours_of_a_blend_that_cross_it_again(kind):
    """A round face and a cone or plane from one of its borders: a line from the start of an arc at the angle b to its tangent meets it again at the angle 2 b, or never."""
    count = [0, 0]
    for k in range(60):
        g = np.random.default_rng(k)
        m, r, R, a, turn = sc.Model(), g.uniform(.2, 1), g.uniform(1.6, 3), g.uniform(-3, 3), g.uniform(.6, 1.8)
        b, L = [0, g.uniform(.03, .8), -g.uniform(.03, .8)][k % 3], g.uniform(.3, .5)*r + g.uniform(0, .5)
        crosses = b > 0 and 2*b < turn and 2*r*math.sin(b) < L
        if b > 0 and min(abs(2*b - turn), abs(2*r*math.sin(b) - L)) < .03:
            continue
        at = lambda t, q=r: (R + q*math.cos(t), 0, q*math.sin(t))
        w = math.cos(turn/2)
        arc = m.arc(r, a, a + turn, (R, 0, 0), (0, -1, 0), (1, 0, 0)) if kind == "torus" else m.bspline([at(a), at(a + turn/2, r/w), at(a + turn)], 2, [0, 0, 0, 1, 1, 1], weights=[1, w, 1])
        t = a + math.pi/2 + b
        line = m.line(at(a), (at(a)[0] + L*math.cos(t), 0, at(a)[2] + L*math.sin(t)))
        way = (lambda q: q.extrude((0, 2, 0))) if kind == "strip" else (lambda q: q.revolve(1.9))
        s = m.collect(way(arc), way(line)).heal()
        assert len(s.edges) == 7, k                         # one is shared
        assert ("faces cross" in [d.kind for d in s.check()]) == crosses, k
        count[crosses] += 1
    assert min(count) > 5
