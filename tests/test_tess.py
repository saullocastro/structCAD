"""Display triangulation: closed, unfolded, within the deflection on dense points of closed formulas, few triangles, derivatives of the nodes."""
from collections import Counter
from math import cos, pi, sin, sqrt
import numpy as np
import pytest
import structcad as sc


def closed(F):
    """Every side is used once in each direction."""
    t = F.triangles
    c = Counter(map(tuple, np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]).tolist()))
    return all(k == 1 and c.get(e[::-1]) == 1 for e, k in c.items())


def unfolded(F):
    for _, t, v, N in F.faces:
        P = F.nodes[v][t]
        n = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
        if not (np.einsum("ij,ikj->ik", n, N[t]) > 0).all() or not np.allclose(np.linalg.norm(N, axis=1), 1, atol=1e-12):
            return False
    return True


def volume(F):
    X = F.nodes - F.nodes.mean(0)
    a, b, c = X[F.triangles].transpose(1, 0, 2)
    return np.einsum("ij,ij->", a, np.cross(b, c)) / 6


def area(F):
    a, b, c = F.nodes[F.triangles].transpose(1, 0, 2)
    return np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() / 2


def dense(F, n=12):
    i, j = np.meshgrid(range(n + 1), range(n + 1))
    w = np.c_[i.ravel(), j.ravel(), n - i.ravel() - j.ravel()][(i + j <= n).ravel()] / n
    return np.einsum("wk,tkj->twj", w, F.nodes[F.triangles]).reshape(-1, 3)


def off_ring(P, R, r):
    return abs(np.hypot(np.hypot(P[:, 0], P[:, 1]) - R, P[:, 2]) - r)


@pytest.mark.parametrize("k", [1e-3, 1, 1e3])
@pytest.mark.parametrize("d", [.05, .004, .0004])
def test_deflection_against_closed_formulas(k, d):
    m = sc.Model()
    for s, off in ((m.sphere(k), lambda P: abs(np.linalg.norm(P, axis=1) - k)), (m.torus(3 * k, k), lambda P: off_ring(P, 3 * k, k)),
                   (m.cylinder(k, 5 * k), lambda P: np.minimum(abs(np.hypot(P[:, 0], P[:, 1]) - k), np.minimum(abs(P[:, 2]), abs(P[:, 2] - 5 * k)))),
                   (m.cone(k, 0, 2 * k), lambda P: np.minimum(abs(np.hypot(P[:, 0], P[:, 1]) - k + P[:, 2] / 2) * 2 / sqrt(5), abs(P[:, 2])))):
        F = s.tessellate(d * k, angle=1.0)
        far = off(dense(F, 8)).max()
        assert closed(F) and unfolded(F) and F.deviation <= d * k * (1 + 1e-9)
        assert far <= F.deviation * (1 + 1e-9) + 1e-12 * k and far > .3 * F.deviation      # a bound, and a close one
        assert abs(volume(F) - s.volume) < d * k * area(F)


@pytest.mark.parametrize("make", [lambda m: m.sphere(1), lambda m: m.torus(3, 1), lambda m: m.cone(2, 1, 3), lambda m: m.torus(3, 1) - m.box(9, 9, 3, origin=(-4, .4, -.3)),
                                  lambda m: m.face(m.wire(m.spline([(1, 0, 0), (1.6, 0, 1), (.8, 0, 2)]), m.line((.8, 0, 2), (0, 0, 2)), m.line((0, 0, 2), (0, 0, 0)), m.line((0, 0, 0), (1, 0, 0)))).revolve()],
                         ids=["sphere", "torus", "cone", "cut torus", "spline"])
def test_volume_and_area_converge_with_the_deflection(make):
    """The errors are of the order of the deflection, that is the square of the sides, and the number of triangles of its inverse."""
    s = make(sc.Model())
    V, A = s.volume, sum(f.area for f in s.faces)
    d = np.array([.02, .005, .00125, .0003125])
    F = [s.tessellate(x, angle=1.0) for x in d]
    for e in ([abs(volume(f) / V - 1) for f in F], [abs(area(f) / A - 1) for f in F]):
        assert np.polyfit(np.log(d), np.log(e), 1)[0] == pytest.approx(1, abs=.2)
    order = np.polyfit(np.log(d), np.log([len(f.triangles) for f in F]), 1)[0]
    assert order == pytest.approx(-.5 if all(f.type in ("plane", "cone", "cylinder") for f in s.faces) else -1, abs=.25)


def test_counts_and_inner_points():
    """Planes, cylinders and cones get no inner points; a drilled plate has the least possible number of triangles."""
    m = sc.Model()
    assert len(m.box(1, 2, 3).tessellate().triangles) == 12
    s = m.box(10, 10, 1) - m.cylinder(1, 1, origin=(3, 3, 0)) - m.cone(2, 1, 1, origin=(7, 7, 0))
    F = s.tessellate(.01)
    on = np.unique(np.concatenate(list(F.edges.values())))
    assert len(on) == len(F.nodes) and closed(F) and unfolded(F)
    assert len(F.triangles) == 2 * len(F.nodes) - 4 * (1 - 2)       # Euler: V - E + T = 2 (1 - g) with g = 2 holes, 2 E = 3 T
    n = pi / np.arccos(1 - .001)                                    # sides of the polygon that is d off a circle
    assert len(m.cylinder(1, 5).tessellate(.001, 1).triangles) <= 4 * np.ceil(n) + 4


@pytest.mark.parametrize("name, make", [
    ("thin washer", lambda m: m.cylinder(1, 1e-4) - m.cylinder(.999, 1e-4)), ("thin shell", lambda m: m.sphere(1) - m.sphere(.9999)), ("needle", lambda m: m.cone(1e-3, 0, 1)),
    ("hole that touches a side", lambda m: m.box(4, 4, 1) - m.cylinder(1, 1, origin=(1 + 1e-6, 2, 0))), ("holes that almost touch", lambda m: m.box(9, 4, 1) - m.cylinder(1, 1, origin=(3, 2, 0)) - m.cylinder(1, 1, origin=(5 + 1e-5, 2, 0))),
    ("tangent", lambda m: m.box(4, 2, 1) + m.cylinder(1, 1, origin=(4, 1, 0))), ("off the axis", lambda m: m.cylinder(1, 4) - m.cylinder(.99, 6, origin=(.0099, 0, -1))),
    ("tip cut open", lambda m: m.cone(2, 0, 3) - m.box(1, 1, 9, origin=(.01, .01, -1))), ("pole cut open", lambda m: m.sphere(1) - m.box(2, 2, 2)),
    ("fillets", lambda m: m.box(4, 3, 2).fillet(.4)), ("crossed pipes", lambda m: m.cylinder(1, 6, origin=(0, 0, -3)) + m.cylinder(1, 6, origin=(-3, 0, 0), axis=(1, 0, 0)))])
def test_hard_shapes(name, make):
    s = make(sc.Model())
    size = np.linalg.norm(np.subtract(*s.bbox))
    for q in (s, s.mirror((1, 2, 3))):                      # mirrored: faces are used from the other side
        for d in (1e-2, 1e-3, 1e-4):
            F = q.tessellate(d * size)
            assert closed(F) and unfolded(F) and F.deviation <= d * size * (1 + 1e-9)
            assert abs(volume(F) - q.volume) <= d * size * area(F)


def test_sheets_and_reversed_faces():
    m = sc.Model()
    for s in (m.disk((0, 0, 0), 1), m.nurbs_face([[(x, y, sin(x) * cos(y)) for y in range(5)] for x in range(5)])):
        a, b = s.tessellate(), s.mirror((0, 0, 1)).tessellate()
        assert unfolded(a) and unfolded(b) and area(a) == pytest.approx(s.area, rel=1e-2)
    s = m.box(1, 1, 1).fragment(m.box(1, 1, 1, origin=(1, 0, 0)))      # the common face is used by both solids
    F = s.tessellate()
    assert len(F.nodes) == 12 and len(F.triangles) == 24 and volume(F) == pytest.approx(2)


def test_offset_of_a_spline_is_measured():
    m = sc.Model()
    s = m.nurbs_face([[(x, y, .4 * sin(x) * cos(y)) for y in range(5)] for x in range(5)]).thicken(.2)
    for d in (.02, .002):
        F = s.tessellate(d, angle=1.0)
        far = 0
        for f, t, v, _ in F.faces:
            P = np.einsum("wk,tkj->twj", [[1 / 3] * 3, [.5, .5, 0], [0, .5, .5], [.5, 0, .5], [.6, .2, .2], [.2, .6, .2], [.2, .2, .6]], F.nodes[v][t]).reshape(-1, 3)
            far = max(far, np.linalg.norm(sc._core.surface_points(m._m, f, P)[1] - P, axis=1).max())
        assert closed(F) and unfolded(F) and far <= d * 1.02


def test_derivatives_of_the_nodes():
    m = sc.Model(r=1.0, a=3.0, h=2.0)
    s = m.box(m["a"], 3, m["h"]) - m.cylinder(m["r"], m["h"], origin=(1.5, 1.5, 0)) + m.sphere(m["r"], (m["a"] + 3, 0, 0)) + m.torus(m["a"], m["r"] / 2, center=(0, 12, 0))
    F = s.tessellate(.02)
    M, e = F.mesh, 1e-5
    assert np.array_equal(M.nodes, F.nodes) and {f: len(t) for f, t, _, _ in F.faces} == {f.index: len(M.cells_of(f)["tri3"]) for f in s.faces}
    for q in "rah":
        g = F.sensitivity(q)
        p = m._m.param_values[list(m._m.param_names).index(q)]
        fd = (M.morph(**{q: p + e}) - M.morph(**{q: p - e})) / (2 * e)
        assert abs(g - fd).max() < 1e-7 and abs(g).max() > .1
    b = np.unique(F.edges[next(x.index for x in s.edges if x.type == "circle" and abs(x.length - pi) < 1e-9)])      # rim of the hole: moves along its radius
    x = F.nodes[b] - [1.5, 1.5, 0]
    assert np.allclose(F.sensitivity("r")[b][:, :2], x[:, :2], atol=1e-9)
    with pytest.raises(ValueError):
        F.sensitivity("q")


def test_refusals_and_defaults(tmp_path):
    m = sc.Model()
    s = m.sphere(1)
    for k in (dict(deflection=0), dict(deflection=-1), dict(angle=0), dict(deflection=float("nan"))):
        with pytest.raises(ValueError, match="positive"):
            s.tessellate(**k)
    with pytest.raises(ValueError, match="neither solids nor sheets"):
        m.circle((0, 0, 0), 1).tessellate()
    assert s.tessellate().deviation <= 2 * sqrt(3) / 500 * 1.02
    with pytest.raises(ValueError, match="either size or deflection"):
        s.export(str(tmp_path / "a.stl"), size=1, deflection=1)


def test_stl_is_closed_and_keeps_the_deflection(tmp_path):
    p = tmp_path / "a.stl"
    m = sc.Model()
    s = m.sphere(2) - m.cylinder(1, 6, origin=(0, 0, -3))
    for k in (dict(deflection=.01), dict(size=.5), {}):
        s.export(str(p), **k)
        a = np.frombuffer(p.read_bytes()[84:], dtype=[("n", "<f4", 3), ("p", "<f4", (3, 3)), ("a", "<u2")])
        P = a["p"].astype(float)
        n = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
        assert (np.einsum("ij,ij->i", n, a["n"]) > 0).all() and np.einsum("ij,ij->", P[:, 0], n) / 6 == pytest.approx(s.volume, rel=.02)
        c = Counter(tuple(sorted((bytes(q[i]), bytes(q[(i + 1) % 3])))) for q in a["p"] for i in range(3))
        assert set(c.values()) == {2}
        if "deflection" in k:
            C = P.mean(1)
            assert np.minimum(abs(np.linalg.norm(C, axis=1) - 2), abs(np.hypot(C[:, 0], C[:, 1]) - 1)).max() <= .01 + 1e-6
