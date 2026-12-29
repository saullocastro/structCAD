"""Faults left before the first release (review faults4)."""
import warnings
import numpy as np
import pytest
import structcad as sc
from math import cos, pi, sin, sqrt
from numpy.linalg import norm
from test_curves import check
from test_mesh import conforming, gradcheck


def many_sides(m, n, r, uneven=0., arcs=False):
    """Closed wire of n sides around the origin; uneven: sides of different length; arcs: every second side bulges outwards."""
    a = [2 * pi * (i + uneven * sin(3. * i)) / n for i in range(n)]
    p = [(r * cos(x), r * sin(x), 0) for x in a]
    if not arcs:
        return m.polyline(p, closed=True)
    E = []
    for i in range(n):
        A, B = p[i], p[(i + 1) % n]
        d = .6 / max(n, 4)
        M = ((A[0] + B[0]) / 2 + d * (B[1] - A[1]), (A[1] + B[1]) / 2 - d * (B[0] - A[0]), 0)
        E.append(m.arc3(A, M, B) if i % 2 else m.line(A, B))
    return m.wire(*E)


@pytest.mark.parametrize("n", [3, 4, 7, 10, 11, 12, 13, 16, 17, 24, 40, 64])
@pytest.mark.parametrize("uneven,arcs", [(0., False), (.2, True)])
def test_fill_with_any_number_of_sides(n, uneven, arcs):
    """12 to 16 corners ended in "singular system" with continuity 0, more than 10 were refused with continuity 1."""
    m = sc.Model()
    w = many_sides(m, n, .5, uneven, arcs)
    s = m.fill(w)
    assert len(s.faces) == n and s.area == pytest.approx(m.face(w).area, rel=1e-10)
    hole = m.face(w).extrude(3)
    ball, tube = m.sphere(1).sheet(), m.circle(1).extrude(4)
    for c in (0, 1):
        b = (ball - hole).fill_hole(continuity=c)
        assert len(b.solids) == 1 and (n > 17 or c or not b.check()) and b.volume == pytest.approx(4 * pi / 3, rel=(1.5e-2, 4e-3)[c])
        t = (tube - hole.rotate(pi / 2, (0, 1, 0)).translate(0, 0, 2)).fill_hole(lambda e: .3 < e.midpoint[2] < 3.7, continuity=c)
        assert t.area == pytest.approx(8 * pi, rel=(1.5e-3, 4e-4)[c])
        for q in (b, t):                                    # check() of 64 faces around one point takes 11 s: only up to 17
            assert q.info["position"] < 1e-10 and q.info["inner_angle"] < 1e-5 and (not c or q.info["angle"] < 1e-6)


@pytest.mark.parametrize("n,c", [(12, 0), (16, 1), (24, 1)])
def test_derivatives_of_a_patch_with_many_sides(n, c):
    m = sc.Model(r=.5)
    s = (m.sphere(1).sheet() - m.face(many_sides(m, n, m["r"], .2)).extrude(3)).fill_hole(continuity=c)
    check(s, 1e-8)
    M = s.mesh(.4)
    conforming(M)
    gradcheck(M)


def test_fill_says_what_many_corners_exclude():
    m = sc.Model()
    s = m.sphere(1).sheet() - m.face(many_sides(m, 12, .5)).extrude(3)
    with pytest.raises(ValueError, match="at most 8 are possible with continuity 2, 128 with continuity 1"):
        s.fill_hole(continuity=2)
    with pytest.raises(ValueError, match="inner points are possible for at most 11 corners"):
        m.fill(many_sides(m, 12, .5), points=[(0, 0, .1)])


def test_nearest_place_on_a_pipe_with_a_sharp_bend():
    """The search for the nearest place gave up after 4000 steps, without a word: 13 to 22 instead of 1, with the wrong sign, and 20 times slower."""
    m = sc.Model()
    s = m.box(19.073, 30.516, 14.56) + m.cone(1.923, 0, 11.608, origin=(10.994, 14.525, 14.56)) + m.cylinder(3.243, 16.3, origin=(1.015, 8.535, 8.301), axis=(1, 0, 0)) - m.box(12, 108, 92, origin=(10.768, -9, 7.347))
    t = 2.7075
    r = s.offset(t, joints="round")
    X = np.random.default_rng(3).uniform(r.bbox[0] - 1, r.bbox[1] + 1, (300, 3))
    old, new = (np.asarray(q.distances(X).value).ravel() for q in (s, r))
    out = old > t                                           # outside of the body the distances differ by t exactly: the nearest place of the given part is t farther
    assert out.sum() > 50 and np.abs(new[out] - old[out] + t).max() < 1e-7
    assert (new[~out] < 1e-9).all()


def test_side_of_a_place_next_to_a_ring_through_its_axis():
    """Rim of radius 3 with a round joint of 3.01: the nearest place is where the ring meets its own axis, which has no normal; `contains` said outside."""
    m = sc.Model()
    s = m.cylinder(8.923, 10.5, origin=(4.4, 6.3, 0)) - m.cylinder(3, 60, origin=(0, 0, -20))
    r = s.offset(3.01, joints="round")
    X = np.array([(x, y, z) for x in (0., .4, 1.) for y in (.2, 1.) for z in np.linspace(-1, 11, 35)])
    d = np.asarray(s.distances(X).value).ravel()
    q = np.asarray(r.distances(X).value).ravel()
    for x, a, b in zip(X, d, q):
        if abs(a - 3.01) > 1e-3:
            assert (r.contains(tuple(x)) > 0) == (a < 3.01) == (b < 0), x


def test_offset_does_not_fill_a_pocket():
    """Both walls of the pocket vanished and its corner was filled, 2.3 from any place that the offset reaches. Right or refused, but not that."""
    m = sc.Model()
    s = m.cone(11.784, 8.371, 12.882, origin=(15.232, 13.246, 0)) - m.cylinder(3.875, 90, origin=(12.337, 12.792, -27.118)) - m.cylinder(4.154, 90, origin=(23.613, 16.097, -27.118), axis=(-.123, -.147, 1)) \
        - m.box(7.705, 6.254, 90, origin=(12.091, 6.96, 3.167))
    try:
        r = s.offset(1.3013)
    except ValueError as e:
        assert "do not close near (" in str(e)
        return
    assert r.contains((14.328, 8.302, 6.539)) < 0


def normals(f):
    """Largest jump of the unit normal across the knot lines of a spline face, and the normals along its first and last line."""
    from scipy.interpolate import BSpline
    q = f.spline()
    (pu, pv), (ku, kv) = q.degrees, q.knots
    B = BSpline(ku, np.concatenate([q.points * q.weights[..., None], q.weights[..., None]], -1), pu)

    def at(u, v):
        h, hu = BSpline(kv, B(u), pv), BSpline(kv, B.derivative()(u), pv)(v)
        hv, h = h.derivative()(v), h(v)
        n = np.cross(hu[:3] - h[:3] / h[3] * hu[3], hv[:3] - h[:3] / h[3] * hv[3])
        return n / np.linalg.norm(n)
    k, V, e = np.unique(ku), np.linspace(.03, .97, 9), 1e-9
    return max([np.linalg.norm(at(x - e, v) - at(x + e, v)) for v in V for x in k[1:-1]] + [0.]), [at(k[0] + e, v) for v in V], [at(k[-1] - e, v) for v in V]


@pytest.mark.parametrize("case", ["three sections", "turned", "slopes", "ellipse"])
def test_loft_between_circle_and_spline_is_smooth(case):
    """The faces met at up to 7 degrees along the two joints, with a smaller kink inside each, and no fillet could cross them."""
    m = sc.Model(a=1.4)
    s = lambda z, turn=0.: m.spline([(m["a"] * cos(pi * i / 6 + turn), .8 * sin(pi * i / 6 + turn), z) for i in range(12)], closed=True)
    S = {"three sections": [m.circle(1), s(2), m.circle(.7, (0, 0, 4))], "turned": [m.circle(1), s(2, .3), s(3, .7)], "slopes": [m.circle(1), s(2)], "ellipse": [m.ellipse(1.5, .7), s(2), m.circle(1, (0, 0, 3))]}[case]
    b = m.loft(S, tangents=("normal", "normal") if case == "slopes" else None)
    A, B = (normals(f) for f in b.faces if "side" in f.tags)
    assert max(A[0], B[0]) < 1e-7
    assert np.abs(np.array(A[2]) - B[1]).max() < 1e-7 and np.abs(np.array(B[2]) - A[1]).max() < 1e-7
    f = b.fillet(.05, lambda e: e.midpoint[2] < 1e-9)
    assert not f.check() and 0 < b.volume - f.volume < .01
    check(b, 1e-7)


def test_step_writes_spheres_along_their_edges(tmp_path):
    """The axis of a sphere was the one of the kernel's chart. OCCT then fitted the edges in the chart of the sphere with an error of 8e-4, and the volume of a vessel head was wrong by 4e-7."""
    import re
    m = sc.Model()
    R, r, x = 100, 10, 40
    c = -sqrt((R - r)**2 - x**2)
    a = np.arcsin(x / (R - r))
    crown = lambda q, t: (q * sin(t), 0, c + q * cos(t))
    knuckle = lambda q, t: (x + q * sin(t), 0, q * cos(t))
    outer = [m.arc3(crown(R, 0), crown(R, a / 2), crown(R, a)), m.arc3(crown(R, a), knuckle(r, (a + pi / 2) / 2), (x + r, 0, 0))]
    inner = [m.arc3((x + r - 4, 0, 0), knuckle(r - 4, (a + pi / 2) / 2), crown(R - 4, a)), m.arc3(crown(R - 4, a), crown(R - 4, a / 2), crown(R - 4, 0))]
    head = m.face(m.wire(m.line(crown(R - 4, 0), crown(R, 0)), *outer, m.line((x + r, 0, 0), (x + r - 4, 0, 0)), *inner)).revolve()
    seen = 0
    for i, b in enumerate([head, m.sphere(20) + m.cylinder(7, 50, axis=(1, 0, 0)), m.sphere(20) & m.box(60, 60, 24, center=(0, 0, 0))]):
        p = str(tmp_path / f"{i}.step")
        b.export(p)
        T = {k: (n, [q for q in re.findall(r"#\d+|[-+\d.]+(?:E[-+]?\d+)?|\.[TF]\.", v)]) for k, n, v in re.findall(r"^(#\d+)=(\w+)\((.*)\);", open(p).read(), re.M)}
        at = lambda k: np.array([float(q) for q in T[k][1]])
        frame = lambda k: [at(q) for q in T[k][1]]
        for n, v in list(T.values()):
            s = [q for q in v if n == "ADVANCED_FACE" and q in T and T[q][0] == "SPHERICAL_SURFACE"]
            if not s:
                continue
            seen += 1
            o, z, _ = frame(T[s[0]][1][0])
            ends = [q for w in v if w in T and "BOUND" in T[w][0] for l in T[w][1] if l in T for q in T[l][1]]
            for q in ends:
                E = next(T[w][1] for w in T[q][1] if w in T)
                g = [w for w in E if w[0] == "#"][2]
                C, N, _ = frame(T[g][1][0])
                parallel, meridian = norm(np.cross(N, z)) < 1e-9, norm(C - o) < 1e-7 and abs(N @ z) < 1e-9
                assert parallel or meridian, "an edge of a sphere is neither a parallel nor a meridian"
        assert abs(sc.read_step(p).volume / b.volume - 1) < 1e-12
    assert seen >= 8


def test_offset_keeps_the_hollow_of_every_boss():
    """Three bosses that run into each other: the hollow of the cone was missing without a word, closed by a wide flat face on which the checks found nothing wrong. Moving the cone away from the others only changes where they overlap."""
    t, V = 2.5353283599199945, []
    for c in ((20.347, 20.5363), (20.347, 24)):
        m = sc.Model()
        s = m.box(32.5677, 30.8887, 9.9809) + m.cone(4.0458, 0, 16.9101, origin=(*c, 9.9809)) + m.cylinder(4.9968, 17.96, (15.6502, 15.8657, 9.9809)) + m.cylinder(4.2941, 12.15, (24.3169, 13.0631, 9.9809))
        r = s.offset(-t, joints="sharp")
        assert abs(s.distances([(*c, 12.5)]).value[0]) > 1.2 * t and r.contains((*c, 12.5)) == 1
        V.append(r.volume)
    assert abs(V[0] / V[1] - 1) < 1e-9                      # the hollows of the bosses do not touch each other


def said(make):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        r = make()
    return r, [str(x.message) for x in w]


def test_fragment_says_where_normals_change_sides():
    m = sc.Model(b=1.)
    a, c = m.rect(1, 1), m.rect(1, 1, origin=(2, 0, 0))
    turned = m.rect(m["b"], 1, origin=(1, -1, 0)).rotate(pi, (1, 0, 0))
    s, w = said(lambda: a | turned)
    assert len(w) == 1 and "(1, 0.5, 0)" in w[0] and "heal(orient=True)" in w[0]
    assert said(lambda: s | m.rect(1, 1, origin=(5, 5, 0)))[1] == []      # it was said before
    assert said(lambda: s.rebuild(b=1.))[1] == []
    assert len(said(lambda: m.fragment(a, turned, c))[1]) == 1
    good, w = said(lambda: s.heal(orient=True))
    assert w == [] and good.check() == [] and said(lambda: good | m.rect(1, 1, origin=(0, 1, 0)))[1] == []
    assert said(lambda: m.rect(2, 2) | m.rect(2, 2, origin=(0, -1, 0)).rotate(pi / 2, (1, 0, 0)))[1] == []       # a T has no sides
    assert said(lambda: m.box(1, 1, 1) | m.box(1, 1, 1, origin=(1, 0, 0)))[1] == []


def test_heal_of_equal_halves_does_not_depend_on_rounding():
    m = sc.Model()
    for a in np.linspace(0.1, 3, 12):                       # turned about an oblique axis, the two areas differ in their last digits only
        s = (m.rect(1, 0.7) | m.rect(1, 0.7, origin=(1, -0.7, 0)).rotate(pi, (1, 0, 0))).rotate(a, (1, 2, 3))
        z = m.rect(1, 1).rotate(a, (1, 2, 3)).faces[0].normal
        assert all(np.dot(f.normal, z) > 0.999 for f in s.heal(orient=True).faces)


def test_counterbore_that_breaks_out_of_the_side():
    m = sc.Model()
    b = m.box(20, 20, 10)
    drill = lambda s, *o: said(lambda: s.hole(2, o, counterbore=(4, 3)))
    s, w = drill(b, 17, 10, 10)
    assert len(w) == 1 and "breaks out of the side" in w[0] and "near (2" in w[0] and s.check() == []
    a = np.degrees(2 * np.arccos(3 / 4))                    # the share of the circle beyond the side
    assert abs(float(w[0].split("over ")[1].split()[0]) - a) < 3
    assert drill(m.cylinder(3.5, 10), 0, 0, 10)[1][0].count("all round") == 1
    assert drill(b, 10, 10, 10)[1] == [] and drill(b, 15.9, 10, 10)[1] == []
    assert drill(b - m.box(6, 6, 6, origin=(12, 7, 5)), 9, 10, 10)[1] == []        # opens into a pocket
    assert drill(m.cylinder(10, 40, axis=(1, 0, 0)), 20, 0, 10)[1] == []           # a flat seat on a shaft
    assert said(lambda: b.hole(2, (1, 10, 10)))[1] == []                           # a plain hole at the edge is a notch


def test_mesh_failure_says_whether_the_shape_is_sound():
    """A solid whose faces cross by 1e-3: 'the surface intersects itself, or is too coarse' left open which of the two it is, and what to do."""
    from structcad.mesh import _way_out
    m = sc.Model()
    b = m.box(2, 2, 1)
    assert _way_out(b, "nothing is selected") == ""
    assert "smaller elements" in _way_out(b, "the surface intersects itself, or is too coarse next to another part of it")
    t = _way_out(m.collect([m.cylinder(1, 4), m.cylinder(1, 4, (1.5, 0, 1))]), "surface recovery failed")
    assert "not sound" in t and "faces cross" in t and "overlap clearly or have a gap" in t
    with pytest.warns(UserWarning, match="along a line"):
        s = b + m.box(2, 2, 1, origin=(2, 2, 0))
    assert "along a line only at (2, 2, 0.5)" in _way_out(s, "surface recovery failed")
