"""Radii given at points of edges that meet at corners."""
import itertools
import math
import numpy as np
import pytest
import structcad as sc

A = (30., 24., 18.)
R = {(0, 0): 1.5, (1, 0): 3., (1, 1): 2., (0, 1): 4.}


def top(e):
    return abs(e.point_at(.5)[2] - A[2]) < 1e-9 * A[2]


def rim(m, k=1., p=1., concave=False):
    """Block with its upper rim rounded, or a block on a plate with its foot blended; radii at the four corners."""
    a, b, h = (k * x for x in A)
    s = m.box(a, b, h) if not concave else m.box(a, b, h, origin=(0, 0, h)) + m.box(3 * a, 3 * b, h, origin=(-a, -b, 0))
    foot = lambda e: top(e) if not concave and k == 1 else abs(e.point_at(.5)[2] / k - A[2]) < 1e-9 and all(-1e-9 < x / k < y + 1e-9 for x, y in zip(e.point_at(.5), A))
    pts = list(R)
    return s.fillet([k * p * R[q] for q in pts], foot, between=[(a * i, b * j, h) for i, j in pts])


def balls(s, k=1., concave=False):
    """Largest distance of points of the blends from the definition: the ball that touches the point touches the wall and the top, and has the radius of the law at its centre."""
    a, b, h = (k * x for x in A)
    worst = 0
    for f in s.faces_with("fillet"):
        for x, n in points(f):
            z = 1 if concave else -1                        # the centre lies on this side of the point
            best = 1e300
            for ax, far in itertools.product((0, 1), (0, 1)):
                o = 1 - ax
                w, l = (x[o], n[o]) if not far else ((a, b)[o] - x[o], -n[o])       # distance from the wall, positive inside the block
                r = -w / (1 + l) if concave else w / (1 + l)                        # so that the centre x + z r n lies at the distance r from the wall
                c = x + z * r * n
                q = [(i, far) if ax == 0 else (far, i) for i in (0, 1)]
                law = k * (R[q[0]] + (R[q[1]] - R[q[0]]) * c[ax] / (a, b)[ax])
                best = min(best, max(abs(c[2] - (h + z * r)), abs(r - law)))
            worst = max(worst, best / k)
    return worst


def points(f):
    """Points of a face on a grid of its outline, with the normal of the same side as f.normal."""
    g = f.spline()
    u, v = (np.linspace(w[0], w[-1], 13)[1:-1] for w in g.knots)
    u, v = (w.ravel() for w in np.meshgrid(u, v))
    x, du, dv = np.moveaxis(g.evaluate(np.stack([u, v], axis=1), 1), 1, 0)
    n = np.cross(du, dv)
    n /= np.linalg.norm(n, axis=1)[:, None]
    i = np.argmin(np.linalg.norm(x - np.array(f.point), axis=1))
    return list(zip(x, n * np.sign(n[i] @ np.array(f.normal))))


@pytest.mark.parametrize("concave", [False, True])
@pytest.mark.parametrize("k", [1., 1e-3, 1e3])
def test_rim_with_mitres(k, concave):
    """Two blends with one radius at every corner. Each is the envelope of its balls, and they end at their common curve."""
    s = rim(sc.Model(), k, concave=concave)
    assert not s.check() and len(s.faces_with("fillet")) == 4 and balls(s, k, concave) < 1e-8
    # the cut of the four corners cannot be written down; a rim of one radius has the volume of its sections: A0 w' integrated over the height
    r = 2.
    m = sc.Model()
    e = lambda x: abs(x.point_at(.5)[2] - A[2]) < 1e-9
    c = m.box(*A).fillet([r] * 4, e, between=[(A[0] * i, A[1] * j, A[2]) for i, j in R])
    i1, i2 = r**2 * (1 - math.pi / 4), r**3 * (5 / 3 - math.pi / 2)
    assert A[0] * A[1] * A[2] - c.volume == pytest.approx(2 * (A[0] + A[1]) * i1 - 4 * i2, rel=1e-8)


@pytest.mark.parametrize("concave", [False, True])
def test_derivative(concave):
    m = sc.Model(p=1.)
    s = rim(m, p=m["p"], concave=concave)
    f = lambda p: rim(sc.Model(), p=p, concave=concave).volume
    d = (8 * (f(1.001) - f(.999)) - (f(1.002) - f(.998))) / .012
    assert s.measure()["d_measure"][0] == pytest.approx(d, rel=1e-6)


def test_all_edges():
    """A ball with the given radius sits in every corner of a block; between two of them the radius is linear in the position of the centre, so every blend is a cone."""
    a = np.array(A)
    r = {p: 1. + .5 * i for i, p in enumerate(itertools.product((0, 1), repeat=3))}
    m = sc.Model(p=1.)
    P = [tuple(a * p) for p in r]
    s = m.box(*A).fillet([m["p"] * x for x in r.values()], between=P)
    assert not s.check() and len(s.faces) == 6 + 12 + 8
    x = np.random.default_rng(1).uniform(-.2, 1.2, (3000, 3)) * a
    v = np.max(np.abs(x - a / 2) - a / 2, axis=1)           # signed distance rule of the sharp block; cut by the balls next to edges and corners
    out = v > 0
    for ax in range(3):
        i, j = [k for k in range(3) if k != ax]
        for p, q in itertools.product((0, 1), repeat=2):
            e0, e1 = ([0] * 3 for _ in range(2))
            e0[i] = e1[i] = p
            e0[j] = e1[j] = q
            e1[ax] = 1
            r0, r1 = r[tuple(e0)], r[tuple(e1)]
            y = np.abs(x - a * e0)                          # from the corner e0: the centres run from (r0, r0, r0) to (l - r1, r1, r1)
            c0, c1 = np.array([r0] * 3), np.array([a[ax] - r1, r1, r1])
            z = np.stack([y[:, ax], y[:, i], y[:, j]], axis=1)
            d, l = c1 - c0, np.linalg.norm(c1 - c0)
            t = (z - c0) @ d / l
            h = np.linalg.norm(z - c0 - t[:, None] * d / l, axis=1)
            sn = (r1 - r0) / l
            t2 = t + h * sn / math.sqrt(1 - sn * sn)        # foot on the cone around both balls
            k = np.clip(t2 / l, 0, 1)
            gap = np.linalg.norm(z - c0 - k[:, None] * d, axis=1) - r0 - k * (r1 - r0)
            # outside of the hull of both balls, on the side of the edge: behind both contact lines
            near = np.minimum(z[:, 1], z[:, 2]) < c0[1] + k * (r1 - r0)
            side = np.maximum(z[:, 1], z[:, 2]) < c0[1] + k * (r1 - r0)
            out |= near & side & (gap > 1e-9)
    assert ((np.asarray(s.distances(x).value) < 0) == ~out).all()
    f = lambda p: sc.Model().box(*A).fillet([p * x for x in r.values()], between=P).volume
    assert s.measure()["d_measure"][0] == pytest.approx((f(1.001) - f(.999)) / .002, rel=1e-5)


def test_patch_and_curved_edges():
    """A corner with convex and concave edges gets a patch; edges that end at a cut of a round rim meet at a mitre. Derivatives against rebuilt parts, and a mesh."""
    def step(p):
        m = sc.Model(p=p)
        s = m.box(20, 20, 10) + m.box(10, 10, 20)
        v = (10, 10, 10)
        E = [e for e in s.edges if any(math.dist(w.point, v) < 1e-9 for w in e.vertices)]
        P = [v] + [next(w.point for w in e.vertices if math.dist(w.point, v) > 1e-9) for e in E]
        return s.fillet([m["p"] * x for x in (1.5, 1., 2., 2.5)], E, between=P)

    def half(p):
        m = sc.Model(p=p)
        s = m.cylinder(20, 12) - m.box(99, 99, 99, origin=(8, -50, -9))
        y = math.sqrt(20**2 - 8**2)
        return s.fillet([m["p"] * x for x in (3, 1.5, 2)], lambda e: abs(e.point_at(.5)[2] - 12) < 1e-9 and abs(e.point_at(.2)[2] - 12) < 1e-9, between=[(8, y, 12), (8, -y, 12), (-20, 0, 12)])
    for make in (step, half):
        s = make(1.)
        assert not s.check()
        assert s.measure()["d_measure"][0] == pytest.approx((make(1.001).volume - make(.999).volume) / .002, rel=2e-5)
        assert s.mesh(2.5).measure() == pytest.approx(s.volume, rel=2e-3)


def test_messages():
    s = sc.Model().box(*A)
    P = [(A[0] * i, A[1] * j, A[2]) for i, j in R]
    with pytest.raises(ValueError, match=r"there is none at \(0, 24, 18\)"):
        s.fillet([1.] * 3, top, between=P[:3])
    with pytest.raises(ValueError, match="point 5 of the radius law does not lie on the edges"):
        s.fillet([1.] * 5, top, between=P + [(3, 3, 3)])
    with pytest.raises(ValueError, match="coincide"):
        s.fillet([1.] * 5, top, between=P + P[:1])
