"""Bent round tubes and bores into hexahedra, lengths far from the origin, damaged IGES files, outlines that cross themselves in a shell, holes that break out."""
import math
import warnings

import numpy as np
import pytest

import structcad as sc
from structcad.mesh import swept_parts

H = math.sqrt(.5)
PATHS = {                                                                  # length and pieces of each
    "L": lambda m: (m.line((0, 0, 0), (40, 0, 0)), m.arc3((40, 0, 0), (40 + 15 * H, 15 - 15 * H, 0), (55, 15, 0))),
    "U": lambda m: (m.line((0, 0, 0), (40, 0, 0)), m.arc3((40, 0, 0), (55, 15, 0), (40, 30, 0)), m.line((40, 30, 0), (0, 30, 0))),
    "S": lambda m: (m.line((0, 0, 0), (30, 0, 0)), m.arc3((30, 0, 0), (30 + 20 * H, 20 - 20 * H, 0), (50, 20, 0)), m.arc3((50, 20, 0), (70 - 20 * H, 20 + 20 * H, 0), (70, 40, 0)), m.line((70, 40, 0), (100, 40, 0))),
    "3D": lambda m: (m.line((0, 0, 0), (30, 0, 0)), m.arc3((30, 0, 0), (30 + 20 * H, 20 - 20 * H, 0), (50, 20, 0)), m.arc3((50, 20, 0), (50, 20 + 15 * H, 15 - 15 * H), (50, 35, 15)), m.line((50, 35, 15), (50, 35, 50))),
}
LENGTH = {"L": 40 + 7.5 * math.pi, "U": 80 + 15 * math.pi, "S": 60 + 20 * math.pi, "3D": 65 + 17.5 * math.pi}


def section(m, kind, angle):
    """Round section with its seam at an angle, and its area, d(area)/dr and length of its outline for r = 5."""
    r, on = m["r"], dict(normal=(1, 0, 0), xdir=(0, math.cos(angle), math.sin(angle)))
    if kind == "bar":
        return m.disk(r, **on), (25 * math.pi, 10 * math.pi, 10 * math.pi)
    if kind == "tube":
        return m.disk(r, **on) - m.disk(.7 * r, **on), (12.75 * math.pi, 5.1 * math.pi, 17 * math.pi)
    if kind == "bore":
        return m.rect(15, 15, center=(0, 0, 0), normal=(1, 0, 0), xdir=(0, 1, 0)) - m.disk(r, **on), (225 - 25 * math.pi, -10 * math.pi, 60 + 10 * math.pi)
    s = m.face(m.ellipse(r, .6 * r, **on))
    return s, (15 * math.pi, 6 * math.pi, sum(e.length for e in s.edges))


def hexes(p, volume, h=2.5):
    """Mesh of hexahedra with a positive volume in every corner, no node twice."""
    M = p.mesh(h, element="hex")
    assert set(M.cells) <= {"hex8", "wedge6"} and M.n_inverted == 0 and M.measure() == pytest.approx(volume, rel=.03)
    X, c = M.nodes, M.cells["hex8"]
    for i, a, b, d in ((0, 1, 3, 4), (1, 2, 0, 5), (2, 3, 1, 6), (3, 0, 2, 7), (4, 7, 5, 0), (5, 4, 6, 1), (6, 5, 7, 2), (7, 6, 4, 3)):
        assert (np.einsum("ij,ij->i", np.cross(X[c[:, a]] - X[c[:, i]], X[c[:, b]] - X[c[:, i]]), X[c[:, d]] - X[c[:, i]]) > 0).all()
    assert len(np.unique((X / np.ptp(X)).round(9), axis=0)) == len(X)
    return M


def test_no_point_on_a_common_circle_that_no_part_needs():
    """The surfaces of a cylinder and a torus cross in a second curve that meets their common circle twice, outside of the faces: two vertices were made there."""
    m = sc.Model(r=5.)
    s = m.sweep(section(m, "bar", 0)[0], m.wire(*PATHS["L"](m)))
    half = m.box(40, 100, 100, origin=(0, -50, -50))
    p = (s & half).fragment(s - half)
    assert sorted(len(f.edges) for b in p.solids for f in b.faces) == [2] * 4 + [4] * 4
    for a, b in ((0, .4), (math.pi / 2, .7), (.5, 1.3)):                    # parts made one by one: the points of both seams, and no others
        x = m.sweep(section(m, "bar", a)[0], PATHS["L"](m)[0])
        y = m.sweep(section(m, "bar", b)[0].translate((40, 0, 0)), PATHS["L"](m)[1])
        f = x.fragment(y)
        at = {round(math.degrees(math.atan2(q[2], q[1])) % 180, 6) for e in f.edges for q in (e.point_at(0.), e.point_at(1.)) if abs(q[0] - 40) < 1e-7}
        assert at == {round(math.degrees(a), 6), round(math.degrees(b), 6)}
        hexes(swept_parts(f), x.volume + y.volume)


def test_a_point_that_is_needed_stays():
    """The torus on the inner side of the same circle, folded back over the cylinder: there the second curve lies in both faces."""
    m = sc.Model()
    a = m.cylinder(5, 40, axis=(1, 0, 0))
    b = m.sweep(m.disk(5, normal=(-1, 0, 0), center=(40, 0, 0)), m.arc3((40, 0, 0), (40 - 15 * H, 15 - 15 * H, 0), (25, 15, 0)))
    both, inner = a.fragment(b), a & b
    assert both.volume == pytest.approx(a.volume + b.volume - inner.volume, rel=1e-9) and 0 < inner.volume < b.volume
    assert any(abs(q[0] - 40) < 1e-6 and abs(abs(q[2]) - 5) < 1e-6 for e in both.edges for q in (e.point_at(0.), e.point_at(1.)))


@pytest.mark.parametrize("path", PATHS)
@pytest.mark.parametrize("kind", ["bar", "tube", "ellipse", "bore"])
def test_bent_tubes_into_hexahedra(path, kind):
    """Refused in most directions of the section; the seam at the top (90 degrees) is a case of its own."""
    for k, (angle, turn, size) in enumerate(((0, 0, 1), (.3, .7, 1e-3), (math.pi / 2, 0, 1), (2.5, 2, 1e3))):
        m = sc.Model(r=5.)
        q, (area, slope, rim) = section(m, kind, angle)
        s = m.sweep(q, m.wire(*PATHS[path](m))).rotate(turn, axis=(1, 2, 3))
        s = s if size == 1 else s.scale(size)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            p = swept_parts(s)
        V, L = area * LENGTH[path] * size**3, LENGTH[path]
        assert len(p.solids) == len(PATHS[path](m)) and p.volume == pytest.approx(V, rel=1e-11)
        assert s.area == pytest.approx((rim * L + 2 * area) * size**2, rel=1e-11)
        assert p.measure()["d_measure"][0] == pytest.approx(slope * L * size**3, rel=1e-9)
        assert not [d for d in p.check() if d.kind != "crowded edge"]
        M = hexes(p, V, 2.5 * size)
        if k == 1:
            r = section(sc.Model(r=5.3), kind, angle)[0].area
            assert p.rebuild(r=5.3).volume == pytest.approx(r * L * size**3, rel=1e-11)
            J, e = M.sensitivity("r"), 1e-5
            assert np.allclose((M.morph(r=5 + e) - M.morph(r=5 - e)) / 2 / e, J, atol=1e-6 * size)
            off = [abs(p.mesh(3 * size / 2**i, element="hex", angle=.8 / 2**i).measure() / V - 1) for i in range(3)]
            assert off[1] < off[0] / 1.8 and off[2] < off[1] / 1.8


@pytest.mark.parametrize("kind", ["bar", "tube", "ellipse", "bore"])
def test_any_division_of_a_u_bend(kind):
    m = sc.Model(r=5.)
    s = m.sweep(section(m, kind, .3)[0], m.wire(*PATHS["U"](m)))
    for o, n in (((20, 0, 0), (1, .3, .1)), ((55, 15, 0), (0, 1, 0)), ((40, 15, 0), (1, 1, 0)), ((0, 0, 0), (0, 0, 1)), ((40, 0, 0), (1, 0, 0))):
        half = m.cylinder(300, 300, origin=o, axis=n)
        p = swept_parts((s & half).fragment(s - half))
        assert p.volume == pytest.approx(s.volume, rel=1e-11)
        hexes(p, s.volume)


def test_deformed_tube_with_a_thickness():
    """Its ends have two faces each, which are not plane and cannot be joined: refused. Also the deformed solid."""
    m = sc.Model(t=.5)
    bent = lambda X: np.c_[0 * X[:, 0], 1e-3 * X[:, 0]**2, .1 * np.sin(X[:, 0] / 10)]
    tube = m.cylinder(5, 40, axis=(1, 0, 0)).sheet("side")
    for s in (tube.deformed(bent).thicken(m["t"]), tube.thicken(m["t"]).deformed(bent)):
        p = swept_parts(s)
        assert len(p.solids) == 2 and p.volume == pytest.approx(s.volume, rel=1e-12)
        assert p.measure()["d_measure"][0] == pytest.approx(s.measure()["d_measure"][0], rel=1e-9)
        hexes(p, s.volume, 2.)
    assert p.rebuild(t=.4).volume == pytest.approx(s.rebuild(t=.4).volume, rel=1e-12)
