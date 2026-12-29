"""Bent round tubes and bores into hexahedra, lengths far from the origin, damaged IGES files, outlines that cross themselves in a shell, holes that break out."""
import math
import re
import warnings

import numpy as np
import pytest

import structcad as sc
from structcad.mesh import swept_parts
from test_mesh_swept import jacobians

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


def test_length_of_straight_edges_far_from_the_origin():
    """39.999999993 instead of 40: the length was taken from points inside of the edge, whose rounding grows on the way to its ends."""
    m = sc.Model(h=30.)
    s = m.loft([m.rect(20, 40), m.rect(20, 40, origin=(0, 0, m["h"]))])
    for t in ((0, 0, 0), (1e6, -2e6, 3e5), (-3e6, 1e5, 7e6)):
        q = s.translate(t).rotate(.3, axis=(0, 0, 1))
        size = max(map(abs, t)) + 40
        assert sorted(e.length for e in q.edges) == pytest.approx([20.] * 4 + [30.] * 4 + [40.] * 4, abs=1e-12 + 8 * 2.3e-16 * size)
    one = next(e for e in s.edges if abs(e.tangent[2]) > .9)
    assert one.length == 30. or one.length == pytest.approx(30., rel=1e-15)
    assert m.line((0, 0, 0), (3, 4 * m["h"] / 30, 0)).measure()["d_measure"][0] == pytest.approx(4 * 4 / 5 / 30, rel=1e-14)


def test_damaged_iges_files_say_where(tmp_path):
    """Messages were those of Python, as "invalid literal for int() with base 10"."""
    f = str(tmp_path / "a.igs")
    m = sc.Model()
    (m.torus(3, 1) + m.cylinder(1, 5)).export(f)
    with open(f) as h:
        good = h.read().split("\n")
    rng = np.random.default_rng(3)
    at = {k: [i for i, l in enumerate(good) if l[72:73] == k] for k in "GDP"}
    said = set()

    def read(lines):
        with open(f, "w") as h:
            h.write("\n".join(lines))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                sc.Model().read_iges(f)
            except ValueError as e:                                         # no IndexError or the like
                assert str(e).startswith(("IGES: ", "import: ", "not an IGES file")), str(e)
                said.add(str(e))
    for i, j, w, text in ((at["P"][2], 5, "x", "entity .* is not a number"), (at["D"][2], 3, "z", "is no type of an entity"), (at["P"][2], 66, "?", "columns 65 to 72")):
        L = list(good)
        L[i] = L[i][:j] + w + L[i][j + 1:]
        with open(f, "w") as h:
            h.write("\n".join(L))
        with pytest.raises(ValueError, match="IGES: the file is damaged.*" + text):
            sc.Model().read_iges(f)
    for _ in range(120):
        L = list(good)
        i = int(rng.choice(at["DP"[rng.integers(2)]]))
        way = rng.integers(4)
        if way == 0:
            L[i] = L[i][:20] + " " * 20 + L[i][40:]
        elif way == 1:
            del L[i]
        else:
            j = int(rng.integers(2, 60))
            L[i] = L[i][:j] + str(rng.choice(list("x#,;9."))) + L[i][j + 1:]
        read(L)
    assert len(said) > 10


def test_check_of_two_edges_with_a_tiny_one_between_them():
    """The corner of a pocket lies 2.6e-5 beside the seam point of a ball. The two edges on both sides of that piece were said to cross, as they are nearer than the tolerance.
    All corners are well conditioned: three faces at right angles."""
    m, gap = sc.Model(), 2.6e-5
    s = m.sphere(5, (7.5, 13.2, 17.2)) - m.box(5, 2, 3, origin=(10.5, 11.2 - gap, 14.2)) + m.cylinder(2, 40, origin=(7.5, 13.2, 17.2))
    assert min(e.length for e in s.edges) == pytest.approx(gap, abs=1e-11)
    assert {d.kind for d in s.check()} == {"tiny edge"} and s.check(1e-7) == []


def test_no_corners_where_the_error_of_a_moved_seam_changes_its_sign():
    """Shell of a random part (1602743). The moved seam of the sphere was a spline, up to 8e-12 beside the circle on alternate sides. Every change of the side became a corner, two of them 3.3e-5 or 1.3e-4 apart, as rounding wanted.
    Only three points are left: both ends at the bore, and the point of the sphere where its two halves of the seam meet."""
    m = sc.Model()
    s = m.cylinder(8.437774814188968, 17.774366489622423, origin=(11.884096784294886, 10.768520105423434, 0)) - m.cylinder(4.779016030988121, 90, origin=(15.705869151645494, 8.953639685881503, -22.225633510377577))
    s = s + m.sphere(5.4695864101789216, (7.584499179905635, 13.208285263981209, 17.224151432567172)) - m.cylinder(6.11808736145182, 90, origin=(11.326545531062227, 11.513618659257729, -22.225633510377577))
    r = s.shell(1.202812099374958, [next(f for f in s.faces if f.type == "plane" and f.normal[2] < -.9)])
    c, inner = np.array((7.584499179905635, 13.208285263981209, 17.224151432567172)), 5.4695864101789216 - 1.202812099374958
    seam = [e for e in r.edges if all(abs(q[2] - c[2]) < 1e-9 and abs(np.linalg.norm(np.array(q) - c) - inner) < 1e-9 for q in map(e.point_at, (0., .4, 1.)))]
    bore, grown = np.array((11.326545531062227, 11.513618659257729)), 6.11808736145182 + 1.202812099374958                # both ends: where the circle of the seam meets that of the bore
    d = np.linalg.norm(bore - c[:2])
    half = math.acos((d * d + inner * inner - grown * grown) / (2 * d * inner))
    assert len(seam) == 2 and sum(e.length for e in seam) == pytest.approx(inner * (2 * math.pi - 2 * half), rel=1e-11)
    assert r.volume == pytest.approx(1428.914135014308, rel=1e-12)                                                      # integral of the lengths of vertical lines, by Gauss points between the circles
    assert r.check() == [] and r.check(1e-7) == []
    assert r.mesh(3.).measure() == pytest.approx(r.volume, rel=1e-2)


def test_no_point_inside_of_a_straight_corner_line():
    """Shell of a random part: the corner line of two parallel bores kept two points in its middle, 2.3e-13 beside one of the bores, which were joined in the build with fused multiply-add."""
    m = sc.Model()
    s = m.cylinder(6.2823124251222335, 13.810427398677056, origin=(8.57905103152093, 10.441973477046856, 0)) - m.cylinder(3.288968184630999, 90, origin=(3.7203485337791093, 11.704670232934992, -22.225633510377577))
    s = s + m.sphere(4.740996919196979, (9.577557260077851, 12.27071708935348, 9.200423793270078)) - m.cylinder(2.3044870203754897, 90, origin=(7.490083804891987, 9.49422874338742, -22.225633510377577))
    r = s.shell(.5771581034167079, [next(f for f in s.faces if f.type == "plane" and f.normal[2] < -.9)])
    ends = {}
    for e in r.edges:
        for t in (0., 1.):
            ends.setdefault(tuple(np.round(e.point_at(t), 7)), []).append(e.type)
    assert ["line", "line"] not in ends.values() and r.check() == []


def test_a_rim_that_ripples_about_a_circle_gives_no_corners():
    """A disk in a ball. Its rim, a spline, runs up to 6e-7 beside the ball, less than the tolerance, and changes the side ten times: 34 edges instead of 4."""
    m = sc.Model()
    rim = [((5 + 4e-7 * math.sin(5 * t)) * math.cos(t), (5 + 4e-7 * math.sin(5 * t)) * math.sin(t), 1.) for t in np.arange(100) * math.pi / 50]
    b = m.sphere(math.sqrt(26)).fragment(m.face(m.spline(rim, closed=True)))
    assert (len(b.solids), len(b.faces), len(b.edges)) == (1, 4, 4)


@pytest.mark.parametrize("h, crosses", [(.7654321, False), (-3., True)])
def test_a_real_crossing_beside_a_tiny_edge_is_found(tmp_path, h, crosses):
    """Line, edge of 8e-6 (less than the tolerance) and spline; a control point in the file is moved across the line."""
    m = sc.Model()
    w = m.wire(m.line((0, 0, 0), (10, 0, 0)), m.line((10, 0, 0), (10, 8e-6, 0)), m.bspline([(10, 8e-6, 0), (8, .7654321, 0), (4, 3, 0), (0, 3, 0)], 3), m.line((0, 3, 0), (0, 0, 0)))
    f = tmp_path / "a.step"
    m.face(w).export(f)
    t = f.read_text()
    assert t.count(".7654321") == 1
    f.write_text(re.sub(r"0?\.7654321\d*", repr(h), t))
    assert ("outline crosses itself" in {d.kind for d in sc.read_step(f).check()}) == crosses


@pytest.mark.parametrize("size, turn", [(1, 0), (1e-3, .7), (1e3, .7)])
def test_holes_that_break_out_of_the_side(size, turn):
    """An opening of less than 2 degrees of a counterbore, one of a countersink or of a plain hole gave no warning; holes that are meant to be open give none."""
    m, u, half = sc.Model(), size, math.pi / 2
    k = np.array([1, 2, 3]) / math.sqrt(14)
    move = lambda p: tuple(np.array(p) * math.cos(turn) + np.cross(k, p) * math.sin(turn) + k * (k @ np.array(p)) * (1 - math.cos(turn)))
    b = m.box(20 * u, 20 * u, 10 * u)

    def drill(s, x, y, **kw):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            (s.rotate(turn, axis=(1, 2, 3)) if turn else s).hole(2 * u, move((x * u, y * u, 10 * u)), axis=move((0, 0, -1)), **kw)
        return [str(q.message) for q in w if "breaks out" in str(q.message)]
    sink, bore = dict(countersink=(3 * u, half)), dict(counterbore=(4 * u, 3 * u))
    for R, kw, what, D in ((2, {}, "wall", (1.9999, 1.99, 1.9, 1.5)), (3, sink, "countersink", (2.999, 2.99, 2.5, 2.2)), (4, bore, "counterbore", (3.9999, 3.99, 3.5))):
        for d in D:
            w = drill(b, 20 - d, 10, **kw)
            assert len(w) == 1 and f"the {what} of radius" in w[0], (what, d, w)
            assert float(w[0].split("over ")[1].split()[0]) == pytest.approx(math.degrees(2 * math.acos(d / R)), rel=.06)
    at = np.array([float(q) for q in drill(b, 18.1, 10)[0].split("near (")[1].split(")")[0].split(",")]) / u
    assert np.allclose(at, np.array(move((20.1 * u, 10 * u, 5 * u))) / u, atol=.02)
    cut = lambda x, y, z, dx, dy, dz: b - m.box(dx * u, dy * u, dz * u, origin=(x * u, y * u, z * u))
    slit, groove = cut(10, 9.85, 0, 10, .3, 10), cut(12, 9.75, 9, 8, .5, 1)
    quiet = [drill(b, 10, 10), drill(b, 18, 10), drill(b, 19, 10), drill(b, 20, 10), drill(b, 20, 20),                       # inside, touching, notches
             drill(b, 10, 10, **sink), drill(b, 17, 10, **sink), drill(b, 16, 10, **bore),
             drill(slit, 10, 10), drill(slit, 10, 10, **sink), drill(cut(10, 8, 0, 10, 4, 10), 10, 10), drill(cut(11.5, 9, 0, 9, 2, 10), 10, 10),      # slits, a slot as wide as the hole
             drill(groove, 10, 10), drill(groove, 10, 10, **sink), drill(b - m.cylinder(2 * u, 10 * u, origin=(13.5 * u, 10 * u, 0)), 10, 10)]       # a groove, another hole
    assert quiet == [[]] * len(quiet)


def test_hexahedra_in_a_thin_bent_wall():
    """The nodes of the second side of the wall were set from its outline alone and slid sideways on the torus: the smallest scaled Jacobian was 0.01 to 0.05. Median of a few sizes."""
    m = sc.Model(r=5.)
    bar = m.sweep(m.disk(m["r"], normal=(1, 0, 0), xdir=(0, math.cos(.4), math.sin(.4))), m.wire(*PATHS["L"](m)))
    oval = lambda X: np.c_[0 * X[:, 0], .06 * X[:, 1], -.06 * X[:, 2]]
    half = bar.sheet([next(f for f in bar.faces if f.type == "torus")])
    for s in (half.thicken(.5), half.deformed(oval).thicken(.5)):
        least = [jacobians(s.mesh(h, element="hex")).min() for h in (2., 1.7, 1.4, 1.2, 1.)]
        assert np.median(least) > .35 and min(least) > 0
