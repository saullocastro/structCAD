"""IGES import: small files written here entity by entity, with volumes and areas known in closed form."""
import os
from math import asinh, cosh, pi, sinh, sqrt
import numpy as np
import pytest
import structcad as sc


class File:
    """Minimal IGES writer; add() returns the pointer of the new entity."""

    def __init__(self, unit=2, name="MM", delimiters=True):
        self.ents, self.unit, self.name, self.delimiters = [], unit, name, delimiters

    def add(self, t, *par, form=0, m=0, status="00000000", label=""):
        self.ents.append((t, par, form, m, status, label))
        return 2 * len(self.ents) - 1

    def write(self, path):
        """Write the file and return its path."""
        def text(v):
            return f"{len(v)}H{v}" if isinstance(v, str) else str(v) if isinstance(v, (int, np.integer)) else f"{float(v):.15G}".replace("E", "D")
        g = ("1H,,1H;," if self.delimiters else ",,") + f"4Htest,8Htest.igs,4Hhand,1H1,32,38,6,308,15,4Hpart,1.,{self.unit},{len(self.name)}H{self.name},1,0.01,15H20261223.120000,1.D-7,100.,2Hme,2Hus,11,0,15H20261223.120000;"
        out = [f"{'made by the tests':<72}S{1:7d}"] + [f"{g[i:i + 72]:<72}G{k + 1:7d}" for k, i in enumerate(range(0, len(g), 72))]
        D, P = [], []
        for k, (t, par, form, m, st, label) in enumerate(self.ents):
            q = [str(t)] + [text(v) for v in par]
            lines, l = [], ""
            for i, v in enumerate(q):
                v += ";" if i + 1 == len(q) else ","
                if len(l) + len(v) > 64:
                    lines.append(l)
                    l = ""
                l += v
            lines.append(l)
            d = 2 * k + 1
            D.append(f"{t:8d}{len(P) + 1:8d}{0:8d}{0:8d}{0:8d}{0:8d}{m:8d}{0:8d}{st}D{d:7d}")
            D.append(f"{t:8d}{0:8d}{0:8d}{len(lines):8d}{form:8d}{'':16}{label:>8}{0:8d}D{d + 1:7d}")
            P += [f"{x:<64}{d:8d}P{len(P) + i + 1:7d}" for i, x in enumerate(lines)]
        G = len(out) - 1
        out += D + P + [f"S{1:7d}G{G:7d}D{len(D):7d}P{len(P):7d}{'':40}T{1:7d}"]
        path.write_text("\n".join(out) + "\n")
        return str(path)

    # shorthands
    def line(self, a, b, **k):
        """Line (110)."""
        return self.add(110, *map(float, a), *map(float, b), **k)

    def loop(self, X, **k):
        """Closed polygon as a composite curve (102)."""
        return self.add(102, len(X), *[self.line(a, b) for a, b in zip(X, X[1:] + X[:1])], **k)

    def plane(self, X):
        """Plane (108) through the first three points."""
        n = np.cross(np.subtract(X[1], X[0]), np.subtract(X[2], X[1])).astype(float)
        return self.add(108, *n, float(n @ np.array(X[0], float)), 0, 0., 0., 0., 0.)

    def flat(self, X, m=0, label=""):
        """Plane trimmed by a polygon."""
        s = self.plane(X)
        return self.add(144, s, 1, 0, self.add(142, 0, s, 0, self.loop(X), 2), m=m, label=label)

    def turn(self, R, t=(0, 0, 0)):
        """Rotation and translation (124)."""
        R = np.asarray(R, float)
        return self.add(124, *[v for i in range(3) for v in (*R[i], float(t[i]))])


def box(a, b, c, o=(0, 0, 0)):
    """The six sides of a box as polygons with outward normals."""
    p = [[o[0] + x * a, o[1] + y * b, o[2] + z * c] for z in (0, 1) for y in (0, 1) for x in (0, 1)]
    return [[p[i] for i in f] for f in ((0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5))]


@pytest.mark.parametrize("unit, name, k", [(2, "MM", 1.0), (1, "IN", 25.4), (6, "M", 1000.0)])
def test_trimmed_planes_are_sewn_to_a_solid(tmp_path, unit, name, k):
    """Six trimmed planes in three units, with outlines in either direction, become one box; volume in mm and m."""
    f = File(unit, name, delimiters=unit != 1)
    for i, X in enumerate(box(1, 2, 3)):
        f.flat(X if i % 2 else X[::-1], label=f"F{i}")      # the direction of an outline is free
    s = sc.Model().read_iges(f.write(tmp_path / "a.igs"))
    assert len(s.solids) == 1 and len(s.faces) == 6 and len(s.edges) == 12
    assert s.volume == pytest.approx(6 * k**3, rel=1e-12)
    m = sc.Model().read_iges(f.write(tmp_path / "a.igs"), units="m")
    assert m.volume == pytest.approx(6 * k**3 * 1e-9, rel=1e-12)


def test_open_shell_stays_a_sheet_and_neighbours_may_be_longer(tmp_path):
    """Three sides of a cube stay a sheet of area 3; a side in two halves is sewn to undivided neighbours."""
    f = File()
    for X in box(1, 1, 1)[:3]:
        f.flat(X)
    s = sc.Model().read_iges(f.write(tmp_path / "a.igs"))
    assert not s.solids and len(s.faces) == 3 and s.area == pytest.approx(3)
    f = File()                                              # one side in two halves: its neighbours have undivided edges
    q = box(2, 1, 1)
    for X in q[:2] + q[3:] + [box(1, 1, 1)[2], box(1, 1, 1, (1, 0, 0))[2]]:
        f.flat(X)
    s = sc.Model().read_iges(f.write(tmp_path / "b.igs"))
    assert len(s.solids) == 1 and len(s.faces) == 7 and s.volume == pytest.approx(2)


def test_sloppy_file_needs_a_tolerance(tmp_path):
    """Sides that miss each other by 3e-3 are sewn only with a larger tolerance."""
    f = File()
    for i, X in enumerate(box(1, 1, 1)):
        f.flat((np.array(X) + 3e-3 * i).tolist())
    assert not sc.Model().read_iges(f.write(tmp_path / "a.igs")).solids
    s = sc.Model().read_iges(f.write(tmp_path / "a.igs"), tol=4e-2)
    assert len(s.solids) == 1 and s.volume == pytest.approx(1, abs=0.05)


@pytest.mark.parametrize("mirror", [1, -1])
def test_every_kind_of_surface_on_a_box(tmp_path, mirror):
    """The six sides as spline (128), bicubic patch (114), ruled (118), tabulated (122), bounded (143) and trimmed (144) surface."""
    f = File()
    M = np.diag([mirror, 1, 1]) @ np.array([[0.6, -0.8, 0], [0.8, 0.6, 0], [0, 0, 1]])
    m = f.turn(M, (1, 2, 3))
    q = box(1, 2, 3)
    a, b, c, d = q[0]
    f.add(128, 1, 1, 1, 1, 0, 0, 1, 0, 0, 0., 0., 1., 1., 0., 0., 1., 1., 1., 1., 1., 1., *a, *b, *d, *c, 0., 1., 0., 1., m=m)
    z = [0.0] * 16
    X, Y, Z = z[:], z[:], z[:]
    X[1], Y[4], Z[0] = 1.0, 2.0, 3.0                        # x = s, y = 2 t, z = 3
    f.add(114, 1, 1, 1, 1, 0., 1., 0., 1., *X, *Y, *Z, *([0.0] * 48 * 3), m=m)
    a, b, c, d = q[2]
    f.add(118, f.line(a, b), f.line(c, d), 1, 0, m=m)       # second rail runs the other way
    a, b, c, d = q[3]
    g = f.add(112, 1, 1, 3, 1, 0., 1., a[0], b[0] - a[0], 0., 0., a[1], b[1] - a[1], 0., 0., a[2], b[2] - a[2], 0., 0., *([0.0] * 12))
    f.add(122, g, *map(float, d), m=m)
    X = q[4]
    s = f.plane(X)
    e = [f.line(u, v) for u, v in zip(X, X[1:] + X[:1])]
    e[1] = f.line(X[2], X[1])
    f.add(143, 0, s, 1, f.add(141, 0, 0, s, 4, e[0], 1, 0, e[1], 2, 0, e[2], 1, 0, e[3], 1, 0), m=m)
    X = q[5]
    s = f.plane(X)
    pts = [v for x in X + X[:1] for v in x]
    f.add(144, s, 1, 0, f.add(142, 0, s, 0, f.add(106, 2, 5, *map(float, pts), form=12), 2), m=m)
    s = sc.Model().read_iges(f.write(tmp_path / "a.igs"))
    assert len(s.solids) == 1 and len(s.faces) == 6
    assert s.volume == pytest.approx(6, rel=1e-9) and s.area == pytest.approx(22, rel=1e-9)
    P = np.array([[x, y, z] for x in (0, 1) for y in (0, 2) for z in (0, 3)]) @ M.T + [1, 2, 3]
    V = np.array([v.point for v in s.vertices])
    assert all(np.linalg.norm(V - p, axis=1).min() < 1e-9 for p in P)


def circle(f, r, z, o=(0, 0)):
    """Full circle (100) at the height z, counterclockwise."""
    return f.add(100, float(z), *map(float, o), o[0] + r, float(o[1]), o[0] + r, float(o[1]))


def around(f, r, z):
    """The same circle about z, clockwise."""
    return f.add(100, 0., 0., 0., float(r), 0., float(r), 0., m=f.turn(np.diag([1, -1, -1]), (0, 0, z)))


@pytest.mark.parametrize("r1", [1.0, 0.4])
def test_analytic_surfaces(tmp_path, r1):
    """Cylinder (192) or cone (194) between two planes (190), a sphere (196) and a torus (198) without outlines."""
    f = File()
    pt = lambda *x: f.add(116, *map(float, x), 0)
    up = f.add(123, 0., 0., 1.)
    t = np.degrees(np.arctan((r1 - 1) / 2))
    side = f.add(192, pt(0, 0, 0), up, 1.) if r1 == 1 else f.add(194, pt(0, 0, 0), up, 1., t)
    l = f.line((1, 0, 0), (r1, 0, 2))
    ring = f.add(102, 4, circle(f, 1, 0), l, around(f, r1, 2), l)          # the line is written once, also for the way back
    f.add(144, side, 1, 0, f.add(142, 0, side, 0, ring, 2))
    for z, r in ((0, 1), (2, r1)):
        s = f.add(190, pt(0, 0, z), up)
        f.add(144, s, 1, 0, f.add(142, 0, s, 0, circle(f, r, z), 2))
    s = f.add(196, pt(5, 0, 0), 1.5)
    f.add(144, s, 0, 0, 0)
    s = f.add(198, pt(0, 9, 0), up, 2., 0.5)
    f.add(144, s, 0, 0, 0)
    s = sc.Model().read_iges(f.write(tmp_path / "a.igs"))
    assert sorted(b.volume for b in s.solids) == pytest.approx(sorted([2 * pi / 3 * (1 + r1 + r1**2), 4 / 3 * pi * 1.5**3, 2 * pi**2 * 2 * 0.25]), rel=1e-9)


def test_revolved_tabulated_and_offset(tmp_path):
    """Tube from an untrimmed surface of revolution (120) and its offset (140): volume pi (R^2 - r^2) h."""
    f = File()
    ax = f.line((0, 0, 0), (0, 0, 1))
    f.add(120, ax, f.line((2, 0, 0), (2, 0, 1)), 0., 2 * pi)                                 # tube: outer wall, untrimmed
    w = f.add(120, ax, f.line((2, 0, 0), (2, 0, 1)), 0., 2 * pi, status="00010000")
    o = f.add(140, 1., 0., 0., -0.5, w)                                                      # inner wall: offset inwards
    l = f.line((1.5, 0, 0), (1.5, 0, 1))
    f.add(144, o, 1, 0, f.add(142, 0, o, 0, f.add(102, 4, circle(f, 1.5, 0), l, around(f, 1.5, 1), l), 2))
    for z in (0, 1):
        s = f.add(108, 0., 0., 1., float(z), 0, 0., 0., 0., 0.)
        f.add(144, s, 1, 1, f.add(142, 0, s, 0, circle(f, 2, z), 2), f.add(142, 0, s, 0, circle(f, 1.5, z), 2))
    s = sc.Model().read_iges(f.write(tmp_path / "a.igs"))
    assert len(s.solids) == 1 and s.volume == pytest.approx(pi * (4 - 2.25), rel=1e-9)


def test_instances_groups_and_names(tmp_path):
    """Subfigure used twice (308, 408), a named group (402, 406) and a blanked face: volumes, tags, and the place of an instance."""
    f = File()
    ids = [f.flat(X) for X in box(1, 1, 1)]
    sub = f.add(308, 0, "cube", 6, *ids, status="00000200")
    f.add(408, sub, 0., 0., 0., 1.)
    m = f.turn([[0, -1, 0], [1, 0, 0], [0, 0, 1]], (9, 0, 0))
    f.add(408, sub, 5., 0., 0., 2., m=m)
    n = f.add(406, 1, "big plate", form=15)
    other = [f.flat(X, m=f.turn(np.eye(3), (0, 0, 20))) for X in box(3, 1, 1)]
    f.add(402, 6, *other, 0, 1, n, form=7)
    f.flat(box(1, 1, 1, (50, 0, 0))[0])
    f.ents[-1] = f.ents[-1][:4] + ("01000000",) + f.ents[-1][5:]                             # blanked: not read
    s = sc.Model().read_iges(f.write(tmp_path / "a.igs"))
    assert sorted(b.volume for b in s.solids) == pytest.approx([1, 3, 8])
    assert len(s.faces) == 18
    assert sum(q.area for q in s.faces if "cube" in q.tags) == pytest.approx(6 + 24)
    assert sum(q.area for q in s.faces if "big plate" in q.tags) == pytest.approx(14)
    c = max(s.solids, key=lambda b: b.volume)
    X = np.array([v.point for v in c.vertices])
    assert X.min(0) == pytest.approx([7, 5, 0]) and X.max(0) == pytest.approx([9, 7, 2])


def test_conics(tmp_path):
    """Areas between a chord and an arc of an ellipse, a parabola and a hyperbola (104), in closed form."""
    f = File()

    def region(c, a, b, z):                                 # between the conic from a to b and the chord
        s = f.add(108, 0., 0., 1., float(z), 0, 0., 0., 0., 0.)
        q = f.add(104, *map(float, c), float(z), *map(float, a), *map(float, b))
        f.add(144, s, 1, 0, f.add(142, 0, s, 0, f.add(102, 2, q, f.line((*b, z), (*a, z))), 2))
    region((1 / 9, 0, 1 / 4, 0, 0, -1), (3, 0), (-3, 0), 0)                                  # half an ellipse
    region((1, 0, 0, 0, -1, 0), (-2, 4), (2, 4), 1)                                          # y = x^2
    h = sqrt(3)
    region((1, 0, -1, 0, 0, -1), (2, -h), (2, h), 2)                                         # x^2 - y^2 = 1 up to x = 2
    s = sc.Model().read_iges(f.write(tmp_path / "a.igs"))
    assert [q.area for q in s.faces] == pytest.approx([3 * pi, 32 / 3, 2 * h - asinh(h)], rel=1e-9)
    assert cosh(asinh(h)) == pytest.approx(2) and sinh(asinh(h)) == pytest.approx(h)


def test_mesh_and_gradient_of_an_imported_part(tmp_path):
    """Imported cube scaled by a parameter k: volume k^3, and the derivative of the nodes is X/k."""
    f = File()
    for X in box(1, 1, 1):
        f.flat(X)
    p = f.write(tmp_path / "a.igs")
    m = sc.Model()
    k = m.param("k", 2.0)
    M = m.read_iges(p).scale(k).mesh(0.7, order=2)
    assert M.measure() == pytest.approx(8)
    assert np.abs(M.jacobian()[:, :, 0] - M.nodes / 2).max() < 1e-12


def test_edge_through_a_flat_spline_face(tmp_path):
    """An upright edge crosses the flat spline within the tolerance: it must not be taken for an edge that lies on it."""
    f = File()
    q = box(1, 1, 1)
    for X in q[:1] + q[2:]:
        f.flat(X)
    a, b, c, d = q[1]
    f.add(128, 1, 1, 1, 1, 0, 0, 1, 0, 0, 0., 0., 1., 1., 0., 0., 1., 1., 1., 1., 1., 1., *a, *b, *d, *c, 0., 1., 0., 1.)
    p = f.write(tmp_path / "a.igs")
    for x in np.random.default_rng(0).uniform(0.1, 0.9, (25, 3)):
        m = sc.Model()
        s = m.read_iges(p)
        h = m.box(2, 2, 2, origin=tuple(x))
        assert (s - h).volume == pytest.approx(1 - np.prod(1 - x), rel=1e-10)


def test_nearer_straight_edge_decides_the_side():
    """Cuts of a slanted cylinder: its long elliptic edge must not decide for points next to a straight edge."""
    for x in np.random.default_rng(1).uniform(0.2, 0.8, 8):
        m = sc.Model()
        s = m.read_iges(os.path.join(os.path.dirname(__file__), "data", "slanted.igs"))
        lo, hi = (np.array(v) for v in s.bbox)
        h = m.box(*(hi - lo), origin=tuple(lo + x * (hi - lo)))
        assert (s - h).volume + (s & h).volume == pytest.approx(s.volume, rel=1e-9)


def test_sheets_with_opposite_normals(tmp_path):
    """A flat and a cylindrical face (510) of one sheet, each right by itself, but with normals on different sides."""
    f = File()
    P = [(0, 0, 0), (1, 0, 0), (2, 0, 1), (0, 1, 0), (1, 1, 0), (2, 1, 1)]
    v = f.add(502, 6, *[float(x) for p in P for x in p], form=1)
    arc = lambda y: f.add(100, 0., 0., 0., 0., -1., 1., 0., m=f.turn([[1, 0, 0], [0, 0, -1], [0, 1, 0]], (1, y, 1)))
    ends = [(1, 2), (2, 5), (5, 4), (4, 1), (2, 3), (3, 6), (5, 6)]
    curves = [f.line(P[a - 1], P[b - 1]) for a, b in ends[:4]] + [arc(0), f.line(P[2], P[5]), arc(1)]
    e = f.add(504, 7, *[x for c, (a, b) in zip(curves, ends) for x in (c, v, a, v, b)], form=1)
    loop = lambda *q: f.add(508, len(q), *[x for k in q for x in (0, e, abs(k), 1 if k > 0 else 2, 0)], form=1)
    A = f.add(510, f.plane([P[0], P[1], P[4]]), 1, 1, loop(1, 2, 3, 4), form=1)
    s = f.add(120, f.line((1, 1, 1), (1, 0, 1)), f.line(P[1], P[4]), 0., pi / 2)
    B = f.add(510, s, 1, 1, loop(2, 7, -6, -5), form=1)     # its normal points down where it meets the flat face
    for shell in (False, True):
        if shell:
            f.add(514, 2, A, 1, B, 1, form=2)
        s = sc.Model().read_iges(f.write(tmp_path / "a.igs"))
        assert len(s.faces) == 2 and s.area == pytest.approx(1 + pi / 2)


def test_messages(tmp_path):
    """Text that is not IGES, a file without surfaces, and an open outline are refused with a message."""
    p = tmp_path / "a.igs"
    p.write_text("nothing here\n")
    with pytest.raises(ValueError, match="not an IGES file"):
        sc.Model().read_iges(str(p))
    f = File()
    f.line((0, 0, 0), (1, 0, 0))
    with pytest.raises(ValueError, match="no solids or surfaces"):
        sc.Model().read_iges(f.write(p))
    f = File()
    X = box(1, 1, 1)[0]
    s = f.plane(X)
    f.add(144, s, 1, 0, f.add(142, 0, s, 0, f.add(102, 3, *[f.line(a, b) for a, b in zip(X, X[1:])]), 2))
    with pytest.raises(ValueError, match="has a gap of 1"):
        sc.Model().read_iges(f.write(p))


def test_references_and_counts_without_limits(tmp_path):
    """A transformation that refers to itself, two in a ring, lists longer than the file and pointers past its end end with a message or are left out."""
    def plane(m=0, more=lambda f: None):
        f = File()
        more(f)
        X = box(1, 1, 1)[0]
        s = f.plane(X)
        f.add(144, s, 1, 0, f.add(142, 0, s, 0, f.add(102, 4, *[f.line(a, b) for a, b in zip(X, X[1:] + X[:1])]), 2), m=m)
        return f
    turn = (1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.)
    for more in (lambda f: f.add(124, *turn, m=1), lambda f: (f.add(124, *turn, m=3), f.add(124, *turn, m=1))):
        with pytest.raises(ValueError, match="refers to itself"):
            sc.Model().read_iges(plane(1, more).write(tmp_path / "a.igs"))
    with pytest.raises(ValueError, match="is missing"):
        sc.Model().read_iges(plane(99999).write(tmp_path / "a.igs"))
    f = plane()
    f.add(402, 2000000000, 2 * len(f.ents) - 1, form=7)
    with pytest.raises(ValueError, match="is missing"):
        sc.Model().read_iges(f.write(tmp_path / "a.igs"))
    f = plane()
    f.add(402, 1, 2 * len(f.ents) + 1, form=7)              # a group that contains itself
    f.add(402, 1, 2 * len(f.ents) - 1, form=7)
    assert sc.Model().read_iges(f.write(tmp_path / "a.igs")).area == pytest.approx(1)
