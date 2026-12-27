"""Shapes that only touch: common edges and vertices of a fragment, warnings where there are none, thin cuts, flat cones and round joints beside faces that vanish."""
import math
import sys
import warnings
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import structcad as sc


def _pipe(m, r, length, origin, axis=(0, 0, 1)):
    return m.cylinder(r, length, origin=origin, axis=axis).sheet("side")


def _all(s):
    return s.sheet(lambda f: True)


def _on_both(mesh, x, tol=1e-9):
    """Nodes that lie on the rule x, and whether each has elements with a node above z = 0 and elements that lie in this plane."""
    c = np.concatenate([np.asarray(q)[:, :3] for q in mesh.cells.values()])
    z = np.abs(mesh.nodes[c][:, :, 2]).max(1)
    k = [i for i in np.nonzero(x(mesh.nodes) < tol)[0] if (c == i).any()]
    return len(k), all((z[(c == i).any(1)] < 1e-9).any() and (z[(c == i).any(1)] > 1e-9).any() for i in k)


def _lying(m, r0, r1, length, up=0.0):
    """A cone that lies on z = 0 with one of its generators."""
    a = sc.atan2(r0 - r1, length)
    return m.cone(r0, r1, length).rotate(math.pi / 2 + a, (0, 1, 0)).translate((5, 20, r0 * sc.cos(a) + up))


LINES = {                                                     # the shape on the plate, and the distance of points from the line of contact
    "pipe": (lambda m: _pipe(m, 5, 40, (20, 0, 5), (0, 1, 0)), lambda x: np.abs(x[:, 2]) + np.abs(x[:, 0] - 20)),
    "short pipe": (lambda m: _pipe(m, 5, 20, (20, 10, 5), (0, 1, 0)), lambda x: np.abs(x[:, 2]) + np.abs(x[:, 0] - 20) + np.maximum(0, np.abs(x[:, 1] - 20) - 10)),
    "pipe over a corner": (lambda m: _pipe(m, 5, 60, (0, 20, 5), (1, 1, 0)), lambda x: np.abs(x[:, 2]) + np.abs(x[:, 1] - x[:, 0] - 20)),
    "cone": (lambda m: _lying(m, 6, 2, 25).sheet("side"), lambda x: np.abs(x[:, 2]) + np.abs(x[:, 1] - 20) + np.maximum(0, 5 - x[:, 0]) + np.maximum(0, x[:, 0] - 29)),
    "cone with a tip": (lambda m: _lying(m, 6, 0, 25).sheet("side"), lambda x: np.abs(x[:, 2]) + np.abs(x[:, 1] - 20) + np.maximum(0, 5 - x[:, 0]) + np.maximum(0, x[:, 0] - 29)),
    "ring": (lambda m: _all(m.torus(10, 3, center=(20, 20, 3))), lambda x: np.abs(x[:, 2]) + np.abs(np.hypot(x[:, 0] - 20, x[:, 1] - 20) - 10)),
}


@pytest.mark.parametrize("name", LINES)
@pytest.mark.parametrize("swap", [False, True])
def test_line_of_contact_is_a_common_edge(name, swap):
    m = sc.Model()
    make, rule = LINES[name]
    s = [make(m).tag("upper"), m.rect(40, 40).tag("plate")]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        r = m.fragment(*(s[::-1] if swap else s))
    assert not r.check() and r.area == pytest.approx(s[0].area + s[1].area, rel=1e-9)
    assert {f.type for f in r.faces if "plate" in f.tags} == {"plane"} and all(("plate" in f.tags) != ("upper" in f.tags) for f in r.faces)
    n, both = _on_both(r.mesh(4), rule)
    assert n >= 4 and both


@pytest.mark.parametrize("r, length, seam", [(6.763, 7.359, 2.544), (5.306, 6.29, 0.952), (7.233, 8.634, 3.841), (2, 1, 1.0), (1, 30, 4.0)])
def test_wide_cone_with_a_tip_on_a_plate(r, length, seam):
    """The line of contact ends at the tip: points beyond it belong to the other half of the cone and must not count."""
    m = sc.Model()
    a = math.atan2(r, length)
    cone = m.cone(r, 0, length).sheet("side").rotate(seam, (0, 0, 1)).rotate(math.pi / 2 + a, (0, 1, 0)).translate((20, 20, r * math.cos(a))).tag("cone")
    f = m.fragment(cone, m.rect(40, 40).tag("plate"))
    assert f.check() == []
    lines = [e for e in f.edges if abs(e.length - math.hypot(r, length)) < 1e-9 and all(abs(v.point[2]) < 1e-9 for v in e.vertices)]
    assert len(lines) == 1
    assert {t for q in f.faces if lines[0].index in [e.index for e in q.edges] for t in q.tags} >= {"cone", "plate"}


def test_solids_on_a_plate():
    m = sc.Model()
    rod, plate = m.cylinder(5, 20, origin=(20, 10, 5), axis=(0, 1, 0)), m.box(40, 40, 3, origin=(0, 0, -3))
    r = rod | plate
    assert len(r.solids) == 2 and r.volume == pytest.approx(rod.volume + plate.volume, rel=1e-12)
    assert [s.volume for s in (rod | m.rect(40, 40)).solids] == pytest.approx([rod.volume])
    assert any(set(a.index for a in r.solids[0].edges) & {b.index for b in r.solids[1].edges})
    several = m.fragment(m.fragment(m.box(1, 1, 3, origin=(0, 0, -3)), m.box(2, 1, 3, origin=(5, 0, -3))), m.cylinder(5, 20, origin=(.5, -10, 5), axis=(0, 1, 0)))
    assert [round(s.volume, 6) for s in several.solids] == [round(s.volume, 6) for s in (m.fragment(m.box(1, 1, 3, origin=(0, 0, -3)), m.box(2, 1, 3, origin=(5, 0, -3))) | m.cylinder(5, 20, origin=(.5, -10, 6), axis=(0, 1, 0))).solids]


@pytest.mark.parametrize("a, b, x", [
    (lambda m: _pipe(m, 5, 40, (0, 0, 0)), lambda m: _pipe(m, 3, 30, (8, 0, 5)), lambda x: np.abs(x[:, 0] - 5) + np.abs(x[:, 1]) + np.maximum(0, np.abs(x[:, 2] - 20) - 15)),
    (lambda m: _pipe(m, 5, 40, (0, 0, 0)), lambda m: _pipe(m, 3, 30, (2, 0, 5)), lambda x: np.abs(x[:, 0] - 5) + np.abs(x[:, 1]) + np.maximum(0, np.abs(x[:, 2] - 20) - 15)),
    (lambda m: _pipe(m, 5, 40, (0, 0, 0)), lambda m: _all(m.sphere(5, center=(0, 0, 20))), lambda x: np.abs(x[:, 2] - 20) + np.abs(np.hypot(x[:, 0], x[:, 1]) - 5))], ids=["beside", "inside", "ball in a pipe"])
def test_cylinders_with_a_common_generator(a, b, x):
    m = sc.Model()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        r = m.fragment(a(m), b(m))
    assert not r.check()
    on = [e for e in r.edges if x(np.array([e.point_at(.3), e.point_at(.6)])).max() < 1e-9]
    assert on and all(sum(e.index in {q.index for q in f.edges} for f in r.faces) == 4 for e in on)


@pytest.mark.parametrize("s", [lambda m: _all(m.sphere(5, center=(20, 20, 5))), lambda m: _all(m.sphere(5, center=(40, 20, 5))), lambda m: _all(m.torus(10, 3, center=(20, 20, 13), axis=(0, 1, 0)))],
                         ids=["ball", "ball on the rim", "tyre"])
def test_common_vertex(s):
    m = sc.Model()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        r = m.fragment(s(m), m.rect(40, 40))
    assert not r.check()
    assert _on_both(r.mesh(6), lambda x: np.abs(x[:, 2]) + np.abs(x[:, 1] - 20) + np.minimum(np.abs(x[:, 0] - 20), np.abs(x[:, 0] - 40))) == (1, True)


def test_pipes_on_a_plate_and_below_another():
    m = sc.Model()
    r = m.fragment(m.rect(40, 40), m.rect(40, 40).translate(0, 0, 10), *[_pipe(m, 5, 40, (x, 0, 5), (0, 1, 0)) for x in (5, 15, 30)])
    assert not r.check() and r.area == pytest.approx(3200 + 3 * 400 * math.pi, rel=1e-9)
    line = [e for e in r.edges if e.type == "line" and e.length > 39 and abs(e.midpoint[1] - 20) < 1e-9]
    assert {(round(e.midpoint[0], 6), round(e.midpoint[2], 6)) for e in line} >= {(5, 0), (5, 10), (10, 5), (15, 0), (15, 10), (30, 0), (30, 10)}


# ---- parameters
@pytest.mark.parametrize("make, keep", [
    (lambda m, g: m.fragment(_pipe(m, m["r"], m["L"], (m["x"], 5, m["r"] + g), (0, 1, 0)), m.rect(40, 40)), dict(r=5., x=20., L=30.)),
    (lambda m, g: m.fragment(_all(m.sphere(m["r"], center=(m["x"], 20, m["r"] + g))), m.rect(40, 40)), dict(r=5., x=20.)),
    (lambda m, g: m.fragment(_lying(m, m["r"], m["s"], m["L"], g).sheet("side"), m.rect(40, 40)), dict(r=6., s=2., L=25.)),
    (lambda m, g: m.fragment(_pipe(m, m["a"], 40, (0, 0, 0)), _pipe(m, m["b"], 30, ((m["a"] + m["b"] + g) * sc.cos(m["t"]), (m["a"] + m["b"] + g) * sc.sin(m["t"]), 5))), dict(a=5., b=3., t=.4)),
    (lambda m, g: m.fragment(_all(m.torus(m["R"], m["r"], center=(20, 20, m["R"] + m["r"] + g), axis=(0, 1, 0))), m.rect(40, 40)), dict(R=10., r=3.))], ids=["pipe", "ball", "cone", "two pipes", "tyre"])
def test_nodes_follow_the_contact(make, keep):
    s = make(sc.Model(**keep), 0.0)
    mesh = s.mesh(6)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for k, x in keep.items():
            h = 1e-5 * max(1, x)
            fd = (np.asarray(mesh.morph(**{k: x + h})) - np.asarray(mesh.morph(**{k: x - h}))) / (2 * h)
            assert np.abs(mesh.sensitivity(k) - fd).max() < 1e-8 * max(1, np.abs(fd).max()), k
    m = sc.Model(**keep, gap=0.0)
    opened = make(m, m["gap"])
    assert "gap" in opened.degenerate_parameters()
    with pytest.warns(sc.DegenerateTopologyWarning, match="gap"):
        opened.mesh(6).sensitivity("gap")


# ---- what is not joined is told
def test_parts_that_nearly_touch():
    m = sc.Model()
    plate = m.rect(40, 40)
    with pytest.warns(UserWarning, match=r"shapes 0 and 1 nearly touch at .* 1e-05 apart.*not joined"):
        apart = m.fragment(_pipe(m, 5, 40, (20, 0, 5 + 1e-5), (0, 1, 0)), plate)
    assert len(apart.faces) == 3
    with pytest.warns(UserWarning, match="closer than the tolerance, so they were joined there"):
        assert not m.fragment(_pipe(m, 5, 40, (20, 0, 5 + 1e-7), (0, 1, 0)), plate).check()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m.fragment(_pipe(m, 5, 40, (20, 0, 5.01), (0, 1, 0)), plate)
        crossing = m.fragment(_pipe(m, 5, 40, (20, 0, 4.99), (0, 1, 0)), plate)
    assert not crossing.check() and len(crossing.faces) >= 6


def test_other_surfaces_are_told():
    m = sc.Model()
    tube = m.ellipse(6, 4).extrude((0, 0, 30)).rotate(math.pi / 2, (1, 0, 0)).translate(20, 35, 4)
    with pytest.warns(UserWarning, match="two faces only touch at .* a mesh is not joined"):
        assert [d.kind for d in m.fragment(tube.sheet("side"), m.rect(40, 40)).check()] == ["faces touch"]
    with pytest.warns(UserWarning, match="two faces nearly touch, 1e-05 apart"):
        m.fragment(tube.translate(0, 0, 1e-5).sheet("side"), m.rect(40, 40))
    with pytest.warns(UserWarning, match="two faces only touch"):       # crossed ring and pipe: one point, which has no closed form here
        m.fragment(_all(m.torus(10, 3)), _pipe(m, 2, 40, (10, -20, 5), (0, 1, 0)))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m.fragment(tube.translate(0, 0, .1).sheet("side"), m.rect(40, 40))
        m.fragment(tube.translate(0, 0, -.1).sheet("side"), m.rect(40, 40))
        m.fragment(tube, tube.translate(0, 30, 0))              # smooth neighbours with a common rim


# ---- cuts as thin as the tolerance
def test_cut_of_parts_that_overlap_by_the_tolerance():
    m = sc.Model()
    a = m.box(20, 20, 10)
    for d in (2e-6, 1e-6, 3e-7):
        with pytest.warns(UserWarning, match="cut: the shapes overlap by about the tolerance only.*off by up to") as w:
            r = a - m.box(20, 20, 10, origin=(0, 0, 10 - d))
        most = float(str(w[0].message).split()[-1])
        assert abs(r.volume - (4000 - 400 * d)) <= most < 0.05
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert (a - m.box(20, 20, 10, origin=(0, 0, 10))).volume == pytest.approx(4000, rel=1e-14)
        assert (a - m.box(20, 20, 10, origin=(0, 0, 9))).volume == pytest.approx(3600, rel=1e-14)


# ---- flat cones
@pytest.mark.parametrize("slope", [.05, .01, 4e-3, 1e-3, 1e-5])
@pytest.mark.parametrize("inner", [0, 20])
def test_flat_cone_gets_thick(slope, inner):
    m = sc.Model()
    s = m.polyline([(inner, 0, inner * slope), (100, 0, 100 * slope)]).revolve()
    r = s.thicken(2)
    # normals all around: area times thickness, and at a tip the ball sector between the normals less than the cone takes; it is below slope^3 there
    assert not r.check() and r.volume == pytest.approx(2 * s.area, rel=1e-12 if inner else 1e-12 + slope**3)


def test_sheet_of_a_slender_cone_has_a_mesh():
    s = sc.Model().cone(6, 0, 25).sheet("side")               # its second half was turned round in the wrong direction of the chart
    assert s.mesh(4).measure() == pytest.approx(s.area, rel=2e-2)


# ---- round joints beside a face that vanishes
def test_round_joint_beside_a_groove_that_vanishes():
    m = sc.Model()
    r, t, H = 2.0, 3.0, 12.0
    s = m.box(20, 10, H) - m.cylinder(r, H, origin=(10, 10, 0))
    g = s.offset(t, joints="round")
    # the section of the part, moved by t: grid points against distances to the half ring and the straight walls
    x = np.random.default_rng(1).uniform((0 - t, 0 - t, -t), (20 + t, 10 + t, H + t), (4000, 3))
    d = np.asarray(s.distances(x).value)
    inside = np.asarray(g.distances(x).value) < 0
    clear = np.abs(d - t) > 1e-6
    assert not g.check() and (inside == (d < t))[clear].all()
