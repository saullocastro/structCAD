"""Faults that notebooks1 and speed12 left: fillings with eight corners, blanks of parts that are no plates."""
import math
import os
import sys
import warnings

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc  # noqa: E402
from test_curves import check  # noqa: E402


def octagon(m, n=8, r=1.0, uneven=0.0):
    a = [2 * math.pi * k / n + uneven * math.sin(3 * k) for k in range(n)]
    return m.polygon([(r * math.cos(t), r * math.sin(t), 0) for t in a])


@pytest.mark.parametrize("uneven", [0, .12])
def test_eight_corners_with_the_curvature_of_a_plane(uneven):
    m = sc.Model()
    s = m.rect(4, 4, origin=(-2, -2, 0)) - octagon(m, uneven=uneven).translate(0, 0, -1).extrude(2)
    s = s.fill_hole(lambda e: max(map(abs, e.midpoint)) < 1.5, continuity=2)
    assert s.area == pytest.approx(16, rel=1e-12) and s.info["curvature"] < 1e-10 and len(s.faces_with("fill")) == 8


def test_eight_corners_with_the_curvature_of_a_ball():
    m = sc.Model(r=1.0)
    ball = m.arc(3, -math.pi / 2, math.pi / 2, (0, 0, 0), normal=(0, -1, 0)).revolve()
    s = (ball - octagon(m, r=m["r"]).extrude(8)).fill_hole(continuity=2)
    assert s.info["angle"] < 1e-9 and s.info["curvature"] < 1e-8 and s.info["inner_curvature"] < 1e-4
    assert s.volume == pytest.approx(36 * math.pi, rel=1e-4)
    check(s, 1e-7, 4e-3)


def test_nine_corners_are_refused_with_the_number_that_works():
    m = sc.Model()
    s = m.rect(4, 4, origin=(-2, -2, 0)) - octagon(m, 9).translate(0, 0, -1).extrude(2)
    with pytest.raises(ValueError, match="9 corners; at most 8"):
        s.fill_hole(lambda e: max(map(abs, e.midpoint)) < 1.5, continuity=2)


@pytest.mark.parametrize("R, r, h", [(10, 9, 30), (10, 9, 1.5), (10, 8.5, 2), (1, None, 30)])
def test_a_tube_or_a_rod_is_no_plate(R, r, h):
    m = sc.Model()
    s = m.cylinder(R, h) - m.cylinder(r, h) if r else m.cylinder(R, h)
    with pytest.raises(ValueError, match="no skin of a sheet"):
        s.unfold()
    with pytest.warns(UserWarning, match="as the face says"):
        assert s.unfold(face="end").area == pytest.approx(s.volume / h, rel=1e-12)


@pytest.mark.parametrize("make, t", [(lambda m: m.cylinder(10, 2) - m.cylinder(5, 2), 2), (lambda m: m.cylinder(10, 1) - m.cylinder(9, 1), 1), (lambda m: m.cylinder(10, 15), 15),
                                     (lambda m: m.box(5, 5, 5), 5), (lambda m: m.box(10, 10, 30), 10), (lambda m: m.box(50, 40, 30), 30),
                                     (lambda m: m.box(60, 40, 8) - m.cylinder(3, 8, origin=(10, 10, 0)) - m.cylinder(12, 8, origin=(30, 22, 0)), 8)])
def test_plates_and_washers_are_read_without_a_word(make, t):
    s = make(sc.Model())
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert s.unfold().area * t == pytest.approx(s.volume, rel=1e-12)


@pytest.mark.parametrize("width", [2.5, 3, 5, 40])
def test_a_short_piece_of_an_angle_is_unfolded_and_not_its_cut_face(width):
    """Up to a width of about 5 the cut face, an L, is larger than a leg."""
    m = sc.Model()
    s = m.box(20, width, 2).flange(lambda e: e.midpoint[0] > 19.9 and e.midpoint[2] > 1.9, 20, 3)
    b = s.unfold()
    assert b.area * 2 == pytest.approx(s.volume, rel=1e-12) and len(b.info["bends"]) == 1


def test_a_grating_needs_its_face():
    m = sc.Model()
    s = m.box(18, 18, 5)
    for i in range(4):
        s = s - m.box(6, 6, 5, origin=(2 + 8 * (i % 2), 2 + 8 * (i // 2), 0))
    with pytest.raises(ValueError, match="name its face"):
        s.unfold()
    with pytest.warns(UserWarning, match="as the face says"):
        assert s.unfold(face="zmax").area == pytest.approx(18 * 18 - 4 * 36)


def socket(m, a, top):
    """Block around the lower part of a, up to the height `top`, without a."""
    lo, hi = a.bbox
    return m.box(hi[0] - lo[0] + 2, hi[1] - lo[1] + 2, top - lo[2] + 1, origin=(lo[0] - 1, lo[1] - 1, lo[2] - 1)) - a


@pytest.mark.parametrize("move", [2.7e-3, 3.3e-6, 1.1e-7])
def test_an_eighth_of_a_ball_moved_in_its_socket_overlaps(move):
    """The moved wall lies deep in the ball and near no face of it, and its rim runs along the other walls: this was called a contact."""
    m = sc.Model()
    a = m.sphere(1.24) & m.box(3, 3, 3)
    b = socket(m, a, .44).translate(move, 0, 0)
    assert a.interferes(b) and b.interferes(a)
    for p, q in ((a, b), (b, a)):
        s = sc.Assembly().add(p, "p").add(q, "q")
        assert len(s.interference()) == 1 and s.contacts() == []


@pytest.mark.parametrize("move, overlap", [(2e-7, True), (-2e-7, False), (1e-9, False)])
def test_a_ring_a_little_out_of_its_socket(move, overlap):
    """The socket ends below the middle of the ring: moved up it runs into the ring by `move`, moved down it only touches at most."""
    m = sc.Model()
    a = m.torus(3, .8)
    b = socket(m, a, -.2).translate(0, 0, move)
    assert a.interferes(b) == overlap and b.interferes(a) == overlap


def test_a_rounded_block_out_of_its_pocket_by_a_few_tolerances():
    m = sc.Model()
    a = m.box(4, 3, 3).fillet(.3)
    b = socket(m, a, 1.3)
    for move, overlap in (((0, 0, 0), False), ((0, 0, -4e-6), False), ((0, 0, 5e-8), True), ((-5e-8, 0, 0), True)):
        c = b.translate(*move)
        assert a.interferes(c) == overlap and c.interferes(a) == overlap


def test_annotations_that_are_not_available_say_so():
    m = sc.Model()
    b = m.box(40, 30, 10) - m.cylinder(4, 10, origin=(10, 10, 0))
    p = sc.pmi.Pmi(b)
    for ask in (lambda: p.size(b.edges[0]), lambda: p.note("x", b.edges[0]), lambda: p.tolerance(b.edges[0], "position", .1), lambda: p.datum((1, 2, 3), "A")):
        with pytest.raises(ValueError, match="belong to faces, not to edges or points"):
            ask()
    with pytest.raises(ValueError, match="composite tolerances are not available"):
        p.tolerance(lambda f: f.type == "cylinder", "position", (.2, .1))
    with pytest.raises(ValueError, match="datum targets"):
        p.datum(b.faces[0], "A1")


def test_stepped_sections_are_refused_with_a_reason():
    d = sc.Drawing(sc.Model().box(40, 30, 10))
    for planes in ([((0, 0, 0), (0, 1, 0)), ((5, 0, 0), (0, 1, 0))], ((0, 0, 0), (5, 0, 0), (5, 3, 0))):
        with pytest.raises(ValueError, match="stepped and aligned sections are not available"):
            d.section(planes, name="A")


def test_shell_models_have_no_solid_elements_and_no_strips_on_slanted_steps():
    from structcad.shellmodel import shell_model
    m = sc.Model()
    with pytest.raises(ValueError, match="no mixed models"):                                   # this gave triangles
        shell_model(m.box(40, 30, 1)).mesh(8, element="tet")
    s = m.polygon([(0, 0, 0), (100, 0, 0), (100, 0, 4), (54, 0, 4), (50, 0, 8), (0, 0, 8)]).extrude((0, 40, 0))
    with pytest.raises(ValueError, match="use joints='offset', which also joins slanted steps"):
        shell_model(s, joints="strip")
    assert shell_model(s, joints="offset").mesh(8).offset


def test_refused_corners_say_whether_a_smaller_size_helps():
    """Between plane faces the size does not matter; at a corner with a curved edge it does, and the smaller one is made."""
    folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verification", "blends")
    sys.path.insert(0, folder)
    import numpy as np
    import refused
    q = refused.corner(None, 11)
    for f in (1, .01):
        with pytest.raises(ValueError, match="a smaller radius seldom helps") as x:
            q["s"].fillet(f * q["r"], q["edges"])
        assert "divide the hole" not in str(x.value)
    for seed, op, word in ((7, "fillet", "a smaller radius may"), (22, "chamfer", "a smaller distance may")):
        q = refused.partly(np.random.default_rng(seed), seed)
        with pytest.raises(ValueError, match=word):
            getattr(q["s"], op)(q["r"], q["edges"])
        assert getattr(q["s"], op)(.3 * q["r"], q["edges"]).check() == []
