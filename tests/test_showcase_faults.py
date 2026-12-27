"""Faults found by the showcase notebooks of a welded bracket, a gearbox shaft and a cam: lost tags of edges, tags joined by &, touching parts cut through their contact."""
import os
import sys
from math import pi
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc


@pytest.mark.parametrize("ends, count", [((0, 9), 1), ((0, 4), 1), ((2, 5), 1), ((-2, 11), 3)])
def test_edge_on_an_edge_keeps_its_tag(ends, count):
    m = sc.Model()
    line = lambda: m.line((ends[0], 0, 0), (ends[1], 0, 0)).tag("w")
    flat, wall = m.rect(9, 9), m.rect(9, 9, normal=(0, 1, 0))
    for s in (flat.fragment(wall).fragment(line()), flat.fragment(line()), m.fragment(flat, wall, line()), m.box(9, 9, 9).fragment(line()), line().fragment(flat)):
        w = s.edges_with("w")
        assert len(w) == count and sum(e.length for e in w) == pytest.approx(ends[1] - ends[0])
        assert s.rebuild().edges_with("w")
    assert not flat.edges_with("w") and not wall.edges_with("w")            # the operands stay as they are


def test_both_edges_on_one_place_give_their_tags():
    m = sc.Model()
    a, b = m.rect(9, 9), m.rect(9, 9, origin=(9, 0, 0))
    next(e for e in a.edges if e.midpoint == (9, 4.5, 0)).tag("left")
    next(e for e in b.edges if e.midpoint == (9, 4.5, 0)).tag("right")
    s = a.fragment(b)
    e, = s.edges_with("left & right")
    assert e.tags.count("left") == 1 and len(e.faces) == 2 and not a.edges_with("right") and not b.edges_with("left")
    assert len(s.mesh(3).nodes_of("left & right")) == 4


def test_several_tags():
    b = sc.Model().box(3, 2, 1).tag("lid")
    top, = b.faces_with("lid & zmax")
    assert top.normal[2] == 1 and b.faces_with("lid&zmax") == [top] and b.faces_with("zmax & zmin") == b.faces_with("lid & none") == []
    e, = b.edges_with("zmax & ymax")
    assert e.midpoint == (1.5, 2, 1)
    mesh = b.mesh(1)
    assert set(mesh.nodes_of("lid & zmax")) == set(mesh.nodes_of(top)) and set(mesh.nodes_of("zmax & ymax")) == set(mesh.nodes_of(e))
    with pytest.raises(KeyError):
        mesh.nodes_of("zmax & zmin")
    assert len(b.mesh(1, sizes={"zmax & ymax": 0.2}).nodes_of("zmax & ymax")) > 12


@pytest.mark.parametrize("at", [(8, 0, 0), (-8, 0, 0), (0, 8, 0), (4.8, 6.4, 0)])
@pytest.mark.parametrize("body", ["cylinder", "sphere", "ring"])
def test_parts_that_touch_are_cut_through_the_place(at, body):
    m = sc.Model()
    a, half = {"cylinder": (m.cylinder(5, 10, origin=(0, 0, -5)), 125 * pi), "sphere": (m.sphere(5), 250 * pi / 3), "ring": (m.cylinder(5, 10, origin=(0, 0, -5)) - m.cylinder(3, 10, origin=(0, 0, -5)), 80 * pi)}[body]
    both, cut = m.collect(a, m.sphere(3, center=at)), m.box(40, 40, 20, origin=(-20, -20, 0))
    for s in (both - cut, both & cut):
        assert s.volume == pytest.approx(half + 18 * pi, rel=1e-9) and len(s.solids) == 2 and s.check() == []
    assert both.fragment(m.rect(40, 40, origin=(-20, -20, 0))).volume == pytest.approx(2 * half + 36 * pi, rel=1e-9)
