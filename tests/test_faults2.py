"""Results that were wrong or doubtful without a message (faults2): contacts within rounding, files with cavities, tags in a recipe, flat elements."""
import math
import time

import numpy as np
import pytest

import structcad as sc

DIGITS = (0, 1, -1, 3, -30, 1000, -1000, 10 ** 5, -10 ** 5)                  # last digits of a place: a contact must not depend on them


def rim(x, y, z, r):
    def on(e):
        p = np.array(e.point_at(0.3))
        return abs(math.hypot(p[0] - x, p[1] - y) - r) < 1e-6 * r and abs(p[2] - z) < 1e-6 * r and abs(e.point_at(0.6)[2] - z) < 1e-6 * r
    return on


def sound(s):
    return not [d for d in s.check() if d.kind != "crowded edge"]


@pytest.mark.parametrize("s", [1e-3, 1, 1e3])
def test_a_chamfer_that_touches(s):
    """Its circle touched the side, another chamfer, or the chamfer of the side touched the hole: right or refused by the last digits, with an outline that crossed itself."""
    ring = lambda r, d: math.pi * d * d * (r + d / 3)                      # Pappus: the triangle turned about the axis
    for k in DIGITS:
        j = 1 + k * 2.2e-16
        m = sc.Model()
        plate = m.box(4 * s, 4 * s, s)
        hole = lambda x, r: m.cylinder(r * s, s, origin=(x * s, 2 * s, 0))
        c = (plate - hole(.55 * j, .35)).chamfer(.2 * s, rim(.55 * s, 2 * s, s, .35 * s))
        assert abs(c.volume / s ** 3 - (16 - math.pi * .35 ** 2 - ring(.35, .2))) < 1e-10 and sound(c)
        c.tessellate()
        both = lambda e: rim(s, 2 * s, s, .3 * s)(e) or rim(2 * s, 2 * s, s, .3 * s)(e)
        c = (plate - hole(1, .3) - hole(2 * j, .3)).chamfer(.2 * s, both)
        assert abs(c.volume / s ** 3 - (16 - 2 * math.pi * .09 - 2 * ring(.3, .2))) < 1e-10 and sound(c)
        c = (plate - hole(.55 * j, .35)).chamfer(.2 * s, lambda e: abs(e.midpoint[0]) < 1e-9 * s and abs(e.midpoint[2] - s) < 1e-9 * s)
        assert abs(c.volume / s ** 3 - (16 - math.pi * .35 ** 2 - .08)) < 1e-10 and sound(c)
        # a boss whose chamfer adds material, with two lengths
        top = lambda f: f.type == "plane" and abs(f.centroid[2] - s) < 1e-9 * s
        c = (plate + m.cylinder(.35 * s, s, origin=(.55 * j * s, 2 * s, s))).chamfer(.2 * s, rim(.55 * s, 2 * s, s, .35 * s), length2=.3 * s, on=top)
        assert abs(c.volume / s ** 3 - (16 + math.pi * .35 ** 2 + math.pi * .2 * .3 * (.35 + .2 / 3))) < 1e-10 and sound(c)


def test_a_chamfer_that_touches_tells_its_parameters():
    m = sc.Model(d=.2)
    c = (m.box(4, 4, 1) - m.cylinder(.35, 1, origin=(.55, 2, 0))).chamfer(m["d"], rim(.55, 2, 1, .35))
    with pytest.warns(sc.DegenerateTopologyWarning):
        c.measure()
    d, x = c.degenerate_parameters()["d"]
    assert d == pytest.approx(1) and x == pytest.approx((0, 2, 1))
    assert c.mesh(.5).measure() == pytest.approx(c.volume, rel=1e-2)


def test_a_draft_that_touches():
    """The wall touches the circle of a boss or a hole: accepted with a crossing outline, or refused with a message of the triangulation."""
    for k in DIGITS:
        for sign, z in ((1, 4), (-1, 3)):
            m = sc.Model()
            x = 4 - 4 * math.tan(.2) - .2 + k * 2.2e-16
            tool = m.cylinder(.2, 1, origin=(x, 2, z))
            b = m.box(4, 4, 4) + tool if sign > 0 else m.box(4, 4, 4) - tool
            with pytest.raises(ValueError, match="itself"):
                b.draft(.2, lambda f: abs(f.centroid[0] - 4) < 1e-9, ((0, 0, 0), (0, 0, 1)))


def test_a_feature_beside_the_edge_that_cannot_be_taken_off_is_given_up_soon():
    """The faces of the torus, continued without the wall that cuts them, have an edge that comes back on its own way: dividing it took 74 s for a refusal."""
    m = sc.Model()
    s = (m.box(5, 9, 3) + m.box(.9545395330358348, 1.3990037479059612, 1.811666360994343, origin=(.7178929888800589, 2.8386239252241587, 1.6989764449071374))).mirror((1, 0, 0), (3, 3, 0))
    s = (s + m.torus(.9323640206873773, .46618201034368867, (2.0082332203025346, 5.517209960440983, 1.24676557400296), axis=(0, 1, 0))).scale(.5)
    s = (s - m.torus(.42753187390403435, .21376593695201718, (.5342035957193093, 1.1453566863643245, 1.752281166223479), axis=(-.9948262710487288, -.05305277911883362, .08663771152938834))).scale(2)
    P = [(1.0, 1.3578748, 2.6289476), (1.0420814, 1.3540853, 2.6287277), (2.0083285, 5.8614153, 0.0)]
    t = time.perf_counter()
    with pytest.raises(ValueError, match="too large"):
        s.fillet(.13117118131033126, lambda e: min(np.linalg.norm(np.array(e.point_at(.5)) - p) for p in P) < 1e-3)
    assert time.perf_counter() - t < 10


def test_a_cavity_outside_of_its_solid_in_a_file(tmp_path):
    """It was read as a second solid without a word."""
    m = sc.Model()
    b = m.box(10, 10, 10) - m.box(2, 2, 2, origin=(3, 3, 3))
    f = tmp_path / "a.step"
    b.export(str(f))
    text = f.read_text()
    assert "BREP_WITH_VOIDS" in text
    q = sc.Model().read_step(str(f))
    assert len(q.solids) == 1 and abs(q.volume - 992) < 1e-9
    away = []                                                                # the points of the cavity, 20 to the right
    for line in text.splitlines():
        if "CARTESIAN_POINT" in line:
            x = [float(v) for v in line[line.index(",(") + 2:line.index("))")].split(",")]
            if min(x) > 2.9 and max(x) < 5.1:
                line = line[:line.index(",(")] + ",(%r,%r,%r));" % (x[0] + 20, x[1], x[2])
        away.append(line)
    f.write_text("\n".join(away))
    with pytest.warns(UserWarning, match=r"not a cavity.*own"):
        q = sc.Model().read_step(str(f))
    assert len(q.solids) == 2


def test_a_tag_is_replayed_when_it_was_given():
    """A tagged face stays apart in a union. A tag given to a part after the union divided the union of the rebuilt model."""
    m = sc.Model(a=2.)
    a = m.box(m["a"], 2, 2)
    b = m.box(2, 2, 2, origin=(m["a"], 0, 0))
    first = a + b
    a.faces[4].tag("late")
    second = a + b
    second.faces[-1].tag("last")
    assert len(first.faces) == 6 and len(second.faces) == 7
    both = m.collect(second.translate(9, 0, 0), first)                       # the later one is met first
    for s, n in ((first, 6), (second, 7), (both, 13), (a, 6)):
        r = s.rebuild(a=2.5)
        assert len(r.faces) == n and sorted(map(sorted, (f.tags for f in r.faces))) == sorted(map(sorted, (f.tags for f in s.faces)))
        again = r.rebuild(a=2.)
        assert len(again.faces) == n and abs(again.volume - s.volume) < 1e-12
    e = first.edges[0]
    e.tag("edge")
    assert [x.point_at(.5) for x in first.rebuild().edges if "edge" in x.tags] == [e.point_at(.5)]


def test_a_boolean_leaves_the_tags_of_its_operands():
    """Two faces on the same place: the one of the first operand kept the tags of both, so that a rule for "xmin" found two faces of it afterwards."""
    m = sc.Model()
    a, b = m.box(2, 2, 2), m.box(2, 2, 2, origin=(2, 0, 0))
    tags = lambda s: [sorted(f.tags) for f in s.faces]
    was = tags(a), tags(b)
    for s in (a + b, a - b, a.common(b), m.fragment(a, b)):
        assert (tags(a), tags(b)) == was
    assert ["side", "xmax", "xmin"] in tags(s)                              # the face between the two cells


def test_solids_that_touch_do_not_cross():
    """check() reported every contact of two solids as "faces cross"; an overlap, also a very small one, still is one."""
    m = sc.Model()
    base = m.box(3, 3, 1)
    bored = base - m.cylinder(.5, 1, origin=(1.5, 1.5, 0))
    on = lambda x, d=0.: x.translate(1.5, 1.5, 1 - d)
    top = [m.box(1, 1, 1), m.sphere(.5, (0, 0, .5)), m.cylinder(.5, 1, origin=(0, 0, .5), axis=(1, 0, 0)), m.box(1, 1, 1).rotate(math.pi / 4, (0, 1, 0)).translate(0, 0, math.sqrt(.5)), m.cone(0, .5, 1)]
    crossed = lambda s: [d for d in s.rotate(.7, (1, 2, 3)).check() if d.kind == "faces cross"]
    for t in top:
        assert not crossed(m.collect(base, on(t)))
        for d in (1e-4, 1e-2):
            assert crossed(m.collect(base, on(t, d)))
    pin = lambda r: m.cylinder(r, 2, origin=(1.5, 1.5, -.5))
    assert not crossed(m.collect(bored, pin(.5))) and not crossed(m.collect(bored, pin(.49)))
    assert crossed(m.collect(base, pin(.5))) and crossed(m.collect(base, m.box(1, 1, 1, origin=(2.5, .5, .5))))


def test_flat_quadratic_elements_are_told():
    """What the last attempt left was not mentioned."""
    from structcad.mesh import FEMesh
    M = sc.Model().box(1, 1, 1).mesh(1.0, order=2)
    assert M._thin() is None
    n, q, x = FEMesh._thin(M, 2.0)
    assert n == len(M.solid_cells["tet10"]) and q == pytest.approx(1)


def test_a_cavity_that_touches_the_wall_in_a_file(tmp_path):
    """The first corner of its shell was the contact, and rounding made a second solid of the cavity: volume 238.88 for 237.84."""
    for i, turn in enumerate((0, .7, 2.)):
        m = sc.Model()
        s = m.box(5, 4, 5) - m.sphere(.5, (4.5, 2, 3.5)) - m.sphere(.5, (2, .5, 2.)) - m.cylinder(.5, 1, origin=(2, 3.5, 3)) - m.box(1, 1, 1, origin=(3, 2, .5))
        s = s.rotate(turn, (1, 2, 3))
        for name in ("a%d.step" % i, "a%d.igs" % i):
            f = str(tmp_path / name)
            s.export(f)
            q = getattr(sc.Model(), "read_step" if name.endswith("step") else "read_iges")(f)
            assert len(q.solids) == 1 and abs(q.volume - s.volume) < 1e-6
    assert abs(s.volume - (100 - 2 * math.pi / 6 - math.pi / 4 - 1)) < 1e-9


def test_a_neighbouring_edge_that_is_continued_has_no_double_point():
    """The edge beside the chamfer was continued beyond its end, which it then had twice: no direction there, and `volume` failed with "cdt: duplicate point"."""
    m = sc.Model()
    s = m.box(10, 9, 4) - m.cylinder(.7, 3.86, origin=(7.24, 4.71, 2.75), axis=(.63, -.71, .31))
    e = [e for e in s.edges if e.type == "line" and abs(e.midpoint[2] - 4) < 1e-9 and 1e-3 < e.midpoint[0] < 9.999 and 1e-3 < e.midpoint[1] < 8.999]
    for d in (.05, .083, .12):
        c = s.chamfer(d, e) if e else s
        assert all(x.length > 0 for x in c.edges) and sound(c)
