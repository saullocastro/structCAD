"""Booleans of shapes whose solids share faces: the solids and their common faces stay, new material goes where it is told to, and parts are chosen by material."""
import os
import sys

import numpy as np
import pytest

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "verification", "robust"))
import assemblies  # noqa: E402

import structcad as sc  # noqa: E402

DRILL = np.pi * .3 ** 2


def part(m):
    f = m.box(4, 4, 1).fragment(m.box(1, 1, m["h"], origin=(1, 1, 1)))
    common, = shared(f)
    common.tag("joint")
    return f


def shared(s):
    a = [{f.index: f for f in q.faces} for q in s.solids]
    return [f for i in range(len(a)) for j in range(i) for k, f in a[i].items() if k in a[j]]


def volumes(s):
    return [q.volume for q in s.solids]


@pytest.fixture
def m():
    return sc.Model(r=.3, h=1.)


@pytest.mark.parametrize("op, want", [("cut", [16 - DRILL, 1 - DRILL]), ("common", [DRILL, DRILL])])
def test_solids_stay_with_face_tag_nodes_and_derivatives(m, op, want):
    s = getattr(part(m), op)(m.cylinder(m["r"], 5, origin=(1.5, 1.5, -1)))
    assert np.allclose(volumes(s), want, atol=1e-10)
    joint, = shared(s)
    assert "joint" in joint.tags
    d = [q._props(3)[1][0] for q in s.solids]
    k = -1 if op == "cut" else 1
    assert np.allclose(d, [[k * 2 * np.pi * .3, 0], [k * 2 * np.pi * .3, 1 - DRILL if op == "cut" else DRILL]], atol=1e-9)
    assert assemblies.meshed(s, {}, None, None) == ""
    M = s.mesh(.3)
    V = M.sensitivity("r")
    on = [set(np.unique(t)) for t in (np.concatenate(v) for v in M._v)]
    both = sorted(on[0] & on[1])
    assert set(both) == set(M.nodes_of(joint)) and np.abs(V[both][:, 2]).max() < 1e-12      # the common nodes slide in the plane of the joint
    t = s.rebuild(r=.2, h=2.)
    assert len(t.solids) == 2 and len(shared(t)) == 1


def test_fuse_joins_what_is_touched(m):
    f = part(m)
    assert np.allclose(volumes(f + m.box(1, 1, .5, origin=(3, 3, 1))), [16.5, 1])
    assert np.allclose(volumes(f + m.box(1, 1, 3, origin=(1, 1, 0))), [16, 2])                # reaches through both, adds only on top
    assert np.allclose(volumes(f + m.box(1, 1, .5, origin=(1, 1, .2))), [16, 1])              # adds nothing
    assert np.allclose(volumes(f + m.box(1, 1, 1, origin=(9, 0, 0))), [16, 1, 1])
    assert np.allclose(volumes(f + m.box(1, 1, 1, origin=(4, 4, 0))), [16, 1, 1])             # an edge in common is no joint
    bridge = m.collect([m.box(1, 1, 1), m.box(1, 1, 1, origin=(3, 0, 0))]) + m.box(2, 1, 1, origin=(1, 0, 0))
    assert np.allclose(volumes(bridge), [4])


def test_ambiguous_fuse_is_refused_and_into_decides(m):
    f, rib = part(m), m.box(1, 1, 1, origin=(2, 1, 1))
    with pytest.raises(ValueError, match="touches solids 0 and 1 .* not clear which"):
        f + rib
    for k, v in ((0, [17, 1]), (1, [16, 2])):
        s = f.fuse(rib, into=k)
        assert np.allclose(volumes(s), v) and len(shared(s)) == 2
    with pytest.raises(ValueError, match="into=2, but the first shape has 2 solids"):
        f.fuse(rib, into=2)
    s = f.fuse(m.box(1, 1, 1, origin=(9, 0, 0)), rib, m.box(1, 1, 1, origin=(3, 1, 1)), into=1)      # followed through several passes
    assert np.allclose(sorted(volumes(s)), [1, 3, 16])
    assert np.allclose(volumes(s.rebuild(h=.5)), [16, 2.5, 1])


def test_cells_by_material(m):
    a, b, c = m.box(4, 4, 1), m.box(2, 2, 2, origin=(1, 1, .5)), m.cylinder(m["r"], 5, origin=(2, 2, -1))
    s = m.cells([a, b, c])
    assert sorted(s.info["inside"]) == [(0,), (0, 1), (0, 1, 2), (0, 2), (1,), (1, 2), (2,), (2,)]
    s = m.cells([a, b, c], {"steel": (0, 2), "rubber": (1, 2), "core": [((0, 2), ()), ((1, 2), ())]})
    assert s.info["materials"] == ["steel", "rubber", "core"] and s.info["inside"] == [(0, 1), (1,), (0, 1, 2)]
    assert np.allclose(volumes(s), [16 - DRILL, 6 - 1.5 * DRILL, 2.5 * DRILL])
    t = s.rebuild(r=.2)
    assert t.info["materials"] == s.info["materials"] and np.isclose(t.solids[2].volume, 2.5 * np.pi * .04)
    assert not m.cells([a, c], {"none": ((0, 1), 0)}).solids
    for rule, text in (((3, ()), "names shape 3"), (((), 0), "no shape inside"), (0, "must be a pair")):
        with pytest.raises(ValueError, match=text):
            m.cells([a, b, c], {"x": rule})
    with pytest.raises(ValueError, match="shape 1 has no solids"):
        m.cells([a, m.rect(1, 1)])


def test_solids_side_by_side(m):
    """Solids that touch without a shared face are cut each on its own."""
    s = m.collect([m.box(1, 1, 1), m.box(1, 1, 1, origin=(1, .5, 0))]) - m.box(1, 1, 3, origin=(.5, .25, -1))
    assert np.allclose(volumes(s), [1 - .375, 1 - .375])


@pytest.mark.parametrize("seed", [2, 5, 6, 33, 1017, 2031, 2048])
def test_random_assemblies(seed):
    bad, n = assemblies.check(seed, mesh=seed in (6, 33))
    assert not bad and n["solids"] > 0


def test_parts_that_touch_along_a_tangent_line_are_two(m):
    """Bore and wall leave the common edge in the same direction: the second order decides which faces belong together. The volume was right, but the parts were one solid."""
    s = m.cylinder(1, 1) - m.cylinder(.5, 1, origin=(.5, 0, 0)) - m.cylinder(.5, 1, origin=(-.5, 0, 0))
    assert np.allclose(volumes(s), [np.pi / 4] * 2)
    s = m.box(2, 2, 1) - m.cylinder(.5, 1, origin=(.5, 1, 0)) - m.cylinder(.5, 1, origin=(1.5, 1, 0))
    assert np.allclose(volumes(s), [2 - np.pi / 4] * 2)
    assert len((m.cylinder(1, 1) - m.cylinder(.5, 1, origin=(.5, 0, 0))).solids) == 1


def test_side_of_a_whole_sphere_and_torus(m):
    """One sphere or torus as the whole boundary: the side comes from the distance. With a cap missing, or a cavity, it does not."""
    g = np.random.default_rng(4)
    a = np.array([.3, -.5, .8]) / np.linalg.norm([.3, -.5, .8])
    c = np.array([4., -2., 7.])
    ball, ring = m.sphere(1.3, tuple(c)), m.torus(1.5, .4, center=tuple(c), axis=tuple(a))
    shell = ball - m.sphere(.7, tuple(c))
    cap = ball & m.box(9, 9, 9, origin=(0, -6, 7.2))
    for X in c + g.uniform(-2, 2, (400, 3)):
        r, z = np.linalg.norm(X - c), (X - c) @ a
        t = np.hypot(np.linalg.norm(X - c - z * a) - 1.5, z)
        p = tuple(map(float, X))
        assert (ball.contains(p), ring.contains(p)) == (1 if r < 1.3 else -1, 1 if t < .4 else -1)
        assert shell.contains(p) == (1 if .7 < r < 1.3 else -1) and cap.contains(p) == (1 if r < 1.3 and X[2] > 7.2 else -1)
    on = c + 1.3 * a
    assert ball.contains(tuple(on)) == 0 and ball.contains(tuple(c)) == 1 and ring.contains(tuple(c)) == -1
