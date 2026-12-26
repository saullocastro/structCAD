"""Faults found by the second review before the first release, each with the small example that showed it."""
import os
import subprocess
import sys
import numpy as np
import pytest

import structcad as sc


def test_rules_with_values_of_parameters_follow_the_rebuild():
    """The rule kept the value of the first model: at t=20 it also took the four upright edges, without a message."""
    m = sc.Model(t=10., r=1.)
    top = m.box(30, 20, m["t"]).fillet(m["r"], lambda e: e.midpoint[2] > m["t"].value - 1e-6)
    right = sc.Model().box(30, 20, 20).fillet(1, lambda e: e.midpoint[2] > 20 - 1e-6)
    b = top.rebuild(t=20.)
    assert len(b.faces) == len(top.faces) and abs(b.volume/right.volume - 1) < 1e-12
    c = b.rebuild(t=5.)                                                  # rules of a rebuilt shape, built again
    assert len(c.faces) == len(top.faces) and abs(max(f.centroid[2] for f in c.faces) - 5) < 1e-9
    assert m["t"].value == 10 and m.values["t"] == 10                    # outside of the rule nothing changed

    m = sc.Model(t=10.)
    for rule in (lambda f: abs(f.centroid[2] - float(m["t"])) < 1e-9, lambda f: abs(f.centroid[2] - m.values["t"]) < 1e-9, lambda f: f"{f.centroid[2]:.3f}" == f"{m['t']:.3f}"):
        s = m.box(30, 20, m["t"]).shell(1., open=rule)
        assert abs(s.rebuild(t=20.).volume - (30*20*20 - 28*18*19)) < 1e-9


def test_rules_of_constraints_follow_the_rebuild():
    m = sc.Model(t=10.)
    a = sc.Assembly().add(m.box(30, 20, m["t"]), "base").add(m.box(5, 5, 5), "top")
    a.mate(("base", lambda f: abs(f.centroid[2] - m["t"].value) < 1e-9), ("top", "zmin")).solve()
    assert abs(a.rebuild(t=20.).placed_shapes()[1].bbox[0][2] - 20) < 1e-9


def test_a_rule_that_fails_leaves_the_values_alone():
    m = sc.Model(t=10.)
    s = m.box(30, 20, m["t"]).fillet(1., lambda e: e.midpoint[2] > m["t"].value - 1e-6 and (m["t"].value < 15 or 1/0))
    with pytest.raises(ZeroDivisionError):
        s.rebuild(t=20.)
    assert m["t"].value == 10


@pytest.mark.parametrize("scale", (1e-3, 1., 1e3))
def test_revolved_walls_with_a_parameter_are_cylinders(scale):
    """The wall of a counterbored hole had the type "cone", so that rules for cylinders missed it."""
    m = sc.Model(r=7.3*scale)
    block = m.box(140*scale, 60*scale, 16*scale, origin=(-60*scale, -30*scale, 0))
    s = block.hole(m["r"], origin=(scale/10, 0, 16*scale), counterbore=(15*scale, 5*scale))
    assert sorted(f.type for f in s.faces if f.type != "plane") == ["cylinder"]*4
    s = block.hole(m["r"], origin=(0, 0, 16*scale), countersink=(15*scale, np.pi/2))
    assert sorted(f.type for f in s.faces if f.type != "plane") == ["cone"]*2 + ["cylinder"]*2
    m = sc.Model(a=5., b=5.)                                             # equal only now: stays a cone, with both derivatives
    s = m.cone(m["a"], m["b"], 3.)
    assert {f.type for f in s.faces} == {"plane", "cone"} and np.allclose(s.measure()["d_measure"], np.pi*15)


def test_loads_given_as_expressions_have_derivatives():
    """force=5 became (5, 5, 5), nan was accepted, and a pressure that is an expression lost its derivative."""
    from structcad.structural import nodal_loads
    m = sc.Model(q=2., b=4.)
    M = m.box(3., m["b"], 1.).mesh(1.)
    F, dF = nodal_loads(M, "zmax", pressure=m["q"], derivatives=True)
    assert np.allclose(F.sum(0), (0, 0, -24)) and np.allclose(dF.sum(0)[2], (-12, -6))
    F, dF = nodal_loads(M, "zmax", force=(m["q"], 0., m["q"]*m["b"]), derivatives=True)
    assert np.allclose(F.sum(0), (24, 0, 96)) and np.allclose(dF.sum(0), [(12, 6), (0, 0), (48, 48)])
    for bad in (dict(force=5.), dict(pressure=np.nan), dict(force=(0, np.inf, 0)), dict(pressure="2")):
        with pytest.raises((TypeError, ValueError), match="nodal_loads"):
            nodal_loads(M, "zmax", **bad)


def test_nothing_is_ignored():
    m = sc.Model(x=1.)
    b = m.box(30, 20, 10)
    for text, call in {"plain numbers are needed": lambda: b.distances([(m["x"], 0., 20.)]), "nodes: plain numbers": lambda: m.from_triangles([(m["x"], 0, 0), (0, 1, 0), (0, 0, 1)], [(0, 1, 2)]),
                       "a radius and a depth": lambda: b.hole(3, (9, 9, 10), counterbore=(5, 2, 1)), "outward must be True or False": lambda: b.shell(1, "zmax", outward="no"),
                       "touching must be True": lambda: b.interferes(b, touching="no"), "name must not be empty": lambda: b.tag(""), "must not be zero": lambda: m.line((0, 0, 0), (1, 0, 0)).offset_wire(1, normal=(0, 0, 0)),
                       "part: a shape or an assembly": lambda: sc.Assembly().add(5), "scale is not finite": lambda: b.mesh(9).deformed(np.zeros((8, 3)), scale=np.nan), "name of a file": lambda: m.read_step(7)}.items():
        with pytest.raises((TypeError, ValueError), match=text):
            call()
    with pytest.raises((KeyError, TypeError)):
        b.mesh(9.).quality(colour=1)
    assert b.fillet(1., "zmax", min_angle=np.float32(.3)).volume == b.fillet(1., "zmax", min_angle=float(np.float32(.3))).volume


@pytest.mark.skipif(sys.platform == "emscripten", reason="needs other processes, which WebAssembly does not have")
@pytest.mark.parametrize("part", (1, 2, 3, 4))
def test_wrong_arguments_of_all_functions(part):
    """verification/robust/arguments.py: every argument of every public function, with wrong and unusual values."""
    env = {**os.environ, "PYTHONPATH": os.pathsep.join([os.path.dirname(os.path.dirname(os.path.abspath(sc.__file__))), os.environ.get("PYTHONPATH", "")])}      # the same package as here
    r = subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verification", "robust", "arguments.py"), f"--{part}/4"], capture_output=True, text=True, env=env)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-2000:]


def test_tag_of_the_faces_that_a_rule_selects():
    m = sc.Model(h=3.)
    s = m.box(3, 2, 1) + m.box(1, 2, m["h"])
    b = s.tag("load", lambda f: f.centroid[2] > m["h"].value - 1e-9)
    assert not s.faces_with("load") and abs(sum(f.area for f in b.faces_with("load")) - 2) < 1e-12 and b.volume == s.volume
    c = b.rebuild(h=5.)
    assert np.allclose([f.centroid[2] for f in c.faces_with("load")], [5.], rtol=0, atol=1e-12) and np.allclose(c.measure()["d_measure"], 2)
    assert len(c.fillet(.1, "load").faces_with("fillet")) == len(s.rebuild(h=5.).fillet(.1, lambda e: e.midpoint[2] > 5 - 1e-9).faces_with("fillet"))
    M = b.mesh(1., order=2)
    assert len(M.nodes_of(b.faces_with("load")[0])) and M.n_inverted == 0
    with pytest.raises(ValueError, match="no faces selected: the rule is false for all"):
        s.tag("load", lambda f: False)


def test_fields_are_displacements():
    """The check of the arguments refused a field, which the documentation names."""
    m = sc.Model()
    mesh = m.box(2, 1, 1).mesh(.5)
    U = mesh.nodes*(.1, 0, 0)
    assert np.allclose(mesh.deformed(mesh.field(U)).nodes, mesh.deformed(U).nodes)
    assert mesh.deformed(mesh.field(U), scale=2).measure() == pytest.approx(2.4)
