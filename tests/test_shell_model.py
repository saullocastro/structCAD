"""Shell models from solids: 38 parts with closed formulas, rays through the solids, derivatives, links, files, refusals; no answer that is wrong without a message."""
import os
import sys
import warnings

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verification", "structural"))
import shell_checks as checks  # noqa: E402
import thin_parts as tp  # noqa: E402

sc, shell_model = tp.sc, tp.shell_model
CURVED = ("tube_with_ring", "tube_with_thick_band", "bend_with_pad", "angle_with_fillet")      # the triangles of curved faces are not exact


@pytest.mark.parametrize("name", tp.PARTS)
def test_parts(name):
    """Thickness, offset and area of every wall by hand; the difference of the volumes is what the joints explain; rays; derivatives against rebuilds."""
    m, s = tp.model(name)
    q = shell_model(s, thick="ignore")
    text, ok = tp.check(name, s, q)
    assert ok, text
    if name != "plate_with_block":
        assert not q.thick and abs(q.volume - q.joint_volume - s.volume) < (1.2e-3 if name not in ("angle_with_fillet", "tube_with_ring") else 1e-2) * s.volume
    assert {w["solid"] for w in q.walls} == set(range(len(s.solids)))
    mesh = q.mesh(.2 if name == "angle_with_fillet" else .25)              # the share of elements beside a joint grows with their size
    seen, joint, worst, wrong = checks.rays(s, mesh, 1e-2 if name in CURVED else 0)
    assert not wrong and joint < .08 * seen
    on, d = checks.moved(q, mesh)
    assert on < 1e-9 and d < 1e-6
    f = tp.PARTS[name].walls
    if f:                                                              # derivatives of volume by hand, without the kernel: sum of t A
        g = tp.derivative(lambda p: sum(t * a for t, _, a in f(p)), name)
        h = 1e-5
        v = [shell_model(tp.model(name, **{k: tp.PARTS[name].params[k] + e})[1], thick="ignore") for k in list(g)[:1] for e in (h, -h)]
        k = list(g)[0]
        if name not in ("tube_with_thick_band", "tube_with_ring"):
            assert abs((v[0].volume - v[1].volume) / (2 * h) - g[k].imag / 1e-30) < 1e-5 * max(1, abs(g[k].imag / 1e-30))


@pytest.mark.parametrize("joints", ["links", "strip"])
@pytest.mark.parametrize("name", tp.PARTS)
def test_every_wall_at_its_middle(name, joints):
    m, s = tp.model(name)
    if (name, joints) == ("pad_with_chamfer", "strip"):
        with pytest.raises(ValueError, match="does not stand on the sheets, so no strip fits it"):
            shell_model(s, joints=joints)
        return
    q = shell_model(s, joints=joints, thick="ignore")
    with warnings.catch_warnings():
        warnings.simplefilter("error")                                 # also: all parts of the mesh are connected
        mesh = q.mesh(.25)
    if name not in ("ply_drop_ramp",):
        assert max(abs(e).max() for e in mesh.offset.values()) < 1e-9
    assert not (joints == "strip" and len(s.solids) == 1 and mesh.links)
    follow = [i for i, _, _ in mesh.links]
    assert len(set(follow)) == len(follow)


def test_links_carry_rigid_motions():
    m, s = tp.model("lap_joint")
    mesh = shell_model(s, joints="links").mesh(.3)
    a, r = np.array([.3, -.2, .5]), np.array([.1, .4, -.7])
    U = np.hstack([a + np.cross(r, mesh.nodes), np.tile(r, (len(mesh.nodes), 1))]).ravel()
    eq = mesh.link_equations()
    assert len(eq) == 6 * len(mesh.links) > 0
    assert max(abs(sum(v * U[6 * n + d] for n, d, v in q)) for q in eq) < 1e-12


@pytest.mark.parametrize("seed", range(24))
def test_random_panels(seed):
    r = checks.one(seed)
    assert not r.startswith("WRONG") and r == "ok", r


@pytest.mark.parametrize("scale", [1e-3, 1e3])
def test_scale(scale):
    m = sc.Model(t=.05 * scale, s=.04 * scale)
    t, s = m["t"], m["s"]
    b = lambda x, y, z: m.box(x[1] - x[0], y[1] - y[0], z[1] - z[0], origin=(x[0], y[0], z[0]))
    k = scale
    solid = b((0, 6 * k), (0, 4 * k), (0, t)) + b((0, 6 * k), (1.6 * k, 2.4 * k), (0, t + s)) + b((0, 6 * k), (1.97 * k, 2.03 * k), (0, .65 * k))
    q = shell_model(solid)
    A = tp.table([(w["thickness"][0] / k, w["offset"][0] / k, w["area"] / k**2) for w in q.walls])
    want = tp.table([(.05, 0, 19.2), (.09, .02, 4.8), (.06, 0, 6 * .625)])
    assert A.keys() == want.keys() and all(abs(A[i] - want[i]) < 1e-9 for i in A)


def test_adhesive_layer():
    m = sc.Model(g=.01)
    s = m.collect([m.box(5, 3, .1), m.box(5, 3, .1, origin=(4, 0, .1 + m["g"]))])
    q = shell_model(s, gap=.02)
    mesh = q.mesh(.5)
    assert sorted({round(w["offset"][0], 9) for w in q.walls}) in ([0, .11], [-.11, 0])
    k = np.unique(np.abs(np.concatenate([d.ravel() for d in mesh.d_offset.values()])).round(9))
    assert k.tolist() == [0, 1]                                        # the offset follows the gap
    assert len(shell_model(s).shape.faces) == 2                        # without the gap two sheets that do not touch


def test_thick_parts_are_named():
    m, s = tp.model("plate_with_block")
    with pytest.warns(UserWarning, match=r"1 part of the body not thin .* solid 0 between \(1, 1, 0\) and \(2, 2, 1.1\)"):
        q = shell_model(s)
    assert len(q.thick) == 1 and q.thick[0]["distance"] > .5
    with pytest.raises(ValueError, match="not thin"):
        shell_model(s, thick="refuse")
    with pytest.raises(ValueError, match="no wall found"):
        shell_model(m.box(1, 1, 1))


@pytest.mark.parametrize("cut", ["not to the middle", "flat", "drilling", "hollow"])
def test_cuts_that_do_not_go_straight_through(cut):
    m = sc.Model()
    s = m.box(4, 3, .1)
    if cut in ("not to the middle", "flat"):
        s = s + m.box(.1, 3, 1, origin=(2, 0, .05)) - m.cylinder(.3, 3, origin=(2.345 if cut != "flat" else 2.32, 1.5, -1))
    elif cut == "drilling":
        s = s - m.cylinder(.03, 9, origin=(2, -1, .05), axis=(0, 1, 0))
    else:
        s = s - m.sphere(.03, center=(2, 1.5, .05))
    with pytest.warns(UserWarning, match="does not cut it straight through"):
        shell_model(s)


@pytest.mark.parametrize("name", sorted(tp.PARTS))
def test_no_false_alarm_about_cuts(name):
    assert not shell_model(tp.model(name)[1], thick="ignore")._notch


def test_wrong_input():
    m = sc.Model()
    p = m.box(4, 3, .1)
    for kw, text in ((dict(joints="glue"), "joints must be"), (dict(thick="no"), "thick must be"), (dict(gap=-1.), "gap must not be negative"), (dict(max_thickness=0.), "must be positive")):
        with pytest.raises(ValueError, match=text):
            shell_model(p, **kw)
    with pytest.raises(ValueError, match="needs a solid"):
        shell_model(m.rect(1, 1))
    with pytest.raises(ValueError, match="cannot hold the"):
        shell_model(tp.model("lap_joint")[1], joints="links").mesh(.5).export("/nonexistent/a.vtk")
    with pytest.raises(ValueError, match="can be written to"):
        shell_model(p).mesh(1.).export("/nonexistent/a.stl")


def test_files(tmp_path):
    """Thickness and offset of every element, read back from the files by a few lines of text processing."""
    m, s = tp.model("T_bonded")
    mesh = shell_model(s).mesh(.4)
    t, e, k = (np.concatenate([np.asarray(q[n]).reshape(len(mesh.cells[n]), -1).mean(1) for n in mesh.cells]) for q in (mesh.thickness, mesh.offset, mesh.solid))
    n = len(t)
    L = open(mesh.export(tmp_path / "a.bdf")).read().split("\n")
    rows = [(L[i].ljust(72) + L[i + 1][8:].ljust(64)) for i in range(len(L)) if L[i].startswith("CQUAD4")]
    f = np.array([[float(r[8 * j:8 * j + 8] or 0) for j in (1, 2, 8, 11, 12, 13, 14)] for r in rows])
    first = mesh.cells["quad4"].shape[0]
    assert len(f) == first and np.allclose(f[:, 1], k[:first] + 1) and np.allclose(f[:, 2], e[:first], atol=1e-7) and np.allclose(f[:, 3:], t[:first, None], rtol=1e-6)
    L = open(mesh.export(tmp_path / "a.inp")).read().split("\n")
    T, O, sets, name = np.zeros(n), np.zeros(n), {}, None
    for i, q in enumerate(L):
        if q.startswith("*ELSET"):
            name = q.split("=")[1]
            sets[name] = []
        elif q.startswith("*SHELL SECTION"):
            ids = np.array(sets[q.split("ELSET=")[1].split(",")[0]]) - 1
            T[ids] = float(L[i + 1].split(",")[0])
            O[ids] = -float(q.split("OFFSET=")[1]) * T[ids]
            name = None
        elif q.startswith("*"):
            name = None
        elif name:
            sets[name] += [int(v) for v in q.split(",")]
    assert np.allclose(T, t) and np.allclose(O, e, atol=1e-9)
    text = open(mesh.export(tmp_path / "a.vtk")).read()
    v = np.array(text.split("SCALARS offset double 1\nLOOKUP_TABLE default\n")[1].split("SCALARS")[0].split(), float)
    assert np.allclose(v, e, atol=1e-9)
    assert open(mesh.export(tmp_path / "a.msh")).read().count("$ElementNodeData") == 2
    linked = shell_model(s, joints="links").mesh(.4)
    text = open(linked.export(tmp_path / "b.inp")).read()
    assert text.count("*EQUATION") == 6 * len(linked.links) > 0
    lines = open(linked.export(tmp_path / "b.bdf")).read().split("\n")
    assert sum(q.startswith("MPC*") for q in lines) == 6 * len(linked.links) and max(map(len, lines)) <= 73


def test_quadratic_elements():
    m, s = tp.model("tube_with_thick_band")
    mesh = shell_model(s).mesh(.4, order=2)
    k = next(iter(mesh.cells))
    assert mesh.cells[k].shape[1] in (8, 9) and set(np.unique(mesh.thickness[k].round(9))) == {.06, .11}
