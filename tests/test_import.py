"""STEP import: exact measures against closed formulas, cutting of faces at seams and poles, orientation repair, units, assemblies."""
import re
from math import pi, sqrt
import numpy as np
import pytest
import structcad as sc


def back(tmp_path, shape, edit=None, **k):
    """Write a shape as STEP, edit the text if asked, and read it into a new model."""
    p = tmp_path / "a.step"
    shape.export(str(p))
    if edit:
        p.write_text(edit(p.read_text()))
    return sc.Model().read_step(str(p), **k)


def area(s):
    """Sum of the areas of the faces."""
    return sum(f.area for f in s.faces)


@pytest.mark.parametrize("make,V", [
    (lambda m: m.box(3, 2, 1), 6), (lambda m: m.cylinder(1, 2), 2 * pi), (lambda m: m.cone(1, 0, 2), 2 * pi / 3),
    (lambda m: m.sphere(1.5), 4.5 * pi), (lambda m: m.torus(2, .5), pi**2), (lambda m: m.sphere(1) - m.cylinder(.3, 4, origin=(0, 0, -2)), 4 / 3 * pi * .91**1.5),
    (lambda m: m.box(4, 3, 1) - m.cylinder(.5, 1, origin=(2, 1.5, 0)), 12 - pi / 4)])
def test_round_trip(tmp_path, make, V):
    """Exported and imported shapes keep their closed-form volume to 1e-10."""
    s = back(tmp_path, make(sc.Model()))
    assert len(s.solids) == 1 and s.volume == pytest.approx(V, rel=1e-10)


def test_units(tmp_path):
    """A file in mm is converted to m and to inches."""
    b = sc.Model().box(3, 2, 1)
    v = back(tmp_path, b).volume
    assert back(tmp_path, b, units="m").volume == pytest.approx(v * 1e-9, rel=1e-12)
    assert back(tmp_path, b, units="in").volume == pytest.approx(v / 25.4**3, rel=1e-12)


HEAD = """ISO-10303-21;
HEADER;FILE_DESCRIPTION((''),'2;1');FILE_NAME('','',(''),(''),'','','');FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;
DATA;
#1=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#5))GLOBAL_UNIT_ASSIGNED_CONTEXT((#2,#3,#4))REPRESENTATION_CONTEXT('',''));
#2=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#3=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#4=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#5=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#2,'','');
#6=CARTESIAN_POINT('',(0.,0.,0.));#7=DIRECTION('',(0.,0.,1.));#8=DIRECTION('',(1.,0.,0.));#9=AXIS2_PLACEMENT_3D('',#6,#7,#8);
"""
# a full torus the way other programs write it: one face, one vertex, both seams used twice
TORUS = HEAD + """#10=CARTESIAN_POINT('',(2.5,0.,0.));#11=VERTEX_POINT('',#10);
#12=CIRCLE('',#9,2.5);#13=EDGE_CURVE('',#11,#11,#12,.T.);
#14=CARTESIAN_POINT('',(2.,0.,0.));#15=DIRECTION('',(0.,-1.,0.));#16=AXIS2_PLACEMENT_3D('',#14,#15,#8);#17=CIRCLE('',#16,0.5);
#18=EDGE_CURVE('',#11,#11,#17,.T.);
#19=ORIENTED_EDGE('',*,*,#13,.T.);#20=ORIENTED_EDGE('',*,*,#18,.T.);#21=ORIENTED_EDGE('',*,*,#13,.F.);#22=ORIENTED_EDGE('',*,*,#18,.F.);
#23=EDGE_LOOP('',(#19,#20,#21,#22));#24=FACE_BOUND('',#23,.T.);#25=TOROIDAL_SURFACE('',#9,2.,0.5);#26=ADVANCED_FACE('skin',(#24),#25,.T.);
#27=CLOSED_SHELL('',(#26));#28=MANIFOLD_SOLID_BREP('',#27);#29=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#28),#1);
ENDSEC;
END-ISO-10303-21;
"""


def read(tmp_path, text, **k):
    """Read a STEP file given as text."""
    p = tmp_path / "t.step"
    p.write_text(text)
    return sc.Model().read_step(str(p), **k)


def test_seams_of_a_torus(tmp_path):
    """Full torus as one face whose seams are used twice: closed-form volume and area, and the name of the face as a tag."""
    s = read(tmp_path, TORUS)
    assert s.volume == pytest.approx(pi**2, rel=1e-11) and area(s) == pytest.approx(4 * pi**2, rel=1e-11)
    assert all("skin" in f.tags for f in s.faces)


CYL = HEAD + """#10=CARTESIAN_POINT('',(1.,0.,0.));#11=VERTEX_POINT('',#10);#12=CARTESIAN_POINT('',(1.,0.,2.));#13=VERTEX_POINT('',#12);
#14=CIRCLE('',#9,1.);#15=EDGE_CURVE('',#11,#11,#14,.T.);
#16=CARTESIAN_POINT('',(0.,0.,2.));#17=AXIS2_PLACEMENT_3D('',#16,#7,#8);#18=CIRCLE('',#17,1.);#19=EDGE_CURVE('',#13,#13,#18,.T.);
#20=VECTOR('',#7,1.);#21=LINE('',#10,#20);#22=EDGE_CURVE('',#11,#13,#21,.T.);
#23=ORIENTED_EDGE('',*,*,#15,.T.);#24=ORIENTED_EDGE('',*,*,#22,.T.);#25=ORIENTED_EDGE('',*,*,#19,.F.);#26=ORIENTED_EDGE('',*,*,#22,.F.);
#27=EDGE_LOOP('',(#23,#24,#25,#26));#28=FACE_BOUND('',#27,.SIDE.);#29=CYLINDRICAL_SURFACE('',#9,1.);#30=ADVANCED_FACE('',(#28),#29,.T.);
#31=ORIENTED_EDGE('',*,*,#15,.F.);#32=EDGE_LOOP('',(#31));#33=FACE_BOUND('',#32,.T.);#34=PLANE('',#9);#35=ADVANCED_FACE('',(#33),#34,.F.);
#36=ORIENTED_EDGE('',*,*,#19,.T.);#37=EDGE_LOOP('',(#36));#38=FACE_BOUND('',#37,.T.);#39=PLANE('',#17);#40=ADVANCED_FACE('',(#38),#39,.T.);
#41=CLOSED_SHELL('',(#30,#35,#40));#42=MANIFOLD_SOLID_BREP('',#41);#43=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#42),#1);
ENDSEC;
END-ISO-10303-21;
"""


@pytest.mark.parametrize("side", ["T", "F"])
def test_outline_that_runs_the_wrong_way(tmp_path, side):
    """OCCT writes some faces with the outline reversed; the neighbours and the seam show what is meant."""
    s = read(tmp_path, CYL.replace(".SIDE.", f".{side}."))
    assert s.volume == pytest.approx(2 * pi, rel=1e-12) and area(s) == pytest.approx(6 * pi, rel=1e-12)


def test_boolean_and_mesh_on_an_import(tmp_path):
    """An imported cylinder is cut by a native box: the volumes of the parts add up, and a mesh has the volume of the part."""
    s = read(tmp_path, CYL.replace(".SIDE.", ".T."))
    b = s.model.box(3, 3, 3, origin=(.2, -1.5, .5))
    assert (s - b).volume + (s & b).volume == pytest.approx(2 * pi, rel=1e-11)
    M = (s - b).mesh(.4, order=2)
    assert M.measure() == pytest.approx((s - b).volume, rel=2e-3)


def test_errors(tmp_path):
    """Text that is not STEP, a file without solids, and a missing entity are refused with a message."""
    with pytest.raises(ValueError, match="not a STEP file"):
        read(tmp_path, "solid")
    with pytest.raises(ValueError, match="no solids"):
        read(tmp_path, HEAD + "ENDSEC;\nEND-ISO-10303-21;\n")
    with pytest.raises(ValueError, match="missing"):
        read(tmp_path, re.sub(r"#14=CIRCLE[^;]*;", "", CYL).replace(".SIDE.", ".T."))


# -- kernel gaps that imported shapes brought to light; all of them can occur in native models
@pytest.mark.parametrize("o", [(-2, -.128, -1), (-.128, -.128, .86), (.3, -2, -1)])
def test_plane_next_to_a_cone_tip(o):
    """Cone cut by a box close to its tip: the volumes of the parts add up to 1e-10."""
    m = sc.Model()
    c, b = m.cone(1, 0, 2), m.box(4, 4, 4, origin=o)
    assert (c - b).volume + (c & b).volume == pytest.approx(c.volume, rel=1e-10)


@pytest.mark.parametrize("o,w", [((0, -2, -1), 4), ((0, 0, -1), 4), ((0, -.05, -1), .1), ((0, -.03, -1), .1)])
def test_plane_through_a_cone_tip(o, w):
    """Cone cut by planes through its tip: the volumes add up, and half or a quarter of the cone is removed exactly."""
    m = sc.Model()
    c, b = m.cone(1, 0, 2), m.box(4, w, 4, origin=o)
    d = c - b
    assert d.volume + (c & b).volume == pytest.approx(c.volume, rel=1e-10)
    if w == 4:
        assert d.volume == pytest.approx(2 * pi / 3 * (.5 if o[1] else .75), rel=1e-12)


@pytest.mark.parametrize("make", [
    lambda m: m.cone(1, 0, 2), lambda m: m.cone(.3, 0, 3), lambda m: m.cone(1, 0, 2) - m.box(4, .1, 4, origin=(0, -.05, -1)),
    lambda m: m.cone(2, 0, 4) - m.cone(1, 0, 2), lambda m: m.face(m.ellipse(1, 2, (0, 0, 0))).extrude(1)])
def test_quadratic_tets_at_tips(make):
    """Quadratic tetrahedra at tips and in slim or curved parts are not inverted and have the exact volume to 2e-3."""
    s = make(sc.Model())
    lo, hi = s.bbox
    M = s.mesh(max(np.subtract(hi, lo)) / 8, order=2)
    assert M.n_inverted() == 0 and M.measure() == pytest.approx(s.volume, rel=2e-3)


def dome(m, a, h):
    """Half an ellipsoid of revolution from a rational spline, with the semi-axes a and h."""
    return m.revolve(m.face(m.wire(m.bspline([(a, 0, 0), (a, 0, h), (0, 0, h)], degree=2, weights=[1, sqrt(.5), 1]), m.line((0, 0, h), (0, 0, 0)), m.line((0, 0, 0), (a, 0, 0)))))


def test_spline_revolved_up_to_the_axis():
    """Spline dome with a pole: volume 2/3 pi a^2 h and its derivatives, a cut, and gradients of the mesh and their adjoint."""
    m = sc.Model()
    a, h = m.param("a", 2.), m.param("h", 1.)
    s = dome(m, a, h)
    assert s.volume == pytest.approx(8 / 3 * pi, rel=1e-12)
    assert s.measure()["d_measure"] == pytest.approx([8 / 3 * pi, 8 / 3 * pi], rel=1e-10)        # V = 2/3 pi a^2 h
    b = m.box(5, 5, 5, origin=(.13, -2.5, -1))
    assert (s - b).volume + (s & b).volume == pytest.approx(s.volume, rel=1e-10)
    M = s.mesh(.5, order=2)
    e = 1e-5
    fd = (M.morph(a=2 + e) - M.morph(a=2 - e)) / (2 * e)
    J = M.jacobian()
    assert np.abs(J[:, :, 0] - fd).max() < 1e-8
    g = np.random.default_rng(0).random(M.nodes.shape)
    assert M.vjp(g) == pytest.approx(np.einsum("ij,ijk->k", g, J), rel=1e-10)


# ---------------------------------------------------------------------------------------------- damaged files
def damaged(text, start, n, seed=3):
    """Texts with 1, 3 or 20 wrong characters behind the place `start`, and texts that end early."""
    import random
    r = random.Random(seed)
    for k in range(n):
        q = list(text)
        for i in (r.randrange(start, len(q) - 1) for _ in range((1, 3, 20)[k % 3])):
            q[i] = r.choice("0123456789,()#'.-;$*E ") if q[i] != "\n" else q[i]
        yield "".join(q)
    for f in (.03, .2, .45, .7, .9, .97, .999):
        yield text[:int(len(text) * f)]


def outcome(read, path, text):
    """Area of what is read, or the message. Anything but these errors fails the test, and so does a crash."""
    path.write_text(text)
    try:
        return read(str(path)).area
    except (ValueError, RuntimeError, IndexError, TypeError, KeyError) as e:
        return f"{type(e).__name__}: {e}"


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("ext", ["step", "igs"])
def test_damaged_files_give_a_message(tmp_path, ext, monkeypatch):
    """The fast reader leaves whatever is unusual to the reader in Python, so that both give the same shapes and messages, and neither crashes."""
    from structcad import _core
    m = sc.Model()
    parts = [m.box(3, 2, 1) - m.cylinder(.3, 3, origin=(1, 1, -1)) + m.sphere(.4, center=(3, 1, .5)), m.nurbs_face([[(x, y, .3 * (0 < x < 3 and 0 < y < 3)) for y in range(4)] for x in range(4)])]
    texts = []
    for s in parts:
        s.export(str(tmp_path / f"a.{ext}"))
        t = (tmp_path / f"a.{ext}").read_text()
        texts += damaged(t, t.index("DATA;") if ext == "step" else 4 * 81, 30)
    read = lambda p: (sc.Model().read_step if ext == "step" else sc.Model().read_iges)(p)
    fast = [outcome(read, tmp_path / f"x.{ext}", t) for t in texts]

    def off(*a):
        raise RuntimeError("switched off")
    monkeypatch.setattr(_core, dict(step="StepShapes", igs="IgesSolids")[ext], off)
    slow = [outcome(read, tmp_path / f"x.{ext}", t) for t in texts]
    assert sum(isinstance(q, float) for q in fast) > 5 and sum(isinstance(q, str) for q in fast) > 20
    for a, b in zip(fast, slow):
        assert a == b or (isinstance(a, float) and a == pytest.approx(b, rel=1e-12))


@pytest.mark.parametrize("edit,message", [
    (lambda t: t.replace("DATA;", "DATA;\n#999999=FOO(" + "(" * 200000 + ")" * 200000 + ");"), "nested too deeply"),
    (lambda t: t.replace("DATA;", "DATA;\n#999999=FOO(" + "(" * 200000), "nested too deeply"),
    (lambda t: re.sub(r"#(\d+)(\s*=\s*ADVANCED_FACE)", r"#99999999999999999999\1\2", t), "cannot read"),
    (lambda t: re.sub(r"(CARTESIAN_POINT\('',\()", r"\1nan,", t), "cannot read"),
    (lambda t: re.sub(r"(B_SPLINE_SURFACE[A-Z_]*\((?:'',)?)3,3", r"\g<1>2000000000,3", t), "knots"),
    (lambda t: re.sub(r"(B_SPLINE_SURFACE[A-Z_]*\((?:'',)?)3,3", r"\g<1>-1,3", t), "knots"),
    (lambda t: t.replace("(4,4),(0.0,1.0)", "(4,4),(0.0,0.0)"), "do not increase"),
    (lambda t: re.sub(r"(CARTESIAN_POINT\('',\()[-0-9.]+", r"\g<1>3.1e308", t), "too large or not a number"),
    (lambda t: t.replace("DATA;", "DATA; /*"), "cannot read"), (lambda t: "", "not a STEP file")])
def test_numbers_and_nesting_without_limits(tmp_path, edit, message):
    m = sc.Model()
    s = m.nurbs_face([[(x, y, .3 * (0 < x < 3 and 0 < y < 3)) for y in range(4)] for x in range(4)])
    with pytest.raises(ValueError, match=message):
        back(tmp_path, s, edit)


@pytest.mark.parametrize("ext", ["step", "igs"])
def test_radius_zero_is_refused(tmp_path, ext):
    """A circle of radius 0 on a cylinder once kept the integrals running without end."""
    m = sc.Model()
    m.cylinder(.25, 1).export(str(tmp_path / f"c.{ext}"))
    t = (tmp_path / f"c.{ext}").read_text()
    if ext == "step":
        t, n = re.subn(r"(CIRCLE\('',#\d+,)0\.25", r"\g<1>0.0", t)
    else:
        t, n = t.replace("0.25", "0.00"), t.count("0.25")
    assert n
    (tmp_path / f"d.{ext}").write_text(t)
    with pytest.raises((ValueError, RuntimeError)):
        read = sc.Model()
        (read.read_step if ext == "step" else read.read_iges)(str(tmp_path / f"d.{ext}")).area
