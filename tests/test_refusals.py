"""Wrong arguments are refused at the call, with a message that names the argument: every public function with every kind of wrong value (see refusals.py)."""
import pytest
import structcad as sc
import refusals as R

# Accepted on purpose: an empty shape is a valid result of a Boolean operation and a valid operand of the next one.
ALLOWED = {*(("Model", f, i, "empty") for f in ("fuse", "fragment", "collect") for i in (0, 1)),
           ("Model", "clearance", "parts", "too few"),                   # one part has no pair
           ("Shape", "fuse", 0, "empty"), ("Shape", "cut", 0, "empty"), ("Shape", "common", 0, "empty"), ("Shape", "fragment", 0, "empty"),
           ("Shape", "control_points", "counts", "one")}                 # one control point in a direction is a constant
FILES = {"read_step", "read_iges", "read_stl", "read_obj", "read_gltf", "from_triangles", "export"}       # the path is checked by the reader: test_import.py and others
READ = {"names", "values", "area", "bbox", "centroid", "crossings", "degenerate_parameters", "dim", "edges", "faces", "free_form", "inertia", "length", "loops", "solids", "vertices", "volume"}     # no arguments, or only a flag
OTHER = {"carry": "test_public_calls.py", "fill_hole": "test_fill.py", "fit": "test_fit.py", "min_thickness": "test_distance.py", "outline": "test_drawing.py", "show": "opens a window", "unify": "test_unify.py"}     # refusals tested there


@pytest.fixture(scope="module")
def two():
    return R.Setting(), R.Setting()


def test_every_public_method_is_in_the_table():
    for cls, table in ((sc.Model, R.MODEL), (sc.Shape, R.SHAPE)):
        public = {n for n in dir(cls) if not n.startswith("_")}
        assert not set(table) - public
        assert not public - set(table) - FILES - READ - set(OTHER), "add the method to tests/refusals.py, or give the reason here"


@pytest.mark.parametrize("cls, table", [("Model", R.MODEL), ("Shape", R.SHAPE)])
def test_the_valid_calls_work(two, cls, table):
    for f in table:
        R.call(*two, cls, f)


def test_wrong_arguments_are_refused_with_a_message(two):
    bad, n = [], 0
    for q in R.calls():
        n += 1
        try:
            R.call(*two, *q)
            if q not in ALLOWED:
                bad.append((*q, "accepted"))
        except Exception as e:
            if R.raw(e):
                bad.append((*q, f"{type(e).__name__}: {str(e)[:90]}"))
    assert n > 1500
    assert not bad, "\n".join(map(str, bad))


def test_a_parameter_takes_no_expression():
    m, k = sc.Model(a=2.0), sc.Model(a=2.0)
    for x in (m["a"], k["a"], 2 * m["a"]):
        with pytest.raises(TypeError, match="derivatives would be lost"):
            m.param("p", x)
    assert m.names == ["a"] and m.param("p", float(2 * m["a"])).value == 4


def test_a_refused_call_leaves_the_model_as_it_was():
    m = sc.Model(a=2.0)
    b = m.box(m["a"], 1, 1)
    with pytest.raises(ValueError, match=r"mirror\(\): normal"):
        b.mirror((0, 0, 0))
    with pytest.raises(ValueError):
        m.box(m["a"], 0, 1)
    assert b.mirror((1, 0, 0)).volume == pytest.approx(2)
    assert b.rebuild(a=3.0).volume == pytest.approx(3)


def test_calls_that_ended_the_program():
    m = sc.Model()
    with pytest.raises(TypeError):
        m.param(5, 1.0)
    with pytest.raises(ValueError):
        m.face(m.box(1, 1, 1) & m.box(1, 1, 1, origin=(5, 0, 0)))


def test_the_names_and_documentation_of_the_functions_are_kept():
    import inspect
    assert list(inspect.signature(sc.Model.box).parameters)[:4] == ["self", "a", "b", "c"]
    assert sc.Shape.mirror.__doc__ and sc.Shape.mirror.__name__ == "mirror"


def refused(kind, match, *calls):
    for f in calls:
        with pytest.raises(kind, match=match):
            f()


def test_one_size_and_one_place():
    """radius or diameter, origin or center: either gives the same shape with the same derivatives, both or none are refused."""
    m = sc.Model(d=3.0, h=5.0)
    d, h, c = m["d"], m["h"], (1, 2, 3)
    b = m.box(20, 20, 10)
    same = [(m.cylinder(d / 2, h, (1, 2, 3 - h / 2)), m.cylinder(diameter=d, height=h, center=c)), (m.box(d, h, 4, (1 - d / 2, 2 - h / 2, 1)), m.box(d, h, 4, center=c)),
            (m.rect(d, h, (1, 2 - d / 2, 3 - h / 2), normal=(1, 0, 0), xdir=(0, 1, 0)), m.rect(d, h, center=c, normal=(1, 0, 0), xdir=(0, 1, 0))), (m.sphere(d / 2, c), m.sphere(diameter=d, center=c)),
            (m.disk(d / 2, c), m.disk(diameter=d, center=c)), (m.circle(d / 2, c), m.circle(diameter=d, center=c)), (m.cone(d / 2, 1, h, c), m.cone(diameters=(d, 2), height=h, origin=c)),
            (m.helix(d / 2, 1, 2), m.helix(diameter=d, pitch=1, turns=2)), (b.hole(d / 2, (9, 9, 10), depth=h, counterbore=(d, 2)), b.hole(diameter=d, origin=(9, 9, 10), depth=h, counterbore=(2 * d, 2))),
            (b.hole(d / 2, (9, 9, 10), countersink=(d, 1.5)), b.hole(diameter=d, origin=(9, 9, 10), countersink=(2 * d, 1.5))), (b.translate(d, h, 1), b.translate((d, h, 1)))]
    for p, q in same:
        x, y = p.measure(), q.measure()
        for k in ("measure", "d_measure", "centroid", "d_centroid"):
            assert x[k] == pytest.approx(y[k], abs=1e-9)
    refused(TypeError, "not both", lambda: m.cylinder(1, 2, diameter=2), lambda: m.sphere(1, diameter=2), lambda: m.box(1, 1, 1, (0, 0, 0), center=c), lambda: m.rect(1, 1, (0, 0, 0), center=c),
            lambda: m.cylinder(1, 1, (0, 0, 0), center=c), lambda: b.hole(1, (9, 9, 10), diameter=2), lambda: b.translate((1, 2, 3), 4))
    refused(TypeError, "give a radius or a diameter|are needed|is needed", lambda: m.sphere(), lambda: m.disk(center=c), lambda: m.cone(height=2), lambda: m.cone(1, height=2), lambda: m.cone(1, 1, 1, diameters=(1, 1)), lambda: m.cylinder(1), lambda: b.hole(1))
    refused(ValueError, r"cylinder\(\): diameter must be positive", lambda: m.cylinder(diameter=-1, height=1))


def test_lists_and_single_shapes():
    m = sc.Model()
    a = [m.box(2, 1, 1, (i, 0, 0)) for i in range(3)]
    for x, y in ((m.fuse(*a), m.fuse(a)), (a[0].fuse(*a[1:]), a[0].fuse(a[1:])), (m.box(9, 9, 9).cut(*a), m.box(9, 9, 9).cut(x for x in a)), (m.fragment(*a), m.fragment(a)), (m.collect(a), m.collect(*a))):
        assert x.volume == pytest.approx(y.volume, rel=1e-14) and len(x.solids) == len(y.solids)
    assert m.box(3, 3, 3).common(a[0], a[1]).volume == pytest.approx(1) and m.box(3, 3, 3).common(a[:2]).volume == pytest.approx(1)
    refused(ValueError, "no shapes", lambda: m.fuse(), lambda: m.fuse([]), lambda: m.collect(), lambda: a[0].common())


def test_unknown_arguments_say_what_is_meant():
    m = sc.Model()
    refused(TypeError, r"sphere\(\) has no argument 'origin': use 'center'", lambda: m.sphere(1, origin=(0, 0, 0)))
    refused(TypeError, r"hole\(\) has no argument 'direction': use 'axis'", lambda: m.box(1, 1, 1).hole(.1, (0, 0, 0), direction=(0, 0, 1)))
    refused(TypeError, r"box\(\) has no argument 'centre': use 'center'", lambda: m.box(1, 1, 1, centre=(0, 0, 0)))
    refused(TypeError, r"mirror\(\) has no argument 'plane'; it has normal, origin", lambda: m.box(1, 1, 1).mirror(plane="xy"))


def test_expressions_are_no_numbers_to_compare():
    import numpy as np
    m = sc.Model(r=5.0)
    r = m["r"]
    refused(TypeError, r"x\.value", lambda: r == 5, lambda: r != 5, lambda: r < 5, lambda: r >= r, lambda: 5 > r, lambda: 5 == r, lambda: bool(r), lambda: not r, lambda: r in (1, 2), lambda: (r, 1) == (2, 1), lambda: np.array([r, r]) == 5)
    refused(TypeError, "unhashable", lambda: {r: 1}, lambda: {r})
    assert r is not None and r in (r, 1) and float(r) == 5 and [r].index(r) == 0 and repr(r) == "<Expr 5>" and f"{r:.2f}" == "5.00" and repr(m["r"] * 1e-9) == "<Expr 5e-09>"
