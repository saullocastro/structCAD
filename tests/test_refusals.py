"""Wrong arguments are refused at the call, with a message that names the argument: every public function with every kind of wrong value (see refusals.py)."""
import pytest
import structcad as sc
import refusals as R

# Accepted on purpose: an empty shape is a valid result of a Boolean operation and a valid operand of the next one.
ALLOWED = {("Model", "fuse", "shapes", "empty in the list"), ("Model", "fragment", "shapes", "empty in the list"), ("Model", "collect", "shapes", "empty in the list"),
           ("Model", "clearance", "parts", "too few"),                   # one part has no pair
           ("Shape", "fuse", 0, "empty"), ("Shape", "cut", 0, "empty"), ("Shape", "common", "o", "empty"), ("Shape", "fragment", 0, "empty"),
           ("Shape", "control_points", "counts", "one")}                 # one control point in a direction is a constant
FILES = {"read_step", "read_iges", "read_stl", "read_obj", "read_gltf", "from_triangles", "export"}       # the path is checked by the reader: test_import.py and others
READ = {"names", "values", "area", "bbox", "centroid", "crossings", "degenerate_parameters", "dim", "edges", "faces", "free_form", "inertia", "length", "loops", "solids", "vertices", "volume"}     # no arguments, or only a flag
OTHER = {"fill_hole": "test_fill.py", "fit": "test_fit.py", "min_thickness": "test_distance.py", "outline": "test_drawing.py", "show": "opens a window", "unify": "test_unify.py"}     # refusals tested there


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
