"""Design parameters from targets: known parameters of all kinds, noise, bad starts, idle and redundant parameters, topology, derivatives against differences."""
import warnings
import numpy as np
import pytest
import structcad as sc
from structcad.fit import _sample, _turn


def drilled(m):
    s = m.box(m["L"], 2, m["h"]) - m.cylinder(m["r"], 3, origin=(m["x"], 1, -1))
    return s.fillet(m["q"], lambda e: e.midpoint[2] > .6 and e.type == "line" and abs(e.tangent()[2]) < 1e-9)


def wing(m):
    """Loft of two spline sections: chord, height, span, sweep and twist."""
    def section(y, k, a):
        P = [(m["c"] * k * x + y * sc.tan(m["sweep"]), y, m["z"] * k * z) for x, z in [(1, 0), (.6, .5), (.2, .8), (0, 0), (.25, -.5), (.65, -.3)]]
        P = [(x * sc.cos(a) + z * sc.sin(a), y, z * sc.cos(a) - x * sc.sin(a)) for x, y, z in P]
        return m.wire(m.spline(P[:4]), m.spline(P[3:] + P[:1]))
    return m.loft([section(0., 1., 0.), section(m["b"], .6, m["a"])])


def vase(m):
    """Revolved spline: the points of the curve are the parameters."""
    return m.spline([(1, 0, 0), (m["r1"], 0, 1), (m["r2"], 0, 2), (.8, 0, m["h"])]).revolve()


PARTS = {"drilled": (drilled, dict(L=4., h=1., r=.4, x=1.5, q=.1), dict(L=4.3, h=.9, r=.5, x=1.7, q=.14)),
         "wing": (wing, dict(c=2., a=.15, sweep=.3, z=.25, b=3.), dict(c=2.2, a=.05, sweep=.5, z=.32, b=3.4)),
         "vase": (vase, dict(r1=1.3, r2=.7, h=3.), dict(r1=1.6, r2=1.1, h=3.4)),
         "torus": (lambda m: m.torus(m["R"], m["r"]), dict(R=2., r=.5), dict(R=2.6, r=.3)),
         "cone": (lambda m: m.cone(m["r"], .2, m["h"]).rotate(m["t"], axis=(1, 0, 0)), dict(r=1., h=2., t=.2), dict(r=1.2, h=2.3, t=.5))}


def error(fit, true):
    return max(abs(fit.parameters[k] - v) for k, v in true.items())


# ------------------------------------------------------------------------------------------------ known parameters
@pytest.mark.parametrize("part", PARTS)
@pytest.mark.parametrize("target", ["nodes", "points", "shape"])
def test_known_parameters(part, target):
    build, p0, p1 = PARTS[part]
    s = build(sc.Model(**p0))
    want = s.rebuild(**p1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")                      # fillets follow morph() to first order only
        if target == "nodes":
            M = s.mesh(.5)
            f = s.fit(M.field(M.morph(**p1) - M.nodes))
        else:
            # points alone: from the small fillet of the model the radius falls to zero, a minimum of its own
            begin = dict(q=.2) if (part, target) == ("drilled", "points") else None
            f = s.fit(want if target == "shape" else _sample(want, .25)[1], size=.2, start=begin)
    assert f.converged and error(f, p1) < 1e-8 and f.rms < 1e-8 and f.iterations < 25
    assert not f.undetermined and not f.without_influence and not f.at_bounds
    assert np.isclose(f.shape._props()[0][0], want._props()[0][0], rtol=1e-7)


@pytest.mark.parametrize("size", [1e-3, 1e3])
def test_scale(size):
    p0, p1 = ({k: v * size for k, v in p.items()} for p in PARTS["torus"][1:])
    s = PARTS["torus"][0](sc.Model(**p0))
    f = s.fit(_sample(s.rebuild(**p1), .3 * size)[1])
    assert f.converged and error(f, p1) < 1e-8 * size


@pytest.mark.parametrize("target", ["nodes", "points", "shape"])
def test_rigid_motion(target):
    build, p0, p1 = PARTS["wing"]
    s = build(sc.Model(**p0))
    R, t = _turn([.08, -.05, .1]), np.array([.1, .2, -.1])
    if target == "nodes":                                    # any motion: the start is found in closed form
        R, t = _turn([2., -1., .5]), np.array([10., 20., -30.])
        M = s.mesh(.5)
        f = s.fit(M.field(M.morph(**p1) @ R.T + t - M.nodes), motion=True)
    elif target == "points":
        f = s.fit(_sample(s.rebuild(**p1), .25)[1] @ R.T + t, motion=True)
    else:
        w = np.array([.08, -.05, .1])
        g = s.rebuild(**p1).rotate(np.linalg.norm(w), axis=tuple(w)).translate(*t)
        f = s.fit(g, motion=True, size=.25)
        x = np.array([v.point for v in f.shape.vertices]) @ f.rotation.T + f.translation
        assert max(np.linalg.norm(x - v.point, axis=1).min() for v in g.vertices) < 1e-7
    # the dihedral of this wing is no parameter, so nothing is redundant
    assert f.converged and error(f, p1) < 1e-7 and np.abs(f.rotation - R).max() < 1e-7 and np.abs(f.translation - t).max() < 1e-7
    g = s.fit(_sample(s.rebuild(**p1), .25)[1] @ R.T + t, motion=(R, t))
    assert error(g, p1) < 1e-8


def test_step_file_as_target(tmp_path):
    build, p0, p1 = PARTS["drilled"]
    s = build(sc.Model(**p0))
    s.rebuild(**p1).export(str(tmp_path / "a.step"))
    f = s.fit(sc.Model().read_step(str(tmp_path / "a.step")), size=.25)
    assert f.converged and error(f, p1) < 1e-7


def test_sheets_need_both_directions():
    """Points on a sheet do not show that the shape reaches beyond them; two shapes are compared in both directions."""
    m = sc.Model(a=3., b=2.)
    s = m.rect(m["a"], m["b"])
    g = sc.Model().rect(2, 1.5)
    f = s.fit(g, size=.2)
    assert f.converged and error(f, dict(a=2., b=1.5)) < 1e-8
    assert s.fit(_sample(g, .2)[1]).without_influence == ["a", "b"]
    w = s.fit(_sample(sc.Model().rect(4, 2.5), .2)[1])
    assert error(w, dict(a=4., b=2.5)) < 1e-8


# ------------------------------------------------------------------------------------------------ independent least squares, noise
def circle_data(n=60, noise=.02, seed=0):
    rng = np.random.default_rng(seed)
    a, z = rng.uniform(0, 2 * np.pi, n), rng.uniform(.3, 1.7, n)
    r = 1.3 + noise * rng.normal(size=n)
    return np.c_[.4 + r * np.cos(a), -.2 + r * np.sin(a), z]


def pipe():
    m = sc.Model(x=0., y=0., r=1.)
    return m.circle((m["x"], m["y"], 0), m["r"]).extrude((0, 0, 2))


def circle_fit(Y, w=None):
    """Least squares of the distances from a circle, written out."""
    opt = pytest.importorskip("scipy.optimize")
    w = np.ones(len(Y)) if w is None else w
    r = lambda p: np.sqrt(w) * (np.hypot(Y[:, 0] - p[0], Y[:, 1] - p[1]) - p[2])
    q = opt.least_squares(r, [0, 0, 1.], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    C = np.linalg.inv(q.jac.T @ q.jac) * (q.fun @ q.fun) / (len(Y) - 3)
    return q.x, np.sqrt(np.diag(C)), np.sqrt(q.fun @ q.fun / w.sum())


@pytest.mark.parametrize("weighted", [False, True])
def test_noisy_points_against_own_least_squares(weighted):
    Y = circle_data()
    w = np.random.default_rng(1).uniform(0, 2, len(Y)) if weighted else None
    x, std, rms = circle_fit(Y, w)
    f = pipe().fit(Y, weights=w)
    assert np.abs(np.array(list(f.parameters.values())) - x).max() < 1e-7 and np.isclose(f.rms, rms, rtol=1e-9)
    assert np.allclose(list(f.std.values()), std, rtol=1e-5)
    d = np.abs(np.hypot(Y[:, 0] - x[0], Y[:, 1] - x[1]) - x[2]) * (1 if w is None else w > 0)
    assert np.isclose(f.largest, d.max(), rtol=1e-5) and np.allclose(f.largest_at, Y[d.argmax()])


def test_standard_deviation_predicts_the_scatter():
    s = pipe()
    P = np.array([list(s.fit(circle_data(seed=k)).parameters.values()) for k in range(60)])
    std = np.array(list(s.fit(circle_data()).std.values()))
    assert np.abs(P.mean(0) - [.4, -.2, 1.3]).max() < 4 * std.max() / np.sqrt(60)
    assert np.allclose(P.std(0), std, rtol=.4)


# ------------------------------------------------------------------------------------------------ starts, bounds, what is not determined
def test_bad_starting_points():
    build, _, p1 = PARTS["wing"]
    s = build(sc.Model(c=2., a=.15, sweep=.3, z=.25, b=3.))
    Y = _sample(s.rebuild(**p1), .25)[1]
    f = s.fit(Y, start=dict(c=5., a=-.4, sweep=-.2, z=1., b=6.))
    assert f.converged and error(f, p1) < 1e-8
    # a hole far from the measured one: the start decides, and a list of starts finds the best
    m = sc.Model(x=.8, r=.3)
    s = m.box(6, 2, .5) - m.cylinder(m["r"], 1, origin=(m["x"], 1, -.25))
    want = s.rebuild(x=4.6, r=.4)
    alone = s.fit(want, size=.2, bounds=dict(r=(.1, .9), x=(1., 5.)), start=dict(x=1.))
    best = s.fit(want, size=.2, bounds=dict(r=(.1, .9), x=(1., 5.)), start=[dict(x=v) for v in (1., 3., 4.7)])
    assert alone.rms > 1e-3 and alone.largest > .1
    assert best.converged and error(best, dict(x=4.6, r=.4)) < 1e-8


def test_bounds():
    m = sc.Model(a=2., b=1.)
    s = m.box(m["a"], m["b"], 1)
    M = s.mesh(.5)
    U = M.morph(a=3., b=1.4) - M.nodes
    f = s.fit(M.field(U), bounds=dict(a=(None, 2.5), b=(.5, None)))
    assert f.converged and f.parameters["a"] == 2.5 and f.at_bounds == ["a"] and abs(f.parameters["b"] - 1.4) < 1e-12
    assert not f.derivative()[0].any() and f.derivative()[1].any()
    f = s.fit(M.field(U), bounds=dict(a=(2., 5.)))           # starts on a bound and leaves it
    assert error(f, dict(a=3., b=1.4)) < 1e-10 and not f.at_bounds


def test_redundant_and_idle_parameters():
    m = sc.Model(a=1., b=2., c=1., idle=7.)
    s = m.box(m["a"] + 2 * m["b"], m["c"], 1)
    M = s.mesh(.5)
    U = M.nodes * [.2, .1, 0]
    f = s.fit(M.field(U))
    assert f.converged and f.rms < 1e-12 and abs(f.parameters["a"] + 2 * f.parameters["b"] - 6) < 1e-10
    assert f.without_influence == ["idle"] and f.parameters["idle"] == 7
    assert len(f.undetermined) == 1 and set(f.undetermined[0]) == {"a", "b"} and abs(f.undetermined[0]["a"] / f.undetermined[0]["b"] + 2) < 1e-6
    assert np.isinf([f.std[k] for k in ("a", "b", "idle")]).all() and np.isfinite(f.std["c"])
    assert f.singular_values[-1] < 1e-10 and len(f.singular_values) == 3
    with pytest.raises(ValueError, match="not determined.*idle"):
        f.derivative()
    g = s.fit(M.field(U), parameters=["a", "c"])
    assert not g.undetermined and abs(g.parameters["a"] - 2) < 1e-10 and g.parameters["b"] == 2
    # regularisation decides: with the weights 1/a0 and 1/b0 the shortest change is (1, 8) / 17 of the sum's
    g = s.fit(M.field(U), parameters=["a", "b", "c"], regularization=1e-3)
    assert not g.undetermined and np.allclose([g.parameters["a"] - 1, g.parameters["b"] - 2], [1 / 17, 8 / 17], atol=1e-4)


def test_a_rotation_that_the_shape_does_not_show():
    m = sc.Model(r=1.)
    f = m.sphere(m["r"]).fit(_sample(sc.Model().sphere(1.2, center=(.1, .2, 0)), .4)[1], motion=True)
    assert f.converged and abs(f.parameters["r"] - 1.2) < 1e-8
    assert set(f.without_influence) | {k for q in f.undetermined for k in q} >= {"rotation x", "rotation y", "rotation z"}
    assert np.abs(f.rotation @ np.zeros(3) + f.translation - [.1, .2, 0]).max() < 1e-8


def test_regularization_in_closed_form():
    m = sc.Model(L=2.)
    bar = m.line((0, 0, 0), (m["L"], 0, 0))
    f = bar.fit([(3., 0, 0)], regularization=.5)
    assert abs(f.parameters["L"] - (3 + .25 / 4 * 2) / (1 + .25 / 4)) < 1e-9
    f = bar.fit([(3., 0, 0)], regularization=dict(L=.5))
    assert abs(f.parameters["L"] - (3 + .25 * 2) / 1.25) < 1e-9


# ------------------------------------------------------------------------------------------------ topology
def slotted(x=3.6, r=.5):
    m = sc.Model(x=x, r=r)
    return m.box(4, 2, .5) - m.cylinder(m["r"], 1, origin=(m["x"], 1, -.25))


def test_topology_changes_are_handled_and_listed():
    s = slotted()                                            # a notch in the side becomes a hole
    f = s.fit(s.rebuild(x=3.3, r=.5), size=.15)
    assert f.converged and error(f, dict(x=3.3, r=.5)) < 1e-8
    assert f.topology_changes and f.topology_changes[0][1]["edges"] != f.topology_changes[-1][2]["edges"] == len(f.shape.edges)


def test_partners_refuse_another_topology():
    s = slotted(x=3.)
    M = s.mesh(.3)
    U = M.sensitivity("x") * .7                              # the hole would cross the side
    with pytest.raises(ValueError, match="topology changes from .* to .* for .*partners=False"):
        s.fit(M.field(U))
    f = s.fit(M.field(U), bounds=dict(x=(None, 3.4)))
    assert f.converged and f.parameters["x"] == 3.4


def test_shapes_that_cannot_be_built():
    s = drilled(sc.Model(**PARTS["drilled"][1]))
    with pytest.raises(ValueError, match="start values.*radius must be positive"):
        s.fit(np.zeros((4, 3)), start=dict(q=-1.))


# ------------------------------------------------------------------------------------------------ derivatives with respect to the target
def check_derivative(run, Y, n=6, h=1e-4, tol=1e-6):
    f = run(Y)
    D = f.derivative()
    rng = np.random.default_rng(5)
    for _ in range(n):
        d = rng.normal(size=Y.shape)
        a, b = (np.array([run(Y + s * h * d).parameters[k] for k in f.fitted]) for s in (1, -1))
        want = np.einsum("kni,ni->k", D, d)
        assert np.abs((a - b) / (2 * h) - want).max() < tol * np.abs(D).sum((1, 2)).max()
    return f


def test_derivative_for_noisy_points():
    s = pipe()
    f = check_derivative(lambda Y: s.fit(Y), circle_data(noise=.1), tol=1e-5)
    assert f.rms > .05                                       # the curvature of the surface matters here


def test_derivative_with_motion_and_bounds():
    build, p0, p1 = PARTS["vase"]
    s = build(sc.Model(**p0))
    Y = _sample(s.rebuild(**p1), .5)[1]
    Y = Y[(Y[:, 2] > .15) & (Y[:, 2] < 3.2)]                 # next to a rim the foot of a point can change between face and edge within the step
    Y = Y + .02 * np.random.default_rng(2).normal(size=Y.shape)
    R, t = _turn([.02, .03, 0]), np.array([.02, -.01, .03])
    f = check_derivative(lambda Y: s.fit(Y, start={**p1, "r2": 1.}, bounds=dict(r2=(None, 1.05)), regularization=1e-3), Y, n=3, tol=1e-5)
    assert f.at_bounds == ["r2"]
    m = sc.Model(a=2., b=1.)
    box = m.box(m["a"], m["b"], 1)
    M = box.mesh(.5)
    Z = (M.morph(a=2.3, b=1.2) + .05 * np.sin(3 * M.nodes)) @ R.T + t
    check_derivative(lambda Y: box.fit(M.field(Y - M.nodes), motion=True), Z, n=3)


def test_derivative_through_an_analysis():
    """Fitted parameters as functions of a load factor: the chain rule with the displacements of the mesh."""
    m = sc.Model(L=4., h=1.)
    s = m.box(m["L"], 1, m["h"])
    M = s.mesh(.5)
    U = lambda k: k * .1 * np.c_[M.nodes[:, 0]**2 / 4, 0 * M.nodes[:, 0], np.sin(M.nodes[:, 0]) * M.nodes[:, 2]]
    f, e = s.fit(M.deformed(U(1.))), 1e-4
    d = np.einsum("kni,ni->k", f.derivative(), U(1.))
    a, b = (np.array(list(s.fit(M.deformed(U(1 + q))).parameters.values())) for q in (e, -e))
    assert np.abs((a - b) / (2 * e) - d).max() < 1e-8 and f.residual.shape == M.nodes.shape
    assert np.abs(M.morph(**f.parameters) + f.residual - M.nodes - U(1.)).max() < 1e-12


# ------------------------------------------------------------------------------------------------ meshes, input
def test_meshes_without_partners():
    """Material that slides along the surface does not count without partners; a mesh of another part gives points."""
    m = sc.Model(r=1., h=2.)
    s = m.cylinder(m["r"], m["h"])
    M = s.mesh(.4)
    x, y, z = M.nodes.T
    twist = np.c_[x * np.cos(z) - y * np.sin(z), x * np.sin(z) + y * np.cos(z), z] * [1.2, 1.2, 1.1] - M.nodes
    f = s.fit(M.deformed(twist), partners=False)
    assert error(f, dict(r=1.2, h=2.2)) < 1e-8 and f.rms < 1e-8
    assert s.fit(M.deformed(twist)).rms > .1
    f = s.fit(sc.Model().cylinder(1.3, 2.5).mesh(.4))
    assert error(f, dict(r=1.3, h=2.5)) < 1e-8


def test_free_form_follows_a_mesh_of_the_base():
    m = sc.Model(L=4.)
    s = m.box(m["L"], 1, 1)
    M = s.mesh(.4)                                           # before the parameters of the control points exist
    c = s.control_points((4, 1, 2))
    g = s.free_form(c, c.variables(directions="xz", rule=lambda p: p[0] > .1))
    x, y, z = M.nodes.T
    U = np.c_[-.02 * x**2 * (z - .5), 0 * x, .02 * x**3 / 3]
    a, b = s.fit(M.field(U)), g.fit(M.field(U))
    assert b.converged and b.rms < 1e-9 < 1e-2 < a.rms
    assert abs(g.model.values["L"] - 4) == 0 and np.abs(b.shape.distances(M.nodes_of("xmax").size and (M.nodes + U)[M.nodes_of("xmax")], signed=False).value).max() < 1e-7


def test_refused_input():
    m = sc.Model(a=2., b=1.)
    s = m.box(m["a"], m["b"], 1)
    P = s.mesh(1.).nodes
    for kw, e, text in ((dict(parameters=["c"]), KeyError, "unknown parameters"), (dict(bounds=dict(c=(0, 1))), KeyError, "bounds"), (dict(start=dict(c=0)), KeyError, "start"),
                        (dict(bounds=dict(a=(3, 4))), ValueError, "'a' starts at 2, outside"), (dict(bounds=dict(a=(3, 1))), ValueError, "increasing"),
                        (dict(weights=[1, 2]), ValueError, "weights must be"), (dict(regularization=-1), ValueError, "negative"), (dict(parameters=[]), ValueError, "no parameters"),
                        (dict(regularization=dict(c=1.)), KeyError, "regularization"), (dict(motion=(np.eye(3) * 2, np.zeros(3))), ValueError, "motion must be"), (dict(start=[]), ValueError, "empty"),
                        (dict(parameters=["a", "a"]), ValueError, "twice"), (dict(parameters=["a"], bounds=dict(b=(0, 2))), ValueError, "'b' is not among")):
        with pytest.raises(e, match=text):
            s.fit(P, **kw)
    with pytest.raises(ValueError, match="shape .n, 3."):
        s.fit(np.zeros((3, 2)))
    with pytest.raises(ValueError, match="point 1 of the target is not finite"):
        s.fit([(0, 0, 0), (0, np.nan, 0)])
    with pytest.raises(TypeError, match="not str"):
        s.fit("target.step")
    with pytest.raises(ValueError, match="recorded operation"):
        s.solids[0].fit(P)
    with pytest.raises(ValueError, match="target is a shape"):
        s.fit(sc.Model().box(2.1, 1, 1), size=.5).derivative()
    with pytest.raises(ValueError, match="three components"):
        s.fit(s.mesh(1.).field(P[:, 0]))
