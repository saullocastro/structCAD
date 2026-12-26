"""Tetrahedral meshes of usual parts with the default options: good angles, no straightened sides, few elements, soon."""
import math
import os
import sys
import time
import warnings

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "python"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "verification", "mesh_quality"))
import structcad as sc
import usual
from structcad import _core
from tets import angles


def quiet(s, h, **kw):
    """Mesh without a warning about its quality, and the smallest dihedral angles of its tetrahedra between their corners."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        warnings.filterwarnings("ignore", message="the curvature of the faces")      # true for small fillets on a large part
        M = s.mesh(h, **kw)
    return M, angles(np.asarray(M.nodes), np.concatenate([c[:, :4] for c in M.solid_cells.values()]))


def several(s, h, n=5, **kw):
    """`quiet` for n sizes that differ by 1e-13, which stands for the last digits of other computers: smallest and mean angle and number of elements of each, all without inverted elements.
    One value can be ten degrees below the usual one, so limits are for the median, and lower ones for the worst."""
    r = []
    for k in range(n):
        M, a = quiet(s, h * (1 + k * 1e-13), **kw)
        assert M.n_inverted == 0
        r.append((a.min(), a.mean(), len(a)))
    return np.array(r).T


@pytest.fixture(scope="module")
def parts():
    return usual.shapes()


@pytest.mark.parametrize("h", [3, 4, 5, 6, 8, 12])
@pytest.mark.parametrize("order", [1, 2])
def test_shaft_with_a_filleted_shoulder(parts, h, order):
    """4.3 degrees at size 5 and over a minute at 4 and 8 before: the ring beside the fillet had a coarse and a fine edge, and hundreds of nodes along the fillet lie on one sphere."""
    low, mean, count = several(parts["shoulder"](), h, order=order)
    assert np.median(low) > 15 and low.min() > 8 and mean.min() > 43.5 and count.max() < 40000, low


@pytest.mark.parametrize("name, h, least", [("stepped_shaft", 5, 14), ("gearbox_shaft", 15, 14), ("flanged_shaft", 8, 14), ("rounded_bracket", 10, 14), ("bearing_housing", 12, 8)])
def test_usual_parts(parts, name, h, least):
    """The flat sides of the bearing housing end in cusps: its round body leaves an edge on them."""
    low, mean, _ = several(parts[name](), h, order=2)
    assert np.median(low) > least and low.min() > 6 and mean.min() > 43, low


def test_sizes_grow_across_a_narrow_face():
    """The outer circle of the ring gets the sizes that suit the inner one, which is 0.875 = 0.35 r beside the fillet, plus 0.35 times the distance."""
    m = sc.Model()
    s = usual.MORE["shoulder"](m)
    M = s.mesh(8)
    X = np.asarray(M.nodes)
    e = np.concatenate([M.cells_of(q)["line2"] for q in s.edges if usual.ring(q, 30, 22.5)])
    d = np.linalg.norm(X[e[:, 0]] - X[e[:, 1]], axis=1)
    assert d.max() < 1.15 * (0.35 * 2.5 + 0.35 * 2.5)


def test_no_fine_layer_through_a_shaft(parts):
    """Nodes that remove flat elements had the size of the fillet although they lie on the axis: now elements there have about the size that grows from the surface."""
    M, _ = quiet(parts["shoulder"](), 8)
    X, T = np.asarray(M.nodes), M.cells["tet4"]
    c = X[T].mean(1)
    at = (np.hypot(c[:, 0], c[:, 1]) < 8) & (abs(c[:, 2] - 31.5) < 6)
    edge = np.linalg.norm(X[T[at]][:, [0, 0, 0, 1, 1, 2]] - X[T[at]][:, [1, 2, 3, 2, 3, 3]], axis=2)
    assert at.sum() > 10 and np.median(edge) > 3


def test_smaller_elements_only_where_some_are_inverted(parts):
    """Four narrow gaps between struts of a lattice node: 115 000 elements with a smaller angle everywhere, or 16 with straight sides, before."""
    M, a = quiet(parts["bcc_node"](), .75, order=2)
    assert M.n_inverted == 0 and len(a) < 40000 and a.min() > 5


def test_thin_part_is_not_slow(parts):
    """Walls of a pipe that are all equally thin: every size was looked for among all others, 3 s for 42 000 elements."""
    s = parts["pipe_branch_with_pad"]()
    t = time.process_time()
    M = s.mesh(29)
    t = time.process_time() - t
    assert t < 120e-6 * len(M.cells["tet4"])


def test_the_last_digits_do_not_decide():
    """50 variants of the shaft with all lengths changed by 1e-13: the same class of quality."""
    low, mean, n, g = [], [], [], np.random.default_rng(3)
    for _ in range(50):
        f = 1 + 1e-13 * g.standard_normal(6)
        m = sc.Model()
        s = m.cylinder(22.5 * f[0], 30 * f[1]) + m.cylinder(17.5 * f[2], 50 * f[3], origin=(0, 0, 30 * f[1]))
        s = s.fillet(2.5 * f[4], lambda e: usual.ring(e, 30, 17.5))
        _, a = quiet(s, 8 * f[5])
        low.append(a.min()), mean.append(a.mean()), n.append(len(a))
    assert min(low) > 15 and min(mean) > 44 and max(n) < 1.07 * min(n), (min(low), min(mean), min(n), max(n))


@pytest.mark.skipif(sys.platform == "emscripten", reason="needs other processes, which WebAssembly does not have")
@pytest.mark.parametrize("name, how", [("gearbox_shaft", "5, order=2"), ("tapered_spar", "250, through=1"), ("stringer_runout", "15, through=2")], ids=["parts", "slide", "layers"])
def test_same_mesh_for_any_number_of_threads(name, how):
    code = ("import sys, hashlib; sys.path[:0] = %r\nimport structcad, usual\nM = usual.shapes()[%r]().mesh(%s)\n"
            "print(hashlib.sha1(M.nodes.tobytes() + max(M.solid_cells.values(), key=len).tobytes()).hexdigest())" % ([os.path.dirname(os.path.dirname(sc.__file__)), os.path.dirname(usual.__file__)], name, how))      # the package under test, which may be the installed one
    import subprocess
    r = {subprocess.run([sys.executable, "-c", code], env=dict(os.environ, OMP_NUM_THREADS=str(k)), capture_output=True, text=True, check=True).stdout for k in (1, 2, 5)}
    assert len(r) == 1 and len(r.pop()) == 41


def test_faces_that_cross_are_refused_early():
    """Random solid 61735: two of its faces cross, so more places fail with every smaller size. It took 20 s to say so."""
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "verification", "robust"))
    import solid_meshes
    s, scale, _ = solid_meshes.solid(61735)
    t = time.process_time()
    with pytest.raises(RuntimeError, match="intersects itself"):
        s.mesh(.5 * scale)
    assert time.process_time() - t < 6


def test_flat_elements_do_not_cost_the_smallest_angle(parts):
    """The fillet of the lug ends in a cusp, where smaller elements do not help: the mesh with the better smallest angle is kept, not that with 7.2 degrees.
    Straightened sides would be a warning. The last digits move the angle from 7.2 to 11.3 degrees (64 variants, median 9.9), hence the median."""
    low = []
    for k in range(7):
        M, a = quiet(parts["rounded_lug"](), 3.8 * (1 + k * 1e-13), order=2)
        assert M.n_inverted == 0
        low.append(a.min())
    assert np.median(low) > 8 and min(low) > 5, low


def spread(s, h, n=5):
    """Smallest angle of the quadratic mesh for sizes that differ in their last digits."""
    return [quiet(s, h*(1 + k*1e-9), order=2)[1].min() for k in range(n)]


def test_a_cusp_keeps_the_angles_of_its_elements(parts):
    """At the end of the foot fillet the front ends in a cusp of 0 degrees. The bent element there is flat whatever its shape, so its repair did not see that the straight angles went:
    2.3 to 21.8 degrees over the last digits, 5.3 in the default set."""
    a = spread(parts["pillow_block"](), 12)
    assert np.median(a) > 15 and min(a) > 8


def test_no_new_mesh_for_a_cusp(parts, monkeypatch):
    """No size helps where two edges have one tangent. The mesh was made three times, and is now made once; also between two arcs that come near each other, where triangles
    that close are found before the tetrahedra."""
    made = []

    class Counted:
        def __getattr__(self, k):
            return getattr(_core, k)

        def make_mesh(self, *a):
            made.append(1)
            return _core.make_mesh(*a)
    monkeypatch.setattr(sys.modules["structcad.mesh"], "_core", Counted())
    for name, h in (("pillow_block", 24), ("hexagon_bolt", 4.2), ("bcc_node", 1.5), ("bcc_node", .75)):
        made.clear()
        M, a = quiet(parts[name](), h, order=2)
        assert len(made) == 1 and M.n_inverted == 0 and a.min() > 7, name


def test_the_mesh_does_not_depend_on_earlier_ones(parts):
    """The foot of a point on a spline surface was searched from the last one found: the second mesh of a model had other last digits, and then other elements."""
    s = parts["spoked_wheel"]()
    A, B = s.mesh(17.), s.mesh(17.)
    assert np.array_equal(A.nodes, B.nodes) and np.array_equal(A.cells["tet4"], B.cells["tet4"])


def wedge(m, a, width=60., length=100.):
    return m.polygon([(0, 0, 0), (width, 0, 0), (width, width*math.tan(math.radians(a)), 0)]).extrude((0, 0, length))


@pytest.mark.parametrize("a, most", [(8, 13), (10, 9), (12, 6)])
def test_few_flat_elements_at_a_sharp_edge(a, most):
    """One element on each segment of the edge has the angle of the edge, and no mesh is without it. The nodes of the two faces lay opposite to each other by chance, which left others flatter
    than that: 7.1 degrees at an edge of 8, and 17 elements under 20 degrees on each segment."""
    m = sc.Model()
    s = wedge(m, a)
    low, flat = [], []
    for k in range(5):
        M = s.mesh(8*(1 + k*1e-9))
        x = angles(np.asarray(M.nodes), M.cells["tet4"])
        low.append(x.min()), flat.append((x < 20).sum()/(100/8))
    assert np.median(low) > .9*a and np.median(flat) < most, (low, flat)


def test_nodes_that_slide_stay_on_their_faces(parts):
    """Nodes inside a face move in it for better elements. They stay on the face, their rates too, and faces between two solids keep theirs."""
    s = parts["twisted_blade"]()
    M = s.mesh(13.)
    X = np.asarray(M.nodes)
    k = np.unique(np.concatenate([M.cells_of(f)["tri3"] for f in s.faces]))
    assert np.abs(s.distances(X[k[::3]], signed=False)[0]).max() < 1e-7*np.ptp(X)
    m = sc.Model()
    p = m.param("p", 20.)
    A = m.polygon([(0, 0, 0), (60, 0, 0), (60, p, 0)]).extrude((0, 0, 100))
    A = A.fragment(m.box(60, 30, 100, origin=(60, -5, 0)))
    M = A.mesh(8.)
    X, t = np.asarray(M.nodes), M.cells["tet4"]
    volume = lambda X: (np.einsum("ij,ij->i", np.cross(X[t[:, 1]] - X[t[:, 0]], X[t[:, 2]] - X[t[:, 0]]), X[t[:, 3]] - X[t[:, 0]])/6)
    assert volume(X).min() > 0 and volume(X).sum() == pytest.approx(60*20*100/2 + 60*30*100, rel=1e-9)
    d, rate = 1e-4, M.sensitivity("p")
    assert (volume(X + d*rate).sum() - volume(X - d*rate).sum())/(2*d) == pytest.approx(60*100/2, rel=1e-6)
    assert volume(np.asarray(M.morph(p=20.5))).min() > 0
