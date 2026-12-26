"""Display triangulation at the ends of folds of pipes, where the normal of an offset has no limit, and the bounds of its loops."""
import os
import sys
import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc  # noqa: E402


@pytest.mark.parametrize("part", [100, 500, 2000])
def test_round_joint_that_ends_at_a_fold(part):
    """Seed 1204536 of verification/offsets/rule.py: triangles at the tip stayed steep however small they were, and the triangulation took more than 40 minutes."""
    m = sc.Model()
    r, a = 3.8381505483098612, (0.172706882339148, 0.37567260170560546, 1.)
    s = m.box(35.46332336967126, 21.175167189979923, 13.857514011797713) - m.cylinder(r, 90, origin=(15.4565641783273, -6.677227871649341, -26.14248598820229), axis=a)
    s = s.offset(2.298463548787793, joints="round")
    d = np.linalg.norm(s.bbox[1] - s.bbox[0]) / part
    F = s.tessellate(d)
    assert F.deviation <= d * (1 + 1e-9) and len(F.triangles) < 6000
    t, x = np.asarray(F.triangles), np.asarray(F.nodes)
    e = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
    assert {tuple(q) for q in e.tolist()} == {tuple(q) for q in e[:, ::-1].tolist()} and len(np.unique(e, axis=0)) == len(e)
    v = np.einsum("ij,ij->", x[t[:, 0]], np.cross(x[t[:, 1]], x[t[:, 2]])) / 6
    assert abs(v - s.volume) < s.area * d


@pytest.mark.parametrize("make, name, d", [(lambda m: m.sphere(1.), "face", 1e-9), (lambda m: m.cylinder(1., 1.), "edge", 1e-17)])
def test_absurd_deflection_is_refused_at_once(make, name, d):
    with pytest.raises(RuntimeError, match=name + r" \d+ needs more than .* points for a deflection of 1e-.. near \("):
        make(sc.Model()).tessellate(d)
