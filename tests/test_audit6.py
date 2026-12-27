"""Faults found by the review audit6: each test failed before its repair."""
import itertools
import math
import sys
import warnings
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import structcad as sc


def _shared(r):
    """Length of the edges that two solids have in common."""
    s = [{e.index: e.length for e in q.edges} for q in r.solids]
    return sum(a[i] for a, b in itertools.combinations(s, 2) for i in a.keys() & b.keys())


@pytest.mark.parametrize("gap", [2e-10, 2e-8, 2e-6])
def test_contact_with_a_gap_within_the_tolerance_is_joined(gap):
    """The line of contact lay off the plate by more than rounding: only its two ends became common, and the warning said that the shapes were joined."""
    m = sc.Model()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        r = m.fragment(m.box(20, 20, 2, origin=(-10, 0, -2)), m.cylinder(3, 20, origin=(0, 0, 3 + gap), axis=(0, 1, 0)))
    assert _shared(r) == pytest.approx(20, rel=1e-9) and not r.check()
    assert any("joined there" in str(q.message) for q in w) == (gap > 1e-9)
    assert len(m.rect(20, 20, origin=(-10, 0, 0)).fragment(m.line((0, -3, gap), (0, 23, gap))).faces) == 2
