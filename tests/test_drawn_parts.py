"""Structural parts from the dimensions of a drawing: values without a CAD kernel, derivatives, meshes with supports and loads (verification/parts/drawn.py)."""
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verification", "parts"))
from drawn import PARTS  # noqa: E402
from drawn_check import check  # noqa: E402


@pytest.mark.parametrize("name", [n for n in PARTS if PARTS[n]["quick"]])
def test_part(name):
    bad, row = check(name)
    assert not bad, bad
