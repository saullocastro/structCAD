"""Common set-up: the path of the package built in place, and a fixture that turns unexpected degeneracy reports into failures."""
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "python"))

import pytest  # noqa: E402
import warnings  # noqa: E402


@pytest.fixture(autouse=True)
def no_degenerate_topology():
    """Every unexpected degeneracy report is a failure."""
    import structcad as sc
    with warnings.catch_warnings():
        warnings.simplefilter("error", sc.DegenerateTopologyWarning)
        yield
