"""Common set-up: the path of the package built in place, and a fixture that turns unexpected degeneracy reports into failures."""
import os
import sys
SOURCE = os.path.join(os.path.dirname(__file__), "..", "python")
if any(n.startswith("_core") for n in os.listdir(os.path.join(SOURCE, "structcad"))):          # built in place by jobs/dev_build.sh; else the installed package is tested
    sys.path.insert(0, SOURCE)
import structcad  # noqa: E402, F401      # now, before a script that some tests import puts the source folder first, which has no kernel where the installed package is tested

import pytest  # noqa: E402
import warnings  # noqa: E402
import numpy as np


@pytest.fixture(autouse=True)
def no_degenerate_topology():
    """Every unexpected degeneracy report is a failure."""
    import structcad as sc
    with warnings.catch_warnings():
        warnings.simplefilter("error", sc.DegenerateTopologyWarning)
        yield


_first = {}


@pytest.fixture(autouse=True)
def same_numbers(request):
    """Random numbers of a module start anew for each test, so that a test has the same ones alone, in another order and on every system."""
    for name, g in vars(request.module).items():
        if isinstance(g, np.random.Generator):
            g.bit_generator.state = _first.setdefault((request.module.__name__, name), g.bit_generator.state)
