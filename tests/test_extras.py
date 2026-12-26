"""Without scipy, matplotlib and pillow the package loads, and a function that needs one of them says so."""
import sys

import pytest

import structcad as sc
from structcad._extras import INSTALL


@pytest.fixture
def without(monkeypatch):
    for n in [n for n in sys.modules if n.split(".")[0] in INSTALL]:
        monkeypatch.delitem(sys.modules, n)
    for n in INSTALL:
        monkeypatch.setitem(sys.modules, n, None)


def test_missing_packages(without, tmp_path):
    m = sc.Model(a=2.0)
    box = m.box(m["a"], 1, 1)
    with pytest.raises(ImportError, match="section properties needs the package scipy, .*pip install scipy"):
        sc.structural.section_properties(m.rect(m["a"], 1), 0.3)
    picture = sc.render.Scene().add(box).render(width=60, height=40)
    with pytest.raises(ImportError, match="picture file needs the package pillow, .*pip install pillow"):
        picture.export(str(tmp_path / "a.png"))
    with pytest.raises(ImportError, match="colour map given by its name needs the package matplotlib, .*pip install matplotlib"):
        sc.render._table("viridis", 0, 1)
