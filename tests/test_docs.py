"""Documentation: completeness of the docstrings and their examples, by the script doc/check_docs.py."""
import doctest
import glob
import importlib.util
import os
import pytest

_spec = importlib.util.spec_from_file_location("check_docs", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "doc", "check_docs.py"))
docs = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(docs)


def test_docstrings_complete():
    """Every public object has a summary, all parameters with types, returns, errors and, with theory, notes."""
    n, bad = docs.check_all()
    assert n > 150
    assert not bad, "\n".join(bad)


def test_api_pages_complete():
    """The API pages, which group the methods by topic, list every public member of the classes of structcad.api once."""
    assert not docs.check_pages()


def test_examples():
    """The examples in the docstrings print what they say; the numbers in them are closed-form values."""
    n, failed = docs.run_examples()
    assert n > 100 and failed == 0


_pages = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "doc", "source")


@pytest.mark.parametrize("page", sorted(os.path.relpath(p, _pages) for g in ("*.rst", "guide/*.rst") for p in glob.glob(os.path.join(_pages, g))))
def test_pages(page):
    """The examples on the pages of the guide and of the features print what they say; most compare with a closed formula."""
    failed, _ = doctest.testfile(os.path.join(_pages, page), module_relative=False, encoding="utf-8")
    assert failed == 0


def _undocumented(a, b=2):
    """Add.

    Parameters
    ----------
    a : float
        First.
    """
    if a is None:
        raise ValueError("a")
    return a + b


@pytest.mark.parametrize("fault", ["parameters ['a']", "Returns is missing", "ValueError is raised"])
def test_checker_finds_faults(fault):
    """The checker reports a function whose docstring lacks a parameter, the result and an error."""
    assert any(fault in b for b in docs.check("x", _undocumented))
