"""Documentation: completeness of the docstrings and their examples, by the script doc/check_docs.py."""
import doctest
import glob
import importlib.util
import os
import re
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
    with open(os.path.join(_pages, page), encoding="utf-8") as f:
        failed, _ = doctest.DocTestRunner(checker=docs.Numbers()).run(doctest.DocTestParser().get_doctest(f.read(), {}, page, page, 0))
    assert failed == 0


def _listings():
    """Code on the pages without outputs that is complete, so that it can be run as a reader would."""
    for p in sorted(glob.glob(os.path.join(_pages, "*.rst"))):
        with open(p, encoding="utf-8") as f:
            for k, b in enumerate(re.findall(r"code-block:: python\n\n((?:    .*\n|\n)+)", f.read())):
                if b.lstrip().startswith("import structcad as sc"):
                    yield pytest.param(re.sub(r"(?m)^    ", "", b), id=f"{os.path.basename(p)}-{k}")


@pytest.mark.parametrize("text", list(_listings()))
def test_listings(text, tmp_path, monkeypatch):
    """The complete listings on the pages run; their files are written to a temporary folder."""
    monkeypatch.chdir(tmp_path)
    exec(compile(text, "listing", "exec"), {})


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


def test_numbers_in_examples_are_compared_as_numbers():
    """Digits beyond the twelfth and the sign of a zero do not matter; everything else does."""
    same = lambda a, b: docs.Numbers().check_output(a + "\n", b + "\n", 0)
    assert same("[0.0, 2.0]", "[-0.0, 2.0000000000000004]") and same("x 1e-3", "x 0.001") and not same("2.0", "2.00001") and not same("[1, 2]", "(1, 2)") and not same("a1", "a2") and not same("1", "1 1")


def _names():
    """Every public name of the package: classes, functions, methods and attributes of instances."""
    import importlib
    import inspect
    import pkgutil

    import structcad
    known, full = set(), {}
    for q in pkgutil.iter_modules(structcad.__path__):
        if q.name.startswith("_core"):
            continue
        M = importlib.import_module("structcad." + q.name)
        for k, v in vars(M).items():
            known.add(k)
            full[f"structcad.{q.name}.{k}"] = v
            if inspect.isclass(v):
                text = v.__doc__ or ""
                try:
                    source = inspect.getsource(v)
                except (OSError, TypeError):                            # classes of the kernel, named tuples
                    source = ""
                for n in {*dir(v), *re.findall(r"self\.([a-z]\w*)", source), *re.findall(r"^\s+([a-z]\w*(?:, [a-z]\w*)*) :", text, re.M), *re.findall(r"^    (\w+): ", source, re.M)}:
                    for one in n.split(", "):
                        known.add(one)
                        full[f"structcad.{q.name}.{k}.{one}"] = None
        for v in list(vars(M).values()):
            if inspect.isfunction(v):
                known.update(inspect.signature(v).parameters)
    known.update(vars(structcad))
    return known, full


def test_names_in_the_text_exist():
    """References of the pages and names in the overviews: a renamed or removed function would stay there unnoticed."""
    known, full = _names()
    root = os.path.join(_pages, "..", "..")
    bad = []
    for path in [*glob.glob(os.path.join(_pages, "*.rst")), *glob.glob(os.path.join(_pages, "guide", "*.rst"))]:
        for x in re.findall(r":(?:func|meth|class|attr|mod):`(?:[^`<]*<)?[~.]*([\w.]+)>?`", open(path, encoding="utf-8").read()):
            if x.split(".")[-1] not in known and "structcad." + x not in full and not os.path.exists(os.path.join(root, "python", *x.split(".")) + ".py"):
                bad.append((os.path.basename(path), x))
    for name in ("README.md", "docs/COVERAGE.md", "web/llms.txt", "CHANGELOG.md"):
        if not os.path.exists(os.path.join(root, name)):            # a part of the files only, as for the tests in WebAssembly
            continue
        for x in re.findall(r"`(?:[\w.]*\.)?([a-z_]\w+)\(", open(os.path.join(root, name), encoding="utf-8").read()):
            if x not in known:
                bad.append((name, x))
    assert not bad, bad
