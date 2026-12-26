"""Packages that only single functions need: if one is missing, the message says which function wants it and how to install it."""
from contextlib import contextmanager

INSTALL = {"scipy": "scipy", "matplotlib": "matplotlib", "PIL": "pillow"}


@contextmanager
def needed_by(what):
    """Around the import of such a package; `what` is the subject of the message."""
    try:
        yield
    except ModuleNotFoundError as e:
        name = INSTALL.get((e.name or "").split(".")[0])
        if not name:
            raise
        raise ModuleNotFoundError(f"{what} needs the package {name}, which is not installed: python -m pip install {name}", name=e.name) from None
