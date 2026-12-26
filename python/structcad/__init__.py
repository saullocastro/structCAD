"""structCAD: parametric, differentiable CAD and meshing for structural design."""
try:
    from . import _core  # noqa: F401
except ImportError as _e:
    if "_core." in (_e.path or ""):                                        # it exists, but does not load: the reason of the system
        raise
    raise ImportError("the kernel structcad._core is not built in this folder: install structCAD with 'python -m pip install .', or build it in place with jobs/dev_build.sh") from None
from .api import *  # noqa: F401,F403
from .api import __all__ as _api
from .io import Assembly  # noqa: F401
from . import structural  # noqa: F401
from . import splines  # noqa: F401

__all__ = [*_api, "Assembly", "Drawing"]

__version__ = "0.1.0.dev0"


def __getattr__(name):
    """Drawings, and the modules that were not needed so far, are loaded at their first use: a third of the time of the import."""
    from importlib import import_module
    if name == "Drawing":
        return import_module(".drawing", __name__).Drawing
    if not name.startswith("_"):
        try:
            return import_module("." + name, __name__)
        except ModuleNotFoundError as e:
            if e.name != f"{__name__}.{name}":
                raise
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}", name=name)


def __dir__():
    return sorted({*globals(), *__all__})
