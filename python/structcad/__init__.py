"""structCAD: parametric, differentiable CAD and meshing for structural design."""
from .api import *  # noqa: F401,F403
from .api import __all__ as _api
from .io import Assembly  # noqa: F401
from . import structural  # noqa: F401
from . import splines  # noqa: F401
from .drawing import Drawing  # noqa: F401

__all__ = [*_api, "Assembly", "Drawing"]

__version__ = "0.1.0.dev0"
