"""The walk of :meth:`structcad.api.Model.carry` through containers and dataclasses."""
import collections
import dataclasses
import functools
import types
import numpy as np
from ._core import Expr

__all__ = []

_PLAIN = (type(None), bool, int, float, complex, str, bytes, type, types.ModuleType, types.BuiltinFunctionType, np.generic)
_VIEWS = (type({}.keys()), type({}.values()), type({}.items()))


def _attributes(a):
    """Names and values of the attributes that an object keeps."""
    r = dict(getattr(a, "__dict__", None) or {})
    for c in type(a).__mro__:
        s = c.__dict__.get("__slots__", ())
        for k in (s,) if isinstance(s, str) else s:
            k = f"_{c.__name__.lstrip('_')}{k}" if k.startswith("__") and not k.endswith("__") else k
            if k not in ("__dict__", "__weakref__") and hasattr(a, k):
                r[k] = getattr(a, k)
    return r


class Carrier:
    """Makes the counterparts of things of the model `src` in the model `new`. An object that is met twice has one counterpart."""

    def __init__(self, src, new):
        self.src, self.new, self.done, self.open = src, new, {}, set()

    def __call__(self, a, where="x"):
        """The counterpart, and whether something of the model was in it."""
        from .api import Model, Shape, _Entity, _Rule
        from .stations import Station, Stations
        if isinstance(a, _PLAIN):
            return a, False
        if isinstance(a, Model):
            if a is not self.src and a is not self.new:
                raise ValueError(f"carry(): {where} is another model than the one on which at() was called")
            return self.new, True
        if isinstance(a, (Expr, Shape, _Entity, Station, Stations)):
            if not (self.src._m.owns(a) if isinstance(a, Expr) else (a._root if isinstance(a, (Station, Stations)) else a).model is self.src):
                raise ValueError(f"carry(): {where} belongs to another model than the one on which at() was called")
            return self.new._tr(a), True
        if isinstance(a, (types.FunctionType, types.MethodType, functools.partial, _Rule)):
            return self.new._tr(a), True
        if id(a) in self.done:
            return self.done[id(a)][1]
        if id(a) in self.open:
            raise ValueError(f"carry(): {where} contains itself, which cannot be repeated")
        self.open.add(id(a))
        r = self._inside(a, where)
        self.open.discard(id(a))
        self.done[id(a)] = a, r                                  # `a` too, so that its number stays its own
        return r

    def _inside(self, a, where):
        if isinstance(a, np.ndarray):
            if a.dtype != object:
                return a, False
            q = [self(x, f"{where}[{i}]") for i, x in enumerate(a.ravel())]
            r = np.empty(len(q), object)
            r[:] = [x for x, _ in q]
            return r.reshape(a.shape), any(c for _, c in q)
        if isinstance(a, (tuple, list, set, frozenset, collections.deque)):
            q = [self(x, f"{where}[{i}]") for i, x in enumerate(a)]
            r, c, t = [x for x, _ in q], any(c for _, c in q), type(a)
            if hasattr(t, "_make") and isinstance(a, tuple):     # a named tuple
                return t._make(r), c
            if t in (tuple, list, set, frozenset):
                return t(r), c
            if t is collections.deque:
                return t(r, a.maxlen), c
            return self._refuse(a, where) if c else a, False     # a class of its own: how it is made is not known
        if isinstance(a, dict):
            q = [(self(k, f"a key of {where}"), self(x, f"{where}[{k!r}]" if isinstance(k, (str, int)) else f"a value of {where}")) for k, x in a.items()]
            r, c = {k: x for (k, _), (x, _) in q}, any(c or d for (_, c), (_, d) in q)
            if type(a) is dict:
                return r, c
            if type(a) is collections.OrderedDict:
                return collections.OrderedDict(r), c
            if type(a) is collections.defaultdict:
                return collections.defaultdict(a.default_factory, r), c
            return self._refuse(a, where) if c else a, False
        if dataclasses.is_dataclass(a):
            return self._dataclass(a, where)
        if isinstance(a, _VIEWS) or hasattr(a, "__next__"):
            raise ValueError(f"carry(): {where} is {self._kind(a)}, whose items cannot be looked at without using it up: give a list or a tuple of them")
        if name := self._holds(a, set()):
            self._refuse(a, where, name)
        return a, False

    def _dataclass(self, a, where):
        F = dataclasses.fields(a)
        kept = _attributes(a)
        late = {k: kept.pop(k) for k in list(kept) if isinstance(getattr(type(a), k, None), functools.cached_property)}      # computed again when they are asked for
        q = {k: self(x, f"{where}.{k}") for k, x in kept.items()}
        if not any(d for _, d in q.values()) and self._holds(late, set()) is None:
            return a, False                                      # nothing of the model: the same object, as for a number
        given = {f.name: q[f.name][0] for f in F if f.init and f.name in q}
        try:
            r = type(a)(**given)                                 # with its __post_init__, so that what it computes follows the new values
        except Exception as e:
            raise ValueError(f"carry(): {where}: the {type(a).__name__} cannot be made again from its fields: {type(e).__name__}: {e}") from e
        made = _attributes(r)
        for k, (x, d) in q.items():                              # what was put there after __init__
            if k not in given and (d or k not in made or not hasattr(type(a), "__post_init__")):
                object.__setattr__(r, k, x)
        return r, True

    def _holds(self, a, seen):
        """The name of an attribute through which an object holds something of a model, or None."""
        from .api import Model, Shape, _Entity
        from .stations import Station, Stations
        if isinstance(a, _PLAIN) or id(a) in seen or isinstance(a, np.ndarray) and a.dtype != object:
            return None
        seen.add(id(a))
        items = [("", x) for x in a] if isinstance(a, (tuple, list, set, frozenset, np.ndarray)) and getattr(a, "ndim", 1) else [("", x) for q in a.items() for x in q] if isinstance(a, dict) else _attributes(a).items()
        for k, x in items:
            if isinstance(x, (Expr, Model, Shape, _Entity, Station, Stations)) or self._holds(x, seen) is not None:
                return k
        return None

    @staticmethod
    def _kind(a):
        t = type(a)
        return f"a {t.__name__}" if t.__module__ == "builtins" else f"an object of the class {t.__module__}.{t.__name__}"

    def _refuse(self, a, where, name=None):
        raise ValueError(f"carry(): {where} is {self._kind(a)}, which holds shapes or expressions of the old model{f' in {name!r}' if name else ''} and cannot be repeated: "
                         "carry these themselves, or put them into a dict, list, tuple, named tuple or dataclass")
