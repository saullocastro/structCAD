"""Finite element meshes whose node positions are differentiable functions of the design parameters."""
import warnings
import numpy as np
from . import _core

_PER = {"line2": 2, "line3": 3, "tri3": 3, "tri6": 6, "quad4": 4, "quad8": 8, "quad9": 9, "tet4": 4, "tet10": 10,
        "hex8": 8, "hex20": 20, "wedge6": 6, "wedge15": 15}


def _key(k):
    return k.index if hasattr(k, "index") else int(k)


def mesh_shape(shape, size, element="tri", order=1, angle=0.35, growth=1.35, min_size=0.0, sizes=None, counts=None,
               mapped=(), centre=False, verbose=0):
    """Mesh a shape.

    element: 'tri' (sheets) / 'tet' (solids; the same setting), 'quad' (all-quadrilateral sheets), 'hex' (swept solids),
             'wedge' (swept solids from triangles).
    order:   1 linear, 2 quadratic (mid-side nodes on the exact geometry; quad8/hex20, or quad9 with centre=True).
    angle:   largest turning angle per element on curved geometry, radians (None: ignore curvature); reduced if quadratic
             elements would be inverted.
    sizes:   {face or edge or vertex or tag: size};  counts: {edge: number of elements};  mapped: faces with a structured grid.
    """
    from .api import Edge, Face, Vertex
    el = {"tri": "tri", "tet": "tri", "quad": "quad", "hex": "hex", "wedge": "wedge"}.get(element)
    if el is None:
        raise ValueError(f"unknown element {element!r}")
    if order not in (1, 2):
        raise ValueError("order must be 1 or 2")
    if shape.dim == 3 and el == "quad":
        raise ValueError("quadrilateral meshes of solids: use element='hex' on sweepable solids")
    o = _core.MeshOpts()
    o.size, o.order, o.growth, o.min_size, o.verbose = float(size), order, growth, min_size, verbose
    o.angle = 0.0 if angle is None else float(angle)
    o.quads, o.sweep, o.centre = el in ("quad", "hex"), el in ("hex", "wedge"), centre
    fs, es, vs = {}, {}, {}
    for k, h in (sizes or {}).items():
        if isinstance(k, str):
            F, E = [f for f in shape.faces if k in f.tags], [e for e in shape.edges if k in e.tags]
            if not F and not E:
                raise KeyError(f"no face or edge has the tag {k!r}")
            fs.update({f.index: h for f in F})
            es.update({e.index: h for e in E})
        else:
            {Face: fs, Edge: es, Vertex: vs}[type(k)][k.index] = float(h)
    o.fsize, o.esize, o.vsize = fs, es, vs
    o.ecount = {_key(k): int(n) for k, n in (counts or {}).items()}
    o.mapped = [_key(k) for k in mapped]
    M = FEMesh(shape, _core.make_mesh(shape.model._m, shape._b, o), el)
    if order == 1:
        return M
    # curved elements much larger than the wall thickness can turn inside out: smaller elements where the geometry is curved
    best, bad = M, M.n_inverted()
    idle = 0
    for _ in range(4 if angle else 0):
        if not bad:
            break
        o.angle *= 0.7
        try:
            M = FEMesh(shape, _core.make_mesh(shape.model._m, shape._b, o), el)
        except RuntimeError:                               # keep what we have
            continue
        k = M.n_inverted()
        if k < bad:
            best, bad = M, k
            idle = 0
        else:
            idle += 1
        if idle == 2 or len(M.nodes) > 4 * len(best.nodes) and k:       # not a matter of size
            break
    if bad:
        warnings.warn(f"{bad} quadratic elements are inverted: the element size is too large for the thickness and curvature of the part", stacklevel=3)
    return best


class FEMesh:
    """nodes (n, 3) and connectivities; node numbering follows the VTK and Abaqus conventions."""

    def __init__(self, shape, mesh, element):
        self.shape, self.model, self._m, self.element = shape, shape.model, mesh, element
        self.nodes = mesh.nodes
        self.p = np.array(self.model._m.param_values)
        self.names = list(self.model._m.param_names)
        self._e, self._t, self._q = mesh.edge_cells(), mesh.tri_cells(), mesh.quad_cells()
        n = shape._b.n_solids
        self._v = [[a for a in (mesh.tet_cells(i), mesh.wedge_cells(i), mesh.hex_cells(i)) if len(a)] for i in range(n)]

    def n_inverted(self):
        """Number of elements whose Jacobian vanishes or changes sign."""
        return sum(q["inverted"] for q in self.quality().values())

    def __repr__(self):
        return f"<FEMesh {len(self.nodes)} nodes, " + ", ".join(f"{len(c)} {k}" for k, c in self.cells.items()) + ">"

    @staticmethod
    def _name(dim, a):
        n = a.shape[1]
        return {1: {2: "line2", 3: "line3"}, 2: {3: "tri3", 6: "tri6", 4: "quad4", 8: "quad8", 9: "quad9"},
                3: {4: "tet4", 10: "tet10", 8: "hex8", 20: "hex20", 6: "wedge6", 15: "wedge15"}}[dim][n]

    def _group(self, dim, arrays):
        d = {}
        for a in arrays:
            d.setdefault(self._name(dim, a), []).append(a)
        return {k: np.vstack(v) for k, v in d.items()}

    @property
    def cells(self):
        """Elements of the highest dimension: {type: connectivity}."""
        return self.solid_cells or self.surface_cells or self.line_cells

    @property
    def solid_cells(self):
        return self._group(3, [a for s in self._v for a in s])

    @property
    def surface_cells(self):
        return self._group(2, [*self._t.values(), *self._q.values()])

    @property
    def line_cells(self):
        return self._group(1, self._e.values())

    def cells_of(self, entity):
        """Elements on a Face or an Edge: {type: connectivity}."""
        from .api import Edge
        if isinstance(entity, Edge):
            return self._group(1, [self._e[entity.index]])
        return self._group(2, [d[entity.index] for d in (self._t, self._q) if entity.index in d])

    def nodes_of(self, entity):
        """Node indices on a Face, Edge, Vertex, or on all faces/edges with a tag."""
        from .api import Vertex
        if isinstance(entity, str):
            E = [f for f in self.shape.faces if entity in f.tags] or [e for e in self.shape.edges if entity in e.tags]
            if not E:
                raise KeyError(f"no face or edge has the tag {entity!r}")
            return np.unique(np.concatenate([self.nodes_of(e) for e in E]))
        if isinstance(entity, Vertex):
            o = self._m.owners
            return np.where((o[:, 0] == 0) & (o[:, 1] == entity.index))[0]
        return np.unique(np.concatenate([c.ravel() for c in self.cells_of(entity).values()]))

    # -- derivatives of the node positions
    def _pv(self, params):
        bad = set(params) - set(self.names)
        if bad:
            raise KeyError(f"unknown parameters {sorted(bad)}")
        return [float(params.get(k, v)) for k, v in zip(self.names, self.p)]

    def morph(self, **params):
        """Node positions for other parameter values with the same connectivity."""
        return self._m.morph(self._pv(params))

    def jacobian(self, **params):
        """dX/dp, shape (n_nodes, 3, n_params), exact derivative of morph()."""
        self.shape._warn_degenerate()
        return self._m.jacobian(self._pv(params))

    def sensitivity(self, name, **params):
        """dX/d(name), shape (n_nodes, 3)."""
        return self.jacobian(**params)[:, :, self.names.index(name)]

    def vjp(self, dJdX, **params):
        """Adjoint product: dJ/dp from dJ/dX (n_nodes, 3), at a cost independent of storing dX/dp."""
        self.shape._warn_degenerate()
        return np.array(self._m.adjoint(self._pv(params), np.asarray(dJdX, float)))

    # -- checks
    def measure(self, X=None):
        """Length, area or volume of the elements, integrated with their own shape functions."""
        from .elements import measure
        return measure(self.nodes if X is None else X, self.cells)

    def quality(self, X=None):
        """dict of the smallest Jacobian ratio, and the angles or dihedral angles, per element type."""
        from .elements import quality
        return quality(self.nodes if X is None else X, self.cells)

    def export(self, path, **kw):
        from .io import export_mesh
        return export_mesh(self, path, **kw)

    def show(self, **kw):
        """Interactive view with nodal fields and vectors, see :func:`structcad.view.show_mesh`."""
        from .view import show_mesh
        return show_mesh(self, **kw)
