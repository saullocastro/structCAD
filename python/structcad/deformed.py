"""Displacements of a finite element analysis on the geometry: fields, moved meshes and deformed shapes.

The methods :meth:`structcad.mesh.FEMesh.field`, :meth:`structcad.mesh.FEMesh.deformed` and :meth:`structcad.api.Shape.deformed`
lead here. :func:`jig_shape` finds the shape that takes a wanted form under load.
"""
import copy
import functools
import numpy as np
from . import _core
from .arguments import warn as _warn
from .elements import _poly, _rule
from .mesh import FEMesh

__all__ = ["NodalField", "SmoothField", "DeformedMesh", "JigShape", "jig_shape", "measure_gradient"]

_KIND = {"line": 0, "tri": 1, "quad": 2, "tet": 3, "hex": 4, "wedge": 5}
_CORNERS = {"line": 2, "tri": 3, "quad": 4, "tet": 4, "hex": 8, "wedge": 6}
_SIDES = {"line": [(0, 1)], "tri": [(0, 1), (1, 2), (2, 0)], "quad": [(0, 1), (1, 2), (2, 3), (3, 0)], "tet": [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)],
          "hex": [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)],
          "wedge": [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]}


# ------------------------------------------------------------------------------------------------ shape functions
@functools.lru_cache(None)
def _element(name):
    """(kind, dimension, exponents (n, 3), coefficients): N_n(s) = sum_b s^e_b C[b, n]."""
    if name.startswith("pyramid"):
        raise ValueError("fields and deformed meshes with pyramids are not supported: use one type of element for all solids")
    kind, X, m = _poly(name)
    V = np.array([[np.prod(x**np.array(e)) for e in m] for x in X])
    E = np.zeros((len(m), 3), int)
    E[:, :X.shape[1]] = m
    return kind, X.shape[1], E, np.linalg.inv(V)


def _functions(name, s):
    """Shape functions (n_points, n_nodes) and derivatives (n_points, n_nodes, dimension) at reference coordinates."""
    _, d, E, C = _element(name)
    P = [np.stack([np.ones(len(s)), s[:, k], s[:, k]**2], 1) for k in range(d)]
    D = [np.stack([np.zeros(len(s)), np.ones(len(s)), 2 * s[:, k]], 1) for k in range(d)]
    f = [P[k][:, E[:, k]] for k in range(d)]
    N = np.prod(f, axis=0) @ C
    dN = np.stack([np.prod([D[j][:, E[:, j]] if j == k else f[j] for j in range(d)], axis=0) @ C for k in range(d)], 2)
    return N, dN


def _inverse(J):
    """Inverse of the columns J (n, 3, d): (n, d, 3); for surfaces and lines the pseudo-inverse, whose gradients are tangential."""
    if J.shape[2] == 3:
        return np.linalg.inv(J)
    return np.linalg.solve(np.einsum("nik,nil->nkl", J, J), J.transpose(0, 2, 1))


class _Finder:
    """Elements at points: a box tree and Newton's method, in the kernel."""

    def __init__(self, nodes, cells):
        self.nodes, self.names, self.cells = nodes, list(cells), [np.asarray(c) for c in cells.values()]
        if not self.names:
            raise ValueError("the mesh has no elements")
        self._s = _core.MeshSearch(nodes, [(_KIND[_element(n)[0]], _element(n)[2], _element(n)[3], c) for n, c in zip(self.names, self.cells)])

    def groups(self, X, near):
        """[(name, points, connectivity, reference coordinates)], distances, element sizes. Within near times the element size the element is
        continued; farther away its nearest point counts."""
        t, e, s, c, d, h = self._s.find(X)
        s = np.where((d <= near * h)[:, None], s, c)
        return [(n, i, self.cells[k][e[i]], s[i]) for k, n in enumerate(self.names) for i in [np.flatnonzero(t == k)] if len(i)], d, h


def _gauss(nodes, cells):
    """Integration points of all elements: yields (connectivity, N, dN, J (e, q, 3, d), weights of the rule)."""
    for n, c in cells.items():
        p, w = _rule(_element(n)[0])
        N, dN = _functions(n, p)
        yield c, N, dN, np.einsum("qak,eai->eqik", dN, nodes[c]), w


def _density(J):
    if J.shape[-1] == 3:
        return np.linalg.det(J)
    return np.linalg.norm(np.cross(J[..., 0], J[..., 1]) if J.shape[-1] == 2 else J[..., 0], axis=-1)


def measure_gradient(X, cells):
    r"""Derivative of the length, area or volume of finite elements with respect to the node coordinates.

    Parameters
    ----------
    X : numpy.ndarray
        Node coordinates, shape (n_nodes, 3).
    cells : dict
        Elements ``{type: connectivity}``.

    Returns
    -------
    numpy.ndarray
        :math:`\partial V/\partial X`, shape (n_nodes, 3).

    See Also
    --------
    structcad.elements.measure : The measure itself.
    DeformedMesh.vjp : Continues to the design parameters.

    Notes
    -----
    It is the derivative of the Gauss sum of :func:`structcad.elements.measure`. With the columns :math:`J_k` of the Jacobian matrix,

    .. math::

        \frac{\partial V}{\partial X_a} = \sum_g w_g \sum_k \frac{\partial |J|}{\partial J_k} \frac{\partial N_a}{\partial \xi_k} .

    For solids :math:`\partial |J| / \partial J` is the matrix of cofactors. For surfaces with the unit normal :math:`n` it has the columns
    :math:`J_2 \times n` and :math:`n \times J_1`, and for lines it is the unit tangent.

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.deformed import measure_gradient
    >>> mesh = sc.Model().box(2, 1, 1).mesh(0.5)
    >>> g = measure_gradient(mesh.nodes, mesh.cells)
    >>> print(round(float((g * mesh.nodes).sum()) / 3, 9))
    2.0
    """
    X = np.asarray(X, float)
    G = np.zeros((len(X), 3))
    for c, _, dN, J, w in _gauss(X, cells):
        d = J.shape[-1]
        if d == 3:
            C = np.stack([np.cross(J[..., 1], J[..., 2]), np.cross(J[..., 2], J[..., 0]), np.cross(J[..., 0], J[..., 1])], -1)
        elif d == 2:
            n = np.cross(J[..., 0], J[..., 1])
            n = n / np.linalg.norm(n, axis=-1)[..., None]
            C = np.stack([np.cross(J[..., 1], n), np.cross(n, J[..., 0])], -1)
        else:
            C = J / np.linalg.norm(J, axis=-2)[..., None, :]
        np.add.at(G, c, np.einsum("q,eqik,qak->eai", w, C, dN))
    return G


# ------------------------------------------------------------------------------------------------ fields
class NodalField:
    r"""Nodal values of a mesh as a function on the part.

    Fields are made by :meth:`structcad.mesh.FEMesh.field`. They can be added, subtracted and multiplied by numbers, and they can be
    called with points: ``field(X)``.

    Parameters
    ----------
    mesh : FEMesh
        Mesh, also a deformed one.
    values : array_like
        Values at the nodes, shape (n_nodes, ...): scalars, vectors or tensors.
    dvalues : array_like, optional
        Total derivatives of the values with respect to the parameters of the model, shape (n_nodes, ..., n_params). By default the values
        do not depend on them.

    Attributes
    ----------
    mesh : FEMesh
        The mesh.
    values : numpy.ndarray
        Values at the nodes.
    dvalues : numpy.ndarray or None
        Their derivatives.

    See Also
    --------
    structcad.api.Shape.deformed : Use of a displacement field.
    structcad.mesh.FEMesh.reorder : Values in the order of an exported file.

    Notes
    -----
    In an element with the shape functions :math:`N_a` of its type, linear or quadratic,

    .. math::

        x(\xi) = \sum_a N_a(\xi) X_a, \qquad u(\xi) = \sum_a N_a(\xi) U_a, \qquad
        \nabla u = \frac{\partial u}{\partial \xi} \left( \frac{\partial x}{\partial \xi} \right)^{-1} .

    Linear functions are reproduced exactly by all elements. Quadratic functions are reproduced by second-order elements with straight sides if they are
    simplices; bricks and quadrilaterals without inner nodes must be parallelepipeds and parallelograms for it.

    A box tree gives the elements that can contain a point. The equation :math:`x(\xi) = X` is solved by Newton's method. On sheets and wires
    :math:`\xi` is the foot of the normal, and the gradient has no component along the normal.

    *Points outside.* Elements do not follow a curved boundary exactly, so points of the part can lie just outside the mesh. A point nearer
    than ``near`` times the size of the nearest element, a tenth by default, counts as a point of the part: the element is continued to it. For
    points farther away the caller chooses: an error, the value at the nearest point of the mesh, or NaN.

    Values are continuous between elements, gradients are not: on a common side the element with the lowest number counts.

    Examples
    --------
    >>> import structcad as sc
    >>> mesh = sc.Model().box(2, 1, 1).mesh(0.5)
    >>> f = mesh.field(3 * mesh.nodes[:, 0])
    >>> print(f([(0.3, 0.2, 0.7)]).round(9), f.gradient([(0.3, 0.2, 0.7)]).round(9) + 0)
    [0.9] [[3. 0. 0.]]
    """

    def __init__(self, mesh, values, dvalues=None):
        v = np.array(values, float)
        n = len(mesh.nodes)
        if v.ndim < 1 or v.shape[0] != n:
            raise ValueError(f"the field needs one value for each of the {n} nodes, not an array of shape {v.shape}; see FEMesh.nodal for values by node number")
        used = np.unique(np.concatenate([c.ravel() for c in mesh.cells.values()]))
        bad = used[~np.isfinite(v[used]).reshape(len(used), -1).all(1)]
        if len(bad):
            raise ValueError(f"the field has no finite value at {len(bad)} nodes, the first is node {bad[0]} at {_at(mesh.nodes[bad[0]])}")
        v[~np.isfinite(v)] = 0.0                              # nodes without elements
        if dvalues is not None:
            dvalues = np.array(dvalues, float)
            if dvalues.shape != v.shape + (len(mesh.names),):
                raise ValueError(f"dvalues must have shape {v.shape + (len(mesh.names),)}, not {dvalues.shape}")
        self.mesh, self.values, self.dvalues, self._maps = mesh, v, dvalues, {}

    def __repr__(self):
        return f"<NodalField {self.values.shape[1:] or 'scalar'} on {len(self.values)} nodes, largest value {np.abs(self.values).max():.6g}>"

    def _with(self, v, d):
        return NodalField(self.mesh, v, d)

    def _sum(self, o, s):
        if not isinstance(o, NodalField) or o.mesh is not self.mesh:
            raise ValueError("only fields of the same mesh can be added; transfer one with .to(mesh) first")
        a, b = self.dvalues, o.dvalues
        return self._with(self.values + s * o.values, None if a is None and b is None else (0 if a is None else a) + s * (0 if b is None else b))

    def __add__(self, o):
        return self._sum(o, 1.0)

    def __sub__(self, o):
        return self._sum(o, -1.0)

    def __mul__(self, s):
        return self._with(self.values * float(s), None if self.dvalues is None else self.dvalues * float(s))

    __rmul__ = __mul__

    def __truediv__(self, s):
        return self * (1 / float(s))

    def __neg__(self):
        return self * -1.0

    # -- evaluation
    @functools.cached_property
    def _finder(self):
        return _Finder(self.mesh.nodes, self.mesh.cells)

    def _places(self, X, outside, near, finder=None):
        X = np.asarray(X, float)
        if X.ndim != 2 or X.shape[1] != 3:
            raise ValueError(f"points must have shape (n, 3), not {X.shape}")
        if outside not in ("error", "nearest", "nan"):
            raise ValueError("outside must be 'error', 'nearest' or 'nan'")
        g, d, h = (finder or self._finder).groups(X, near)
        far = np.flatnonzero(d > near * h)
        if len(far) and outside == "error":
            k = far[np.argmax(d[far])]
            raise ValueError(f"{len(far)} of {len(X)} points lie outside the mesh, the farthest at {_at(X[k])} by {d[k]:.4g}; choose outside='nearest' or 'nan'")
        return X, g, far if outside == "nan" else far[:0]

    def _evaluate(self, X, outside, near, finder=None, gradient=False, nodes=None):
        X, groups, blank = self._places(X, outside, near, finder)
        V, x = self.values, self.mesh.nodes if nodes is None else nodes
        R = np.empty((len(X),) + V.shape[1:] + ((3,) if gradient else ()))
        for n, i, c, s in groups:
            N, dN = _functions(n, s)
            if gradient:
                G = np.einsum("nak,nki->nai", dN, _inverse(np.einsum("nai,nak->nik", x[c], dN)))
                R[i] = np.einsum("na...,nai->n...i", V[c], G)
            else:
                R[i] = np.einsum("na,na...->n...", N, V[c])
        R[blank] = np.nan
        return R

    def __call__(self, X, outside="error", near=0.1):
        return self._evaluate(X, outside, near)

    def gradient(self, X, outside="error", near=0.1):
        """Gradient at points in space.

        Parameters
        ----------
        X : array_like
            Points, shape (n, 3).
        outside : {"error", "nearest", "nan"}, optional
            What to do with points outside the mesh: raise an error (default), take the nearest point of the mesh, or return NaN.
        near : float, optional
            Distance up to which a point counts as a point of the part, as a fraction of the size of the nearest element; 0.1 by default.

        Returns
        -------
        numpy.ndarray
            Shape (n, ..., 3): the derivative with respect to the coordinates is on the last axis. On sheets and wires it is the tangential
            gradient.

        Raises
        ------
        ValueError
            If points lie outside and ``outside`` is ``"error"``.

        See Also
        --------
        on_face : Values on the exact geometry of a face.

        Examples
        --------
        The deformation gradient of a stretched bar:

        >>> import numpy as np
        >>> import structcad as sc
        >>> mesh = sc.Model().box(2, 1, 1).mesh(0.5)
        >>> u = mesh.field(mesh.nodes * (0.1, 0, 0))
        >>> print((np.eye(3) + u.gradient([(1, 0.5, 0.5)])[0]).round(9) + 0)
        [[1.1 0.  0. ]
         [0.  1.  0. ]
         [0.  0.  1. ]]
        """
        return self._evaluate(X, outside, near, gradient=True)

    def chart(self, face):
        """Range of the chart coordinates of a face.

        Parameters
        ----------
        face : Face
            Face of the meshed shape.

        Returns
        -------
        tuple of float
            ``(u0, u1, v0, v1)``, the box around the outline in the chart (u, v) of the surface.

        See Also
        --------
        on_face
        """
        r = _core.face_chart(self.mesh.model._m, face.index)
        if r["type"] != "apex":
            return tuple(r["inner"])
        a, b, c, d = r["inner"]                              # tip of a cone: the box of a sector in the developed chart
        sa = _sine_of_tip(self.mesh.model._m, face.index)
        t = np.r_[np.linspace(c, d, 65), 0.0 if c < 0 < d else c] * sa
        P = np.concatenate([q * np.c_[np.cos(t), np.sin(t)] for q in (a, b)])
        return (*np.c_[P.min(0), P.max(0)].ravel().tolist(),)

    def _on(self, X, cells, gradient):
        """Values at points of the undeformed geometry, by the elements of one face or edge."""
        ref = self.mesh._reference()
        return self._evaluate(X, "nearest", 0.5, _Finder(ref.nodes, cells), gradient)

    def on_face(self, face, uv, gradient=False):
        """Values on a face, at points of its exact surface.

        Parameters
        ----------
        face : Face
            Face of the meshed shape.
        uv : array_like
            Chart coordinates, shape (n, 2), see :meth:`chart`.
        gradient : bool, optional
            If True, the tangential gradient is returned instead of the value. False by default.

        Returns
        -------
        numpy.ndarray
            Values, shape (n, ...), or gradients, shape (n, ..., 3).

        See Also
        --------
        on_edge

        Notes
        -----
        The point :math:`S(u, v)` is evaluated on the surface itself, not on the facets of the mesh. Only elements of this face are
        searched, so faces that touch or nearly touch are not mixed up. In a deformed mesh the point is the material point that was at
        :math:`S(u, v)` before.

        Examples
        --------
        >>> import structcad as sc
        >>> s = sc.Model().cylinder(1, 2)
        >>> mesh = s.mesh(0.5, order=2)
        >>> f, r = mesh.field(mesh.nodes[:, 2]), [f for f in s.faces if f.type == "cylinder"][0]
        >>> u0, u1, v0, v1 = f.chart(r)
        >>> print(f.on_face(r, [((u0 + u1) / 2, 0.5)]).round(9))
        [0.5]
        """
        X = _core.surface_at(self.mesh.model._m, face.index, np.asarray(uv, float), plain=True)[0]
        return self._on(X, self.mesh.cells_of(face), gradient)

    def on_edge(self, edge, f, gradient=False):
        """Values on an edge, at points of its exact curve.

        Parameters
        ----------
        edge : Edge
            Edge of the meshed shape.
        f : array_like
            Fractions of the edge from 0 to 1, shape (n,), as in :meth:`structcad.api.Edge.point_at`.
        gradient : bool, optional
            If True, the gradient along the edge is returned instead of the value. False by default.

        Returns
        -------
        numpy.ndarray
            Values, shape (n, ...), or gradients, shape (n, ..., 3).

        See Also
        --------
        on_face
        """
        X = _core.edges_at(self.mesh.model._m, [edge.index], [[float(q) for q in np.ravel(f)]], False)[0]
        return self._on(X, self.mesh.cells_of(edge), gradient)

    def integral(self):
        """Integral over the elements of the highest dimension.

        Returns
        -------
        float or numpy.ndarray
            Integral, with the shape of one nodal value.

        See Also
        --------
        structcad.elements.measure : The integration rules.
        """
        r = np.zeros(self.values.shape[1:])
        for c, N, _, J, w in _gauss(self.mesh.nodes, self.mesh.cells):
            r = r + np.einsum("eq,q,qa,ea...->...", _density(J), w, N, self.values[c])
        return float(r) if r.ndim == 0 else r

    # -- derivatives with respect to the nodal values
    def matrix(self, X, outside="error", near=0.1):
        r"""Derivatives of values at points with respect to the nodal values, as a sparse matrix.

        Parameters
        ----------
        X : array_like
            Points, shape (n, 3).
        outside, near : optional
            As in :meth:`gradient`; for points marked by ``"nan"`` there is no entry.

        Returns
        -------
        rows, columns, entries : numpy.ndarray
            Triplets of the matrix :math:`N` with shape (n, n_nodes), for example for ``scipy.sparse.coo_matrix((entries, (rows, columns)))``.

        See Also
        --------
        vjp : Product with the transposed matrix.

        Notes
        -----
        The values are linear in the nodal values, :math:`u(X_i) = \sum_a N_{ia} U_a`, with the shape functions as entries. The
        same matrix holds for every component of a vector. If the nodes move with fixed points in space, the derivative is
        :math:`\partial u / \partial X_a = -N_{ia} \nabla u`.
        """
        X, groups, blank = self._places(X, outside, near)
        skip = np.zeros(len(X), bool)
        skip[blank] = True
        r, c, v = [], [], []
        for n, i, q, s in groups:
            N, k = _functions(n, s)[0], ~skip[i]
            r.append(np.repeat(i[k], q.shape[1]))
            c.append(q[k].ravel())
            v.append(N[k].ravel())
        return np.concatenate(r), np.concatenate(c), np.concatenate(v)

    def vjp(self, X, dJ, outside="error", near=0.1):
        r"""Gradient with respect to the nodal values of a function of values at points.

        Parameters
        ----------
        X : array_like
            Points, shape (n, 3).
        dJ : array_like
            Derivatives of a scalar with respect to the values ``field(X)``, with the same shape.
        outside, near : optional
            As in :meth:`gradient`.

        Returns
        -------
        numpy.ndarray
            :math:`\partial J/\partial U`, with the shape of the nodal values.

        See Also
        --------
        matrix
        """
        r, c, v = self.matrix(X, outside, near)
        G = np.zeros_like(self.values)
        dJ = np.asarray(dJ, float)
        np.add.at(G, c, dJ[r] * v.reshape((-1,) + (1,) * (dJ.ndim - 1)))
        return G

    # -- transfer
    def to(self, mesh, method="interpolate", outside="error"):
        r"""Transfer the field to another mesh of the same part.

        Parameters
        ----------
        mesh : FEMesh
            Mesh with any size, order and type of elements.
        method : {"interpolate", "project"}, optional
            ``"interpolate"``, the default, takes the values at the nodes of the new mesh. ``"project"`` minimises the mean square of the
            difference and keeps the mean value.
        outside : {"error", "nearest"}, optional
            What to do with points farther from this mesh than the size of an element, see :meth:`gradient`. A field needs a number at every node, so ``"nan"`` ends with an error if there are such points.

        Returns
        -------
        NodalField
            Field on ``mesh``.

        Raises
        ------
        ValueError
            If the method is unknown, or if the new mesh does not lie on this one.

        Notes
        -----
        *Interpolation.* If both meshes belong to the same shape, nodes on a vertex, edge or face take their value from the elements of the same
        entity, so faces that touch each other keep their own values.

        *Projection.* The nodal values :math:`U'` solve

        .. math::

            \int N_a \left( \sum_b N_b U'_b - u \right) d\Omega = 0 \quad \text{for all nodes } a

        with the integrals over the new elements by Gauss rules. The kinks of :math:`u` inside a new element leave a small error of the rules.
        A constant is therefore added, so that the mean value over the part is kept to rounding. Where both meshes have the same measure this
        keeps the integral, for example the resultant of a distributed load. The projection can overshoot next to steep gradients, the
        interpolation cannot.

        The derivatives ``dvalues`` are not transferred: they follow the nodes of the old mesh.

        Examples
        --------
        >>> import structcad as sc
        >>> s = sc.Model().box(2, 1, 1)
        >>> a, b = s.mesh(0.5, order=2), s.mesh(0.4, element="hex")
        >>> f = a.field(a.nodes[:, 0]**2)
        >>> print(round(f.to(b, "project").integral(), 9), round(f.integral(), 9))
        2.666666667 2.666666667
        """
        if method not in ("interpolate", "project"):
            raise ValueError("method must be 'interpolate' or 'project'")
        if method == "project":
            R = np.zeros((len(mesh.nodes),) + self.values.shape[1:])
            I, K, A = [], [], []
            for c, N, _, J, w in _gauss(mesh.nodes, mesh.cells):
                x, w = np.einsum("qa,eai->eqi", N, mesh.nodes[c]), _density(J) * w
                u = self._evaluate(x.reshape(-1, 3), outside, 1.0).reshape(x.shape[:2] + self.values.shape[1:])
                np.add.at(R, c, np.einsum("eq,qa,eq...->ea...", w, N, u))
                I.append(np.repeat(c, c.shape[1], 1).ravel())
                K.append(np.tile(c, c.shape[1]).ravel())
                A.append(np.einsum("eq,qa,qb->eab", w, N, N).ravel())
            U = np.zeros_like(R)
            i = np.unique(np.concatenate(I))
            back = np.zeros(len(R), int)
            back[i] = np.arange(len(i))
            U[i] = _core.solve_spd(len(i), back[np.concatenate(I)], back[np.concatenate(K)], np.concatenate(A), R[i].reshape(len(i), -1)).reshape(R[i].shape)
            f = NodalField(mesh, U)
            one = np.ones(len(self.mesh.nodes))
            U[i] += self.integral() / NodalField(self.mesh, one).integral() - f.integral() / NodalField(mesh, np.ones(len(U))).integral()
            return NodalField(mesh, U)
        a, b = self.mesh._reference(), mesh._reference()
        U = np.full((len(mesh.nodes),) + self.values.shape[1:], np.nan)
        rest = np.ones(len(U), bool)
        if a.model is b.model:
            own, old = b._m.owners, a._m.owners
            at = {v: i for i, (d, v) in enumerate(old) if d == 0}
            for d, e in np.unique(own[own[:, 0] < 3], axis=0):
                i = np.flatnonzero((own == (d, e)).all(1))
                cells = a._group(2, [q[e] for q in (a._t, a._q) if e in q]) if d == 2 else a._group(1, [a._e[e]]) if d == 1 and e in a._e else {}
                if d == 0 and e in at:
                    U[i] = self.values[at[e]]
                elif cells:
                    U[i] = self._evaluate(b.nodes[i], outside, 1.0, _Finder(a.nodes, cells))
                else:
                    continue
                rest[i] = False
            if rest.any():
                U[rest] = self._evaluate(b.nodes[rest], outside, 1.0, _Finder(a.nodes, a.cells))
        else:
            U = self._evaluate(mesh.nodes, outside, 1.0)
        return NodalField(mesh, U)

    # -- a smooth map
    def smooth(self, tol=None, max_dofs=20000):
        r"""Smooth function of space close to the field.

        Parameters
        ----------
        tol : float, optional
            Largest distance from the nodal values, in their unit. By default a thousandth of the largest value, without the part of the field that
            is linear in the coordinates. If the field has local details, the default ends between this and a hundredth, where twice as many
            coefficients no longer halve the distance.
        max_dofs : int, optional
            Largest number of coefficients per component, 20000 by default.

        Returns
        -------
        SmoothField
            Function with its measured error; it is kept, so a second call costs nothing.

        Warns
        -----
        UserWarning
            If the tolerance is not reached. The function is then as close as the element size allows, and says how close.

        See Also
        --------
        SmoothField : Theory.
        """
        k = (tol, max_dofs)
        if k not in self._maps:
            self._maps[k] = SmoothField(self, tol, max_dofs)
        return self._maps[k]


def _at(x):
    return "(" + ", ".join(f"{q:.6g}" for q in x) + ")"


def _sine_of_tip(m, f):
    return float(np.sin(_core.surface_data(m, f)["a"]))


# ------------------------------------------------------------------------------------------------ splines
def _spline_basis(K, p, x, n):
    """First index, values and derivatives (n_points, p + 1) of the B-splines of degree p over the knots K, continued beyond the ends."""
    s = np.clip(np.searchsorted(K, x, "right") - 1, p, n - 1)
    B, low = [np.ones(len(x))], None
    for d in range(1, p + 1):
        low, new = B, [0.0] * (d + 1)
        for k in range(d):
            a, b = K[s - d + 1 + k], K[s + 1 + k]
            w = B[k] / (b - a)
            new[k] = new[k] + (b - x) * w
            new[k + 1] = new[k + 1] + (x - a) * w
        B = new
    D = [np.zeros(len(x))] * (p + 1)
    if p:
        D = []
        for j in range(p + 1):
            d = np.zeros(len(x))
            if j:
                d = d + p * low[j - 1] / (K[s + j] - K[s + j - p])
            if j < p:
                d = d - p * low[j] / (K[s + j + 1] - K[s + j + 1 - p])
            D.append(d)
    return s - p, np.stack(np.broadcast_arrays(*B), 1), np.stack(D, 1)


_LEVELS = [(1, 1), (2, 1), (3, 1), (5, 1), (5, 2), (5, 3), (5, 4), (5, 6), (5, 8), (5, 12), (5, 16), (5, 24), (5, 32), (5, 48), (5, 64), (5, 96), (5, 128)]
_PENALTY = [(3, 1e-10), (2, 1e-13), (1, 1e-14), (0, 1e-15)]


class SmoothField:
    r"""Smooth function of space fitted to nodal values.

    It is made by :meth:`NodalField.smooth`, can be called with points, ``smooth(X)``, and is what deforms a shape in
    :meth:`structcad.api.Shape.deformed`.

    Parameters
    ----------
    field : NodalField
        Scalars or vectors at the nodes.
    tol : float, optional
        Largest distance from the nodal values, see :meth:`NodalField.smooth`.
    max_dofs : int, optional
        Largest number of coefficients per component, 20000 by default.

    Attributes
    ----------
    error : float
        Largest distance from the values at the nodes; for solids at those on the surface.
    error_at : numpy.ndarray
        Node with this distance.
    error_between : float
        Largest distance from the finite element field at the centres of the elements. For linear elements it contains the
        deviation of the straight field from the smooth one.
    tol : float
        Tolerance that was asked for.
    size : float
        Largest value at the nodes without the part that is linear in the coordinates.
    linear : bool
        True if the field is linear in the coordinates to rounding; the function is then exact.
    degrees, spans : tuple of int
        Polynomial degree and number of intervals along the axes of the box.

    Raises
    ------
    ValueError
        If the field has tensors as values.

    Warns
    -----
    UserWarning
        If the tolerance is not reached.

    See Also
    --------
    NodalField : The field itself, exact within the elements.

    Notes
    -----
    The displacement of a finite element model has kinks between the elements. A surface that followed them would have them too. The field is
    therefore replaced by one smooth function on a box around the part,

    .. math::

        \tilde u(x) = A x + b + \sum_{ijk} B_i(\xi_1) B_j(\xi_2) B_k(\xi_3) \, c_{ijk} , \qquad \xi = Q^T x ,

    with tensor products of B-splines [1]_. This is the free-form deformation of [2]_ with coefficients found by least squares. All faces, edges and
    vertices move with the same function, so what is joined stays joined. The axes :math:`Q` follow the largest flat faces of the part.

    First :math:`A` and :math:`b` are fitted; rigid motions and homogeneous strains are found here to rounding. The rest is fitted with
    degrees that grow from 1 to 5, and then with more intervals, along the axis that reduces the error most. The function has four continuous
    derivatives. An interval is never shorter than the mean element edge: finer splines would follow the kinks and oscillate. For the same reason a finer map
    is only taken if it does not move away from the finite element field between the nodes.

    The nodes on the surface have the weight 1 and those inside 0.01: they settle what the surface leaves open. ``error`` is measured on the surface.
    Many coefficients can lie away from the part. Squares of the differences of neighbouring coefficients, as in [3]_,
    with factors of :math:`10^{-10}` and less settle them. The system is solved again for the remaining error, which removes the effect of these terms on
    the part. The box is a tenth larger than the part on every side.
    The outer polynomials are continued beyond it by a quarter of its size, and linearly from there.

    *Limit.* Points that are close in space get similar displacements. If two sides of a narrow slit move apart, the error is large unless
    the intervals are smaller than the slit. ``error`` and ``error_at`` show it.

    The derivatives of the nodes and values with respect to the parameters pass through the least squares system with frozen knots and box,

    .. math::

        M c' = B^T (U' - \nabla \tilde u \, X') + B'^T (U - B c) .

    References
    ----------
    .. [1] C. de Boor, *A Practical Guide to Splines*, revised ed., Springer, 2001.
    .. [2] T. W. Sederberg and S. R. Parry, "Free-form deformation of solid geometric models", *Computer Graphics* 20(4) (SIGGRAPH '86),
       151-160, 1986. doi:10.1145/15886.15903
    .. [3] P. H. C. Eilers and B. D. Marx, "Flexible smoothing with B-splines and penalties", *Statistical Science* 11(2), 89-121,
       1996. doi:10.1214/ss/1038425655

    Examples
    --------
    >>> import numpy as np
    >>> import structcad as sc
    >>> mesh = sc.Model().box(4, 1, 1).mesh(0.5, order=2)
    >>> x = mesh.nodes[:, 0]
    >>> s = mesh.field(np.c_[0 * x, 0 * x, np.sin(x)]).smooth(1e-4)
    >>> bool(s.error < 1e-4), bool(abs(s([(2, 0.5, 0.5)])[0, 2] - np.sin(2)) < 1e-4)
    (True, True)
    """

    def __init__(self, field, tol=None, max_dofs=20000):
        mesh = field.mesh
        if field.values.ndim > 2:
            raise ValueError("only fields of scalars or vectors can be made smooth")
        cells = mesh.surface_cells if mesh.cells is not None and mesh.solid_cells else mesh.cells
        i = np.unique(np.concatenate([c.ravel() for c in mesh.cells.values()]))
        outer = np.isin(i, np.concatenate([c.ravel() for c in cells.values()]))
        k = outer | (np.cumsum(~outer) % (1 + (~outer).sum() // 20000) == 0)        # enough of the inner nodes
        lo, hi = mesh.nodes[i].min(0), mesh.nodes[i].max(0)
        i, outer = i[k], outer[k]
        X, U = mesh.nodes[i], field.values[i].reshape(len(i), -1)
        self._weight = np.where(outer, 1.0, 1e-2)            # the surface makes the shape; it does not determine the inside
        self._scalar, self.params = field.values.ndim == 1, None
        size = np.linalg.norm(hi - lo)
        self._linear_part(X, U, size)
        V = U - self._affine(X)
        big = np.linalg.norm(V, axis=1).max()
        self.size = float(big)
        self.linear = bool(big <= 1e-12 * (size + np.abs(X).max() + np.abs(U).max()))
        self.tol = float(tol) if tol is not None else 1e-3 * big
        self.degrees, self.spans, self._c = (0, 0, 0), (0, 0, 0), None
        self.Q = _axes(mesh.nodes, cells)
        Y = X @ self.Q
        a, b = Y.min(0), Y.max(0)
        flat = b - a < 1e-9 * size
        w = np.where(flat, size, b - a)
        self._lo, self._w, self._flat = a - 0.1 * w, 1.2 * w, flat
        if not self.linear:
            P = [(_functions(n, _rule(_element(n)[0])[0])[0], c) for n, c in cells.items()]
            P, W = (np.concatenate([np.einsum("qa,ea...->eq...", N, z[c]).reshape(-1, z.shape[1]) for N, c in P]) for z in (mesh.nodes, field.values.reshape(len(mesh.nodes), -1)))
            self._refine(X, V, outer, P, W - self._affine(P), w, _edge_length(mesh.nodes, cells), max_dofs, tol is None)
        r = np.linalg.norm(U - self._raw(X), axis=1) * outer
        k = int(np.argmax(r))
        self.error, self.error_at = float(r[k]), X[k]
        g = [(mesh.nodes[c], field.values[c], _functions(n, _middle(n))[0][0]) for n, c in mesh.cells.items()]
        self.error_between = max(float(np.linalg.norm(np.einsum("a,ea...->e...", N, u).reshape(len(x), -1) - self._raw(np.einsum("a,eai->ei", N, x)), axis=1).max()) for x, u, N in g)
        if field.dvalues is not None:
            self._differentiate(mesh, i, X, U, field.dvalues[i].reshape(U.shape + (-1,)))
        if self.error > max(self.tol, 1e-12 * size):
            _warn(f"the smooth map is up to {self.error:.3g} away from the nodal values, at {_at(self.error_at)}; the tolerance is {self.tol:.3g}. "
                          "A finer mesh allows a closer map")

    def __repr__(self):
        return f"<SmoothField {'linear' if self.linear else f'degrees {self.degrees}, spans {self.spans}'}, error {self.error:.3g}>"

    def _linear_part(self, X, U, size):
        """Least-squares fit of A x + b. Directions in which the points have no extent get no gradient."""
        self._mid = X.mean(0)
        P, s, R = np.linalg.svd(X - self._mid, full_matrices=False)
        k = s > 1e-9 * s[0]
        self.rank = int(k.sum())
        self._pinv = (R[k].T / s[k]) @ P[:, k].T
        self.A, self.b = self._fit_linear(U)
        self._tangent = R[k]

    def _fit_linear(self, U):
        A = (self._pinv @ U).T
        return A, U.mean(0)

    def _affine(self, X):
        return (X - self._mid) @ self.A.T + self.b

    def _refine(self, X, V, outer, P, W, w, h, max_dofs, loose):
        """Raises the level along one axis at a time. The points P with the values W lie between the nodes: a map that is far off there oscillates."""
        Y, Z = ((q @ self.Q - self._lo) / self._w for q in (X, P))
        cap = [0 if f else max([k for k, (p, n) in enumerate(_LEVELS) if n == 1 or 1.2 * e >= n * h] or [0]) for f, e in zip(self._flat, w)]

        def cost(lev):
            n = [1 if f else sum(_LEVELS[l]) for l, f in zip(lev, self._flat)]
            order = np.argsort(n)[::-1]
            p = [0 if self._flat[a] else _LEVELS[lev[a]][0] for a in order]
            n = [n[a] for a in order]
            band = p[0] * n[1] * n[2] + p[1] * n[2] + p[2]
            return np.prod(n), float(np.prod(n)) * band**2

        def solve(lev):
            g = _Grid(lev, self._flat, Y, self._weight)
            c = g.fit(V)
            r = (V - g.values(c))[outer]
            return dict(lev=lev, grid=g, c=c, max=np.linalg.norm(r, axis=1).max(), rms=np.sqrt((r * r).sum(1).mean()), n=cost(lev)[0],
                        between=np.linalg.norm(W - g.values(c, Z), axis=1).max())
        ok = lambda l: all(a <= b for a, b in zip(l, cap)) and cost(l)[0] <= max_dofs and cost(l)[1] < 2e10
        best = now = solve((0, 0, 0))
        low = best["between"]
        reached = {best["n"]: best["max"]}
        while best["max"] > self.tol:
            if loose and best["max"] <= 10 * self.tol and best["max"] > 0.5 * min([e for n, e in reached.items() if 2 * n <= best["n"]], default=np.inf):
                self.tol = float(max(1.0001 * best["max"], 2 * self.tol))
                break
            L = now["lev"]
            up = [l for l in (tuple(q + (k == a) for k, q in enumerate(L)) for a in range(3)) if ok(l)]
            if not up:
                break
            T = [solve(l) for l in up]
            t = max(T, key=lambda t: np.log(now["rms"] / max(t["rms"], 1e-300)) / np.log(t["n"] / now["n"]))
            if t["rms"] > 0.95 * now["rms"]:                 # no axis helps by itself: all of them
                l = tuple(min(q + 1, c) for q, c in zip(L, cap))
                if not ok(l) or l == L:
                    break
                t = solve(l)
            now = t
            if now["max"] < best["max"] and now["between"] < 1.5 * low + self.tol:
                best = now
                reached[best["n"]] = best["max"]
            low = min(low, now["between"])
        self._grid, self._c = best["grid"], best["c"]
        self.degrees, self.spans = self._grid.p, self._grid.m

    def _local(self, X):
        y = (X @ self.Q - self._lo) / self._w
        z = np.clip(y, -0.25, 1.25)
        return z, y - z

    def _lattice(self, X, c, gradient=False):
        if c is None:
            return np.zeros((len(X), len(self.b)) + ((3,) if gradient else ()))
        z, d = self._local(X)
        out = np.abs(d).max(1) > 0
        if gradient:
            G = self._grid.values(c, z, True) / self._w
            return np.einsum("nci,ji->ncj", G, self.Q)
        v = self._grid.values(c, z)
        if out.any():                                        # continued linearly far from the box
            v[out] += np.einsum("nci,ni->nc", self._grid.values(c, z[out], True), d[out])
        return v

    def _raw(self, X):
        return self._affine(X) + self._lattice(X, self._c)

    def __call__(self, X):
        v = self._raw(np.asarray(X, float))
        return v[:, 0] if self._scalar else v

    def gradient(self, X):
        """Gradient at points in space.

        Parameters
        ----------
        X : array_like
            Points, shape (n, 3).

        Returns
        -------
        numpy.ndarray
            Shape (n, 3) for scalars and (n, n_components, 3) for vectors, with the derivatives with respect to the coordinates on the last axis. Across
            sheets it depends on the regularisation and has no meaning.
        """
        X = np.asarray(X, float)
        g = self.A[None] + self._lattice(X, self._c, True)
        return g[:, 0] if self._scalar else g

    def _differentiate(self, mesh, on, X, U, dU):
        """Derivatives of the coefficients with respect to the parameters, for moving nodes and values."""
        dX = mesh.jacobian()[on]
        G = self.A[None] + self._lattice(X, self._c, True)
        rate = dU - np.einsum("nci,nip->ncp", G, dX)
        n, nc, np_ = rate.shape
        flat = rate.reshape(n, -1)
        A, b = self._fit_linear(flat)
        self.params, self._p = mesh.names, np.array(mesh.p)
        self._dA, self._db = A.reshape(nc, np_, 3), b.reshape(nc, np_)
        rest = flat - ((X - self._mid) @ A.T + b)
        self._dc = None
        if self._c is not None:
            r = U - self._raw(X)
            self._dc = self._grid.fit(rest, self._grid.moving_load(r, np.einsum("nip,ij->njp", dX, self.Q) / self._w[None, :, None]))
        elif np.abs(rest).max() > 1e-11 * max(np.abs(flat).max(), 1e-300):         # linear now, but not for other parameters
            Y = (X @ self.Q - self._lo) / self._w
            self._grid = _Grid(tuple(0 if f else 2 for f in self._flat), self._flat, Y, self._weight)
            self._dc = self._grid.fit(rest)
            self.linear = False

    def _predicted(self, p):
        """The function for other parameter values, continued linearly."""
        d = np.asarray(p, float) - self._p
        if not d.any():
            return self
        r = copy.copy(self)
        r._p = np.asarray(p, float)
        r.A, r.b = self.A + np.einsum("cpi,p->ci", self._dA, d), self.b + self._db @ d
        if self._dc is not None:
            r._c = (0 if self._c is None else self._c) + self._dc.reshape(-1, *self._db.shape) @ d
        return r

    def breaks(self, a):
        """Knots along an axis of the box.

        Parameters
        ----------
        a : int
            Axis, 0 to 2.

        Returns
        -------
        list of tuple
            Pairs of the coordinate along the axis, measured from the origin of space, and the number of continuous derivatives there.
        """
        return [(self._lo[a] + self._w[a] * k / self.spans[a], 4) for k in range(1, self.spans[a])]

    def rate(self, X):
        r"""Derivatives with respect to the parameters at fixed points in space.

        Parameters
        ----------
        X : array_like
            Points, shape (n, 3).

        Returns
        -------
        numpy.ndarray or None
            :math:`\partial \tilde u/\partial p`, shape (n, n_components, n_params); None if the field was made without derivatives.
        """
        if self.params is None:
            return None
        X = np.asarray(X, float)
        n, (nc, k) = len(X), self._db.shape
        r = np.einsum("cpi,ni->ncp", self._dA, X - self._mid) + self._db
        if self._dc is not None:
            r = r + self._lattice(X, self._dc).reshape(n, nc, k)
        return r


class _Grid:
    """Tensor products of B-splines on the unit cube, with the points of a fit."""

    def __init__(self, lev, flat, Y, weight):
        self.p = tuple(0 if f else _LEVELS[l][0] for l, f in zip(lev, flat))
        self.m = tuple(1 if f else _LEVELS[l][1] for l, f in zip(lev, flat))
        self.K = [np.r_[[0.0] * p, np.linspace(0, 1, m + 1), [1.0] * p] for p, m in zip(self.p, self.m)]
        self.n = [p + m for p, m in zip(self.p, self.m)]
        self.order = np.argsort(self.n)[::-1]                # the longest axis first: smallest band
        self.at = self._basis(Y)
        o = self.order
        s, B, _ = self.at
        self.solver = _core.Lattice([self.n[a] for a in o], np.stack([s[a] for a in o], 1).astype(np.int32), [B[a] for a in o], weight, _PENALTY)
        self.weight = weight

    def _basis(self, Y):
        return tuple(zip(*[_spline_basis(K, p, Y[:, k], n) for k, (K, p, n) in enumerate(zip(self.K, self.p, self.n))]))

    def fit(self, V, load=None):
        return self.solver.fit(np.ascontiguousarray(V), load)

    def _entries(self, s, F):
        """Indices and products of the basis functions, one pair at a time."""
        a, b, c = self.order
        for i in range(self.p[a] + 1):
            for j in range(self.p[b] + 1):
                for k in range(self.p[c] + 1):
                    yield ((s[a] + i) * self.n[b] + s[b] + j) * self.n[c] + s[c] + k, F[a][:, i] * F[b][:, j] * F[c][:, k]

    def values(self, c, Y=None, gradient=False):
        s, B, D = self.at if Y is None else self._basis(Y)
        R = []
        for F in ([[D[q] if q == k else B[q] for q in range(3)] for k in range(3)] if gradient else [B]):
            r = np.zeros((len(B[0]), c.shape[1]))
            for i, f in self._entries(s, F):
                r += c[i] * f[:, None]
            R.append(r)
        return np.stack(R, 2) if gradient else R[0]

    def moving_load(self, r, dY):
        """Load of the residuals r on the coefficients because the points move with dY (n, 3, n_params)."""
        s, B, D = self.at
        L = np.zeros((int(np.prod(self.n)), r.shape[1], dY.shape[2]))
        for k in range(3):
            for i, f in self._entries(s, [D[q] if q == k else B[q] for q in range(3)]):
                np.add.at(L, i, (f * self.weight)[:, None, None] * r[:, :, None] * dY[:, k, None, :])
        return L.reshape(len(L), -1)


def _middle(name):
    return {"tri": np.full((1, 2), 1 / 3), "tet": np.full((1, 3), 0.25), "wedge": np.array([[1 / 3, 1 / 3, 0.0]])}.get(_element(name)[0], np.zeros((1, _element(name)[1])))


def _edge_length(X, cells):
    """Median length of the element edges between corners."""
    return float(np.median(np.concatenate([np.linalg.norm(X[c[:, a]] - X[c[:, b]], axis=1) for n, c in cells.items() for a, b in _SIDES[_element(n)[0]]])))


def _axes(X, cells):
    """Orthonormal axes along the largest flat parts of a surface, else along its principal axes."""
    Y = np.concatenate([X[c].mean(1) for c in cells.values()])
    P = np.linalg.svd(Y - Y.mean(0), full_matrices=False)[2] if len(Y) > 2 else np.eye(3)
    N = []
    for n, c in cells.items():
        k = _CORNERS[_element(n)[0]]
        if _element(n)[1] == 2:
            N.append(np.cross(X[c[:, 1]] - X[c[:, 0]], X[c[:, k - 1]] - X[c[:, 0]]))
    Q = []
    if N:
        N = np.concatenate(N)
        A = np.linalg.norm(N, axis=1)
        N, A = N[A > 0] / A[A > 0, None], A[A > 0]
        first = np.argmax(np.abs(N) > 1e-6, axis=1)
        N = N * np.sign(N[np.arange(len(N)), first])[:, None]
        U, j = np.unique(N.round(6), axis=0, return_inverse=True)
        S = np.bincount(j.ravel(), A)
        for i in np.argsort(-S):
            if S[i] < 0.05 * A.sum() or len(Q) == 2:
                break
            q = N[np.flatnonzero(j.ravel() == i)[0]]
            if all(abs(q @ z) < 1e-6 for z in Q):
                Q.append(q)
    for q in [*np.eye(3), *P] if len(Q) == 2 else [*P, *np.eye(3)]:
        for z in Q:
            q = q - (q @ z) * z
        if len(Q) < 3 and np.linalg.norm(q) > 0.1:
            Q.append(q / np.linalg.norm(q))
    Q = np.linalg.qr(np.array(Q).T)[0]
    return Q * np.where(np.linalg.det(Q) < 0, -1.0, 1.0)


# ------------------------------------------------------------------------------------------------ meshes with moved nodes
def _defects(X, cells, X0=None):
    """Centres of the elements that are turned inside out: solids with a Jacobian that is not positive, surface elements that are folded or
    turned against most of their neighbours. With X0, elements that were already so are left out."""
    bad = []
    for n, c in cells.items():
        kind, d, _, _ = _element(n)
        if d == 1:
            continue
        s = np.vstack([_poly(n)[1], _rule(kind)[0], _middle(n)])
        dN = _functions(n, s)[1]

        def fault(Y):
            J = np.einsum("qak,eai->eqik", dN, Y[c])
            if d == 3:
                return np.linalg.det(J).min(1) <= 0
            N = np.cross(J[..., 0], J[..., 1])
            m = N[:, -1]
            f = np.einsum("eqi,ei->eq", N, m).min(1) <= 0
            k = _CORNERS[kind]
            E = np.sort(np.concatenate([np.c_[c[:, i], c[:, (i + 1) % k]] for i in range(k)]), axis=1)
            e = np.tile(np.arange(len(c)), k)
            o = np.lexsort(E.T)
            p = np.flatnonzero((E[o[1:]] == E[o[:-1]]).all(1))
            a, b = e[o[p]], e[o[p + 1]]
            turned = (m[a] * m[b]).sum(1) < 0
            all_, against = np.bincount(np.r_[a, b], minlength=len(c)), np.bincount(np.r_[a, b], np.r_[turned, turned], len(c))
            return f | (2 * against > all_)
        f = fault(X)
        if X0 is not None and f.any():
            f &= ~fault(X0)
        bad.append(X[c[f]].mean(1))
    return np.concatenate(bad) if bad else np.zeros((0, 3))


class _Inner:
    """Linear map from given nodes to the others by a harmonic or an elastic continuation in the elements.

    The part of the displacements that is linear in the coordinates is split off first and continued as it is."""

    def __init__(self, X, cells, given, method):
        n = len(X)
        used = np.zeros(n, bool)
        for c in cells.values():
            used[c.ravel()] = True
        self.free, self.elastic = np.flatnonzero(used & ~given), method == "elastic"
        self.given, mid = np.flatnonzero(given), X[given].mean(0)
        self._X = np.c_[(X - mid) / max(np.ptp(X[given], axis=0).max(), 1e-300), np.ones(n)]
        self._P = np.linalg.pinv(self._X[self.given], rcond=1e-9)
        k = 3 if self.elastic else 1
        I, J, A = [], [], []
        mean = np.median(np.concatenate([(np.abs(_density(Q)) @ w) for _, _, _, Q, w in _gauss(X, cells)]))
        for c, _, dN, Q, w in _gauss(X, cells):
            if self.elastic and Q.shape[-1] != 3:
                raise ValueError("inner='elastic' needs solid elements; use inner='harmonic' for sheets")
            D = np.abs(_density(Q)) * w
            G = np.einsum("qak,eqki->eqai", dN, _inverse(Q.reshape(-1, 3, Q.shape[-1])).reshape(Q.shape[:2] + (Q.shape[-1], 3)))
            D = D * (mean / D.sum(1))[:, None]               # small elements are stiff: they keep their shape
            e, a = c.shape
            if self.elastic:                                 # lambda = mu / 2, Poisson's ratio 1/6
                g = G.reshape(e, -1, 3 * a)
                T = np.matmul((g * D[:, :, None]).transpose(0, 2, 1), g).reshape(e, a, 3, a, 3)
                K = 0.5 * T + T.transpose(0, 1, 4, 3, 2) + np.einsum("eakbk->eab", T)[:, :, None, :, None] * np.eye(3)[:, None]
                d = (c[:, :, None] * 3 + np.arange(3)).reshape(e, -1)
            else:
                g = G.transpose(0, 1, 3, 2).reshape(e, -1, a)
                K, d = np.matmul((g * np.repeat(D, 3, 1)[:, :, None]).transpose(0, 2, 1), g), c
            m = d.shape[1]
            I.append(np.repeat(d, m, 1).ravel())
            J.append(np.tile(d, m).ravel())
            A.append(K.ravel())
        I, J, A = np.concatenate(I), np.concatenate(J), np.concatenate(A)
        f = (self.free[:, None] * k + np.arange(k)).ravel()
        self.dof, back = f, -np.ones(n * k, int)
        back[f] = np.arange(len(f))
        a, b = back[I] >= 0, back[J] >= 0
        self.ii = back[I[a & b]].astype(np.int32), back[J[a & b]].astype(np.int32), A[a & b]
        self.ib = back[I[a & ~b]], J[a & ~b], A[a & ~b]

    def _solve(self, r):
        return _core.solve_spd(len(self.dof), *self.ii, r) if len(self.dof) else r

    def apply(self, U):
        """U (n, 3, ...) with the free nodes replaced."""
        U = np.array(U, float)
        s = U.shape
        L = (self._X @ (self._P @ U[self.given].reshape(len(self.given), -1))).reshape(s)
        U -= L
        U[self.free] = 0
        V = U.reshape(-1, int(np.prod(s[2:]))) if self.elastic else U.reshape(s[0], -1)
        r = np.zeros((len(self.dof), V.shape[1]))
        i, j, a = self.ib
        np.add.at(r, i, -a[:, None] * V[j])
        V[self.dof] = self._solve(r)
        return V.reshape(s) + L

    def pull(self, g):
        """Transposed map: load on the given nodes."""
        V = np.array(g, float).reshape(-1, 1 if self.elastic else 3)
        l = self._solve(np.ascontiguousarray(V[self.dof]))
        i, j, a = self.ib
        np.add.at(V, j, -a[:, None] * l[i])
        V[self.dof] = 0
        V = V.reshape(-1, 3)
        V[self.given] += self._P.T @ (self._X.T @ np.asarray(g, float) - self._X[self.given].T @ V[self.given])
        return V


class DeformedMesh(FEMesh):
    r"""Mesh with moved nodes, still linked to the shape it was made for.

    It is made by :meth:`structcad.mesh.FEMesh.deformed`. Elements, tags, node sets, :meth:`~structcad.mesh.FEMesh.cells_of`, export and view
    work as before, on the moved nodes. It can be deformed again, so it serves as the new reference configuration in a nonlinear analysis.

    Parameters
    ----------
    mesh : FEMesh
        Mesh before this step.
    U : array_like
        Displacements of the nodes, shape (n_nodes, 3).
    scale : float, optional
        Factor of the displacements, 1 by default.
    dU : array_like, optional
        Total derivatives of ``U`` with respect to the parameters, shape (n_nodes, 3, n_params).
    inner : {None, "harmonic", "elastic"}, optional
        How the inner nodes are found if only the boundary is given.
    steps : int, optional
        Number of steps in which the inner nodes are found.

    Attributes
    ----------
    reference : FEMesh
        Mesh on the undeformed geometry.
    displacement : numpy.ndarray
        Displacements since then, shape (n_nodes, 3).
    inverted : numpy.ndarray
        Centres of the elements that this deformation turned inside out, shape (n, 3).

    Raises
    ------
    ValueError
        If ``U`` or ``dU`` has the wrong shape, if displacements are missing, or if an option is not valid.

    Warns
    -----
    UserWarning
        If elements are turned inside out.

    See Also
    --------
    structcad.api.Shape.deformed : Deformed geometry instead of a deformed mesh.

    Notes
    -----
    The nodes are :math:`x = X(p) + s\,U`. Their total derivative with respect to the design parameters is

    .. math::

        \frac{dx}{dp} = \frac{\partial X}{\partial p} + s \frac{dU}{dp} ,

    where :math:`dU/dp` comes from the analysis and must be the derivative at the moving node, not at a fixed point in space. Without ``dU`` the
    displacements count as constants.

    *Inner nodes.* If only the displacements of the boundary are known, the inner nodes follow from a linear problem on the undeformed mesh:
    :math:`\Delta u = 0` for each component (harmonic), or the equations of an elastic solid with Poisson's ratio 1/6. The elements get a stiffness
    in inverse proportion to their size, so that small elements keep their shape [1]_. The part of the displacements that is linear in the coordinates is
    split off before and continued exactly. Elastic smoothing resists shear and
    keeps more elements valid. For large displacements it can be done in several steps, each on the mesh of the step before. With one step the map from
    the boundary to the inner nodes is linear, and it is part of the derivatives, with constant coefficients.

    References
    ----------
    .. [1] K. Stein, T. Tezduyar and R. Benney, "Mesh moving techniques for fluid-structure interactions with large displacements",
       *Journal of Applied Mechanics* 70(1), 58-63, 2003. doi:10.1115/1.1530635

    Examples
    --------
    >>> import structcad as sc
    >>> mesh = sc.Model().box(2, 1, 1).mesh(0.5)
    >>> d = mesh.deformed(mesh.nodes * (0.1, 0, 0))
    >>> print(round(mesh.measure(), 9), round(d.measure(), 9))
    2.0 2.2
    """

    def __init__(self, mesh, U, scale=1.0, dU=None, inner=None, steps=1):
        n = len(mesh.nodes)
        U = np.array(U, float)
        if U.shape != (n, 3):
            raise ValueError(f"the displacements must have shape {(n, 3)}, not {U.shape}")
        if inner not in (None, "harmonic", "elastic"):
            raise ValueError("inner must be None, 'harmonic' or 'elastic'")
        if int(steps) < 1 or (steps > 1 and inner is None):
            raise ValueError("steps must be at least 1, and more than one only makes sense with inner='harmonic' or 'elastic'")
        if dU is not None:
            dU = np.array(dU, float)
            if dU.shape != (n, 3, len(mesh.names)):
                raise ValueError(f"dU must have shape {(n, 3, len(mesh.names))}, not {dU.shape}")
        self.__dict__.update(mesh.__dict__)
        self.__dict__.pop("_finder", None)
        self._before, self.reference, self.scale = mesh, mesh._reference(), float(scale)
        used = np.zeros(n, bool)
        used[np.unique(np.concatenate([c.ravel() for c in mesh.cells.values()]))] = True
        given = used.copy()
        if inner:
            given[mesh._m.owners[:, 0] >= max(1, mesh.shape.dim)] = False
        bad = np.flatnonzero(given & ~np.isfinite(U).all(1))
        if len(bad):
            raise ValueError(f"{len(bad)} nodes have no displacement, the first is node {bad[0]} at {_at(mesh.nodes[bad[0]])}"
                             + ("" if inner else "; inner='elastic' finds those inside the part"))
        U[~np.isfinite(U).all(1)] = 0
        self._extend, self._steps = None, int(steps)
        if inner and self._steps == 1:
            self._extend = _Inner(mesh.nodes, mesh.cells, given, inner)
            U = self._extend.apply(U)
            dU = None if dU is None else self._extend.apply(dU)
        elif inner:
            X = mesh.nodes
            for _ in range(self._steps):
                X = X + _Inner(X, mesh.cells, given, inner).apply(U * (self.scale / self._steps))
            U = (X - mesh.nodes) / (self.scale or 1.0)
            if dU is not None:
                raise ValueError("derivatives need steps=1: with more steps the inner nodes depend on the displacements in a nonlinear way")
        self._U, self._dU = U, dU
        self.nodes = mesh.nodes + self.scale * U
        self.displacement = self.nodes - self.reference.nodes
        self.inverted = _defects(self.nodes, self.cells, mesh.nodes)
        if len(self.inverted):
            _warn(f"{len(self.inverted)} elements are turned inside out by the deformation, one at {_at(self.inverted[0])}"
                          + ("" if inner else "; inner='elastic' moves the inner nodes if the boundary itself is not folded"))

    def _reference(self):
        return self.reference

    def _rate(self):
        r = self._before._rate() if isinstance(self._before, DeformedMesh) else 0.0
        return r if self._dU is None else r + self.scale * self._dU

    def morph(self, **params):
        """Deformed nodes at other parameter values.

        Parameters
        ----------
        **params
            New values by parameter name, as in :meth:`structcad.mesh.FEMesh.morph`.

        Returns
        -------
        numpy.ndarray
            Nodes of the undeformed mesh at these values plus the displacements, continued linearly with ``dU``, shape (n_nodes, 3).
        """
        X = self.reference.morph(**params) + self.displacement
        r = self._rate()
        return X if isinstance(r, float) else X + r @ (np.array(self._pv(params)) - self.p)

    def jacobian(self, **params):
        """Total derivatives of the deformed nodes with respect to all parameters.

        Parameters
        ----------
        **params
            Parameter values at which the undeformed mesh is differentiated. By default those of the mesh.

        Returns
        -------
        numpy.ndarray
            Shape (n_nodes, 3, n_params). Without ``dU`` the displacements count as constants.

        See Also
        --------
        vjp : Gradient of a function of the nodes, without this matrix.
        """
        return self.reference.jacobian(**params) + self._rate()

    def vjp(self, dJdX, adjoint=None, **params):
        r"""Gradient with respect to the parameters of a function of the deformed nodes.

        Parameters
        ----------
        dJdX : array_like
            Derivatives of a scalar with respect to the deformed nodes, shape (n_nodes, 3).
        adjoint : callable, optional
            Function ``f(g)`` of the analysis that returns the product of ``g``, shape (n_nodes, 3), with :math:`dU/dp`, shape (n_params,), usually by an
            adjoint solution. It takes the place of ``dU``. After several deformations it is a list with one function, or None, for each of them.
        **params
            Parameter values, as in :meth:`jacobian`.

        Returns
        -------
        numpy.ndarray
            :math:`dJ/dp`, shape (n_params,).

        Raises
        ------
        ValueError
            If a deformation has both ``dU`` and an adjoint function, if their number is wrong, or if the inner nodes were found in several steps.

        See Also
        --------
        load : The vector that the adjoint function gets.

        Notes
        -----
        .. math::

            \frac{dJ}{dp} = \frac{\partial J}{\partial x} \frac{\partial X}{\partial p} + \left( s \, \frac{\partial J}{\partial x} \right) \frac{dU}{dp} .

        For a linear analysis :math:`K U = F` with the adjoint solution :math:`K^T \lambda = s \, \partial J / \partial x`, the second term is
        :math:`\lambda^T (dF/dp - (dK/dp) \, U)`. Neither matrix of derivatives is formed.

        Examples
        --------
        A bar whose stretch grows with a parameter:

        >>> import numpy as np
        >>> import structcad as sc
        >>> from structcad.deformed import measure_gradient
        >>> m = sc.Model(L=2.0, e=0.1)
        >>> mesh = m.box(m["L"], 1, 1).mesh(0.5)
        >>> d = mesh.deformed(0.1 * mesh.nodes * (1, 0, 0))
        >>> dU = np.zeros((len(mesh.nodes), 3, 2))
        >>> dU[:, 0] = np.c_[0.1 * mesh.nodes[:, 0] / 2, mesh.nodes[:, 0]]
        >>> g = measure_gradient(d.nodes, d.cells)
        >>> print(d.vjp(g, lambda v: np.einsum("ni,nip->p", v, dU)).round(9))
        [1.1 2. ]
        """
        g = np.asarray(dJdX, float)
        chain = [self]
        while isinstance(chain[-1]._before, DeformedMesh):
            chain.append(chain[-1]._before)
        f = list(adjoint) if isinstance(adjoint, (list, tuple)) else [adjoint] if len(chain) == 1 or adjoint is None else []
        f = [None] * len(chain) if adjoint is None else f
        if len(f) != len(chain):
            raise ValueError(f"the mesh was deformed {len(chain)} times: give a list of {len(chain)} adjoint functions, the first for the first deformation")
        r = self.reference.vjp(g, **params)
        for d, a in zip(reversed(chain), f):
            if a is not None and d._dU is not None:
                raise ValueError("this deformation has dU already: an adjoint function would count it twice")
            if a is not None:
                r = r + np.asarray(a(d.load(g)), float)
            elif d._dU is not None:
                r = r + d.scale * np.einsum("ni,nip->p", g, d._dU)
        return r

    def load(self, dJdX):
        """Derivatives with respect to the displacements that were given for the last deformation.

        Parameters
        ----------
        dJdX : array_like
            Derivatives of a scalar with respect to the deformed nodes, shape (n_nodes, 3).

        Returns
        -------
        numpy.ndarray
            Derivatives with respect to ``U``, shape (n_nodes, 3). If inner nodes were found from the boundary, their part is moved to the boundary.

        Raises
        ------
        ValueError
            If the inner nodes were found in several steps.
        """
        if self._steps > 1:
            raise ValueError("derivatives need steps=1: with more steps the inner nodes depend on the displacements in a nonlinear way")
        g = self.scale * np.asarray(dJdX, float)
        return g if self._extend is None else self._extend.pull(g)


# ------------------------------------------------------------------------------------------------ jig shape
class JigShape:
    """Result of :func:`jig_shape`: the shape or mesh to build, so that it takes the wanted form under load.

    Parameters
    ----------
    target : Shape or FEMesh
        Wanted form.
    mesh : FEMesh
        Mesh of the wanted form.
    offset : numpy.ndarray
        Displacements from the wanted form to the unloaded one, at the nodes of ``mesh``.
    history : list of float
        Largest error of the loaded form after every iteration.
    tol : float
        Tolerance of the splines of a deformed shape, or None.

    Attributes
    ----------
    mesh : FEMesh
        Mesh of the wanted form.
    offset : numpy.ndarray
        Displacements from the wanted form to the unloaded one, shape (n_nodes, 3).
    history : list of float
        Largest distance between the loaded and the wanted form, one number per iteration.

    See Also
    --------
    jig_shape
    """

    def __init__(self, target, mesh, offset, history, tol=None):
        self.target, self.mesh, self.offset, self.history, self._tol = target, mesh, offset, history, tol

    def __repr__(self):
        return f"<JigShape after {len(self.history)} iterations, error {self.history[-1]:.3g}>"

    @functools.cached_property
    def unloaded(self):
        """Unloaded form.

        Returns
        -------
        Shape or DeformedMesh
            The same kind of object as the wanted form.
        """
        return self.mesh.deformed(self.offset) if isinstance(self.target, FEMesh) else self.shape(self._tol)

    def shape(self, tol=None):
        """Unloaded form as geometry.

        Parameters
        ----------
        tol : float, optional
            Tolerance, see :meth:`structcad.api.Shape.deformed`.

        Returns
        -------
        Shape
            Shape that can be meshed, cut and exported.
        """
        return self.mesh._reference().shape.deformed(self.mesh.field(self.offset + self.mesh.nodes - self.mesh._reference().nodes), tol=tol)


def jig_shape(target, solve, size=None, tol=1e-6, max_iterations=50, shape_tol=None, **mesh_options):
    r"""Find the unloaded shape that takes a wanted form under load.

    Parameters
    ----------
    target : FEMesh or Shape
        Wanted form under load.
    solve : callable
        The analysis. For a mesh, ``solve(mesh)`` gets a mesh of the unloaded form with the same nodes and elements, and returns the displacements,
        shape (n_nodes, 3). For a shape, ``solve(shape)`` gets the unloaded shape and returns a field, for example
        ``mesh.field(U)`` on a mesh of that shape, or a function of points.
    size : float, optional
        For a shape: element size of the mesh that carries the difference of both forms.
    tol : float, optional
        Largest distance between the loaded and the wanted form as a fraction of the largest displacement, 1e-6 by default. For shapes with a new
        mesh in every iteration the noise of the analysis can require more, for example 1e-3.
    max_iterations : int, optional
        50 by default.
    shape_tol : float, optional
        For a shape: tolerance of the deformed shapes, see :meth:`structcad.api.Shape.deformed`.
    **mesh_options
        For a shape: further options of :meth:`structcad.api.Shape.mesh`.

    Returns
    -------
    JigShape
        Unloaded form and history of the iteration.

    Raises
    ------
    ValueError
        If ``size`` is missing for a shape or ``solve`` returns a wrong shape.
    RuntimeError
        If the iteration does not converge.

    See Also
    --------
    structcad.api.Shape.deformed

    Notes
    -----
    Let :math:`x^*` be a point of the wanted form, :math:`v(x^*)` the offset to the unloaded form, and :math:`u_v` the displacements that the analysis finds
    for the unloaded form. The solution satisfies

    .. math::

        r(v) = v + u_v(x^* + v) = 0 .

    The simplest iteration is :math:`v \leftarrow v - r`. It converges like a geometric series, with the ratio of the change of the
    displacements to the change of the shape, which is small for stiff parts. Anderson's method [1]_ combines the last five steps, so that the residual
    of the combination is smallest, if :math:`r` were linear. It needs fewer steps, and converges in many cases where the plain iteration does not.

    If the analysis is nonlinear, the loaded form is meant after all of the load. Buckling between both forms is not detected.

    References
    ----------
    .. [1] H. F. Walker and P. Ni, "Anderson acceleration for fixed-point iterations", *SIAM Journal on Numerical Analysis* 49(4),
       1715-1735, 2011. doi:10.1137/10078356X

    Examples
    --------
    A part that grows by a tenth must be built smaller by the factor 1.1:

    >>> import structcad as sc
    >>> from structcad.deformed import jig_shape
    >>> mesh = sc.Model().box(1.1, 1.1, 1.1).mesh(0.5)
    >>> j = jig_shape(mesh, lambda m: 0.1 * m.nodes)
    >>> print(round(j.unloaded.measure(), 6))
    1.0
    """
    on_mesh = isinstance(target, FEMesh)
    if not on_mesh and size is None:
        raise ValueError("give the element size of the mesh that carries the offset: jig_shape(shape, solve, size=...)")
    mesh = target if on_mesh else target.mesh(size, **mesh_options)
    v, last, history = np.zeros_like(mesh.nodes), [], []
    for _ in range(max_iterations):
        if on_mesh:
            u = np.asarray(solve(mesh.deformed(v) if v.any() else mesh), float)
            if u.shape != v.shape:
                raise ValueError(f"solve must return displacements of shape {v.shape}, not {u.shape}")
        else:
            f = solve(target.deformed(mesh.field(v), tol=shape_tol) if v.any() else target)
            u = f(mesh.nodes + v, outside="nearest") if isinstance(f, NodalField) else np.asarray(f(mesh.nodes + v), float)
        r = v + u
        history.append(float(np.linalg.norm(r, axis=1).max()))
        big = float(np.linalg.norm(u, axis=1).max())
        if history[-1] <= tol * big or big == 0:
            return JigShape(target, mesh, v, history, shape_tol)
        if not np.isfinite(history[-1]) or history[-1] > 1e3 * history[0]:
            break
        last = last[-5:] + [(v, r)]
        w = v - r
        if len(last) > 1:
            D, S = (np.stack([(b[k] - a[k]).ravel() for a, b in zip(last, last[1:])], 1) for k in (1, 0))
            w = w - ((S - D) @ np.linalg.lstsq(D, r.ravel(), rcond=1e-10)[0]).reshape(v.shape)
        v = w
    raise RuntimeError(f"the iteration for the unloaded shape did not converge: the error went from {history[0]:.3g} to {history[-1]:.3g} in {len(history)} iterations")


# ------------------------------------------------------------------------------------------------ deformed shapes
class _Function:
    """A displacement given as a function of points, with its gradient by differences of sixth order unless it has one."""

    params = None

    def __init__(self, f, size):
        self.f, self.h = f, 5e-3 * size

    def __call__(self, X):
        v = np.asarray(self.f(X), float)
        if v.shape != X.shape or not np.isfinite(v).all():
            raise ValueError(f"the displacement function must return finite values of shape {X.shape}, not {v.shape}" if v.shape != X.shape
                             else f"the displacement function has no finite value at {_at(X[np.flatnonzero(~np.isfinite(v).all(1))[0]])}")
        return v

    def gradient(self, X):
        if hasattr(self.f, "gradient"):
            return np.asarray(self.f.gradient(X), float)
        c = (45 / 60, -9 / 60, 1 / 60)
        return np.stack([sum(q * (self(X + (k + 1) * self.h * e) - self(X - (k + 1) * self.h * e)) for k, q in enumerate(c)) / self.h for e in np.eye(3)], 2)

    def rate(self, X):
        return None


class _Motion:
    """x -> x + s u(x), with derivatives along the parameters."""

    def __init__(self, m, u, scale):
        self.u, self.s, self.np = u, float(scale), len(m.param_names)
        self.ds = _core.expr_rate(m, scale) if self.np and not isinstance(scale, (int, float)) else np.zeros(self.np)

    def __call__(self, X, V=None):
        u = self.u(X)
        x = X + self.s * u
        if V is None or not self.np:
            return x, None
        d = V + self.s * np.einsum("nij,njp->nip", self.u.gradient(X), V) + u[:, :, None] * self.ds
        r = self.u.rate(X)
        return x, d if r is None else d + self.s * r


def _greville(K, p):
    return np.array([K[i + 1:i + p + 1].mean() for i in range(len(K) - p - 1)])


def _knots(lo, hi, joints, breaks, p=5):
    """Knots of degree p with the continuity of the joints, and simple ones at the breaks."""
    inner = sorted([(x, p - k) for x, k in joints if lo < x < hi] + [(x, 1) for x in breaks])
    return np.r_[[lo] * (p + 1), np.repeat([x for x, _ in inner], [m for _, m in inner]).astype(float), [hi] * (p + 1)]


class _Axis:
    """One direction of an interpolating spline of degree 5: intervals, knots, places of interpolation and the inverse of its matrix."""

    def __init__(self, lo, hi, joints, start):
        e = 1e-7 * (hi - lo)
        self.lo, self.hi, self.joints = lo, hi, [(x, k) for x, k in joints if lo + e < x < hi - e]
        c = np.unique([lo, *[x for x, _ in self.joints], hi])
        self.fixed, self.cuts = c, [np.linspace(a, b, start + 1) for a, b in zip(c, c[1:])]
        self.update()

    def update(self):
        self.cells = np.unique(np.concatenate(self.cuts))
        self.K = _knots(self.lo, self.hi, self.joints, np.setdiff1d(self.cells, self.fixed))
        self.n = len(self.K) - 6
        self.x = np.clip(_greville(self.K, 5), self.lo, self.hi)
        self.inv = np.linalg.inv(self.matrix(self.x))
        self.test = (self.cells[:-1, None] + np.diff(self.cells)[:, None] * [0.13, 0.5, 0.87]).ravel()

    def matrix(self, x):
        s, B, _ = _spline_basis(self.K, 5, x, self.n)
        A = np.zeros((len(x), self.n))
        A[np.arange(len(x))[:, None], s[:, None] + np.arange(6)] = B
        return A

    def refine(self, err, tol):
        """Halves the intervals with an error above the tolerance; True if there are any."""
        bad = err > tol
        if not bad.any():
            return False
        mid = 0.5 * (self.cells[:-1] + self.cells[1:])[bad]
        self.cuts.append(mid)
        self.update()
        return True


def _fit_curve(D, ax, tol, what):
    """Spline through D(x): control points, derivatives, error."""
    while True:
        C = ax.inv @ D(ax.x)[0]
        e = np.linalg.norm(ax.matrix(ax.test) @ C - D(ax.test)[0], axis=1).reshape(-1, 3).max(1)
        if e.max() <= tol or ax.n > 400 or not ax.refine(e, tol):
            break
    if e.max() > 50 * tol:
        raise RuntimeError(f"{what} could not be fitted: the error is still {e.max():.3g}")
    V = D(ax.x, True)[1]
    return C, None if V is None else np.tensordot(ax.inv, V, 1), float(e.max())


def _dilate(M):
    M = M.copy()
    for a in (0, 1):
        q = np.moveaxis(M, a, 0)
        q[1:], q[:-1] = q[1:] | q[:-1].copy(), q[:-1] | q[1:]
    return M


def _turned(c, m, f, u):
    """Rectangle around a plane face: origin and axes in the chart, sides, and the places of the knots of the field along them.

    The axes of the chart can have any direction. Along those of the field its polynomials stay polynomials of the same degree, and its knots are lines."""
    L = [np.array(l) for l in c["outline"]]
    P = np.concatenate(L)
    D = np.concatenate([np.roll(l, -1, 0) - l for l in L])
    D = D[np.argsort(-np.linalg.norm(D, axis=1))[:16]]
    X, A, B, _ = _core.surface_at(m, f, P[:1])
    T, Q = np.stack([A[0], B[0]]), getattr(u, "Q", None)
    if Q is not None:
        on = (T @ Q).T
        D = np.concatenate([on[np.argsort(-np.linalg.norm(on, axis=1))[:1]], D])
    D = D / np.linalg.norm(D, axis=1)[:, None]
    R = np.stack([D, np.c_[-D[:, 1], D[:, 0]]], 1)
    s = np.einsum("kij,nj->kni", R, P)
    area = np.ptp(s, axis=1).prod(1)
    k = 0 if Q is not None and area[0] < 1.5 * area.min() else int(np.argmin(area))
    R, lo, hi = R[k], s[k].min(0), s[k].max(0)
    e, joints = 0.02 * (hi - lo), [[], []]
    if Q is not None and not u.linear:
        for i, d in enumerate(R @ T):
            for a in np.flatnonzero(np.abs(d @ Q) > 1 - 1e-9):
                joints[i] = sorted((float((x - X[0] @ Q[:, a]) * np.sign(d @ Q[:, a]) + R[i] @ P[0]), k) for x, k in u.breaks(a))
    return R, (lo[0] - e[0], hi[0] + e[0], lo[1] - e[1], hi[1] + e[1]), joints


def _fit_face(m, f, move, tol, check):
    """Spline surface S + u(S) of one face: data for the kernel and the error."""
    c = _core.face_chart(m, f)
    w, J, R, start = c["window"], c["joints"], np.eye(2), 2
    if c["type"] == "plane":
        (R, w, J), start = _turned(c, m, f, move.u), 1
    U, V = _Axis(w[0], w[1], J[0], start), _Axis(w[2], w[3], J[1], start)

    def places(u, v):
        return np.stack(np.meshgrid(u, v, indexing="ij"), -1).reshape(-1, 2) @ R

    def grid(u, v, rate=False):
        X, _, _, S = _core.surface_at(m, f, places(u, v), rate=rate)
        x, d = move(X, S)
        return x.reshape(len(u), len(v), 3), d

    def inside(u, v):
        return _dilate(_core.in_outline(m, f, places(u, v)).reshape(len(u), len(v)))

    def across(A, P, B):
        return np.matmul(np.tensordot(A, P, 1).transpose(2, 0, 1), B.T).transpose(1, 2, 0)
    for _ in range(30):
        P = grid(U.x, V.x)[0]
        C = across(U.inv, P, V.inv)
        # where to refine: errors of the interpolation in one direction only
        eu = np.linalg.norm(np.tensordot(U.matrix(U.test) @ U.inv, P, 1) - grid(U.test, V.x)[0], axis=2) * inside(U.test, V.x)
        ev = np.linalg.norm(across(np.eye(U.n), P, V.matrix(V.test) @ V.inv) - grid(U.x, V.test)[0], axis=2) * inside(U.x, V.test)
        eu, ev = eu.reshape(-1, 3, eu.shape[1]).max((1, 2)), ev.reshape(ev.shape[0], -1, 3).max((0, 2))
        if U.n * V.n > 40000:
            break
        a, b = U.refine(eu, tol / 2), V.refine(ev, tol / 2)
        if not (a or b):
            break
    T = across(U.matrix(U.test), C, V.matrix(V.test))
    E = np.linalg.norm(T - grid(U.test, V.test)[0], axis=2) * inside(U.test, V.test)
    err = float(E.max())
    if err > 50 * tol:
        k = np.unravel_index(E.argmax(), E.shape)
        raise RuntimeError(f"face {f} could not be fitted: the error is still {err:.3g} at {_at(T[k])}")
    check(f, places(U.test, V.test), (len(U.test), len(V.test)))
    S = grid(U.x, V.x, True)[1]
    D = None if S is None else across(U.inv, S.reshape(U.n, V.n, -1), V.inv).reshape(U.n, V.n, 3, -1)
    for k, pole in enumerate(c["poles"]):                    # a side that is a point stays one
        if pole:
            i = (slice(None),) * (k // 2) + (-(k % 2),)
            C[i] = C[i].mean(0)
            if D is not None:
                D[i] = D[i].mean(0)
    return (5, 5, U.K.tolist(), V.K.tolist(), C.reshape(-1, 3), None if D is None else D.reshape(U.n * V.n, 3, -1)), err


def _matrix_of(A, tangent, rank):
    """I + A for the whole space: if the points span only a plane or a line, the rest is turned with them."""
    M = np.eye(3) + A
    if rank == 3:
        return M
    T = tangent
    if rank == 2:
        n = np.cross(T[0], T[1])
        a = np.cross(M @ T[0], M @ T[1])
        return M @ (T.T @ T) + np.outer(a / max(np.linalg.norm(a), 1e-300), n)
    a, b = T[0], M @ T[0]
    b = b / np.linalg.norm(b)
    v, c = np.cross(a, b), float(a @ b)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    R = np.eye(3) + K + K @ K / (1 + c) if c > -1 + 1e-12 else 2 * np.outer(q := np.linalg.svd(a[None])[2][1], q) - np.eye(3)
    return M @ np.outer(a, a) + R @ (np.eye(3) - np.outer(a, a))


class _Linear:
    """A function that is linear in the coordinates at the points of a shape."""

    params = None

    def __init__(self, X, U):
        self._linear_part(X, U, None)
        self.error = np.linalg.norm(U - self._affine(X), axis=1).max()

    _linear_part, _fit_linear, _affine = SmoothField._linear_part, SmoothField._fit_linear, SmoothField._affine


def deform_body(model, shape, field, scale, tol):
    """Body of :meth:`structcad.api.Shape.deformed` and what is reported about it."""
    from .freeform import ControlField
    m, b = model._m, shape._b
    F, E, V = m.entities(b)
    if not V:
        raise ValueError("the shape is empty")
    s = float(scale)
    XV = np.array([m.vertex_x(v) for v in V])
    XE = _core.edges_at(m, E, [[k / 12 for k in range(13)]] * len(E), False)[0] if E else XV
    lo, hi = (np.array(q) for q in m.bbox(b))
    size = max(np.linalg.norm(hi - lo), 1e-300)
    info = {}
    if isinstance(field, NodalField):
        if field.values.shape[1:] != (3,):
            raise ValueError(f"the field must be a displacement with three components, not {field.values.shape[1:] or 'a scalar'}")
        u = field.smooth(None if tol is None or s == 0 else tol / abs(s))
    else:
        u = field
    if isinstance(u, SmoothField):
        if u.b.shape != (3,):
            raise ValueError("the field must be a displacement with three components")
        info.update(field_error=abs(s) * u.error, field_error_at=tuple(u.error_at.tolist()), field_error_between=abs(s) * u.error_between, tolerance=abs(s) * u.tol)
        if u.params is not None and u.params != list(m.param_names):
            raise ValueError("the derivatives of the field belong to another model")
        if u.params is not None:
            u = u._predicted(m.param_values)
        if tol is None and not u.linear and u.error > 0.2 * u.size:
            raise ValueError(f"no smooth map can follow the displacements: it is still {abs(s) * u.error:.3g} away from them at {_at(u.error_at)}, and they vary by {abs(s) * u.size:.3g} "
                             "besides their linear part. If a gap opens there, deform the parts on both sides one by one; tol=... accepts the distance")
        L = u if u.linear else None
    elif callable(u):
        fixed = not isinstance(u, ControlField) or u.constant
        if isinstance(u, ControlField) and fixed and not u.values.any():
            return b, {"kind": "unchanged", "surface_error": 0.0, "edge_gap": 0.0}
        u = u if isinstance(u, ControlField) else _Function(u, size)
        P = [XV, XE]
        for f in F:
            a, c, d, e = _core.face_chart(m, f)["window"]
            P.append(_core.surface_at(m, f, np.stack(np.meshgrid(np.linspace(a, c, 7), np.linspace(d, e, 7), indexing="ij"), -1).reshape(-1, 2))[0])
        P = np.concatenate(P)
        U = u(P)
        L = _Linear(P, U)
        L = L if fixed and L.error <= 1e-12 * (size + np.abs(P).max() + np.abs(U).max()) else None
    else:
        raise ValueError("the field must come from mesh.field(U), or be a function of points")
    if isinstance(field, NodalField):
        _covered(field, XV, XE, m, F)
        d = _defects(field.mesh.nodes + s * field.values, field.mesh.cells, field.mesh.nodes)
        if len(d):
            raise ValueError(f"the deformation folds the part: {len(d)} elements are turned inside out, one at {_at(d[0])} after the deformation")
    motion = _Motion(m, u, scale)
    faceted = _facets(m, F)
    body, kind = _affine_copy(model, b, L, motion, scale, any(_core.face_chart(m, f)["offset"] for f in F)) if L is not None else (None, None)
    if body is not None:
        info.update(kind=kind, surface_error=0.0, edge_gap=0.0)
    else:
        body = _spline_copy(m, b, F, E, V, u, motion, size, isinstance(field, NodalField), info)
        info["kind"] = "spline"
    if faceted is not None and _core.self_crossing(*faceted) is None:
        x = crossing_place(m, body)
        if x is not None:
            _warn(f"parts of the deformed shape pass through each other at {_at(x)}")
    return body, info


def crossing_place(m, body):
    """Point where the faces of a body run through each other or through themselves, or None.

    Triangles find it quickly, but those of two walls near each other also cross where the walls do not, because they leave their faces by a few percent of their
    length. So a crossing of triangles only asks for a closer look: at the exact faces, and with ever finer triangles at a face that may cross itself.
    """
    F = m.entities(body)[0]
    q = _facets(m, F)
    if q is None or _core.self_crossing(*q) is None:
        return None
    hit = next((d for d in _core.defects(m, body, 1e-7) if d[0] == "faces cross"), None)
    if hit:
        return hit[-1]
    for f in F:
        P, T, d = m.facets(f)
        x = _core.self_crossing(P, T.astype(np.int32))
        for k in (4, 16, 64):
            if x is None:
                break
            t = _core.tessellate(m, _core.Body.of([f], [], []), max(d, 1e-6 * np.linalg.norm(np.ptp(P, axis=0))) / k, 0.35)
            x = _core.self_crossing(t.nodes, t.points[t.triangles].astype(np.int32))
        if x is not None:
            return x[2]
    return None


def _facets(m, F):
    if not F:
        return None
    P, T, n = [], [], 0
    for f in F:
        x, t, _ = m.facets(f)
        P.append(x)
        T.append(t + n)
        n += len(x)
    return np.concatenate(P), np.concatenate(T).astype(np.int32)


def _covered(field, XV, XE, m, F):
    """Warns if the shape reaches beyond the mesh of the field."""
    X = np.concatenate([XV, XE] + [np.array([m.face_info(f)["point"]]) for f in F])
    ref = field.mesh
    _, d, h = field._finder.groups(X, 0.1)
    k = int(np.argmax(d - h))
    if d[k] > h[k]:
        _warn(f"the shape reaches {d[k]:.4g} beyond the mesh of {len(ref.nodes)} nodes that gives the displacements, at {_at(X[k])}: they are extrapolated there")


def _affine_copy(model, b, L, motion, scale, offset):
    """Exact copy after a linear displacement; None for offset surfaces, unless angles are kept."""
    m, s = model._m, motion.s
    M = _matrix_of(s * L.A, L._tangent, L.rank)
    t = L._mid + s * L.b - M @ L._mid
    det = np.linalg.det(M)
    if not det > 1e-12:
        raise ValueError(f"the deformation folds the part: the determinant of its gradient is {det:.3g} everywhere")
    fixed = not motion.ds.any() and L.params is None
    c = np.cbrt(det)
    if fixed and np.abs(M @ M.T / c**2 - np.eye(3)).max() < 1e-12:      # rigid motion, perhaps with a change of size
        P, _, Q = np.linalg.svd(M)
        c = 1.0 if abs(c - 1) < 1e-12 else float(c)
        return _core.affine_body(m, b, (c * (P @ Q)).tolist(), t.tolist(), c), "rigid" if c == 1 else "similarity"
    if offset:
        return None, None
    if fixed:
        return _core.affine_body(m, b, M.tolist(), t.tolist(), 0.0), "affine"
    # the matrix depends on the parameters: exactly on the scale, to first order on the displacements
    x = np.r_[(M - np.eye(3)).ravel() / s if s else L.A.ravel(), L.b - L.A @ L._mid if L.rank == 3 or not s else (t / s)]
    d = np.zeros((12, motion.np))
    if L.params is not None:
        d[:9], d[9:] = L._dA.transpose(0, 2, 1).reshape(9, -1), L._db - np.einsum("cpi,i->cp", L._dA, L._mid)
    e = _core.linear_expr(m, x, d)
    r = [[scale * e[3 * i + j] + (1.0 if i == j else 0.0) for j in range(3)] for i in range(3)]
    return _core.affine_body(m, b, r, [scale * q for q in e[9:]], 0.0), "affine"


def _spline_copy(m, b, F, E, V, u, motion, size, by_elements, info):
    tol = 1e-9 * size
    solid_faces = {q[0] for i in range(b.n_solids) for sh in b.shells(i) for q in sh}

    def check(f, uv, s):
        """Refuses faces that are folded or crushed; the points uv are a grid of s points."""
        k = _core.in_outline(m, f, uv)
        X, A, B, _ = _core.surface_at(m, f, uv)
        G = np.eye(3) + motion.s * u.gradient(X)
        n0, n = np.cross(A, B), np.cross(np.einsum("nij,nj->ni", G, A), np.einsum("nij,nj->ni", G, B))
        l0, l = np.linalg.norm(n0, axis=1), np.linalg.norm(n, axis=1)
        k &= l0 > 1e-9 * l0.max()
        det = np.linalg.det(G)
        if f in solid_faces and not by_elements and (k & (det <= 0)).any():
            i = np.flatnonzero(k & (det <= 0))[0]
            raise ValueError(f"the deformation folds the part: the determinant of its gradient is {det[i]:.3g} at {_at(X[i])}, on face {f}")
        r = np.where(k, l / np.maximum(l0, 1e-300), np.inf)
        if r.min() < 1e-6:
            raise ValueError(f"the deformation crushes face {f} at {_at(X[r.argmin()])}: its area vanishes there")
        N0, N, K = n0.reshape(s + (3,)), n.reshape(s + (3,)), k.reshape(s)
        for a in (0, 1):
            p, q = [np.take(z, range(1, s[a]), a) for z in (N0, N, K)], [np.take(z, range(s[a] - 1), a) for z in (N0, N, K)]
            fold = p[2] & q[2] & ((p[1] * q[1]).sum(2) < 0) & ((p[0] * q[0]).sum(2) > 0)
            if fold.any():
                i = np.argwhere(fold)[0]
                raise ValueError(f"the deformation folds face {f} at {_at(X.reshape(s + (3,))[tuple(i)])}: its normal turns over")
    fits, worst, n = [], 0.0, 0
    for f in F:
        d, e = _fit_face(m, f, motion, tol, check)
        fits.append(d)
        worst, n = max(worst, e), n + len(d[4])
    S = _core.add_surfaces(m, fits)
    of = {}
    for f, k in zip(F, S):
        for l in m.face_info(f)["loops"]:
            for e, _ in l:
                of.setdefault(e, []).append(k)
    P, dP = motion(*[np.array([m.vertex_x(v) for v in V]), _core.vertices_at(m, V)])
    verts = {v: (P[i], None if dP is None else dP[i]) for i, v in enumerate(V)}
    edges = {}
    for e in E:
        c = _core.edge_chart(m, e)

        def D(x, rate=False):
            return motion(*_core.edges_at(m, [e], [x.tolist()], rate))
        s = sorted(set(of.get(e, [])))
        best = (0.0, None)
        if len(s) > 1:
            X = D(np.linspace(0, 1, 13))[0]
            best = max((_core.crossing_angle(m, p, q, X), (p, q)) for i, p in enumerate(s) for q in s[:i])
        if best[0] > 0.1:                                    # the faces cross at an angle: their exact intersection
            f = np.asarray(c["poly"])
            k = max(1, int(np.ceil(12 / (len(f) - 1))))
            f = np.r_[(f[:-1, None] + np.diff(f)[:, None] * np.arange(k) / k).ravel(), 1.0]
            edges[e] = (*best[1], D(f)[0])
        else:
            C, dC, err = _fit_curve(D, ax := _Axis(0.0, 1.0, c["joints"], 1), tol, f"edge {e}")
            edges[e] = (5, ax.K.tolist(), C, dC)
            worst = max(worst, err)
    body, gap, at, _ = _core.deformed_body(m, b, dict(zip(F, S)), verts, edges)
    info.update(surface_error=worst, edge_gap=gap, control_points=n)
    if gap > 1e-7 * size:
        raise RuntimeError(f"an edge of the deformed shape misses its face by {gap:.3g} at {_at(at)}")
    return body
