"""Free-form design: a box or a patch of control points whose displacements move everything inside.

:meth:`structcad.api.Shape.control_points` makes the points, :meth:`structcad.api.Shape.free_form` the moved shape. The matrix
:meth:`ControlPoints.matrix` drives the nodes of a mesh by the same points, so that an analysis can use them as unknowns.
"""
import numpy as np
from . import _core
from ._extras import needed_by
from .deformed import _at, _spline_basis

__all__ = ["ControlPoints", "ControlField"]

_SIDES = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")


def _numbers(model, items):
    """Values and derivatives (n, n_params) of numbers and expressions."""
    e = [x if isinstance(x, _core.Expr) else _core.Expr(float(x)) for x in items]
    v, d = _core.expr_rates(model._m, e)
    bad = [k for k, x in enumerate(v) if not np.isfinite(x)]
    if bad:
        raise ValueError(f"number {bad[0]} of the control points is not finite")
    return np.array(v, float), d


def _triple(x, what):
    x = tuple(x) if np.iterable(x) else ()
    if len(x) != 3:
        raise ValueError(f"{what} needs three values")
    return x


class _Axis:
    """Splines of degree p along one axis of the box, from 0 to 1.

    A side that is held gets simple knots. The functions that reach beyond it are left out, so the others vanish there with p - 1 derivatives."""

    def __init__(self, n, p, held):
        self.p, self.held, self.m = p, held, n - p + p * sum(held)
        c = np.linspace(0, 1, self.m + 1)
        out = np.arange(1, p + 1) / self.m
        self.K = np.r_[-out[::-1] if held[0] else np.zeros(p), c, 1 + out if held[1] else np.ones(p)]
        self.all, self.first, self.n = self.m + p, p * held[0], n
        g = [self.K[i + 1:i + p + 1].mean() if p else 0.5 for i in range(self.all)]
        self.place = np.array(g)[self.first:self.first + n]
        self.breaks = c[0 if held[0] else 1:len(c) if held[1] else -1]

    def __call__(self, x):
        """Numbers of the functions, their values and derivatives, (n_points, p + 1); functions that are left out have the number -1."""
        s, B, D = _spline_basis(self.K, self.p, x, self.all)
        i = s[:, None] + np.arange(self.p + 1) - self.first
        off = (i < 0) | (i >= self.n) | ((x < 0) & self.held[0] | (x > 1) & self.held[1])[:, None]
        return np.where(off, -1, i), np.where(off, 0.0, B), np.where(off, 0.0, D)


class ControlPoints:
    r"""Control points in a box around a shape or a part of it.

    They are made by :meth:`structcad.api.Shape.control_points`.

    Parameters
    ----------
    shape : Shape
        Shape that will be moved.
    counts : tuple of int
        Number of control points along the three axes of the box. With 1 the displacement does not vary along that axis: ``(5, 4, 1)`` is a patch.
    degree : int or tuple of int, optional
        Degree of the splines along the axes, 1 to 5. By default the number of points less one, at most 5, and 5 along axes with a fixed side.
    origin : tuple of float or Expr, optional
        Corner of the box. By default the box just surrounds the shape, and follows it when its parameters change.
    size : tuple of float or Expr, optional
        Lengths of its sides; ``origin`` and ``size`` are given together.
    xdir, normal : tuple of float or Expr, optional
        Directions of the first and the third axis; those of the coordinates by default.
    fixed : iterable of str, optional
        Sides of the box where the displacement fades out: ``"xmin"``, ``"xmax"``, ``"ymin"`` and so on, along the axes of the box. What lies beyond them does
        not move.

    Attributes
    ----------
    shape : Shape
        The shape.
    counts, degree, spans : tuple of int
        Points, degree and number of intervals along the axes.
    points : numpy.ndarray
        Places of the control points, shape (n, 3). The last axis of the box runs fastest.
    axes : numpy.ndarray
        Unit vectors of the axes in the columns, shape (3, 3).
    origin, size : numpy.ndarray
        Corner and lengths of the box.
    fixed : tuple of str
        Sides where the displacement fades out.

    Raises
    ------
    ValueError
        If the counts, degrees, sides or lengths are not valid, or if the shape has no extent along an axis with more than one point.

    See Also
    --------
    structcad.api.Shape.free_form : Shape moved by the points.
    structcad.deformed.SmoothField : The same functions, fitted to an analysis.

    Notes
    -----
    A point :math:`x` with the coordinates :math:`\xi_a = q_a \cdot (x - o) / w_a` in the box moves by

    .. math::

        u(x) = \sum_{ijk} B_i(\xi_1) \, B_j(\xi_2) \, B_k(\xi_3) \; c_{ijk} ,

    with B-splines :math:`B` on uniform knots [2]_ and the displacements :math:`c` of the control points. This is the free-form deformation of [1]_ with
    splines instead of Bernstein polynomials. The functions add up to 1 if no side is fixed: equal displacements move the part
    rigidly. The places in ``points`` are the Greville points, so :math:`c = A x + b` at these places gives the displacement :math:`A x + b`
    everywhere, along axes with at least two points.

    *Fixed sides.* The knots end simply there, and only functions that vanish at the side are used. The displacement and its first :math:`p - 1`
    derivatives are zero, so the surfaces keep this continuity between the moved and the unmoved part.

    *Continuity.* Within the box there are :math:`p - 1` continuous derivatives. With one interval, ``spans`` equal to 1, the function is a polynomial.
    Low degrees make kinks that the surfaces of the shape must follow, which needs many more knots on curved faces.

    References
    ----------
    .. [1] T. W. Sederberg and S. R. Parry, "Free-form deformation of solid geometric models", *Computer Graphics* 20(4) (SIGGRAPH '86),
       151-160, 1986. doi:10.1145/15886.15903
    .. [2] C. de Boor, *A Practical Guide to Splines*, revised ed., Springer, 2001.

    Examples
    --------
    >>> import structcad as sc
    >>> c = sc.Model().box(4, 1, 1).control_points((3, 2, 2))
    >>> print(c.degree, c.points[[0, 4, 11]].tolist())
    (2, 1, 1) [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [4.0, 1.0, 1.0]]
    """

    def __init__(self, shape, counts, degree=None, origin=None, size=None, xdir=None, normal=None, fixed=()):
        from .api import _frame
        n = tuple(int(k) for k in _triple(counts, "counts"))
        if min(n) < 1 or n != tuple(counts):
            raise ValueError(f"counts must be three whole numbers from 1 on, not {tuple(counts)}")
        fixed = (fixed,) if isinstance(fixed, str) else tuple(fixed)
        bad = [k for k in fixed if k not in _SIDES]
        if bad:
            raise ValueError(f"unknown side {bad[0]!r}: the sides are {', '.join(_SIDES)}")
        held = [tuple(k + e in fixed for e in ("min", "max")) for k in "xyz"]
        if degree is None:
            degree = [0 if k == 1 and not any(h) else 5 if any(h) else min(5, k - 1) for k, h in zip(n, held)]
        elif np.ndim(degree) == 0:
            degree = [0 if k == 1 and not any(h) else degree for k, h in zip(n, held)]
        p = tuple(int(k) for k in _triple(degree, "degree"))
        for a, k, d, h in zip("xyz", n, p, held):
            if d > 5 or d < (0 if k == 1 and not any(h) else 1):
                raise ValueError(f"the degree along the axis {a} must be 1 to 5, not {d}")
            if k - d + d * sum(h) < 1:
                raise ValueError(f"degree {d} along the axis {a} needs at least {d + 1} control points, not {k}")
        if (origin is None) != (size is None):
            raise ValueError("give both origin and size of the box, or none of them")
        self.shape, self.counts, self.degree, self.fixed = shape, n, p, fixed
        if xdir is None and normal is None:
            frame = np.eye(3).tolist()
        elif normal is None:
            y, z, x = _frame(xdir)
            frame = x, y, z
        else:
            frame = _frame(normal, xdir)
        self._spec = (n, p, None if origin is None else _triple(origin, "origin"), None if size is None else _triple(size, "size"),
                      None if xdir is None else _triple(xdir, "xdir"), None if normal is None else _triple(normal, "normal"), fixed)
        self._frame = [c for q in frame for c in q]
        self._ax = [_Axis(*q) for q in zip(n, p, held)]
        self.spans = tuple(a.m for a in self._ax)
        self.axes, self.origin, self.size = (q[0] for q in self._place(False))
        G = np.stack(np.meshgrid(*[a.place for a in self._ax], indexing="ij"), -1).reshape(-1, 3)
        self.points = self.origin + (G * self.size) @ self.axes.T

    def __repr__(self):
        return f"<ControlPoints {' x '.join(map(str, self.counts))}, degree {self.degree}{', fixed ' + ' '.join(self.fixed) if self.fixed else ''}>"

    def __len__(self):
        return len(self.points)

    def _place(self, rates=True):
        """Axes (columns), origin and size of the box, each with its derivatives."""
        m, np_ = self.shape.model, len(self.shape.model.names)
        Q, dQ = _numbers(m, self._frame)
        Q, dQ = Q.reshape(3, 3).T, dQ.reshape(3, 3, np_).transpose(1, 0, 2)
        if self._spec[2] is not None:
            (o, do), (w, dw) = (_numbers(m, x) for x in self._spec[2:4])
            if w.min() <= 0:
                raise ValueError(f"the size of the box must be positive, not {tuple(w.tolist())}")
            return (Q, dQ), (o, do), (w, dw)
        E, dE = self._extent(Q, dQ, rates)
        w, dw = E[1] - E[0], dE[1] - dE[0]
        for a, k in enumerate(self.counts):
            if w[a] <= 1e-9 * w.max():
                if k > 1 or any(self._ax[a].held):
                    raise ValueError(f"the shape has no extent along the axis {'xyz'[a]} of the box: use one control point there, or give origin and size")
                w[a], dw[a] = 1.0, 0.0                         # nothing varies along this axis
        return (Q, dQ), (Q @ E[0], np.einsum("iap,a->ip", dQ, E[0]) + Q @ dE[0]), (w, dw)

    def _extent(self, Q, dQ, rates):
        """Smallest and largest coordinate of the shape along the axes: distances from planes outside; the point that is found carries the derivative."""
        from .api import Model
        from .near import near
        s, np_ = self.shape, dQ.shape[2]
        if not s._ent()[2]:
            raise ValueError("the shape is empty")
        lo, hi = s.bbox
        mid, L = (lo + hi) / 2, max(np.linalg.norm(hi - lo), 1e-300)
        E, dE = np.zeros((2, 3)), np.zeros((2, 3, np_))
        for a in range(3):
            t = Q[:, (a + 1) % 3]
            for k, sign in enumerate((-1, 1)):
                n = sign * Q[:, a]
                wall = Model().rect(4 * L, 4 * L, origin=mid + L * n - 2 * L * (t + np.cross(n, t)), normal=n, xdir=t)
                x = np.array(near(s).distance(near(wall), 1e300, False)[0][0][1][2:5])
                E[k, a] = Q[:, a] @ x
                if rates and np_:
                    dE[k, a] = Q[:, a] @ near(s).feet(x[None], True)[4][0] + x @ dQ[:, a]
        return E, dE

    def _basis(self, X):
        z = (X - self.origin) @ self.axes / self.size
        return [a(z[:, k]) for k, a in enumerate(self._ax)]

    def _inside(self, X, tol=1e-9):
        """Refuses points beyond a side of the box where the displacement does not fade out."""
        z = (X - self.origin) @ self.axes / self.size
        for a, x in enumerate(self._ax):
            for k, d in enumerate((-z[:, a], z[:, a] - 1)):
                if x.p and not x.held[k] and len(d) and d.max() > tol:
                    i = int(d.argmax())
                    side = _SIDES[2 * a + k]
                    raise ValueError(f"the point {_at(X[i])} lies {d[i] * self.size[a]:.4g} outside the box of the control points, at its side {side}: make the box larger, "
                                     f"or let the displacement fade out there with fixed=({side!r},)")

    @staticmethod
    def _entries(n, T, deriv=None):
        """Products of the functions along the axes: numbers of the control points and values, one array for each combination."""
        F = [t[2] if k == deriv else t[1] for k, t in enumerate(T)]
        for i in range(F[0].shape[1]):
            for j in range(F[1].shape[1]):
                for k in range(F[2].shape[1]):
                    a, b, c = T[0][0][:, i], T[1][0][:, j], T[2][0][:, k]
                    yield np.where((a < 0) | (b < 0) | (c < 0), 0, (a * n[1] + b) * n[2] + c), F[0][:, i] * F[1][:, j] * F[2][:, k]

    def matrix(self, where, components=3):
        r"""Sparse matrix from the displacements of the control points to those of nodes or points.

        Parameters
        ----------
        where : FEMesh or array_like
            Mesh of the shape, or points of shape (n, 3).
        components : int, optional
            3, the default, for vectors ``q.ravel()`` with x, y and z of each control point in turn. 1 for one number per control point.

        Returns
        -------
        scipy.sparse.csr_matrix
            Matrix :math:`T` of shape (components n_nodes, components n_control_points): ``nodes.ravel() + T @ q.ravel()`` are the moved nodes.

        Raises
        ------
        ValueError
            If a point lies outside the box, beyond a side that is not fixed.

        See Also
        --------
        structcad.api.Shape.free_form : The shape for the same ``q``.
        field : Displacements without a matrix.

        Notes
        -----
        The entries are the products of the splines at the nodes. With :math:`x = X + T q`, a linear analysis :math:`K U = f` restricted to
        the displacements of the control points is

        .. math::

            (T^T K T) \, q = T^T f .

        This is the method of Ritz: the energy is never larger than that of the full model, and it grows with more control points. If a clamped face of the part
        is a side of the box, the condition is met exactly by leaving out the first layer of control points, since only this layer moves that side. The nodes
        :math:`X + T q` lie on the shape ``shape.free_form(control, q)``, up to the tolerance of its splines.

        It needs scipy.

        Examples
        --------
        >>> import numpy as np
        >>> import structcad as sc
        >>> s = sc.Model().box(4, 1, 1)
        >>> c, mesh = s.control_points((4, 2, 2)), s.mesh(0.5)
        >>> T = c.matrix(mesh)
        >>> U = (T @ (0.1 * c.points).ravel()).reshape(-1, 3)
        >>> print(T.shape == (3 * len(mesh.nodes), 48), bool(abs(U - 0.1 * mesh.nodes).max() < 1e-12))
        True True
        """
        with needed_by("the matrix of the control points"):
            from scipy.sparse import csr_matrix, identity, kron
        X = np.asarray(getattr(where, "nodes", where), float)
        if X.ndim != 2 or X.shape[1] != 3:
            raise ValueError(f"points must have shape (n, 3), not {X.shape}")
        self._inside(X)
        P = list(self._entries(self.counts, self._basis(X)))
        N = csr_matrix((np.concatenate([v for _, v in P]), (np.tile(np.arange(len(X)), len(P)), np.concatenate([i for i, _ in P]))), (len(X), len(self)))
        N.eliminate_zeros()
        return N if components == 1 else kron(N, identity(components), format="csr")

    def field(self, moves):
        """Displacement as a function of points in space.

        Parameters
        ----------
        moves : array_like, list or dict
            Displacements of the control points, as in :meth:`structcad.api.Shape.free_form`.

        Returns
        -------
        ControlField
            Function with gradient and derivatives.

        See Also
        --------
        matrix
        """
        return ControlField(self, self._moves(moves))

    def _moves(self, moves):
        """Displacements as a list with three numbers or expressions for each control point."""
        n = self.counts
        if moves is None:
            return [(0.0, 0.0, 0.0)] * len(self)
        if isinstance(moves, dict):
            r = [(0.0, 0.0, 0.0)] * len(self)
            for k, d in moves.items():
                if not isinstance(k, tuple) or len(k) != 3 or any(not 0 <= i < q for i, q in zip(k, n)):
                    raise ValueError(f"there is no control point {k!r}: the indices (i, j, k) go from 0 to {tuple(q - 1 for q in n)}")
                r[(k[0] * n[1] + k[1]) * n[2] + k[2]] = _triple(d, f"the displacement of the control point {k}")
            return r
        if isinstance(moves, np.ndarray):
            if moves.size != 3 * len(self):
                raise ValueError(f"the displacements must have shape {(len(self), 3)}, not {moves.shape}")
            moves = moves.reshape(-1, 3).tolist()
        moves = [_triple(d, "the displacement of a control point") for d in moves]
        if len(moves) != len(self):
            raise ValueError(f"{len(moves)} displacements for {len(self)} control points")
        return moves

    def variables(self, name="q", rule=None, directions="xyz"):
        """Declare displacements of control points as design parameters.

        Parameters
        ----------
        name : str, optional
            Beginning of the names: ``"q"``, the default, gives ``q0_0_1z`` for the z displacement of the control point (0, 0, 1).
        rule : callable, optional
            Function of the place ``(x, y, z)`` of a control point that returns True if it can move. By default all can.
        directions : str, optional
            Letters of the directions in which they move, ``"xyz"`` by default.

        Returns
        -------
        list of tuple
            Displacements for :meth:`structcad.api.Shape.free_form`: parameters with the value 0, and 0 for all that cannot move.

        Raises
        ------
        ValueError
            If a name is already used, a direction is unknown, or no control point can move.

        See Also
        --------
        structcad.api.Model.param

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(L=4.0)
        >>> s = m.box(m["L"], 1, 1)
        >>> c = s.control_points((3, 1, 1))
        >>> f = s.free_form(c, c.variables("q", directions="z"))
        >>> print(m.names, round(f.rebuild(q0_0_0z=1, q1_0_0z=1, q2_0_0z=1).volume, 9))
        ['L', 'q0_0_0z', 'q1_0_0z', 'q2_0_0z'] 4.0
        """
        if not directions or set(directions) - set("xyz"):
            raise ValueError(f"directions must be letters of 'xyz', not {directions!r}")
        on = [rule is None or bool(rule(tuple(x))) for x in self.points.tolist()]
        if not any(on):
            raise ValueError("the rule selects no control point")
        names = [f"{name}{i}_{j}_{k}" for i, j, k in np.ndindex(*self.counts)]
        used = [n + d for n, k in zip(names, on) if k for d in directions if n + d in self.shape.model.names]
        if used:
            raise ValueError(f"the parameter {used[0]!r} already exists: choose another name")
        return [tuple(self.shape.model.param(n + d, 0.0) if k and d in directions else 0.0 for d in "xyz") for n, k in zip(names, on)]


class ControlField:
    """Displacement of space by control points.

    It is made by :meth:`ControlPoints.field` and can be called with points: ``field(X)``.

    Parameters
    ----------
    control : ControlPoints
        The control points.
    moves : list of tuple
        Three numbers or expressions for each.

    Attributes
    ----------
    control : ControlPoints
        The control points.
    values : numpy.ndarray
        Their displacements, shape (n, 3).

    Raises
    ------
    ValueError
        If splines of degree 1 have knots that move with the parameters.

    See Also
    --------
    structcad.api.Shape.free_form
    """
    linear = False                                             # read by the fit of plane faces in deformed.py

    def __init__(self, control, moves):
        self.control = control
        v, self._dc = _numbers(control.shape.model, [x for d in moves for x in d])
        self.values = v.reshape(-1, 3)
        (_, self._dQ), (_, self._do), (_, self._dw) = control._place()
        self.params = list(control.shape.model.names)
        self.Q = control.axes
        # the knots of a box that moves wander through the faces: the rate has one continuous derivative less than the displacement
        self._moving = bool(self.values.any() and (self._dQ.any() or self._do.any() or self._dw.any()))
        for a, x in enumerate(control._ax):
            if self._moving and x.p == 1 and len(x.breaks):
                raise ValueError(f"degree 1 along the axis {'xyz'[a]} makes kinks that move with the parameters, which no spline with fixed knots can follow: "
                                 "use degree 2 or more, or a box given by numbers")

    def __repr__(self):
        return f"<ControlField of {len(self.values)} control points, largest displacement {np.linalg.norm(self.values, axis=1).max():.6g}>"

    @property
    def constant(self):
        """Whether the field is independent of the parameters.

        Returns
        -------
        bool
            True if neither the displacements nor the box depend on them.
        """
        return not self._dc.any() and not self._moving

    def breaks(self, a):
        """Knots along an axis of the box.

        Parameters
        ----------
        a : int
            Axis, 0 to 2.

        Returns
        -------
        list of tuple
            Pairs of the coordinate along the axis, measured from the origin of space, and the number of continuous derivatives there, of the displacement
            and of its rate.
        """
        c = self.control
        return [(float(self.Q[:, a] @ c.origin + c.size[a] * x), c._ax[a].p - 1 - self._moving) for x in c._ax[a].breaks] if c._ax[a].p else []

    def _sum(self, T, C, deriv=None):
        r = np.zeros((len(T[0][0]), C.shape[1]))
        for i, f in self.control._entries(self.control.counts, T, deriv):
            r += C[i] * f[:, None]
        return r

    def __call__(self, X):
        return self._sum(self.control._basis(np.asarray(X, float)), self.values)

    def _local(self, T):
        """Derivatives with respect to the coordinates in the box, (n, 3, 3)."""
        return np.stack([self._sum(T, self.values, k) for k in range(3)], 2)

    def gradient(self, X):
        """Gradient at points in space.

        Parameters
        ----------
        X : array_like
            Points, shape (n, 3).

        Returns
        -------
        numpy.ndarray
            Shape (n, 3, 3), with the derivatives with respect to the coordinates on the last axis.
        """
        return self._local(self.control._basis(np.asarray(X, float))) / self.control.size @ self.Q.T

    def rate(self, X):
        r"""Derivatives with respect to the parameters at fixed points in space.

        Parameters
        ----------
        X : array_like
            Points, shape (n, 3).

        Returns
        -------
        numpy.ndarray
            Shape (n, 3, n_params), for displacements and for a box that depend on the parameters.

        Notes
        -----
        .. math::

            \frac{\partial u}{\partial p} = \sum_i B_i \frac{dc_i}{dp} + \nabla_\xi u \cdot \frac{\partial \xi}{\partial p} , \qquad
            \frac{\partial \xi_a}{\partial p} = \frac{1}{w_a} \left( \frac{dq_a}{dp} \cdot (x - o) - q_a \cdot \frac{do}{dp} - \xi_a \frac{dw_a}{dp} \right) .
        """
        X, c = np.asarray(X, float), self.control
        T = c._basis(X)
        r = self._sum(T, self._dc.reshape(len(self.values), -1)).reshape(len(X), 3, -1)
        if self.constant or not self.values.any():
            return r
        z = (X - c.origin) @ self.Q / c.size
        dz = (np.einsum("iap,ni->nap", self._dQ, X - c.origin) - np.einsum("ia,ip->ap", self.Q, self._do) - z[:, :, None] * self._dw) / c.size[:, None]
        return r + np.einsum("nia,nap->nip", self._local(T), dz)
