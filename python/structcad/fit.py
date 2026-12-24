"""Design parameters from a wanted shape: least squares of distances with exact derivatives.

Use :meth:`structcad.api.Shape.fit`; it returns a :class:`Fit`.
"""
import functools
import warnings
import numpy as np
from . import _core
from .deformed import NodalField, _at, _density, _gauss
from .mesh import FEMesh
from .near import near

__all__ = ["Fit", "fit_shape"]

_MOTION = ["rotation x", "rotation y", "rotation z", "shift x", "shift y", "shift z"]
_WEAK = 1e-5                                               # singular values below this fraction of the largest one count as zero


def _turn(w):
    """Rotation matrix of a rotation vector."""
    a = np.linalg.norm(w)
    K = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
    return np.eye(3) + np.sinc(a / np.pi) * K + 0.5 * np.sinc(a / 2 / np.pi)**2 * K @ K


def _cross_matrix(v):
    r = np.zeros((len(v), 3, 3))
    r[:, 0, 1], r[:, 0, 2], r[:, 1, 2] = -v[:, 2], v[:, 1], -v[:, 0]
    return r - r.transpose(0, 2, 1)


def _node_areas(mesh, X):
    """Area (length of a wire) that every node stands for. The integrals of the squared shape functions share out each element, so none is negative."""
    w = np.zeros(len(X))
    for c, N, _, J, g in _gauss(X, mesh.surface_cells or mesh.line_cells):
        D = _density(J) * g
        s = np.einsum("eq,qa,qa->ea", D, N, N)
        np.add.at(w, c, s * (D.sum(1) / s.sum(1))[:, None])
    return w


def _skin(shape):
    """The faces of a shape without its solids, so that a mesh has no inner nodes."""
    from .api import Shape
    b = shape._b
    return Shape(shape.model, _core.Body.of(shape._ent()[0], b.free_edges, b.free_verts)) if b.n_solids else shape


def _sample(shape, size):
    """Mesh of the boundary with its nodes and their areas."""
    M = _skin(shape).mesh(size, angle=0.8, min_size=size / 8)
    return M, M.nodes, _node_areas(M, M.nodes)


def _topology(shape):
    kinds = [f.type for f in shape.faces]
    return {"solids": shape._b.n_solids, "faces": len(kinds), "edges": len(shape.edges), "vertices": len(shape.vertices),
            **{k: kinds.count(k) for k in sorted(set(kinds))}}


def _normal_part(e, kind, t):
    """Components of vectors (n, 3, ...) at feet on faces, edges and vertices that change the distance."""
    s = np.einsum("ni...,ni->n...", e, t)
    s = np.einsum("n...,ni->ni...", s, t)
    k = kind.reshape((-1,) + (1,) * (e.ndim - 1))
    return np.where(k == 2, s, np.where(k == 1, e - s, e))


class _Built:
    """The shape for the last few parameter values."""

    def __init__(self, shape):
        self.shape, self.last = shape, []

    def __call__(self, p):
        k = tuple(p.values())
        for q, s in self.last:
            if q == k:
                return s
        s = self.shape if k == tuple(self.shape.model.values.values()) else self.shape.rebuild(**p)
        if not s._ent()[2]:
            raise ValueError("the shape is empty")
        self.last = self.last[-3:] + [(k, s)]
        return s


class _Partners:
    """Nodes of a mesh of the shape and their wanted places."""
    kind, builds = "nodes", False

    def __init__(self, shape, mesh, Y, w):
        self.mesh, self.Y, self.w, self.base = mesh, Y, w / w.sum(), None
        self.rows = 3 * np.count_nonzero(w)
        if mesh.shape is not shape:                          # a mesh of the shape before free_form()
            self.base, self.spec, self.moves = shape._recipe[1]

    def nodes(self, p, rate=True):
        q = {k: p[k] for k in self.mesh.names}               # parameters declared after the mesh was made come last and do not move it
        X, V = self.mesh.morph(**q), None
        if rate:
            V = np.zeros(X.shape + (len(p),))
            V[:, :, :len(q)] = self.mesh.jacobian(**q)
        if self.base is None:
            return X, V
        from .freeform import ControlPoints
        m = self.base.model.at(**p)
        c = ControlPoints(m._replay(self.base), *m._tr(self.spec))
        u = c.field(m._tr(self.moves))
        return X + u(X), V + np.einsum("nij,njp->nip", u.gradient(X), V) + u.rate(X) if rate else None

    def __call__(self, p, R, t, c, motion):
        X, V = self.nodes(p)
        v = self.Y - c - t
        e = v @ R + c - X
        J = -V
        if motion:
            J = np.concatenate([J, np.einsum("ji,njk->nik", R, _cross_matrix(v)), np.broadcast_to(-R.T, (len(X), 3, 3))], 2)
        return [(e, J, self.w, e @ R.T)]


class _Cloud:
    """Points and their distances from the shape."""
    kind, builds = "points", True

    def __init__(self, built, Y, w):
        self.built, self.Y, self.w, self.rows = built, Y, w / w.sum(), 0

    def __call__(self, p, R, t, c, motion):
        s = self.built(p)
        v = self.Y - c - t
        y = v @ R + c
        _, x, q, d, V = near(s).feet(y, True)
        k, e, J = q[:, 0], y - x, -V
        if motion:
            J = np.concatenate([J, np.einsum("ji,njk->nik", R, _cross_matrix(v)), np.broadcast_to(-R.T, (len(y), 3, 3))], 2)
        self.rows = int((np.array([3, 2, 1])[k] * (self.w > 0)).sum())
        return [(e, _normal_part(J, k, d), self.w, e @ R.T)]


class _Surfaces(_Cloud):
    """Two shapes: points of the target and their distances from the shape, points of the shape and their distances from the target."""
    kind = "shape"

    def __init__(self, built, target, size, p):
        self.target, self.size = target, size
        _, Y, w = _sample(target, size)
        super().__init__(built, Y, w)
        self.renew(p)

    def renew(self, p):
        """Chooses new points on the shape, for the values p. They stay the same during an iteration: one set for each topology, as points of faces that are gone
        mean nothing. A step that is not taken must not change them."""
        self.at, self.sets = dict(p), {}
        self.pick(p)

    def pick(self, p):
        s = self.built(p)
        k = str(_topology(s))
        if k not in self.sets:
            M, _, w = _sample(s, self.size)
            self.sets[k] = M, w / w.sum()
        self.own, self.wo = self.sets[k]

    def __call__(self, p, R, t, c, motion):
        r = super().__call__(p, R, t, c, motion)
        self.pick(p)
        X, V = self.own.morph(**p), self.own.jacobian(**p)
        x = (X - c) @ R.T
        _, f, q, d, _ = near(self.target).feet(x + c + t, False)
        k, e, J = q[:, 0], x + c + t - f, np.einsum("ij,njp->nip", R, V)
        if motion:
            J = np.concatenate([J, -_cross_matrix(x), np.broadcast_to(np.eye(3), (len(x), 3, 3))], 2)
        self.rows += int((np.array([3, 2, 1])[k] * (self.wo > 0)).sum())
        return [(a, b, w / 2, g) for a, b, w, g in r + [(e, _normal_part(J, k, d), self.wo, -e)]]


class _Problem:
    """Weighted residuals r and derivatives J for the unknowns z = (chosen parameters, motion)."""

    def __init__(self, data, base, names, all_names, centre, motion, prior):
        self.data, self.base, self.names, self.motion, self.c, self.prior = data, base, names, motion, centre, prior
        self.col = [all_names.index(k) for k in names] + [len(all_names) + k for k in range(6 if motion else 0)]
        self.labels = names + (_MOTION if motion else [])

    def step(self, s, dz):
        """New state (values, R, t) after the step dz."""
        x, R, t = s
        n = len(x)
        return (x + dz[:n], _turn(dz[n:n + 3]) @ R, t + dz[n + 3:]) if self.motion else (x + dz, R, t)

    def params(self, x):
        return {**self.base, **dict(zip(self.names, x.tolist()))}

    def __call__(self, s):
        x, R, t = s
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            parts = self.data(self.params(x), R, t, self.c, self.motion)
        rows = [(np.sqrt(w)[:, None] * e, np.sqrt(w)[:, None, None] * J[:, :, self.col]) for e, J, w, _ in parts]
        r, J = np.concatenate([a.ravel() for a, _ in rows]), np.concatenate([b.reshape(-1, len(self.col)) for _, b in rows])
        if not (np.isfinite(r).all() and np.isfinite(J).all()):
            raise ValueError("the distances or their derivatives are not finite")
        q, x0 = self.prior
        P = np.zeros((len(q), len(self.col)))
        np.fill_diagonal(P, q)
        return dict(state=s, r=np.r_[r, q * (x - x0)], J=np.vstack([J, P]), cost=float(r @ r + (q * (x - x0))**2 @ np.ones(len(q))), parts=parts,
                    mean=float(r @ r))


def _solve(R, g2, lam, D, free, z, lo, hi):
    """Step of Levenberg and Marquardt within the bounds; R is the triangular factor of J and g2 = Q^T r. Unknowns that hit a bound stop there."""
    n = len(z)
    dz, on = np.zeros(n), free.copy()
    while on.any():
        b = -(g2 + R @ np.where(on, 0, dz))
        A = np.vstack([R[:, on], np.diag(np.sqrt(lam) * D[on])])
        dz[on] = np.linalg.lstsq(A, np.r_[b, np.zeros(on.sum())], rcond=None)[0]
        out = on & ((z + dz < lo) | (z + dz > hi))
        if not out.any():
            break
        dz[out] = np.clip(z + dz, lo, hi)[out] - z[out]
        on &= ~out
    return dz


def _minimise(f, state, lo, hi, size, tol, max_iterations, on_step):
    """Levenberg-Marquardt. Returns the last evaluation, the history of the cost, whether it converged, and what stopped it."""
    now, lam, grow, history, reason = f(state), 1e-3, 2.0, [], None
    history.append(now["cost"])
    big = np.zeros(now["J"].shape[1])
    for _ in range(max_iterations):
        J, r = now["J"], now["r"]
        Q, R = np.linalg.qr(J)
        g2 = Q.T @ r
        D = np.linalg.norm(J, axis=0)
        big = np.maximum(big, D)
        g = R.T @ g2
        z = np.r_[now["state"][0], np.zeros(len(D) - len(now["state"][0]))]
        free = (D > 1e-14 * max(D.max(initial=0), 1e-300)) & ~((z <= lo) & (g > 0)) & ~((z >= hi) & (g < 0))
        slope = np.abs(g[free]) / D[free] if free.any() else np.zeros(1)
        if now["cost"] <= (1e-13 * size)**2 or slope.max() <= 1e-12 * np.sqrt(now["cost"]):
            return now, history, True, "the slope vanishes"
        done = False
        while True:
            dz = _solve(R, g2, lam, big, free, z, lo, hi)
            move = float(np.abs(D * dz).max())               # how far the surface goes, root mean square
            try:
                new = f(f.step(now["state"], dz))
                reason = None
            except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as e:
                new, reason = None, str(e)
            gain = (now["cost"] - new["cost"]) / max(now["cost"] - float(((g2 + R @ dz)**2).sum() + max(now["cost"] - g2 @ g2, 0)), 1e-300) if new else -1.0
            if new and (new["cost"] < now["cost"] or move <= tol * size and new["cost"] <= now["cost"] * (1 + 1e-9)):
                lam, grow = min(max(lam * max(0.1, 1 - (2 * min(max(gain, 0.0), 1.0) - 1)**3), 1e-12), 1e8), 2.0
                now, done = new, move <= tol * size and lam < 1
                on_step(now)
                history.append(now["cost"])
                break
            if move <= tol * size:
                # shorter steps do not help: a minimum only if the slope is flat there
                flat = slope.max() <= 1e-5 * np.sqrt(now["cost"]) or now["cost"] <= (1e-8 * size)**2
                return now, history, bool(flat), "no step reduces the distances" if flat else reason or "the distances have a kink here"
            lam, grow = lam * grow, grow * 2
        if done:
            return now, history, True, "the steps vanish"
    return now, history, False, f"{max_iterations} iterations were not enough"


class Fit:
    r"""Result of :meth:`structcad.api.Shape.fit`.

    Parameters
    ----------
    problem : object
        Residuals and derivatives.
    result : dict
        The last evaluation.
    shape : Shape
        Shape for the fitted parameters.
    size : float
        Size of the target.
    info : dict
        What the iteration reports.

    Attributes
    ----------
    parameters : dict
        ``{name: value}`` of all parameters of the model.
    fitted : list of str
        Names of the parameters that could change.
    shape : Shape
        The shape rebuilt with these values, before the rigid motion.
    rotation, translation : numpy.ndarray
        Rigid motion ``R @ x + t`` that takes the shape to the target; the identity and zero if none was asked for.
    rms, largest : float
        Root mean square, with the weights, and largest of the remaining distances.
    largest_at : numpy.ndarray
        Point of the target with the largest distance.
    residual : numpy.ndarray
        Vectors from the shape to the points of the target, shape (n, 3). For a target on a mesh of the shape they belong to its nodes.
    points : numpy.ndarray
        The points of the target, shape (n, 3).
    converged : bool
        True if a minimum was reached.
    message : str
        Why the iteration ended.
    iterations : int
        Number of steps.
    history : list of float
        Root mean square distance after every step, with the regularisation.
    at_bounds : list of str
        Parameters that are stopped by their bound.
    topology_changes : list of tuple
        ``(step, before, after)`` with the numbers of solids, faces, edges and vertices and the kinds of faces, where they changed.

    sampling : float
        For a shape as target: distance by which the surface still moved when the points on it were chosen again; else 0.

    See Also
    --------
    structcad.api.Shape.fit : Theory.
    """

    def __init__(self, problem, result, shape, size, info):
        self._f, self._now, self.shape, self._size = problem, result, shape, size
        self._lo, self._hi = info.pop("bounds")
        self.parameters, self.fitted = problem.params(result["state"][0]), problem.names
        x, R, t = result["state"]
        self.rotation, self.translation = R, problem.c + t - R @ problem.c
        e, _, w, g = result["parts"][0]
        d = np.linalg.norm(e, axis=1)
        self.points, self.residual = problem.data.Y, g
        self.rms = float(np.sqrt(result["mean"]))
        d = d * (w > 0)
        k = int(np.argmax(d))
        self.largest, self.largest_at = float(d[k]), self.points[k]
        for e, _, w, g in result["parts"][1:]:               # distances of points of the shape from the target
            o = np.linalg.norm(e, axis=1) * (w > 0)
            if o.max() > self.largest:
                k = int(np.argmax(o))
                self.largest, self.largest_at = float(o[k]), (problem.data.own.morph(**self.parameters)[k] - problem.c) @ R.T + problem.c + t + g[k]
        z = x
        self.at_bounds = [n for n, v, a, b in zip(self.fitted, z, self._lo, self._hi) if v <= a or v >= b]
        self.__dict__.update(info)

    def __repr__(self):
        v = ", ".join(f"{k}={self.parameters[k]:.6g}" for k in self.fitted[:6]) + (", ..." if len(self.fitted) > 6 else "")
        return f"<Fit {v}; rms distance {self.rms:.3g}, largest {self.largest:.3g}{'' if self.converged else '; not converged'}>"

    @functools.cached_property
    def _svd(self):
        """Columns of J in units of their own length: singular values, vectors, lengths, and which have any."""
        J = self._now["J"]
        n = np.linalg.norm(J, axis=0)
        x = np.r_[np.abs(self._now["state"][0]), np.ones(J.shape[1] - len(self.fitted))]
        on = n * np.where(x > 0, x, 1.0) > 1e-9 * self._size
        if not on.any():
            return np.zeros(0), np.zeros((0, 0)), n, on
        _, s, V = np.linalg.svd(J[:, on] / n[on], full_matrices=False)
        return s, V, n, on

    @property
    def singular_values(self):
        """Singular values of the scaled derivatives.

        Returns
        -------
        numpy.ndarray
            Decreasing. Each parameter is measured by the distance that it moves the surface, so 1 means a parameter that acts by itself, and 0 a combination
            that changes nothing. Parameters without influence are left out.

        See Also
        --------
        undetermined, without_influence
        """
        return self._svd[0]

    @property
    def without_influence(self):
        """Parameters that do not change the distances.

        Returns
        -------
        list of str
            Names, also of the parts of the rigid motion. They keep their start value.
        """
        return [k for k, on in zip(self._f.labels, self._svd[3]) if not on]

    @property
    def undetermined(self):
        """Combinations of parameters that cannot be told apart.

        Returns
        -------
        list of dict
            ``{name: change}`` for each combination that leaves the distances as they are, to first order. The parameter with the largest effect has the
            change 1. The sum of two parameters, for example, gives ``{'a': 1.0, 'b': -1.0}``.

        See Also
        --------
        singular_values
        """
        s, V, n, on = self._svd
        r, names = [], [k for k, q in zip(self._f.labels, on) if q]
        for v in V[s < _WEAK * s.max(initial=0)]:
            z = v / n[on]
            z = z / z[np.argmax(np.abs(v))]
            r.append({names[i]: float(z[i]) for i in np.argsort(-np.abs(v), kind="stable") if abs(v[i]) > 1e-3 * np.abs(v).max()})
        return r

    @functools.cached_property
    def _covariance(self):
        """Covariance of the free unknowns; infinite variances for what is not determined."""
        s, V, n, on = self._svd
        k = len(n)
        C, weak = np.zeros((k, k)), s < _WEAK * s.max(initial=0)
        i = np.flatnonzero(on)
        s2 = self._now["mean"] / max(self._f.data.rows - k, 1)
        A = V[~weak].T / s[~weak]
        C[np.ix_(i, i)] = s2 * (A @ A.T) / np.outer(n[i], n[i])
        C[~on, ~on] = np.inf
        if weak.any():
            q = i[(np.abs(V[weak]) > 1e-3).any(0)]
            C[q, q] = np.inf
        return C

    @property
    def std(self):
        r"""Standard deviations of the fitted parameters.

        Returns
        -------
        dict
            ``{name: value}``, infinite for parameters that are not determined.

        See Also
        --------
        derivative : Change with the points of the target.

        Notes
        -----
        With the weighted residuals :math:`r` of :math:`m` distances and their derivatives :math:`J` for :math:`n` unknowns, the covariance is

        .. math::

            C = \frac{r^T r}{m - n} \, (J^T J)^{-1} .

        This assumes that the remaining distances are random, independent, and have variances in inverse proportion to the weights. If they show a shape that
        the parameters cannot follow, the numbers have no statistical meaning. Bounds are not considered.
        """
        return dict(zip(self._f.labels, np.sqrt(np.diag(self._covariance)).tolist()))

    @property
    def correlation(self):
        """Correlation matrix of the unknowns.

        Returns
        -------
        numpy.ndarray
            Shape (n, n), in the order of ``std``; NaN for parameters that are not determined.
        """
        C = self._covariance
        d = np.sqrt(np.diag(C))
        with np.errstate(invalid="ignore", divide="ignore"):
            r = C / np.outer(d, d)
        r[~np.isfinite(d)] = r[:, ~np.isfinite(d)] = np.nan
        return r

    def derivative(self):
        r"""Derivatives of the fitted parameters with respect to the points of the target.

        Returns
        -------
        numpy.ndarray
            :math:`dp/dy`, shape (n_fitted, n_points, 3), in the order of ``fitted``. For a mesh the points are its nodes. Parameters at their bounds do not change.

        Raises
        ------
        ValueError
            If the target is a shape, if the fit did not converge, or if parameters are not determined.

        See Also
        --------
        std

        Notes
        -----
        At the solution the slope :math:`g = \partial F/\partial z` of the sum :math:`F(z, y)` vanishes for the free unknowns :math:`z`, so by the theorem of implicit
        functions

        .. math::

            \frac{dz}{dy} = - \left( \frac{\partial g}{\partial z} \right)^{-1} \frac{\partial g}{\partial y} , \qquad
            \frac{\partial g}{\partial y} = \left( \frac{\partial}{\partial z} \frac{\partial F}{\partial y} \right)^T .

        Both matrices contain the curvature of the surfaces and not only :math:`J^T J`, which matters if the remaining distances are not small. They are
        central differences of the exact first derivatives, with steps that move the surface by :math:`10^{-5}` of its size. With the
        displacements :math:`U` of an analysis as target, ``derivative()`` and the derivatives of :math:`U` give those of the fitted parameters.

        For points the derivative jumps where the nearest place of a point goes over from a face to an edge.

        Examples
        --------
        The fitted length of a bar follows the mean of its two ends:

        >>> import structcad as sc
        >>> m = sc.Model(L=2.0)
        >>> bar = m.line((0, 0, 0), (m["L"], 0, 0))
        >>> fit = bar.fit([(2.5, 0, 0)])
        >>> print(round(fit.parameters["L"], 9), (fit.derivative().round(6) + 0).tolist())
        2.5 [[[1.0, 0.0, 0.0]]]
        """
        f, now = self._f, self._now
        if f.data.kind == "shape":
            raise ValueError("the target is a shape: derivatives exist for points and meshes as targets")
        if not self.converged:
            raise ValueError(f"the fit did not converge: {self.message}")
        z = now["state"][0]
        J, n = now["J"], len(f.col)
        x = np.r_[z, np.zeros(n - len(z))]
        lo, hi = self._lo, self._hi
        free = np.flatnonzero((x > lo) & (x < hi))
        if not set(self.without_influence).isdisjoint(f.labels[k] for k in free) or self.undetermined:
            raise ValueError(f"some parameters are not determined: without influence {self.without_influence}, combinations {self.undetermined}; choose others or use regularization")
        D = np.linalg.norm(J, axis=0)
        H, B = np.zeros((len(free), len(free))), np.zeros((len(free), len(self.points), 3))
        for a, k in enumerate(free):
            h = 1e-5 * self._size / D[k]
            g = []
            for q in (h, -h):
                d = np.zeros(n)
                d[k] = q
                s = f(f.step(now["state"], d))
                e, _, w, r = s["parts"][0]
                g.append(((s["J"].T @ s["r"])[free], w[:, None] * r))
            H[a], B[a] = (g[0][0] - g[1][0]) / (2 * h), (g[0][1] - g[1][1]) / (2 * h)
        s = 1 / D[free]
        H = 0.5 * (H + H.T) * np.outer(s, s)
        R = np.zeros((len(f.labels),) + self.points.shape)
        R[free] = -np.tensordot(s[:, None] * np.linalg.inv(H) * s, B, 1)
        return R[:len(self.fitted)]


def _prior(regularization, names, start):
    if isinstance(regularization, dict):
        bad = set(regularization) - set(names)
        if bad:
            raise KeyError(f"regularization: {sorted(bad)} are not among the fitted parameters")
        q = np.array([float(regularization.get(k, 0.0)) for k in names])
    else:
        q = float(regularization) / np.where(start != 0, np.abs(start), 1.0)
    if not (np.isfinite(q).all() and (q >= 0).all()):
        raise ValueError("regularization must not be negative")
    return q


def fit_shape(shape, target, parameters=None, start=None, bounds=None, motion=False, weights=None, partners=True, size=None, regularization=0.0,
              tol=1e-10, max_iterations=100):
    """Find the design parameters for which a shape comes closest to a target.

    Parameters
    ----------
    shape : Shape
        Parametric shape.
    target, parameters, start, bounds, motion, weights, partners, size, regularization, tol, max_iterations : optional
        See :meth:`structcad.api.Shape.fit`.

    Returns
    -------
    Fit
        Result.

    Raises
    ------
    KeyError
        If a parameter is unknown.
    TypeError
        If the target is of an unknown kind.
    ValueError
        If an argument is not valid, or if the topology of the result differs from that of the mesh with partners.

    See Also
    --------
    structcad.api.Shape.fit : The method that calls this, with the options, the theory and examples.
    """
    from .api import Shape
    model = shape.model
    values = model.values
    names = list(values) if parameters is None else [parameters] if isinstance(parameters, str) else list(parameters)
    for what, k in (("parameters", names), ("start", {} if start is None or isinstance(start, (list, tuple)) else start), ("bounds", bounds or {})):
        bad = [q for q in k if q not in values]
        if bad:
            raise KeyError(f"{what}: unknown parameters {bad}")
    if not names:
        raise ValueError("the model has no parameters to fit")
    if len(set(names)) != len(names):
        raise ValueError("a parameter is given twice")
    if shape._recipe is None:
        raise ValueError("this shape was not created by a recorded operation (e.g. an item of .solids), so it cannot be rebuilt with other parameters")
    if isinstance(start, (list, tuple)):                     # several starts: the best result counts
        if not start:
            raise ValueError("the list of starts is empty")
        best, faults = None, []
        for s in start:
            try:
                r = fit_shape(shape, target, parameters, s, bounds, motion, weights, partners, size, regularization, tol, max_iterations)
            except (ValueError, RuntimeError) as e:
                faults.append(e)
                continue
            if best is None or (r.rms, not r.converged) < (best.rms, not best.converged):
                best = r
        if best is None:
            raise faults[0]
        return best
    base = {**values, **{k: float(v) for k, v in (start or {}).items()}}
    lo, hi = np.full(len(names), -np.inf), np.full(len(names), np.inf)
    for k, b in (bounds or {}).items():
        if k not in names:
            raise ValueError(f"bounds: {k!r} is not among the fitted parameters")
        a, b = (-np.inf if b[0] is None else float(b[0])), (np.inf if b[1] is None else float(b[1]))
        if not a < b:
            raise ValueError(f"the bounds of {k!r} must be increasing, not {a:g}, {b:g}")
        lo[names.index(k)], hi[names.index(k)] = a, b
    x0 = np.array([base[k] for k in names])
    for k, x, a, b in zip(names, x0, lo, hi):
        if not a <= x <= b:
            raise ValueError(f"the parameter {k!r} starts at {x:g}, outside its bounds {a:g}, {b:g}: give a start value")
    if not tol > 0 or int(max_iterations) < 1:
        raise ValueError("tol must be positive and max_iterations at least 1")
    built, mesh, Y, area = _Built(shape), None, None, None
    try:
        built(base)
    except (ValueError, RuntimeError) as e:
        raise ValueError(f"the shape cannot be built for the start values: {e}") from e
    if isinstance(target, NodalField):
        if target.values.shape[1:] != (3,):
            raise ValueError(f"a field as target must be a displacement with three components, not {target.values.shape[1:] or 'a scalar'}")
        mesh, Y = target.mesh, target.mesh.nodes + target.values
    elif isinstance(target, FEMesh):
        mesh, Y = target, target.nodes
    elif not isinstance(target, Shape):
        try:
            Y = np.array(target, float)
        except (TypeError, ValueError):
            raise TypeError(f"the target must be a mesh, a field, a shape or points, not {type(target).__name__}") from None
        if Y.ndim != 2 or Y.shape[1] != 3 or not len(Y):
            raise ValueError(f"points must have shape (n, 3), not {Y.shape}")
        if not np.isfinite(Y).all():
            raise ValueError(f"point {np.flatnonzero(~np.isfinite(Y).all(1))[0]} of the target is not finite")
    if mesh is not None:
        ref = mesh._reference()
        area = _node_areas(ref, ref.nodes)
        own = ref.shape is shape or shape._recipe[0] == "_free_form" and ref.shape is shape._recipe[1][0]
        if not own:
            on = area > 0                                    # another part: only its surface counts
            Y = np.where(on[:, None], Y, Y[on].mean(0))
        partners = partners and own
        if own and any(abs(values[k] - v) > 0 for k, v in zip(ref.names, ref.p)):
            raise ValueError("the mesh was made for other parameter values")
    if isinstance(target, Shape):
        if weights is not None:
            raise ValueError("weights belong to points or nodes; a shape as target has none")
        lo_, hi_ = target.bbox
        L = float(np.linalg.norm(hi_ - lo_))
        data = _Surfaces(built, target, L / 30 if size is None else size, base)
        if not len(data.w):
            raise ValueError("the target is empty")
    else:
        w = np.ones(len(Y)) if area is None else area / area.sum()
        if weights is not None:
            q = np.asarray(weights, float)
            if q.shape != w.shape or not (np.isfinite(q).all() and (q >= 0).all()) or not (q * w).any():
                raise ValueError(f"weights must be {len(w)} numbers that are not negative, and not all zero")
            w = w * q
        L = float(np.linalg.norm(np.ptp(Y[w > 0], axis=0)))
        L = max(L, float(np.linalg.norm(np.subtract(*shape.bbox)))) if L == 0 or area is None else L
        data = _Partners(shape, mesh._reference(), Y, w) if mesh is not None and partners else _Cloud(built, Y, w)
    shape._warn_degenerate()
    R, t = np.eye(3), np.zeros(3)
    c = (data.w[:, None] * data.Y).sum(0)
    if motion is not False and motion is not True:
        R, t = np.array(motion[0], float), np.array(motion[1], float)
        if R.shape != (3, 3) or t.shape != (3,) or np.abs(R @ R.T - np.eye(3)).max() > 1e-9 or np.linalg.det(R) < 0:
            raise ValueError("motion must be True, False or a start (rotation matrix, translation)")
        t = t - c + R @ c
        motion = True
    elif motion and isinstance(data, _Partners):             # the best motion for the start values is known in closed form
        X = data.nodes(base, False)[0]
        a = (data.w[:, None] * X).sum(0)
        U, _, V = np.linalg.svd((X - a).T @ (data.w[:, None] * (data.Y - c)))
        R = V.T @ np.diag([1, 1, np.sign(np.linalg.det(V.T @ U.T))]) @ U.T
        t = R @ (c - a)
    f = _Problem(data, base, names, list(values), c, motion, (_prior(regularization, names, x0), x0))
    free = 6 if motion else 0
    lo, hi = np.r_[lo, np.full(free, -np.inf)], np.r_[hi, np.full(free, np.inf)]
    changes, steps = [], [0]
    seen = [_topology(built(base))] if data.builds else []

    def on_step(now):
        steps[0] += 1
        if seen:
            q = _topology(built(f.params(now["state"][0])))
            if q != seen[-1]:
                changes.append((steps[0], seen[-1], q))
                seen.append(q)
    try:
        now, history, ok, why = _minimise(f, (x0, R, t), lo, hi, L, tol, max_iterations, on_step)
    except (ValueError, RuntimeError) as e:
        raise ValueError(f"the distances cannot be found at the start values: {e}") from e
    sampling = 0.0
    for _ in range(4 if isinstance(data, _Surfaces) else 0):
        # the points on the shape itself were chosen on an older form: choose them again, as long as the result still moves
        old = now["state"][0]
        sampling = float(np.abs(np.linalg.norm(now["J"][:, :len(old)], axis=0) * (old - np.array([data.at[k] for k in names]))).max(initial=0))
        if sampling <= 1e-7 * L:
            break
        data.renew(f.params(old))
        now, more, ok, why = _minimise(f, now["state"], lo, hi, L, tol, max_iterations, on_step)
        history += more[1:]
        sampling = float(np.abs(np.linalg.norm(now["J"][:, :len(old)], axis=0) * (now["state"][0] - old)).max(initial=0))
    if ok and sampling > 0.1 * getattr(data, "size", np.inf):
        ok, why = False, "the result still depends on the choice of the points: use a smaller size"
    p = f.params(now["state"][0])
    new = built(p)
    if isinstance(data, _Partners):
        before, after = _topology(built(values)), _topology(new)
        if before != after:
            raise ValueError(f"the nodes have no partners any more: the topology changes from {before} to {after} for {({k: round(p[k], 9) for k in names})}. "
                             "Use partners=False, which measures distances from the new shape, or bounds that exclude the change")
        on = data.w > 0
        d = near(new).feet(data.nodes(p, False)[0][on], False)[0][:, 0]
        if d.max() > 1e-6 * L:
            warnings.warn(f"the moved nodes lie up to {d.max():.3g} beside the rebuilt shape, at {_at(data.Y[on][d.argmax()])}: its surfaces follow the parameters only to first order. "
                          "Start again from the result, or use partners=False" + ("; for control points use a mesh of the shape before free_form()" if shape._recipe[0] == "_free_form" else ""), stacklevel=3)
    if not ok:
        warnings.warn(f"the fit stopped before a minimum: {why}", stacklevel=3)
    return Fit(f, now, new, L, dict(converged=ok, message=why, iterations=steps[0], history=[float(np.sqrt(h)) for h in history], topology_changes=changes, sampling=sampling, bounds=(lo, hi)))
