"""Faces as rational spline patches for isogeometric analysis: control points, trimming, quadrature and coupling, all with derivatives.
The kernel is in src/spline_face.cpp."""
import numpy as np
from . import _core
from .api import Edge

SIDES = ("u0", "u1", "v0", "v1")


def _grid(face, u, v):
    """Knot lines of the elements as two increasing arrays; they must contain the knots of the patch."""
    r = []
    for g, k, n in zip((u, v), face.knots, "uv"):
        k = np.unique(k)
        g = k if g is None else np.unique(np.asarray(g, float))
        z = 1e-10 * (k[-1] - k[0])
        i = np.abs(g[:, None] - k).argmin(0) if len(g) > 1 else np.zeros(len(k), int)
        if len(g) < 2 or np.abs(g[i] - k).max() > z or g[0] < k[0] - z or g[-1] > k[-1] + z:
            raise ValueError(f"the knot lines in {n} must go from {k[0]:.6g} to {k[-1]:.6g} and contain the {len(k)} knots of face {face.face.index}")
        g = g.copy()
        g[i] = k
        r.append(g)
    return r


class OutlineCurve:
    """Edge of a face as a curve in the chart of its spline.

    Made by ``SplineFace.outline``.

    Parameters
    ----------
    spline : SplineFace
        Patch.
    index : int
        Number of the curve in the outline.

    Attributes
    ----------
    edge : Edge
        Edge of the shape.
    reversed : bool
        Whether the outline runs from the end to the start of the edge. The face lies on the left of the outline in the chart.
    loop : int
        0 for the outer loop, then the holes.
    side : str or None
        Side of the patch on which the whole edge lies: ``"u0"``, ``"u1"``, ``"v0"`` or ``"v1"``.
    slit : bool
        Whether the face lies on both sides of the edge, as where a web stands on the middle of a skin. Such an edge bounds nothing.

    See Also
    --------
    SplineFace, edge_quadrature

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model(r=1.0)
    >>> c = m.disk(m["r"]).faces[0].spline().outline[0]
    >>> uv, t, d = c.point_at([0.0])
    >>> c.side, d.shape
    (None, (1, 2, 1))
    """

    def __init__(self, spline, index):
        e, self.reversed, self.loop, s, self.slit = spline._s.uses[index]
        self.spline, self.index, self.edge = spline, index, Edge(spline.face.model, e)
        self.side = SIDES[s] if s >= 0 else None

    def __repr__(self):
        return f"<OutlineCurve of edge {self.edge.index}, side {self.side}>"

    def point_at(self, f):
        r"""Points of the curve, tangents and velocities.

        Parameters
        ----------
        f : array_like
            Fractions of the edge, 0 to 1, as in :meth:`structcad.api.Edge.point_at`: the same fraction is the same point on all faces at the edge.

        Returns
        -------
        tuple of numpy.ndarray
            Points :math:`(u, v)`, shape (n, 2); their derivatives with respect to `f`, shape (n, 2), in the direction of the edge; and with respect to the
            parameters at a fixed fraction, shape (n, 2, n_params).

        Notes
        -----
        The control points move with the parameters as well: the velocity in space is :math:`S_u \\dot u + S_v \\dot v` plus that of the patch at a
        fixed place of the chart.
        """
        return self.spline._s.along(self.index, np.atleast_1d(np.asarray(f, float)))


class SplineFace:
    r"""One face as one rational B-spline surface with derivatives.

    Made by :meth:`structcad.api.Face.spline`.

    See :doc:`/splines`.

    Parameters
    ----------
    face : Face
        Face of a shape.
    tol : float, optional
        Largest distance from an offset surface, which has no exact rational form; default 1e-9 of the diagonal of the face.
    box : bool, default False
        Plane and spherical faces: use the box of the outline in the chart of the surface, without regard to the edges.

    Attributes
    ----------
    face : Face
        Face.
    names : list of str
        Parameters, the last axis of all derivatives.
    degrees : tuple of int
        Degrees in u and v.
    knots : tuple of numpy.ndarray
        Knot vectors with repeated ends.
    points, weights : numpy.ndarray
        Control points, shape (nu, nv, 3), and weights, shape (nu, nv).
    d_points, d_weights : numpy.ndarray
        Their derivatives, shapes (nu, nv, 3, n_params) and (nu, nv, n_params), at fixed knots.
    kind : str
        How the patch was made: ``"plane"``, ``"ruled"`` (plane, between four sides), ``"cylinder"``, ``"cone"``, ``"sphere"``, ``"torus"``, ``"nurbs"`` or
        ``"offset"``.
    exact : bool
        Whether the patch is the surface itself, up to rounding.
    error : float
        Largest distance measured from the exact surface; 0 for exact patches.
    whole : bool
        Whether the face is the whole patch, now and to first order for all parameters. Otherwise it is trimmed.
    leaving : list of str
        If the face is the whole patch now but not for other values of some parameters: their names. Gradients need the trimmed rules then.
    sides : dict
        For ``"u0"``, ``"u1"``, ``"v0"`` and ``"v1"``: the edges on this side of the patch as pairs (Edge, whether it runs against the direction of the side).
    poles : tuple of str
        Sides that are a single point.

    Raises
    ------
    ValueError
        If the outline goes all the way around the axis of a cylinder or a cone, so that it has no box.
    RuntimeError
        If an offset surface cannot be approximated to `tol`, or an outline is not closed; the message names the face.

    See Also
    --------
    splines, edge_quadrature

    Notes
    -----
    The normal :math:`S_u \times S_v` of the patch is that of the face. The patch covers the box of the outline:

    - plane: bilinear, along and across the longest straight edge if there is one; between four sides of which two opposite ones are straight, the ruled surface between the other two (lines or arcs);
    - cylinder, cone, torus, and spheres between circles of latitude: arcs about the axis. Arcs up to 120 degrees are one quadratic piece, up to 200 degrees one
      cubic piece, so that the patch is smooth inside; longer ones are quadratic pieces with a double knot between them [1]_;
    - other parts of spheres: the stereographic projection, biquadratic and without poles, with one middle knot in each direction for large parts, so that
      all weights are positive;
    - spline surfaces: their own control points, cut to the box if the edges lie along it, else to the knot lines around it;
    - offsets of spline surfaces: interpolation by splines of degree 5, refined until the measured distance is below `tol`. Knots where the base surface has
      :math:`k` continuous derivatives have :math:`k - 1` here.

    A corner of the box follows the point of the outline that lies farthest. If two points are equally far now and move differently, the patch follows one
    of them. The integrals and their derivatives do not depend on this choice, as the outline moves in the chart accordingly.

    With knots that do not depend on the parameters, the derivative of the surface at a fixed place of the chart is that of the rational spline with
    respect to its control points and weights.

    References
    ----------
    .. [1] L. Piegl and W. Tiller, *The NURBS Book*, 2nd ed., Springer, 1997, chapters 7 and 8. doi:10.1007/978-3-642-59223-2

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model(r=2.0, h=3.0)
    >>> s = m.cylinder(m["r"], m["h"]).faces[-1].spline()
    >>> s.kind, s.degrees, s.whole, [len(e) for e in s.sides.values()]
    ('cylinder', (3, 1), True, [1, 1, 1, 1])
    >>> print(s.d_points[0, 1, :, 1].round(9) + 0.0)
    [0. 0. 1.]
    """

    def __init__(self, face, tol=None, box=False):
        if tol is not None and not tol > 0:
            raise ValueError("tol must be positive")
        m = face.model
        self.face, self.names = face, list(m.names)
        s = self._s = _core.SplineFace(m._m, face.index, float(tol or 0), bool(box))
        self.degrees, self.knots = s.degrees, s.knots
        self.points, self.weights, self.d_points, self.d_weights = s.net
        self.kind, self.exact, self.error, self.whole = s.kind, s.exact, s.error, s.whole
        self.leaving = [self.names[i] for i in s.leaving]
        self.poles = tuple(n for n, p in zip(SIDES, s.poles) if p)
        self.outline = [OutlineCurve(self, i) for i in range(len(s.uses))]
        self.sides = {n: [] for n in SIDES}
        for c in self.outline:
            if c.side:                                      # counterclockwise around the patch: v0 and u1 forwards, u0 and v1 backwards
                self.sides[c.side].append((c.edge, c.reversed != (c.side in ("u0", "v1"))))

    def __repr__(self):
        return f"<SplineFace {self.face.index}: {self.kind}, degrees {self.degrees}, {self.weights.shape[0]} x {self.weights.shape[1]} control points, {'whole' if self.whole else 'trimmed'}>"

    def grid(self, n=1):
        """Knot lines with every span between knots divided evenly.

        Parameters
        ----------
        n : int or tuple of int, default 1
            Number of elements per span, the same or one for u and one for v.

        Returns
        -------
        tuple of numpy.ndarray
            Knot lines in u and v, for :meth:`elements` and :meth:`trimmed_quadrature`.
        """
        r = []
        for k, c in zip(self.knots, np.broadcast_to(n, 2)):
            k = np.unique(k)
            r.append(np.append((k[:-1, None] + np.diff(k)[:, None] * np.arange(c) / c).ravel(), k[-1]))
        return tuple(r)

    def evaluate(self, uv, order=1, derivatives=False):
        r"""Points of the patch and derivatives in the chart.

        Parameters
        ----------
        uv : array_like
            Places in the chart, shape (n, 2).
        order : {0, 1, 2}, default 1
            Highest derivative.
        derivatives : bool, default False
            Whether to return the derivatives with respect to the parameters, at fixed (u, v), as well.

        Returns
        -------
        numpy.ndarray or tuple of numpy.ndarray
            Shape (n, k, 3) with the rows :math:`S; S_u, S_v; S_{uu}, S_{uv}, S_{vv}` up to the order, so k = 1, 3 or 6. With `derivatives` also their derivatives,
            shape (n, k, 3, n_params).

        Raises
        ------
        ValueError
            If the places are not an array of pairs inside the patch, or the order is not 0, 1 or 2.
        """
        uv = np.asarray(uv, float)
        if uv.ndim != 2 or uv.shape[1] != 2:
            raise ValueError("the places must have the shape (n, 2)")
        if order not in (0, 1, 2):
            raise ValueError(f"the order must be 0, 1 or 2, not {order!r}")
        lo, hi = np.array([(k[0], k[-1]) for k in self.knots]).T
        if len(uv) and not ((uv >= lo - 1e-9 * (hi - lo)) & (uv <= hi + 1e-9 * (hi - lo))).all():
            raise ValueError(f"a place lies outside the patch, which goes from {tuple(lo.tolist())} to {tuple(hi.tolist())}")
        X, dX = self._s.evaluate(uv, order, bool(derivatives))
        return (X, dX) if derivatives else X

    def elements(self, u=None, v=None):
        """Position of the elements between knot lines relative to the face.

        Parameters
        ----------
        u, v : array_like, optional
            Knot lines, increasing, which contain the knots of the patch; default: these knots.

        Returns
        -------
        numpy.ndarray
            For every element, shape (n_u, n_v): 0 outside, 1 inside, 2 cut by the outline.

        Raises
        ------
        ValueError
            If the lines do not contain the knots of the patch.

        See Also
        --------
        trimmed_quadrature, grid
        """
        u, v = _grid(self, u, v)
        return self._s.rule(u, v, 0, 1.0, False, None)["status"]

    def trimmed_quadrature(self, degree, u=None, v=None, tol=1e-12, fewer=False):
        r"""Quadrature on the part of every element that belongs to the face.

        Parameters
        ----------
        degree : int or tuple of int
            Total degree of the polynomials in (u, v) that are integrated exactly, 0 to 30. Twice the degree of the basis suits stiffness matrices. With `fewer` also
            a pair: the degrees in u and in v, whose sum is at most 30.
        u, v : array_like, optional
            Knot lines, increasing, which contain the knots of the patch; default: these knots.
        tol : float, default 1e-12
            Error aimed at, relative to the area of the element.
        fewer : bool, default False
            Keep only as many points in a cut element as there are polynomials, and compute the derivatives of their weights: see the notes. Making the rule takes
            longer, using it less time.

        Returns
        -------
        Quadrature
            Points inside the face, positive weights, and the motion of the outline.

        Raises
        ------
        ValueError
            If the degree is not possible or the lines do not contain the knots of the patch.
        RuntimeError
            If the outline is not closed; the message names the face and the element.

        See Also
        --------
        Quadrature.derivative : How an integral depends on the parameters.
        edge_quadrature : Points along the edges.

        Notes
        -----
        The edges are taken into the chart as polynomials of degree 11 on short pieces, with coefficients that have decayed to 1e-13 of the patch, and are cut
        where they cross a knot line. In every cut element the region is covered by Gauss points mapped to one of two simple shapes:

        - strips between two graphs over u or over v;
        - a star around a point O from which the whole outline of the region is seen from inside: :math:`X = O + r (c(t) - O)` with the weight
          :math:`r\, (c - O) \times c'(t)`, which is positive.

        A region that is neither is divided in two, again and again. The rule is compared with boundary integrals of all products of Legendre polynomials up to
        `degree`; points are added, and then the region is divided, until the difference is below `tol`. The largest difference is reported for every element.
        Whole elements get the product rule of Gauss.

        *Fewer points.* A sum with positive weights over any number of points can be replaced by one over at most as many of them as there are polynomials, with positive
        weights and the same result for all these polynomials (Tchakaloff's theorem; here by the exchange steps of linear programming, as proposed for quadrature
        by Davis [1]_). With ``fewer=True`` this is done in every cut element: :math:`N = (d + 1)(d + 2) / 2` points for the total degree d,
        :math:`(a + 1)(b + 1)` for the degrees (a, b). The points that stay are chosen by a pivoted QR factorisation, so that they decide the polynomials
        :math:`\varphi_k` well. The weights are then the only solution of :math:`\sum_i \varphi_k(x_i)\, w_i = \int \varphi_k`, and with the points held in their
        places the derivatives follow from the same equations with the motion of the outline on the right side:

        .. math:: \sum_i \varphi_k(x_i)\, \frac{dw_i}{dp} = \oint \varphi_k\, (\dot u\, dv - \dot v\, du)

        They are in ``d_weights``. A matrix that is assembled as :math:`\sum_i w_i F(x_i)` thus has the derivative :math:`\sum_i \dot w_i F(x_i) + w_i \dot F(x_i)`,
        without extra points on the outline. An element of which the outline cuts off so little that its points cannot tell the polynomials
        apart gets further ones in the box of that part, with the weight 0 and a derivative.

        The geometry is a rational function, not a polynomial, so an integral over the surface converges with the degree and with the number of elements.

        References
        ----------
        .. [1] P. J. Davis, "A construction of nonnegative approximate quadratures", *Mathematics of Computation* 21(100), 578-582, 1967. doi:10.1090/S0025-5718-1967-0222534-4

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=0.4)
        >>> s = (m.rect(2, 2) - m.disk(m["r"], (1, 1, 0))).faces[0].spline()
        >>> q = s.trimmed_quadrature(4, *s.grid(3))
        >>> print(q.status)
        [[1 2 1]
         [2 2 2]
         [1 2 1]]
        >>> bool(q.weights.min() > 0), bool(q.error.max() < 1e-12)
        (True, True)
        >>> f = s.trimmed_quadrature(4, *s.grid(3), fewer=True)
        >>> len(q.weights), len(f.weights)                              # 4 whole elements with 9 points, 5 cut ones with 15
        (684, 111)
        """
        pair = isinstance(degree, (tuple, list, np.ndarray))
        if pair and not fewer:
            raise ValueError("degrees for u and v are possible with fewer=True only")
        a, b = (int(k) for k in degree) if pair else (int(degree), -1)
        if min(a, b if pair else a) < 0 or a + max(b, 0) > 30:
            raise ValueError(f"the degree must be from 0 to 30, not {degree}")
        if not tol > 0:
            raise ValueError("tol must be positive")
        u, v = _grid(self, u, v)
        return Quadrature(self, (a, b) if pair else a, u, v, self._s.rule(u, v, a + max(b, 0), float(tol), True, (a, b) if fewer else None))

    def measure(self, degree=12, u=None, v=None):
        r"""Area, centroid and second moments from the patch and its quadrature, with derivatives.

        Parameters
        ----------
        degree : int, default 12
            Degree of the quadrature.
        u, v : array_like, optional
            Knot lines of the elements; default: the knots.

        Returns
        -------
        tuple of numpy.ndarray
            Values, shape (10,): area, centroid (3), then the integrals of xx, yy, zz, xy, xz and yz, as in :meth:`structcad.api.Shape.measure`; and their derivatives,
            shape (10, n_params).

        See Also
        --------
        Quadrature.derivative

        Notes
        -----
        An independent check of the patch, the outline and the quadrature against the kernel, and an example of their use: the integrand is
        :math:`F = |S_u \times S_v|\, g(S)`, and its derivative at fixed (u, v) comes from :meth:`evaluate`.

        Examples
        --------
        >>> import structcad as sc
        >>> m = sc.Model(r=0.5)
        >>> f = (m.rect(2, 2) - m.disk(m["r"], (1, 1, 0))).faces[0]
        >>> v, d = f.spline().measure()
        >>> bool(abs(v[0] - f.area) < 1e-12), print(d[0].round(9))
        [-3.14159265]
        (True, None)
        """
        q = self.trimmed_quadrature(degree, u, v)

        def moments(X, dX=None):
            x, a, b = X[:, 0], X[:, 1], X[:, 2]
            n = np.cross(a, b)
            J = np.linalg.norm(n, axis=1)
            i, j = np.array([0, 1, 2, 0, 0, 1]), np.array([0, 1, 2, 1, 2, 2])
            g = np.concatenate([np.ones((len(x), 1)), x, x[:, i] * x[:, j]], 1)
            if dX is None:
                return J[:, None] * g
            dn = np.cross(dX[:, 1], b[:, :, None], axis=1) + np.cross(a[:, :, None], dX[:, 2], axis=1)
            dJ = np.einsum("ni,nip->np", n / J[:, None], dn)
            dx = dX[:, 0]
            dg = np.concatenate([np.zeros((len(x), 1, dx.shape[2])), dx, dx[:, i] * x[:, j, None] + x[:, i, None] * dx[:, j]], 1)
            return J[:, None] * g, dJ[:, None] * g[:, :, None] + J[:, None, None] * dg
        F, dF = moments(*self.evaluate(q.points, 1, True))
        r = q.integrate(F)
        d = q.derivative(dF, moments(self.evaluate(q.outline_points)))
        d[1:4] = (d[1:4] - np.outer(r[1:4] / r[0], d[0])) / r[0]
        r[1:4] /= r[0]
        return r, d


class Quadrature:
    r"""Quadrature points on the elements of a trimmed face.

    Made by :meth:`SplineFace.trimmed_quadrature`.

    Parameters
    ----------
    spline : SplineFace
        Patch.
    degree : int or tuple of int
        Degree of exactness, total or in u and v.
    u, v : numpy.ndarray
        Knot lines.
    rule : dict
        Arrays of the kernel.

    Attributes
    ----------
    spline, degree, u, v
        As given.
    status : numpy.ndarray
        0 outside, 1 inside, 2 cut, shape (n_u, n_v).
    points, weights : numpy.ndarray
        Places (u, v), shape (n, 2), and weights for :math:`du\, dv`, shape (n,), ordered by elements.
    d_weights : numpy.ndarray or None
        Derivatives of the weights with respect to the parameters while the points stay where they are, shape (n, n_params); only for a rule with fewer points.
    start : numpy.ndarray
        The points of element (i, j) are those from ``start[k]`` to ``start[k + 1]`` with ``k = i * n_v + j``.
    error : numpy.ndarray
        Largest error of the integrals of the products of Legendre polynomials (at most 1 in the element) up to the degree, relative to the area of the
        element, shape (n_u, n_v).
    outline_points : numpy.ndarray
        Places on the parts of the outline that move in the chart, shape (k, 2).
    outline_rates : numpy.ndarray
        Area in the chart that the face gains there per unit of every parameter, weights included, shape (k, n_params).
    outline_element : numpy.ndarray
        Number ``i * n_v + j`` of the element on the inner side, shape (k,).

    See Also
    --------
    SplineFace.trimmed_quadrature

    Examples
    --------
    >>> import structcad as sc
    >>> m = sc.Model(r=0.5)
    >>> s = m.disk(m["r"]).faces[0].spline()
    >>> q = s.trimmed_quadrature(2, *s.grid(4))
    >>> print(round(float(q.integrate(q.points[:, 0] * 0 + 1)), 9))              # in the chart, which is a unit square
    0.785398163
    """

    def __init__(self, spline, degree, u, v, rule):
        self.spline, self.degree, self.u, self.v = spline, degree, u, v
        self.status, self.points, self.weights, self.start, self.error = (rule[k] for k in ("status", "uv", "w", "start", "error"))
        self.outline_points, self.outline_rates, self.outline_element = (rule[k] for k in ("outline_uv", "outline_rate", "outline_element"))
        self.d_weights = rule.get("dw")

    def __repr__(self):
        n = np.bincount(self.status.ravel(), minlength=3)
        return f"<Quadrature of degree {self.degree}: {len(self.weights)} points, {n[1]} elements inside, {n[2]} cut, {n[0]} outside>"

    def integrate(self, F):
        """Sum over all points.

        Parameters
        ----------
        F : array_like
            Values at `points`, shape (n, ...), with the area ratio of the patch if the integral is over the surface.

        Returns
        -------
        numpy.ndarray
            Integral, shape (...).
        """
        return np.tensordot(self.weights, np.asarray(F), 1)

    def derivative(self, dF, F_outline=None, F=None):
        r"""Derivative of an integral with respect to the parameters.

        Parameters
        ----------
        dF : array_like
            Derivatives of the integrand at the fixed places `points`, shape (n, ..., n_params).
        F_outline : array_like, optional
            Integrand at `outline_points`, shape (k, ...). Needed if `F` is not given.
        F : array_like, optional
            Integrand at `points`, shape (n, ...), for a rule with fewer points: the derivatives of the weights take the place of the outline.

        Returns
        -------
        numpy.ndarray
            Shape (..., n_params).

        Raises
        ------
        ValueError
            If neither `F_outline` nor `F` is given, or `F` for a rule whose weights have no derivatives.

        Notes
        -----
        The transport theorem [1]_ for the domain :math:`\Omega(p)` in the chart, whose outline moves with the velocity :math:`(\dot u, \dot v)`:

        .. math:: \frac{d}{dp} \int_{\Omega} F\, du\, dv = \int_{\Omega} \frac{\partial F}{\partial p}\, du\, dv + \oint_{\partial\Omega} F\, (\dot u\, dv - \dot v\, du)

        The places stay where they are and no derivative of :math:`F` in the chart is needed. For the polynomials that the rule integrates exactly this is the
        derivative of the sum itself. For other integrands it differs from that by the order of the error of the quadrature. Where the outline runs along
        a knot line, its motion counts for the element inside the face.

        With `F` the result is :math:`\sum_i \dot w_i F_i + w_i \dot F_i`, the derivative of the sum itself for every integrand.

        References
        ----------
        .. [1] H. Flanders, "Differentiation under the integral sign", *The American Mathematical Monthly* 80(6), 615-627, 1973. doi:10.2307/2319163
        """
        r = np.tensordot(self.weights, np.asarray(dF), 1)
        if F is not None:
            if self.d_weights is None:
                raise ValueError("the weights have derivatives only with fewer=True; give the integrand on the outline")
            return r + np.tensordot(np.asarray(F), self.d_weights, (0, 0))
        if F_outline is None:
            raise ValueError("the integrand on the outline or at the points is needed")
        return r + np.tensordot(np.asarray(F_outline), self.outline_rates, (0, 0)) if len(self.outline_points) else r


class EdgeSide:
    """What one face contributes to the quadrature along an edge.

    Made by :func:`edge_quadrature`.

    Parameters
    ----------
    curve : OutlineCurve
        Edge in the chart of the face.
    data : dict
        Arrays of the kernel.

    Attributes
    ----------
    curve : OutlineCurve
        Edge in the chart of the face; ``curve.spline`` is the patch.
    uv : numpy.ndarray
        Places in the chart of the face, shape (n, 2).
    element : numpy.ndarray
        Element (i, j) between the knot lines, shape (n, 2); on a knot line the one inside the face.
    normal : numpy.ndarray
        Unit normals of the face, shape (n, 3).
    conormal : numpy.ndarray
        Unit vectors in the tangent plane, normal to the edge, that point out of the face, shape (n, 3).
    angle : numpy.ndarray
        Angle in radians, 0 to 2 pi, from the first face to this one, counterclockwise about the tangent of the edge, shape (n,). It is pi for the smooth
        continuation of the first face, and 0 for the first face itself.
    d_uv, d_normal, d_conormal, d_angle : numpy.ndarray
        Total derivatives, following the points, with the parameters on the last axis.

    See Also
    --------
    EdgeQuadrature
    """

    def __init__(self, curve, data):
        self.curve = curve
        for k, v in data.items():
            setattr(self, k, v)

    def __repr__(self):
        return f"<EdgeSide of face {self.curve.spline.face.index}>"


class EdgeQuadrature:
    r"""Common quadrature points of all faces at an edge.

    Made by :func:`edge_quadrature`.

    Parameters
    ----------
    edge : Edge
        Edge.
    curves : list of OutlineCurve
        The edge in the charts of its faces.
    data : dict
        Arrays of the kernel.

    Attributes
    ----------
    edge : Edge
        Edge.
    sides : list of EdgeSide
        One entry for every face at the edge, and two for a face that lies on both sides of it.
    f : numpy.ndarray
        Fractions of the edge, shape (n,).
    interval : numpy.ndarray
        Number of the interval between crossings of knot lines of any face, shape (n,).
    points, tangents : numpy.ndarray
        Points and unit tangents in the direction of the edge, shape (n, 3).
    weights : numpy.ndarray
        Weights for the arc length, shape (n,).
    d_points, d_tangents, d_weights : numpy.ndarray
        Total derivatives, with the parameters on the last axis.

    See Also
    --------
    edge_quadrature
    """

    def __init__(self, edge, curves, data):
        self.edge = edge
        self.f, self.interval, self.points, self.tangents, self.weights = (data[k] for k in ("f", "interval", "x", "t", "w"))
        self.d_points, self.d_tangents, self.d_weights = (data[k] for k in ("d_x", "d_t", "d_w"))
        self.sides = [EdgeSide(c, d) for c, d in zip(curves, data["sides"])]

    def __repr__(self):
        return f"<EdgeQuadrature of edge {self.edge.index}: {len(self.f)} points, {len(self.sides)} sides>"


def splines(shape, tol=None, box=False):
    """All faces of a shape as spline patches.

    See :doc:`/splines`.

    Parameters
    ----------
    shape : Shape
        Sheets or solids. Sheets that meet must share their edges, see :meth:`structcad.api.Shape.fragment`.
    tol : float, optional
        See :class:`SplineFace`.
    box : bool, default False
        See :class:`SplineFace`.

    Returns
    -------
    list of SplineFace
        In the order of ``shape.faces``.

    See Also
    --------
    structcad.api.Face.spline, edge_quadrature

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.splines import splines
    >>> [s.whole for s in splines(sc.Model().box(1, 2, 3))]
    [True, True, True, True, True, True]
    """
    return [SplineFace(f, tol, box) for f in shape.faces]


def edge_quadrature(faces, degree, grids=None, shared=False):
    r"""Quadrature points along the edges of patches, common to all faces that meet there.

    See :doc:`/splines`.

    Parameters
    ----------
    faces : list of SplineFace
        Patches, e.g. from :func:`splines`.
    degree : int
        Degree of the polynomials in the arc length that are integrated exactly on every interval of a straight edge, 0 to 60.
    grids : list of tuple, optional
        Knot lines ``(u, v)`` of the elements for every face, e.g. from :meth:`SplineFace.grid`; default: the knots of the patches.
    shared : bool, default False
        Whether to leave out edges with one side only.

    Returns
    -------
    list of EdgeQuadrature
        One for every edge, in the order of their numbers.

    Raises
    ------
    ValueError
        If the faces belong to different models, the degree is not possible, or a grid is missing or does not contain the knots of its patch.

    See Also
    --------
    SplineFace.trimmed_quadrature : Points on the faces.

    Notes
    -----
    The edge is divided where it crosses a knot line of any of its faces and where one of the curves in the charts begins a new polynomial piece. On
    every interval lie ``degree // 2 + 1`` Gauss points in the fraction of the edge, so on each face an interval belongs to one element.

    A crossing moves with the parameters, :math:`\dot f = -\dot u / u_f` on the line u = const, and the points move with the ends of their interval. All
    derivatives follow the points: :math:`\sum_i \dot w_i g_i + w_i \dot g_i` is the derivative of the sum :math:`\sum_i w_i g_i`, not of the integral.
    A crossing at a very small angle (below 1e-7 of the patch per edge length) is held at its fraction.

    With the tangent t, the normal n of a face and the direction in which its outline runs along the edge, :math:`\sigma = \pm 1`, the conormal is
    :math:`\sigma\, t \times n`. For a web on the middle of a skin three sides meet: both sides of the skin and the web. If the edge ends inside the
    skin, the skin is one face with two sides.

    Examples
    --------
    >>> import structcad as sc
    >>> from structcad.splines import splines, edge_quadrature
    >>> m = sc.Model(h=1.0)
    >>> s = m.rect(4, 2).fragment(m.rect(4, m["h"], origin=(0, 1, 0), normal=(0, -1, 0), xdir=(1, 0, 0)))
    >>> joint, = edge_quadrature(splines(s), 3, shared=True)
    >>> len(joint.sides), print(sorted(float(abs(q.angle[0]).round(6)) for q in joint.sides))
    [0.0, 1.570796, 4.712389]
    (3, None)
    """
    faces = list(faces)
    if not 0 <= int(degree) <= 60:
        raise ValueError(f"the degree must be from 0 to 60, not {degree}")
    if not faces:
        return []
    m = faces[0].face.model
    if any(s.face.model is not m for s in faces):
        raise ValueError("the faces belong to different models")
    if grids is not None and len(grids) != len(faces):
        raise ValueError(f"{len(grids)} grids for {len(faces)} faces")
    at = {}
    for s, g in zip(faces, grids or [(None, None)] * len(faces)):
        g = _grid(s, *g)
        for c in s.outline:
            at.setdefault(c.edge.index, []).append((c, g))
    r = []
    for e in sorted(at):
        if shared and len(at[e]) < 2:
            continue
        d = _core.edge_rule(m._m, e, [(c.spline._s, c.index, *g) for c, g in at[e]], int(degree) // 2 + 1)
        r.append(EdgeQuadrature(Edge(m, e), [c for c, _ in at[e]], d))
    return r
