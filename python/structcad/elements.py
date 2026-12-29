"""Shape functions and element integrals, used to check meshes.

They are independent of the mesher and know only node coordinates and connectivities. The names of the element types are
those of :class:`structcad.mesh.FEMesh`.
"""
import numpy as np
from ._core import solid_jacobians

_G3 = (np.array([-np.sqrt(.6), 0, np.sqrt(.6)]), np.array([5, 8, 5]) / 9)


def _tri_rule():
    a, b, w1, w2 = .445948490915965, .091576213509771, .223381589678011, .109951743655322
    p = [(a, a), (1 - 2 * a, a), (a, 1 - 2 * a), (b, b), (1 - 2 * b, b), (b, 1 - 2 * b)]
    return np.array(p), np.array([w1] * 3 + [w2] * 3) / 2


def _poly(name):
    """Reference nodes and monomials: shape functions follow from the inverse Vandermonde matrix."""
    tri = [(0, 0), (1, 0), (0, 1)]
    quad = [(-1, -1), (1, -1), (1, 1), (-1, 1)]
    tet = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    hx = [(*q, z) for z in (-1, 1) for q in quad]
    wd = [(*q, z) for z in (-1, 1) for q in tri]
    E = {"line": [(0, 1)], "tri": [(0, 1), (1, 2), (2, 0)], "quad": [(0, 1), (1, 2), (2, 3), (3, 0)],
         "tet": [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)],
         "hex": [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)],
         "wedge": [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)],
         "pyramid": [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]}
    kind = name.rstrip("0123456789")
    n = int(name[len(kind):])
    X = [np.array(p, float) for p in {"line": [(-1,), (1,)], "tri": tri, "quad": quad, "tet": tet, "hex": hx, "wedge": wd, "pyramid": [(*q, 0) for q in quad] + [(0, 0, 1)]}[kind]]
    if n > len(X):
        X = X + [(X[a] + X[b]) / 2 for a, b in E[kind]]
    if name == "quad9":
        X.append(np.zeros(2))
    m = {"line2": [(0,), (1,)], "line3": [(0,), (1,), (2,)],
         "tri3": [(0, 0), (1, 0), (0, 1)], "tri6": [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)],
         "quad4": [(i, j) for i in range(2) for j in range(2)], "quad9": [(i, j) for i in range(3) for j in range(3)],
         "quad8": [(i, j) for i in range(3) for j in range(3) if i + j < 4],
         "tet4": [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],
         "tet10": [(i, j, k) for i in range(3) for j in range(3) for k in range(3) if i + j + k < 3],
         "hex8": [(i, j, k) for i in range(2) for j in range(2) for k in range(2)],
         "hex20": [(i, j, k) for i in range(3) for j in range(3) for k in range(3) if sum(q == 2 for q in (i, j, k)) < 2],
         "wedge6": [(i, j, k) for i in range(2) for j in range(2 - i) for k in range(2)],
         "wedge15": [(i, j, k) for i in range(3) for j in range(3 - i) for k in range(3) if i + j < (2 if k == 2 else 3)],
         # x^i y^j z^k / (1 - z)^l: the last terms are linear or quadratic on the four sides, as in the tetrahedra next to them
         "pyramid5": [(0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (1, 1, 0, 1)],
         "pyramid13": [(i, j, k, 0) for i in range(3) for j in range(3) for k in range(3) if i + j + k < 3] + [(1, 1, 0, 1), (2, 1, 0, 1), (1, 2, 0, 1)]}[name]
    return kind, np.array(X), m


def _terms(X, m):
    """Values of the monomials at points: (point, monomial). A fourth exponent is that of 1/(1 - z), 0 at the tip of a pyramid, where the terms vanish."""
    X = np.asarray(X, float)
    if len(m[0]) > X.shape[1]:
        r = 1 - X[:, 2]
        X = np.column_stack([X, np.where(r > 1e-14, 1 / np.where(r > 1e-14, r, 1), 0)])
    return np.array([[np.prod(x**np.array(e)) for e in m] for x in X])


def _rule(kind):
    g, w = _G3
    if kind == "line":
        return g[:, None], w
    if kind == "quad":
        return np.array([(a, b) for a in g for b in g]), np.array([a * b for a in w for b in w])
    if kind == "hex":
        return np.array([(a, b, c) for a in g for b in g for c in g]), np.array([a * b * c for a in w for b in w for c in w])
    p, q = _tri_rule()
    if kind == "tri":
        return p, q
    if kind == "wedge":
        return np.array([(*a, c) for a in p for c in g]), np.array([a * c for a in q for c in w])
    if kind == "pyramid":                                          # squares that shrink to the tip; the shape functions are polynomials in these coordinates
        x, y = np.polynomial.legendre.leggauss(5)
        z, y = (x + 1) / 2, y / 2
        return (np.array([(a * (1 - c), b * (1 - c), c) for c in z for a in g for b in g]),
                np.array([v * wa * wb * (1 - c)**2 for c, v in zip(z, y) for wa in w for wb in w]))
    # tetrahedron: collapsed Gauss rule, exact to degree 3 or more
    x, y = np.polynomial.legendre.leggauss(4)
    x, y = (x + 1) / 2, y / 2
    P, W = [], []
    for a, wa in zip(x, y):
        for b, wb in zip(x, y):
            for c, wc in zip(x, y):
                P.append((a, b * (1 - a), c * (1 - a) * (1 - b)))
                W.append(wa * wb * wc * (1 - a)**2 * (1 - b))
    return np.array(P), np.array(W)


def _dN(name, xi):
    """Derivatives of the shape functions: (n_points, n_nodes, dim)."""
    _, X, m = _poly(name)
    V = _terms(X, m)
    C = np.linalg.inv(V)
    d = X.shape[1]
    D = np.zeros((len(xi), len(m), d))
    if len(m[0]) > d:                                              # d/dz of (1 - z)^-l is l (1 - z)^(-l - 1)
        for k in range(d):
            f = [e[k] for e in m]
            D[:, :, k] = _terms(xi, [tuple(q - (j == k) if e[k] else 0 for j, q in enumerate(e)) for e in m]) * f
        D[:, :, 2] += _terms(xi, [(*e[:3], e[3] + 1) if e[3] else e for e in m]) * [e[3] for e in m]
        return np.einsum("abk,bn->ank", D, C)
    for a, x in enumerate(xi):
        for b, e in enumerate(m):
            for k in range(d):
                if e[k]:
                    D[a, b, k] = e[k] * np.prod([x[j]**(e[j] - (j == k)) for j in range(d)])
    return np.einsum("abk,bn->ank", D, C)


def _N(name, xi):
    """Shape functions at points: (point, node)."""
    _, X, m = _poly(name)
    return _terms(xi, m) @ np.linalg.inv(_terms(X, m))


def _jac(name, X, c, xi):
    """Determinant, area or length at the points of all elements: (element, point)."""
    D = _dN(name, xi)
    if D.shape[2] != 3:
        J = np.einsum("ank,eni->eaik", D, X[c])
        return np.linalg.norm(np.cross(J[..., 0], J[..., 1]) if J.shape[3] == 2 else J[..., 0], axis=-1)
    return solid_jacobians(X, c, D)


_TYPES = {"line2": 2, "line3": 3, "tri3": 3, "tri6": 6, "quad4": 4, "quad8": 8, "quad9": 9, "tet4": 4, "tet10": 10, "hex8": 8, "hex20": 20, "wedge6": 6, "wedge15": 15, "pyramid5": 5, "pyramid13": 13}


def _checked(X, cells, name):
    """Nodes and elements as arrays. A negative number would silently be a node counted from the end."""
    X, out = np.asarray(X, float), {}
    if X.ndim != 2 or X.shape[1] != 3:
        raise ValueError(f"{name}: X: node coordinates of the shape (n, 3) are needed, not {X.shape}")
    for k, c in cells.items():
        if k not in _TYPES:
            raise ValueError(f"{name}: unknown type of element {k!r}; there are {', '.join(_TYPES)}")
        c = np.asarray(c)
        if c.ndim != 2 or c.shape[1] != _TYPES[k] or c.dtype.kind not in "iu":
            raise ValueError(f"{name}: {k!r} needs whole numbers of the shape (n, {_TYPES[k]}), not {c.dtype} {c.shape}")
        if c.size and not 0 <= c.min() <= c.max() < len(X):
            raise ValueError(f"{name}: {k!r} has the node {c.min() if c.min() < 0 else c.max()}, but the {len(X)} nodes are numbered from 0 to {len(X) - 1}")
        out[k] = c
    return X, out


def measure(X, cells):
    r"""Length, area or volume of finite elements.

    Parameters
    ----------
    X : numpy.ndarray
        Node coordinates, shape (n_nodes, 3).
    cells : dict
        Elements ``{type: connectivity}``.

    Returns
    -------
    float
        Sum over all elements. Inverted solid elements count as negative.

    See Also
    --------
    quality
    sizes : Element by element.

    Notes
    -----
    Every element is integrated with its own shape functions,

    .. math::

        \sum_g w_g \, |J(\xi_g)|, \qquad J = \sum_a X_a \, \frac{\partial N_a}{\partial \xi} .

    For solids :math:`|J|` is the determinant, for surfaces the norm of the cross product of the two columns, and for lines the
    norm of the column. The Gauss rules have three points per direction in lines, quadrilaterals and hexahedra, and six points
    in triangles, exact to degree 4 [1]_. Wedges combine both. Tetrahedra use a collapsed product rule with 64 points.

    References
    ----------
    .. [1] D. A. Dunavant, "High degree efficient symmetrical Gaussian quadrature rules for the triangle", *International
       Journal for Numerical Methods in Engineering* 21(6), 1129-1148, 1985. doi:10.1002/nme.1620210612

    Examples
    --------
    >>> import numpy as np
    >>> from structcad.elements import measure
    >>> X = np.array([[0., 0, 0], [2, 0, 0], [2, 1, 0], [0, 1, 0]])
    >>> print(round(measure(X, {"quad4": np.array([[0, 1, 2, 3]])}), 9))
    2.0
    """
    X, cells = _checked(X, cells, "measure")
    t = 0.0
    for k, c in cells.items():
        p, w = _rule(k.rstrip("0123456789"))
        t += float((_jac(k, X, c, p) * w).sum())
    return t


def _slope(J):
    """Derivative of the determinant, area or length with respect to the entries of the Jacobian matrices, shape (..., 3, d) as they have."""
    if J.shape[-1] == 3:
        return np.stack([np.cross(J[..., 1], J[..., 2]), np.cross(J[..., 2], J[..., 0]), np.cross(J[..., 0], J[..., 1])], -1)
    if J.shape[-1] == 2:
        n = np.cross(J[..., 0], J[..., 1])
        n = n / np.linalg.norm(n, axis=-1)[..., None]
        return np.stack([np.cross(J[..., 1], n), np.cross(n, J[..., 0])], -1)
    return J / np.linalg.norm(J, axis=-2)[..., None, :]


def sizes(X, cells, dX=None):
    r"""Length, area or volume of every finite element, also of quadratic ones.

    Parameters
    ----------
    X : numpy.ndarray
        Node coordinates, shape (n_nodes, 3).
    cells : dict
        Elements ``{type: connectivity}``.
    dX : numpy.ndarray, optional
        Derivatives of the coordinates, shape (n_nodes, 3, n_params), e.g. from :meth:`structcad.mesh.FEMesh.jacobian`.

    Returns
    -------
    dict
        ``{type: sizes}``, arrays of shape (n_elements,) in the order of the connectivity. Inverted solid elements have a negative volume.
    dict
        Only with `dX`: ``{type: derivatives}``, arrays of shape (n_elements, n_params).

    Raises
    ------
    ValueError
        If `dX` does not have three derivatives for every node, a type of element is unknown, or a node does not exist.

    See Also
    --------
    measure : Their sum.
    structcad.mesh.FEMesh.sizes : The same for a mesh.
    structcad.deformed.measure_gradient : Derivative of the sum with respect to the nodes.

    Notes
    -----
    The size of the element :math:`e` is the Gauss sum of :func:`measure`, and its derivative

    .. math::

        \frac{\partial V_e}{\partial p} = \sum_g w_g \sum_{a,k} \frac{\partial |J|}{\partial J_k} \cdot \frac{\partial X_a}{\partial p} \, \frac{\partial N_a}{\partial \xi_k}

    is the exact derivative of this sum. A surface or line element of the size zero has no derivative: it is nan.

    Examples
    --------
    >>> import numpy as np
    >>> from structcad.elements import sizes
    >>> X = np.array([[0., 0, 0], [2, 0, 0], [2, 1, 0], [0, 1, 0], [3, 0, 0]])
    >>> sizes(X, {"tri3": np.array([[1, 4, 2]]), "quad4": np.array([[0, 1, 2, 3]])})["quad4"].round(9).tolist()
    [2.0]
    """
    X, cells = _checked(X, cells, "sizes")
    if dX is not None:
        dX = np.asarray(dX, float)
        if dX.ndim != 3 or dX.shape[:2] != (len(X), 3):
            raise ValueError(f"sizes: dX must have the shape ({len(X)}, 3, n_params), not {dX.shape}")
    S, D = {}, {}
    for k, c in cells.items():
        p, w = _rule(k.rstrip("0123456789"))
        S[k] = _jac(k, X, c, p) @ w
        if dX is not None:
            dN = _dN(k, p)
            with np.errstate(invalid="ignore", divide="ignore"):
                g = np.einsum("q,eqik,qak->eai", w, _slope(np.einsum("qak,eai->eqik", dN, X[c])), dN)
            D[k] = np.stack([np.einsum("eai,eai->e", g, dX[c, :, j]) for j in range(dX.shape[2])], -1) if dX.shape[2] else np.zeros((len(c), 0))
    return S if dX is None else (S, D)


_FACES = {"tri": ((0, 1), (1, 2), (2, 0)), "quad": ((0, 1), (1, 2), (2, 3), (3, 0)), "tet": ((0, 1, 2), (0, 1, 3), (1, 2, 3), (0, 2, 3)),
          "hex": ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)),
          "wedge": ((0, 1, 2), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)), "pyramid": ((0, 1, 2, 3), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4))}


def heights(X, cells):
    r"""Smallest height of every element.

    Parameters
    ----------
    X : numpy.ndarray
        Node coordinates, shape (n_nodes, 3).
    cells : dict
        Elements ``{type: connectivity}``.

    Returns
    -------
    dict
        ``{type: heights}`` in the order of the connectivity, in the unit of the coordinates.

    See Also
    --------
    sizes : Length, area or volume.
    quality : Angles and Jacobians.

    Notes
    -----
    The height is the smallest distance of a corner node from a side of the element, in solids from a face, that it does not lie on: from the straight line or from the plane parallel to both diagonals
    through the mean of its nodes. For lines it is the length. Nodes in the middle of sides are not used. In explicit dynamics the stable time step is about :math:`h_\mathrm{min} / c`, where
    :math:`c` is the speed of sound, so that the element with the smallest height sets it for the whole model.

    Examples
    --------
    >>> import numpy as np
    >>> from structcad.elements import heights
    >>> X = np.array([(0, 0, 0), (3, 0, 0), (3, 4, 0), (0, 4, 0)], float)
    >>> heights(X, {"quad4": np.array([(0, 1, 2, 3)]), "tri3": np.array([(0, 1, 2)])})
    {'quad4': array([3.]), 'tri3': array([2.4])}
    """
    out = {}
    for k, c in cells.items():
        kind = _poly(k)[0]
        if kind == "line":
            out[k] = np.linalg.norm(X[c[:, 1]] - X[c[:, 0]], axis=1)
            continue
        F, n = _FACES[kind], 1 + max(max(f) for f in _FACES[kind])
        P, r = X[c[:, :n]], np.full(len(c), np.inf)
        for f in F:
            Q = P[:, f]
            o = Q.mean(1)
            t = Q[:, 1] - Q[:, 0] if len(f) == 2 else np.cross(Q[:, 1] - Q[:, 0], Q[:, 2] - Q[:, 0]) if len(f) == 3 else np.cross(Q[:, 2] - Q[:, 0], Q[:, 3] - Q[:, 1])
            t = t / np.maximum(np.linalg.norm(t, axis=1), 1e-300)[:, None]
            for i in set(range(n)) - set(f):
                d = P[:, i] - o
                r = np.minimum(r, np.linalg.norm(np.cross(d, t), axis=1) if len(f) == 2 else np.abs((d * t).sum(1)))
        out[k] = r
    return out


def _signs(X, c, N, T, normals, faces):
    """Side of the surface to which elements point, 1 or -1, at every evaluation point."""
    s, a = np.ones(T.shape[:2]), 0
    for f, m in faces:
        e = c[a:a + m]
        ids, at = np.unique(e, return_inverse=True)
        n = normals(f, X[ids], True)[at.reshape(e.shape)]
        k = np.einsum("an,eni->eai", N, n)
        # normals of the nodes that differ little are interpolated; at a pole (0) and on coarse meshes the surface is asked at the points themselves
        l = np.nonzero(np.einsum("eni,emi->enm", n, n).min((1, 2)) < 0.7)[0]
        if len(l):
            q = normals(f, np.einsum("an,eni->eai", N, X[e[l]]).reshape(-1, 3)).reshape(len(l), -1, 3)
            k[l] = np.where((q != 0).any(2)[..., None], q, k[l])
        s[a:a + m] = np.where(np.einsum("eai,eai->ea", T[a:a + m], k) < 0, -1, 1)
        a += m
    return s


def quality(X, cells, normals=None):
    r"""Shape quality of finite elements.

    Parameters
    ----------
    X : numpy.ndarray
        Node coordinates, shape (n_nodes, 3).
    cells : dict
        Elements ``{type: connectivity}``.
    normals : dict, optional
        Exact normals of the surface for elements of surfaces, as :meth:`structcad.mesh.FEMesh.quality` gives them:
        ``{type: (function, faces)}``. The function returns the normals at points of a face; the list ``faces`` holds the number of
        the face and its number of elements, in the order of the connectivity. By default the side of the elements is not known.

    Returns
    -------
    dict
        For every type a dict with

        - ``n``: number of elements;
        - ``min_jacobian_ratio``: smallest ratio of an element, 1 for a constant Jacobian;
        - ``inverted``: number of elements whose Jacobian is not positive everywhere;
        - ``min_angle``, ``max_angle`` and ``mean_min_angle``: corner angles of triangles and quadrilaterals, in degrees, and
          the mean of the smallest angle of each element;
        - ``min_dihedral`` and ``max_dihedral``: angles between the faces of tetrahedra, in degrees.

    See Also
    --------
    measure

    Notes
    -----
    The Jacobian ratio of an element is :math:`\min |J| / \max |J|` over its nodes and integration points. The angles are those
    of the straight-sided elements through the corner nodes. In elements of surfaces :math:`J` is the area of the normal
    :math:`x_\xi \times x_\eta`, negative where this vector points against the exact normal of the surface. Without ``normals``, and
    in elements of lines, it is a norm and never negative, so elements that are folded over are not counted as inverted.

    An element whose corners lie on one point or on one line has the Jacobian 0 everywhere. It counts as inverted with the ratio 0; angles between sides of the length zero are nan.
    """
    X, cells = _checked(X, cells, "quality")
    out = {}
    for k, c in cells.items():
        if not len(c):
            continue
        kind, nodes, _ = _poly(k)
        pts = np.vstack([nodes, _rule(kind)[0]])
        J = _jac(k, X, c, pts)
        if normals and k in normals:
            D = np.einsum("ank,eni->eaik", _dN(k, pts), X[c])
            J = J * _signs(X, c, _N(k, pts), np.cross(D[..., 0], D[..., 1]), *normals[k])
        big = np.abs(J).max(1)
        r = {"n": len(c), "min_jacobian_ratio": float((J.min(1) / np.where(big > 0, big, 1)).min()), "inverted": int((J.min(1) <= 0).sum())}
        if kind in ("tri", "quad"):
            n = 3 if kind == "tri" else 4
            A = []
            for i in range(n):
                a, b = X[c[:, (i + 1) % n]] - X[c[:, i]], X[c[:, (i - 1) % n]] - X[c[:, i]]
                with np.errstate(invalid="ignore", divide="ignore"):
                    A.append(np.degrees(np.arccos(np.clip((a * b).sum(1) / np.linalg.norm(a, axis=1) / np.linalg.norm(b, axis=1), -1, 1))))
            r["min_angle"], r["max_angle"] = float(np.min(A)), float(np.max(A))
            r["mean_min_angle"] = float(np.min(A, axis=0).mean())
        if kind == "tet":
            f = [np.cross(X[c[:, a]] - X[c[:, d]], X[c[:, b]] - X[c[:, d]]) for a, b, d in ((1, 3, 2), (0, 2, 3), (0, 3, 1), (0, 1, 2))]
            with np.errstate(invalid="ignore", divide="ignore"):
                f = [q / np.linalg.norm(q, axis=1)[:, None] for q in f]
            A = [np.degrees(np.arccos(np.clip(-(f[i] * f[j]).sum(1), -1, 1))) for i in range(4) for j in range(i)]
            r["min_dihedral"], r["max_dihedral"] = float(np.min(A)), float(np.max(A))
        out[k] = r
    return out
