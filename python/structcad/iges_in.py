"""IGES import: solids (type 186) and trimmed surfaces (types 143 and 144), which are sewn into sheets and solids.

Use :meth:`structcad.api.Model.read_iges`. The result is a :class:`structcad.step_in.Brep`, with the data described in
:mod:`structcad.step_in`. Type numbers are those of the IGES entities.

Notes
-----
A file of trimmed surfaces has no topology: every face has its own outline. The ends of the outlines that are closer than a
tolerance become one vertex, outlines are divided at the vertices of others, and pieces that run close to each other
become one edge (:func:`sew`). A shell in which every edge joins two faces is closed and becomes a solid, one inside
another a cavity.
"""
import re
from math import cos, pi, sin, sqrt, tan
import numpy as np
from . import _core
from .step_in import (_LENGTH, Brep, _arc_nurbs, _clamped, _curve_h, _insert, _nurbs_curve, _nurbs_surface, _unit, extrusion, finished,
                      offset_surface, revolution, simple_surface)
_UNIT = {1: 25.4, 2: 1.0, 4: 304.8, 5: 1609344.0, 6: 1000.0, 7: 1e6, 8: 0.0254, 9: 1e-3, 10: 10.0, 11: 25.4e-6}
_EPS = 1e-8                                                 # rounding of directions: files carry about 10 digits


# ---------------------------------------------------------------- the file
_HOLLERITH = re.compile(r"(\d+)H")


def _tokens(s, sep, end):
    """Fields of a free-format record; Hollerith strings (5Habcde) may contain the delimiters."""
    if "H" not in s and s:
        return [q.strip() for q in s.split(end, 1)[0].split(sep)]
    out, i, n = [], 0, len(s)
    while i < n:
        while i < n and s[i] == " ":
            i += 1
        m = _HOLLERITH.match(s, i)
        if m:
            j = m.end() + int(m.group(1))
            out.append(s[m.end():j])
            while j < n and s[j] not in (sep, end):
                j += 1
        else:
            j = i
            while j < n and s[j] not in (sep, end):
                j += 1
            out.append(s[i:j].strip())
        if j >= n or s[j] == end:
            break
        i = j + 1
        if i >= n:
            out.append("")
    return out


class _Damaged(ValueError):
    """A value that cannot be read; :func:`_reading` says where it is."""


def _num(s):
    try:
        return float(s.replace("D", "E").replace("d", "e")) if s else 0.0
    except ValueError:
        raise _Damaged(f"{s[:40]!r} is not a number") from None


def _whole(s, what):
    try:
        return int(s or 0)
    except ValueError:
        raise _Damaged(f"{s[:40]!r} is no {what}") from None


def _reading(s, f):
    """Result of f(); what goes wrong in it because of the content of the file is said with the entity that the reader `s` was at, in words that do not need the code of the reader."""
    try:
        return f()
    except (ValueError, IndexError, KeyError, TypeError, AttributeError, ArithmeticError, RecursionError, np.linalg.LinAlgError) as e:
        said = str(e)
        if not isinstance(e, _Damaged) and isinstance(e, ValueError) and said.startswith(("IGES:", "not an IGES", "unknown unit")):
            raise
        t = s.D[s.at]["t"] if s.at in s.D else None
        place = f" at entity {s.at}" + (f" (type {t})" if t is not None else "") if s.at is not None else ""
        why = said if isinstance(e, _Damaged) else said[6:] if said.startswith("STEP:") else "its numbers do not fit together, or some are missing"
        raise ValueError(f"IGES: the file is damaged{place}: {why}") from e


def _header(g, units):
    """Delimiters of fields and of records, unit in mm, factor of lengths, and resolution, from the global section."""
    sep = g[2] if g[:2] == "1H" else ","
    rest = g[4:] if g[:2] == "1H" else g[1:]
    end = rest[2] if rest[:2] == "1H" else ";"
    G = _tokens(g[:3] + sep + (g[4:7] if rest[:2] == "1H" else "") + g[7 if rest[:2] == "1H" else 4:], sep, end) if g[:2] == "1H" else _tokens(g, sep, end)
    G += [""] * (26 - len(G))
    unit = _UNIT.get(int(_num(G[13]) or 1))
    if unit is None:
        unit = {"MM": 1.0, "IN": 25.4, "INCH": 25.4, "FT": 304.8, "M": 1000.0, "CM": 10.0, "UM": 1e-3, "KM": 1e6, "MIL": .0254, "MI": 1609344.0}.get(G[14].strip().upper(), 1.0)
    L = unit / _LENGTH[units] / (_num(G[12]) or 1.0)
    return sep, end, unit, L, _num(G[18]) * L


class Piece:
    """Part of a curve between two parameters.

    Parameters
    ----------
    c : dict
        Curve, see the notes of :mod:`structcad.step_in`.
    t0, t1 : float
        Parameters of the start and the end; ``t1 < t0`` runs against the curve. The parameter is the length for a line, the
        angle in radians for an ellipse, and the knot parameter for a spline.
    """

    __slots__ = ("c", "t0", "t1")

    def __init__(self, c, t0, t1):
        self.c, self.t0, self.t1 = c, t0, t1

    def point_at(self, f):
        """Points at fractions of the parameter range.

        Parameters
        ----------
        f : float or array_like
            Fractions, 0 at the start and 1 at the end.

        Returns
        -------
        numpy.ndarray
            Points, shape (n, 3).
        """
        return point(self.c, self.t0 + (self.t1 - self.t0) * np.atleast_1d(np.asarray(f, float)))

    def back(self):
        """Reverse the piece.

        Returns
        -------
        Piece
            The same part, run the other way.
        """
        return Piece(self.c, self.t1, self.t0)

    def ends(self):
        """Start and end.

        Returns
        -------
        numpy.ndarray
            Points, shape (2, 3).
        """
        return self.point_at([0.0, 1.0])


def point(c, t):
    """Points of a curve.

    Parameters
    ----------
    c : dict or callable
        Curve, see the notes of :mod:`structcad.step_in`, or a function of `t` (edges of a model that is healed).
    t : numpy.ndarray
        Parameters, shape (n,), as in :class:`Piece`.

    Returns
    -------
    numpy.ndarray
        Points, shape (n, 3).

    Notes
    -----
    Splines are evaluated with their basis functions in homogeneous coordinates [1]_. The homogeneous points are kept in the
    curve for later calls.

    References
    ----------
    .. [1] L. Piegl and W. Tiller, *The NURBS Book*, 2nd ed., Springer, 1997. doi:10.1007/978-3-642-59223-2
    """
    if callable(c):
        return c(t)
    if c["type"] == "line":
        return np.asarray(c["o"]) + t[:, None] * np.asarray(c["ex"])
    if c["type"] == "ellipse":
        return np.asarray(c["o"]) + np.cos(t)[:, None] * c["a"] * np.asarray(c["ex"]) + np.sin(t)[:, None] * c["b"] * np.asarray(c["ey"])
    if "_h" not in c:
        c["_h"] = _curve_h(c)
    return _core.spline_points(*c["_h"], t)


def nearest(q, X, F, G):
    """Point of a piece next to a given point.

    Parameters
    ----------
    q : Piece
        Piece.
    X : numpy.ndarray
        Point, shape (3,).
    F : numpy.ndarray
        Fractions of samples of the piece, shape (n,).
    G : numpy.ndarray
        Points at ``F``, shape (n, 3).

    Returns
    -------
    f : float
        Fraction of the nearest point.
    d : float
        Distance.

    Notes
    -----
    The search starts around the nearest sample and repeats 12 times a grid of nine points over the two intervals next to the
    best one. It needs no derivatives, so it also works at kinks. It finds the nearest point only if the samples are dense
    enough to find the right part of the curve.

    Examples
    --------
    >>> import numpy as np
    >>> from structcad.iges_in import Piece, nearest
    >>> q = Piece(dict(type="line", o=[0, 0, 0], ex=[1, 0, 0]), 0.0, 2.0)
    >>> F = np.linspace(0, 1, 9)
    >>> f, d = nearest(q, np.array([0.5, 1.0, 0.0]), F, q.point_at(F))
    >>> print(round(float(f), 6), round(d, 6))
    0.25 1.0
    """
    i = int(np.argmin(((G - X)**2).sum(1)))
    a, b = F[max(0, i - 1)], F[min(len(F) - 1, i + 1)]
    for _ in range(12):                                     # shrinking grid: works at kinks too
        f = np.linspace(a, b, 9)
        d = ((q.point_at(f) - X)**2).sum(1)
        i = int(np.argmin(d))
        a, b = f[max(0, i - 1)], f[min(8, i + 1)]
    return f[i], sqrt(d[i])


def _closed(H):
    """Ends of a net that meet, or shrink to a point, but for the rounding of the file."""
    X = H[..., :3] / H[..., 3:]
    e = 1e-5 * np.linalg.norm(np.ptp(X.reshape(-1, 3), axis=0))
    w = abs(H[0, ..., 3] - H[-1, ..., 3]).max() < 1e-6 * abs(H[..., 3]).max()
    if w and np.linalg.norm(X[0] - X[-1], axis=-1).max() < e:
        H = H.copy()
        H[0] = H[-1] = (H[0] + H[-1]) / 2
    if H.ndim == 3:
        for i in (0, -1):
            if 0 < np.linalg.norm(np.ptp(X[i], axis=0)) < e:
                H = H.copy()
                H[i, :, :3] = X[i].mean(0) * H[i, :, 3:]
    return H


def _rounded(p, K, H):
    """Knots on [0, 1] without the rounding of the file, so that the edges and surfaces of one spline get the same ones."""
    p, K, H = p, *_clamped(p, K, H)
    R = np.round(K, 9)
    return (p, R, H) if len(np.unique(R)) == len(np.unique(K)) else (p, K, H)


def _part(p, K, H, a, b):
    """The part [a, b] of a spline, on the knots of the file."""
    K = np.asarray(K, float)
    lo, hi = K[p], K[len(H)]
    e = 1e-9 * (hi - lo)
    a, b = max(a, lo), min(b, hi)
    for k in K:
        a, b = (k if abs(k - a) < e else a), (k if abs(k - b) < e else b)
    if K[p] != a or K[0] != a:                              # splines need not be clamped at their ends
        K, H = _insert(p, K, H, a)
    if K[len(H)] != b or K[-1] != b:
        K, H = _insert(p, K, H, b)
    i, j = int(np.searchsorted(K, a, "right")) - 1 - p, int(np.searchsorted(K, b, "left")) - 1
    H, K = H[i:j + 1], np.r_[[a] * (p + 1), K[(K > a) & (K < b)], [b] * (p + 1)]
    return p, K, H


def _bezier_power(n):
    """Bezier ordinates of 1, s, .., s^n on [0, 1]: row = control point."""
    from math import comb
    return np.array([[comb(i, k) / comb(n, k) if i >= k else 0.0 for k in range(n + 1)] for i in range(n + 1)])


class Iges:
    """Reader of one IGES file.

    The methods follow the entities of the file. Arguments called ``i`` are entity numbers, the sequence numbers in the directory.

    Parameters
    ----------
    text : str
        Content of the file.
    units : {"mm", "cm", "m", "um", "in", "ft"}, optional
        Unit of the result, ``"mm"`` by default.

    Attributes
    ----------
    D : dict
        Directory entries by entity number.
    B : Brep
        Result.
    L : float
        Factor from the lengths in the file to those of the result, with the model scale of the file.
    tol : float
        Resolution stated in the file, in the unit of the result.
    M : numpy.ndarray
        Placement of the subfigure being read, shape (4, 4).
    miss : float
        Largest distance of a vertex from its edge found so far.

    Raises
    ------
    ValueError
        If the unit is unknown or if the text is not in the fixed ASCII format.

    See Also
    --------
    read_iges
    """

    def __init__(self, text, units="mm"):
        if units not in _LENGTH:
            raise ValueError(f"unknown unit {units!r}")
        self.D, self.at = {}, None                          # at: the entity asked for last, for messages
        _reading(self, lambda: self._sections(text, units))

    def _sections(self, text, units):
        sec = {k: [] for k in "SGDPT"}
        for l in text.splitlines():
            l = l.ljust(80)
            if l[72] in sec and l[73:80].strip().isdigit():
                sec[l[72]].append(l)
        if not sec["G"] or not sec["D"] or not sec["P"]:
            raise ValueError("not an IGES file in fixed ASCII format")
        g = "".join(l[:72] for l in sec["G"])
        sep, end, self.unit, self.L, self.tol = _header(g, units)
        P = {}
        for l in sec["P"]:
            P.setdefault(_whole(l[64:72].strip(), "number of an entity (columns 65 to 72 of the parameters)"), []).append(l[:64])
        self._p, self.sep, self.end = {k: "".join(v) for k, v in P.items()}, sep, end
        for a, b in zip(sec["D"][::2], sec["D"][1::2]):
            f = [a[8 * i:8 * i + 8].strip() for i in range(9)]
            h = [b[8 * i:8 * i + 8].strip() for i in range(9)]
            st = a[64:72].replace(" ", "0")
            self.at = int(a[73:80])
            self.D[self.at] = dict(t=_whole(f[0], "type of an entity"), m=_whole(f[6], "number of a transformation"), blank=st[:2] == "01", sub=st[2:4], use=st[4:6], form=_whole(h[4], "form of an entity"), label=h[7], no=h[8])
        self.B, self.par, self.miss = Brep(), {}, 0.0              # miss: largest distance of a vertex from its edge
        self.M = np.eye(4)                                  # placement of the subfigure being read

    # -- parameters
    def e(self, i):
        """Directory entry and parameters of an entity.

        Parameters
        ----------
        i : int
            Entity number.

        Returns
        -------
        d : dict
            Directory entry: type ``t``, transformation ``m``, ``form``, ``label``, and flags of the status.
        a : list of str
            Parameters as text, without the type.

        Raises
        ------
        ValueError
            If the entity is missing.
        """
        i = self.at = int(i)
        if i not in self.par:
            if i not in self.D or i not in self._p:
                raise ValueError(f"IGES: entity {i} is missing")
            self.par[i] = _tokens(self._p[i], self.sep, self.end)[1:]
        return self.D[i], self.par[i]

    def f(self, a):
        """Convert parameters to numbers.

        Parameters
        ----------
        a : list of str
            Parameters; empty ones count as 0.

        Returns
        -------
        numpy.ndarray
            Numbers.
        """
        return np.array([_num(q) for q in a])

    def i(self, a, k):
        """One parameter as an integer.

        Parameters
        ----------
        a : list of str
            Parameters.
        k : int
            Position in the list.

        Returns
        -------
        int
            Value; 0 if it is missing.

        Raises
        ------
        _Damaged
            If it is no number, or too large.
        """
        x = _num(a[k]) if k < len(a) else 0.0
        if not abs(x) < 1e15:
            raise _Damaged(f"{a[k][:40]!r} is no whole number")
        return int(x)

    def count(self, a, k):
        """Length of a list of entities, not more than the parameters there are: a damaged number must not start an endless loop.

        Parameters
        ----------
        a : list of str
            Parameters.
        k : int
            Position of the length in the list.

        Returns
        -------
        int
            Length.
        """
        return min(self.i(a, k), len(a))

    def matrix(self, i):
        r"""Product of a chain of transformations (type 124).

        Parameters
        ----------
        i : int
            Entity number of the first transformation, 0 for none.

        Returns
        -------
        numpy.ndarray
            Homogeneous matrix in the lengths of the file, shape (4, 4).

        Raises
        ------
        ValueError
            If a transformation is missing or refers to itself.

        Notes
        -----
        The rotations carry the rounding of the file. Each is replaced by the nearest orthogonal matrix :math:`U V^T` of its singular
        value decomposition :math:`U \Sigma V^T`.
        """
        T, seen = np.eye(4), set()
        while i:
            if i in seen:
                raise ValueError(f"IGES: the transformation {i} refers to itself")
            seen.add(i)
            d, a = self.e(i)
            q = np.eye(4)
            q[:3] = self.f(a[:12]).reshape(3, 4)
            U, _, V = np.linalg.svd(q[:3, :3])              # rotations carry the rounding of the file
            q[:3, :3] = U @ V
            T, i = q @ T, d["m"]
        return T

    def place(self, d, flat=False):
        """Functions that move points and directions of an entity to the result.

        Parameters
        ----------
        d : dict
            Directory entry.
        flat : bool, optional
            True for curves in the parameter plane of a surface: only the transformation of the entity is applied. False by
            default.

        Returns
        -------
        P, V : callable
            Functions for points and for directions, on arrays of shape (..., 3).
        """
        T = self.matrix(d["m"])
        if flat:
            return lambda X: np.asarray(X, float) @ T[:3, :3].T + T[:3, 3], lambda V: np.asarray(V, float) @ T[:3, :3].T
        M = self.M @ np.diag([self.L] * 3 + [1.0]) @ T
        s = abs(np.linalg.det(M[:3, :3]))**(1 / 3)
        self.scale = s
        return lambda X: np.asarray(X, float) @ M[:3, :3].T + M[:3, 3], lambda V: np.asarray(V, float) @ M[:3, :3].T / s

    def inside(self, d):
        """Apply the transformation of an entity to the parts it is made of.

        Parameters
        ----------
        d : dict
            Directory entry.

        Returns
        -------
        numpy.ndarray
            The placement ``M`` before, to be restored by the caller.
        """
        old = self.M
        if d["m"]:
            S = np.diag([self.L] * 3 + [1.0])
            self.M = old @ S @ self.matrix(d["m"]) @ np.linalg.inv(S)
        return old

    def name(self, i, n):
        """Names of an entity: the label of the directory entry and the name property (type 406, form 15).

        Parameters
        ----------
        i : int
            Entity number.
        n : int
            Number of its own parameters, after which the properties are listed.

        Returns
        -------
        list of str
            Names.
        """
        d, a = self.e(i)
        out = [d["label"]] if d["label"] else []
        k = n + 1 + self.i(a, n)
        for j in range(self.count(a, k)):
            q = self.i(a, k + 1 + j)
            if q in self.D and self.D[q]["t"] == 406 and self.D[q]["form"] == 15:
                out.append(self.e(q)[1][1])
        return list(dict.fromkeys(q.replace(",", " ").strip() for q in out if q.strip()))

    # -- curves
    def curve(self, i, flat=False):
        """Read a curve.

        Parameters
        ----------
        i : int
            Entity number of a line, an arc, a conic, a polyline, a spline or a composite curve.
        flat : bool, optional
            True for a curve in the parameter plane of a surface, in the numbers of the file. False by default.

        Returns
        -------
        list of Piece
            Pieces in the order of the curve; empty if its length is zero.

        Raises
        ------
        ValueError
            If the type of curve is not supported.
        """
        d, a = self.e(i)
        P, V = self.place(d, flat)
        s = 1.0 if flat else self.scale
        t = d["t"]
        if t == 102:
            old, out = self.inside(d), []
            for q in a[1:1 + self.i(a, 0)]:
                out += self.curve(q, flat)
            self.M = old
            return out
        if t == 110:
            X = P(self.f(a[:6]).reshape(2, 3))
            n = np.linalg.norm(X[1] - X[0])
            return [Piece(dict(type="line", o=X[0].tolist(), ex=((X[1] - X[0]) / n).tolist()), 0.0, n)] if n > 0 else []
        if t == 100:
            z, x1, y1, x2, y2, x3, y3 = self.f(a[:7])
            r = np.hypot(x2 - x1, y2 - y1)
            t0, t1 = np.arctan2(y2 - y1, x2 - x1), np.arctan2(y3 - y1, x3 - x1)
            if r == 0:
                return []
            if np.hypot(x3 - x2, y3 - y2) < 1e-9 * max(r, abs(x1), abs(y1)):
                t1 = t0
            while t1 <= t0 + 1e-12:
                t1 += 2 * pi
            return [Piece(dict(type="ellipse", o=P([x1, y1, z]).tolist(), ex=V([1, 0, 0]).tolist(), ey=V([0, 1, 0]).tolist(), a=r * s, b=r * s), t0, t1)]
        if t == 104:
            return self.conic(a, d, P, V, s)
        if t == 106 and d["form"] in (1, 2, 3, 11, 12, 13, 63):
            n = self.i(a, 1)
            k = self.i(a, 0)
            X = self.f(a[3:3 + 2 * n]).reshape(-1, 2) if k == 1 else self.f(a[2:2 + (3 if k == 2 else 6) * n]).reshape(n, -1)[:, :3]
            if k == 1:
                X = np.c_[X, np.full(n, _num(a[2]))]
            X = P(X)
            return [Piece(dict(type="line", o=u.tolist(), ex=_unit(v - u).tolist()), 0.0, np.linalg.norm(v - u)) for u, v in zip(X, X[1:]) if np.linalg.norm(v - u) > 0]
        if t == 126:
            k, p = self.i(a, 0), self.i(a, 1)
            n = k + 1
            q = 6
            K = self.f(a[q:q + n + p + 1])
            q += n + p + 1
            w = self.f(a[q:q + n])
            q += n
            X = P(self.f(a[q:q + 3 * n]).reshape(-1, 3))
            q += 3 * n
            v0, v1 = (_num(a[q]), _num(a[q + 1])) if q + 1 < len(a) else (K[p], K[n])
            p, K, H = _part(p, K, np.c_[X * w[:, None], w], v0, v1)
            p, K, H = _rounded(p, K, H)
            return self.whole(_nurbs_curve(p, K, _closed(H)))
        if t == 112:
            n = self.i(a, 3)
            T = self.f(a[4:5 + n])
            C = self.f(a[5 + n:5 + n + 12 * n]).reshape(n, 3, 4)
            H, h = [], np.diff(T)
            for c, u in zip(C, h):
                H += list(P(_bezier_power(3) @ (c * u**np.arange(4)).T))[0 if not H else 1:]
            T = (T - T[0]) / (T[-1] - T[0])
            return self.whole(_nurbs_curve(3, np.r_[0, np.repeat(T, 3), 1], np.c_[np.array(H), np.ones(len(H))]))
        raise ValueError(f"IGES: curves of type {t} are not supported yet")

    def whole(self, c):
        """Piece that covers a whole spline.

        Parameters
        ----------
        c : dict
            Spline.

        Returns
        -------
        list of Piece
            One piece.
        """
        return [Piece(c, 0.0, 1.0)]

    def conic(self, a, d, P, V, s):
        """Read a conic arc (type 104).

        Parameters
        ----------
        a : list of str
            Parameters: coefficients A to F, height, start and end.
        d : dict
            Directory entry.
        P, V : callable
            Functions of :meth:`place`.
        s : float
            Scale of lengths.

        Returns
        -------
        list of Piece
            One piece: an ellipse, or a rational quadratic spline for a hyperbola or a parabola.

        Notes
        -----
        The conic :math:`A x^2 + B x y + C y^2 + D x + E y + F = 0` is brought to its principal axes by the eigenvectors of its
        quadratic part. The signs of the eigenvalues tell its kind: equal for an ellipse, different for a hyperbola, one of them
        zero for a parabola.
        """
        A, B, C, D, E, F, z, x1, y1, x2, y2 = self.f(a[:11])
        Q, l = np.array([[A, B / 2], [B / 2, C]]), np.array([D, E]) / 2
        w, R = np.linalg.eigh(Q)
        if np.linalg.det(R) < 0:
            R[:, 1] *= -1
        X = np.array([[x1, y1], [x2, y2]])
        up = lambda q: np.r_[q, z]
        if min(abs(w)) > 1e-9 * max(abs(w)):
            o = -np.linalg.solve(Q, l)
            k = -(F + l @ o)                                # w0 x^2 + w1 y^2 = k in the principal frame
            if w[0] * w[1] > 0:                             # ellipse, counterclockwise from the first to the second point
                r = np.sqrt(k / w)
                t0, t1 = (np.arctan2(q[1] / r[1], q[0] / r[0]) for q in (X - o) @ R)
                if np.linalg.norm(X[1] - X[0]) < 1e-9 * max(r):
                    t1 = t0
                while t1 <= t0 + 1e-12:
                    t1 += 2 * pi
                return [Piece(dict(type="ellipse", o=P(up(o)).tolist(), ex=V(np.r_[R[:, 0], 0]).tolist(), ey=V(np.r_[R[:, 1], 0]).tolist(), a=r[0] * s, b=r[1] * s), t0, t1)]
            i = 0 if k / w[0] > 0 else 1                    # hyperbola: branch through the points
            x, y = R[:, i], R[:, 1 - i]
            if (X[0] - o) @ x < 0:
                x = -x
            ra, rb = sqrt(k / w[i]), sqrt(-k / w[1 - i])
            t0, t1 = (np.arcsinh((q - o) @ y / rb) for q in X)
            n = max(1, int(np.ceil(abs(t1 - t0) / 0.8)))
            h, H, K = (t1 - t0) / n, [], [0.0] * 3
            for j in range(2 * n + 1):
                t = t0 + j * h / 2
                g = np.cosh(h / 2) if j % 2 else 1.0
                H.append(np.r_[P(up(o + (x * ra * np.cosh(t) + y * rb * np.sinh(t)) / g)) * g, g])
            for j in range(1, n):
                K += [j / n] * 2
            return self.whole(_nurbs_curve(2, K + [1.0] * 3, np.array(H)))
        i = int(np.argmin(abs(w)))                          # parabola: tangents at the ends meet at the middle control point
        g = lambda q: Q @ q + l
        m = np.linalg.solve(np.array([g(X[0]), g(X[1])]), [g(X[0]) @ X[0], g(X[1]) @ X[1]])
        _ = i
        return self.whole(_nurbs_curve(2, [0.0] * 3 + [1.0] * 3, np.c_[P(np.array([up(X[0]), up(m), up(X[1])])), np.ones(3)]))

    # -- surfaces
    def surface(self, i, X):
        """Read a surface.

        Parameters
        ----------
        i : int
            Entity number.
        X : numpy.ndarray or None
            Points on the outline of the face, shape (n, 3), or None if it has none.

        Returns
        -------
        s : dict
            Surface, see the notes of :mod:`structcad.step_in`.
        up : bool
            True if its chart normal is that of the surface in the file.

        Raises
        ------
        ValueError
            If the type of surface is not supported, or if a torus cuts itself.
        """
        d, a = self.e(i)
        if d["m"] and d["t"] in (118, 120, 122, 140):       # made of other entities
            old = self.inside(d)
            try:
                return self._surface(i, X, dict(d, m=0), a)
            finally:
                self.M = old
        return self._surface(i, X, d, a)

    def _surface(self, i, X, d, a):
        P, V = self.place(d)
        s, t = self.scale, d["t"]
        flip = np.linalg.det(self.M[:3, :3]) * np.linalg.det(self.matrix(d["m"])[:3, :3]) < 0      # mirrored: normals of charts are made anew
        if t == 108:
            q = self.f(a[:4])
            n = np.linalg.norm(q[:3])
            z, o = V(q[:3] / n), P(q[:3] * q[3] / n**2)
            x = _unit(np.cross(z, [1.0, 0, 0] if abs(z[0]) < 0.6 else [0, 1.0, 0]))
            return simple_surface("plane", o, x, np.cross(z, x), z), True
        if t in (190, 192, 194, 196, 198):
            loc = P(self.f(self.e(a[0])[1][:3]))
            k = {190: (1, 2), 192: (1, 3), 194: (1, 4), 196: (2, 3), 198: (1, 4)}[t]
            vec = lambda j: _unit(V(self.f(self.e(a[j])[1][:3]))) if self.i(a, j) else None
            z, x = vec(k[0]), vec(k[1]) if d["form"] == 1 else None
            z = np.array([0, 0, 1.0]) if z is None else z
            x = _unit(np.cross(z, [1.0, 0, 0] if abs(z[0]) < 0.6 else [0, 1.0, 0])) if x is None else _unit(x - z * (x @ z))
            y = np.cross(z, x)
            if t == 190:
                return simple_surface("plane", loc, x, y, z), True
            if t == 192:
                return simple_surface("cone", loc, x, y, z, _num(a[2]) * s, 0.0), True
            if t == 194:
                return simple_surface("cone", loc, x, y, z, _num(a[2]) * s, tan(_num(a[3]) * pi / 180)), True
            if t == 196:
                return simple_surface("sphere", loc, x, y, z, _num(a[1]) * s), True
            if _num(a[2]) <= _num(a[3]):
                raise ValueError("IGES: tori that cut themselves are not supported")
            return simple_surface("torus", loc, x, y, z, _num(a[2]) * s, _num(a[3]) * s), True
        if t == 128:
            k1, k2, p, q = (self.i(a, j) for j in range(4))
            n, m, j = k1 + 1, k2 + 1, 9
            U = self.f(a[j:j + n + p + 1])
            j += n + p + 1
            W = self.f(a[j:j + m + q + 1])
            j += m + q + 1
            w = self.f(a[j:j + n * m]).reshape(m, n).T
            j += n * m
            G = P(self.f(a[j:j + 3 * n * m]).reshape(m, n, 3)).transpose(1, 0, 2)
            j += 3 * n * m
            r = self.f(a[j:j + 4]) if j + 3 < len(a) else [U[p], U[n], W[q], W[m]]
            H = np.concatenate([G * w[..., None], w[..., None]], 2)
            p, U, H = _part(p, U, H, r[0], r[1])
            p, U, H = _rounded(p, U, H)
            q, W, H = _part(q, W, H.transpose(1, 0, 2), r[2], r[3])
            q, W, H = _rounded(q, W, H)
            H = _closed(_closed(H).transpose(1, 0, 2)).transpose(1, 0, 2)
            return _nurbs_surface(p, U, q, W, H.transpose(1, 0, 2)), True
        if t == 114:
            m, n = self.i(a, 2), self.i(a, 3)
            U, W = self.f(a[4:5 + m]), self.f(a[5 + m:6 + m + n])
            C = self.f(a[6 + m + n:6 + m + n + 48 * (m + 1) * (n + 1)])
            G, Z = np.zeros((3 * m + 1, 3 * n + 1, 3)), _bezier_power(3)
            for u in range(m):
                for v in range(n):
                    c = C[48 * (u * (n + 1) + v):][:48].reshape(3, 4, 4)       # x, y, z; power of t; power of s
                    c = c * ((U[u + 1] - U[u])**np.arange(4))[None, None, :] * ((W[v + 1] - W[v])**np.arange(4))[None, :, None]
                    G[3 * u:3 * u + 4, 3 * v:3 * v + 4] = np.einsum("ia,jb,xba->ijx", Z, Z, c)
            k = lambda T: np.r_[0, np.repeat((T - T[0]) / (T[-1] - T[0]), 3), 1]
            return _nurbs_surface(3, k(U), 3, k(W), np.concatenate([P(G), np.ones(G.shape[:2] + (1,))], 2)), True
        if t == 122:
            q = self.curve(a[0])
            c, u = self.single(q)
            o = q[0].point_at(0.0)[0]
            v = P(self.f(a[1:4])) - o
            f, up = extrusion(c, v, X if X is not None else np.array([o, o + v]), _EPS)
            return f, (up == u) != flip
        if t == 120:
            l = self.curve(a[0])[0]
            c, u = self.single(self.curve(a[1]))
            o, e = l.ends()
            f, up = revolution(c, o, e - o, X if X is not None else self.single_points(self.curve(a[1]), o, e - o), _EPS)
            if up is None:                                  # sphere: the half that carries the meridian decides
                m = self.curve(a[1])[0].point_at(0.5)[0] - np.array(f["o"])
                z = _unit(e - o)
                r = m - z * (m @ z)
                up = np.cross(np.cross(c["ex"], c["ey"]), r) @ z > 0
            return f, ((not up) == u) != flip               # S_curve x S_angle
        if t == 118:
            A, C = self.single(self.curve(a[0])), self.single(self.curve(a[1]))
            H = [_curve_h(c, *b) for c, b in ((self.trimmed(self.curve(a[k]))) for k in (0, 1))]
            _ = A, C
            if self.i(a, 2):
                p, K, G = H[1]
                H[1] = p, (K[0] + K[-1] - K[::-1]), G[::-1]
            p, K, G0, G1 = _same_knots(*H)
            return _nurbs_surface(p, K, 1, [0.0, 0, 1, 1], np.stack([G0, G1], 1)), True
        if t == 140:
            f, up = self.surface(self.i(a, 4), X)
            d0 = V(self.f(a[:3]))
            h = _num(a[3]) * s * self.side(f, d0)
            if X is not None and h:                         # some programs write the sign the other way round: the outlines decide
                g = gap(f, X)
                if np.median(abs(g + h)) < 0.1 * np.median(abs(g - h)):
                    self.B.note("the side of an offset surface in the file contradicts its outlines; the outlines were followed")
                    h = -h
            return offset_surface(f, h), up
        raise ValueError(f"IGES: surfaces of type {t} are not supported yet")

    def single(self, q):
        """Curve behind a generatrix.

        Parameters
        ----------
        q : list of Piece
            Generatrix, one piece.

        Returns
        -------
        c : dict
            Curve.
        along : bool
            True if the piece runs along it.

        Raises
        ------
        ValueError
            If there are several pieces.
        """
        if len(q) == 1:
            return q[0].c, q[0].t1 > q[0].t0
        p = max(_curve_h(*self.trimmed([z])[:1], *self.trimmed([z])[1])[0] for z in q)      # joined pieces of one spline
        raise ValueError(f"IGES: generatrices made of several curves (degree {p}) are not supported yet")

    def trimmed(self, q):
        """Curve that covers just one piece.

        Parameters
        ----------
        q : list of Piece
            One piece.

        Returns
        -------
        c : dict
            Curve; an arc becomes a spline.
        span : tuple
            Range of the parameter for a line; not used for splines.

        Raises
        ------
        ValueError
            If there are several pieces.
        """
        z = q[0]
        c = z.c
        if len(q) != 1:
            raise ValueError("IGES: rulings between composite curves are not supported yet")
        if c["type"] == "ellipse":
            return _nurbs_curve(*_arc_nurbs(np.array(c["o"]), np.array(c["ex"]), np.array(c["ey"]), c["a"], c["b"], z.t0, z.t1)), (None, None)
        return c, (z.t0, z.t1)

    def single_points(self, q, o, z):
        """Sample points of a generatrix.

        Parameters
        ----------
        q : list of Piece
            Generatrix.
        o, z : numpy.ndarray
            Not used.

        Returns
        -------
        numpy.ndarray
            Nine points per piece, shape (n, 3).
        """
        return np.concatenate([p.point_at(np.linspace(0, 1, 9)) for p in q])

    def side(self, f, n):
        """Side of a surface to which a direction points.

        Parameters
        ----------
        f : dict
            Surface.
        n : numpy.ndarray
            Direction at the start of the chart, as offset surfaces give it.

        Returns
        -------
        int
            1 on the side of the chart normal, -1 on the other.
        """
        if f["type"] == "plane":
            return 1 if np.array(f["ez"]) @ n > 0 else -1
        if f["type"] != "nurbs":
            x, z = np.array(f["ex"]), np.array(f["ez"])
            return 1 if (x @ n if abs(x @ n) > 0.1 else z @ n) > 0 else -1
        C = np.array(f["cp"]).reshape(f["nu"], f["nv"], 3)
        for i, j in ((0, 0), (0, -1), (-1, 0), (-1, -1)):   # corner with a proper normal
            u, v = (C[1, j] - C[0, j] if i == 0 else C[-1, j] - C[-2, j]), (C[i, 1] - C[i, 0] if j == 0 else C[i, -1] - C[i, -2])
            m = np.cross(u, v)
            if np.linalg.norm(m) > 1e-9 * np.linalg.norm(u) * np.linalg.norm(v) and np.linalg.norm(u) * np.linalg.norm(v) > 0:
                return 1 if m @ n > 0 else -1
        return 1

    # -- natural outline of a surface, counterclockwise in its parameters
    def natural(self, i):
        """Natural outline of a surface without trimming curves.

        Parameters
        ----------
        i : int
            Entity number.

        Returns
        -------
        list of Piece
            Outline, counterclockwise in the parameters of the surface; empty for a sphere and a torus.

        Raises
        ------
        ValueError
            If the surface has no natural bounds, e.g. a plane.
        """
        d, a = self.e(i)
        if d["m"] and d["t"] in (118, 120, 122, 140):
            old = self.inside(d)
            try:
                return self._natural(i, dict(d, m=0), a)
            finally:
                self.M = old
        return self._natural(i, d, a)

    def _natural(self, i, d, a):
        t = d["t"]
        if t == 120:
            l, g = self.curve(a[0])[0], self.curve(a[1])
            o, e = l.ends()
            z, s0, s1 = _unit(e - o), _num(a[2]), _num(a[3])

            def turn(X, w):
                r = X - o
                return o + r * cos(w) + np.cross(z, r) * sin(w) + np.outer(r @ z, z).reshape(r.shape) * (1 - cos(w))

            def moved(p, w):
                c = dict(p.c)
                c.pop("_h", None)
                q = np.zeros(3)
                for k in ("ex", "ey"):
                    if k in c:
                        c[k] = (turn(o + np.array(c[k]), w) - turn(o + q, w)).tolist()
                if "o" in c:
                    c["o"] = turn(np.array(c["o"]), w).tolist()
                if "cp" in c:
                    c["cp"] = turn(np.array(c["cp"]), w).tolist()
                return Piece(c, p.t0, p.t1)

            def arc(X):
                h = (X - o) @ z
                r = X - o - h * z
                n = np.linalg.norm(r)
                return [] if n < 1e-9 * max(1e-300, np.linalg.norm(X - o)) else [Piece(dict(type="ellipse", o=(o + h * z).tolist(), ex=(r / n).tolist(), ey=np.cross(z, r / n).tolist(), a=n, b=n), s0, s1)]
            A, E = g[0].point_at(0.0)[0], g[-1].point_at(1.0)[0]
            return [moved(p, s0) for p in g] + arc(E) + [moved(p, s1).back() for p in g[::-1]] + [p.back() for p in arc(A)]
        s, up = self._surface(i, None, d, a)
        if s["type"] in ("sphere", "torus"):
            return []
        if t == 122:
            g = self.curve(a[0])
            P, _ = self.place(d)
            o = g[0].point_at(0.0)[0]
            v = P(self.f(a[1:4])) - o

            def shift(p):
                c = dict(p.c)
                c.pop("_h", None)
                if "o" in c:
                    c["o"] = (np.array(c["o"]) + v).tolist()
                if "cp" in c:
                    c["cp"] = (np.array(c["cp"]) + v).tolist()
                return Piece(c, p.t0, p.t1)
            n = np.linalg.norm(v)
            up_ = lambda x: Piece(dict(type="line", o=x.tolist(), ex=(v / n).tolist()), 0.0, n)
            return g + [up_(g[-1].point_at(1.0)[0])] + [shift(p).back() for p in g[::-1]] + [up_(o).back()]
        if s["type"] != "nurbs":
            raise ValueError(f"IGES: a surface of type {t} without outline")
        w = np.array(s["w"]) if s["w"] else np.ones(s["nu"] * s["nv"])
        H = np.c_[np.array(s["cp"]) * w[:, None], w].reshape(s["nu"], s["nv"], 4)
        q = [(s["pu"], s["ku"], H[:, 0], 1), (s["pv"], s["kv"], H[-1], 1), (s["pu"], s["ku"], H[:, -1], 0), (s["pv"], s["kv"], H[0], 0)]
        out = []
        size = np.linalg.norm(np.ptp(np.array(s["cp"]), axis=0))
        for p, K, h, fw in q:
            if np.linalg.norm(np.ptp(h[:, :3] / h[:, 3:], axis=0)) > 1e-9 * size:
                z = self.whole(_nurbs_curve(p, K, h))[0]
                out.append(z if fw else z.back())
        return out

    # -- faces
    def outline(self, i):
        """Read an outline of a face (type 142 or 141).

        Parameters
        ----------
        i : int
            Entity number.

        Returns
        -------
        pieces : list of Piece
            Pieces, reversed where they run against the others.
        area : float
            Its sign is that of the area enclosed in the parameters of the surface; 0 if it is not known.

        Raises
        ------
        ValueError
            If the outline is given only in the parameters of the surface, or is of another type.
        """
        d, a = self.e(i)
        out, flat = [], []
        if d["t"] == 142:
            if not self.i(a, 3):
                raise ValueError("IGES: outlines given only in the parameters of a surface are not supported yet")
            out = self.curve(a[3])
            flat = [self.i(a, 2)] if self.i(a, 2) else []
        elif d["t"] == 141:
            k = 4
            for _ in range(self.count(a, 3)):
                q = self.curve(a[k])
                out += [p.back() for p in q[::-1]] if self.i(a, k + 1) == 2 else q
                n = self.count(a, k + 2)
                flat += [self.i(a, k + 3 + j) for j in range(n)]
                k += 3 + n
        else:
            raise ValueError(f"IGES: outlines of type {d['t']} are not supported")
        dist = lambda x, n: min(np.linalg.norm(x - y) for y in n)
        for k in range(len(out) if len(out) > 1 else 0):    # members that run against the others
            q, n = out[k].ends(), out[k - 1].ends()[1:] if k else out[1].ends()
            wrong, right = dist(q[int(k == 0)], n), dist(q[int(k > 0)], n)     # distances of the two ends from the neighbour
            if wrong > max(10 * right, 1e-4 * dist(out[k].point_at(0.5)[0], q)):      # closed ones have both the same
                out[k] = out[k].back()
        A = 0
        if flat:
            try:
                Y = np.concatenate([p.point_at(np.linspace(0, 1, 2 if p.c["type"] == "line" else 33))[:, :2] for q in flat for p in self.curve(q, True)])
                Y = Y - Y.mean(0)
                Y = Y / max(1e-300, np.abs(Y).max())
                Z = np.roll(Y, -1, 0)
                A = float((Y[:, 0] * Z[:, 1] - Y[:, 1] * Z[:, 0]).sum() / 2)
                A = 0 if abs(A) < 1e-6 else A
            except ValueError:
                pass
        return out, A

    def trimmed_face(self, i, tags):
        """Read a trimmed surface (type 143 or 144), or a surface that stands alone.

        Parameters
        ----------
        i : int
            Entity number.
        tags : list of str
            Tags of the part; the names of the face are added.

        Returns
        -------
        dict
            Surface ``s``, sense ``up``, outlines ``loops`` as lists of pieces, and ``tags``, as :func:`sew` needs them.
        """
        d, a = self.e(i)
        old = self.inside(d) if d["t"] in (143, 144) else self.M
        try:
            return self._face(i, tags, d, a)
        finally:
            self.M = old

    def _face(self, i, tags, d, a):
        if d["t"] == 144:
            s, holes = self.i(a, 0), a[4:4 + self.i(a, 2)]
            loops = [self.outline(q) for q in (([a[3]] if self.i(a, 1) else []) + list(holes))]
            if not self.i(a, 1):
                n = self.natural(s)
                loops = ([(n, 1.0)] if n else []) + loops
            own = self.name(i, 4 + self.i(a, 2))
        elif d["t"] == 143:
            s = self.i(a, 1)
            loops = [self.outline(q) for q in a[3:3 + self.i(a, 2)]]
            own = self.name(i, 3 + self.i(a, 2))
        else:                                               # a surface that stands alone
            s, own = i, [d["label"]] if d["label"] else []
            n = self.natural(i)
            loops = [(n, 1.0)] if n else []
        X = np.concatenate([p.point_at(np.linspace(0, 1, 9)) for l, _ in loops for p in l]) if any(l for l, _ in loops) else None
        f, up = self.surface(s, X)
        L = []
        if f["type"] == "plane":                            # the plane itself tells the direction of its outlines
            x, y = np.array(f["ex"]), np.array(f["ey"])
            up, area = True, []
            for l, _ in loops:
                Y = np.concatenate([p.point_at(np.linspace(0, 1, 2 if p.c["type"] == "line" else 33))[:-1] for p in l]) - X.mean(0)
                Y = np.c_[Y @ x, Y @ y]
                Z = np.roll(Y, -1, 0)
                area.append(float((Y[:, 0] * Z[:, 1] - Y[:, 1] * Z[:, 0]).sum() / 2))
            loops = [(l, A) for (l, _), A in zip(loops, area)]
        for k, (l, A) in enumerate(loops):
            if (A < 0) == (k == 0) and A != 0:              # outer outlines counterclockwise, holes clockwise
                l = [p.back() for p in l[::-1]]
            if l:
                L.append(l)
        return dict(s=f, up=bool(up), loops=L, tags=own + [t for t in tags if t not in own])

    # -- solids with their own topology
    def shell(self, i, out, tags, faces=None):
        """Add the faces of a shell (type 514) to the result.

        Parameters
        ----------
        i : int
            Entity number.
        out : bool
            Orientation flag of the shell.
        tags : list of str
            Tags of the part.
        faces : list of tuple, optional
            Faces ``(entity number, flag)`` that replace those of the entity.

        Returns
        -------
        list of int
            Numbers of the faces in the result.
        """
        if faces is None:
            _, a = self.e(i)
            faces = [(self.i(a, 1 + 2 * k), self.i(a, 2 + 2 * k)) for k in range(self.count(a, 0))]
        ids = []
        for f, of in faces:
            of = of == 1
            _, b = self.e(f)
            loops, pts = [], []
            for q in b[3:3 + self.i(b, 1)]:
                _, c = self.e(q)
                k2, l = 1, []
                for _ in range(self.count(c, 0)):
                    typ, el, nx, o, n = (self.i(c, k2 + j) for j in range(5))
                    k2 += 5 + 2 * n
                    if typ == 0:
                        l.append((self.edge(el, nx), o == 1))
                if l:
                    loops.append(l)
                    pts += [self.pieces[e].point_at(np.linspace(0, 1, 9)) for e, _ in l]
            s, up = self.surface(self.i(b, 0), np.concatenate(pts) if pts else np.zeros((1, 3)))
            if np.linalg.det(self.M[:3, :3]) < 0:
                up = not up
            if not (of == out):                             # outlines keep the face on the left of the surface normal; here of the outer normal
                loops, up = [[(e, not w) for e, w in l[::-1]] for l in loops], not up
            own = self.name(f, 3 + self.i(b, 1))
            self.B.faces.append((self.B.surf(s), bool(up), loops, own + [t for t in tags if t not in own]))
            ids.append(len(self.B.faces) - 1)
        return ids

    def vertex(self, l, k):
        """Add a vertex of a vertex list (type 502) to the result, once per placement.

        Parameters
        ----------
        l : int
            Entity number of the list.
        k : int
            Position in the list, from 1.

        Returns
        -------
        int
            Number of the vertex in the result.
        """
        key = l, k, self.M.tobytes()                        # per placement
        if key not in self.mv:
            d, a = self.e(l)
            P, _ = self.place(d)
            self.B.verts.append(P(self.f(a[3 * k - 2:3 * k + 1])).tolist())
            self.mv[key] = len(self.B.verts) - 1
        return self.mv[key]

    def edge(self, l, k):
        """Add an edge of an edge list (type 504) to the result, once per placement.

        Parameters
        ----------
        l : int
            Entity number of the list.
        k : int
            Position in the list, from 1.

        Returns
        -------
        int
            Number of the edge in the result.

        Raises
        ------
        ValueError
            If the edge is made of several curves.
        """
        key = l, k, self.M.tobytes()
        if key not in self.me:
            _, a = self.e(l)
            c, vp, v, wp, w = (self.i(a, 5 * k - 4 + j) for j in range(5))
            q = self.curve(c)
            if len(q) != 1:
                raise ValueError("IGES: edges made of several curves are not supported yet")
            v0, v1 = self.vertex(vp, v), self.vertex(wp, w)
            ends = q[0].ends()
            for x in (v0, v1):
                X = np.array(self.B.verts[x])
                r = ends - X
                m = sqrt((r * r).sum(1).min())              # a vertex is nearly always an end of the curve: the distance is not larger
                if m > max(self.miss, 1e-12 * np.abs(X).max()):
                    F = np.linspace(0, 1, 65)
                    self.miss = max(self.miss, nearest(q[0], X, F, q[0].point_at(F))[1])
            self.B.edges.append((self.B.curve(q[0].c), v0, v1, q[0].t1 > q[0].t0))
            self.me[key] = len(self.B.edges) - 1
            self.pieces[self.me[key]] = q[0]
        return self.me[key]

    # -- the whole file
    def read(self, tol=None):
        """Read all shapes of the file.

        Parameters
        ----------
        tol : float, optional
            Tolerance for sewing, see :func:`sew`.

        Returns
        -------
        Brep
            Solids and sheets.

        Raises
        ------
        ValueError
            If there are no solids or surfaces, or if the content is not supported.
        """
        units, self.pieces, self.mv, self.me = [], {}, {}, {}
        self.collect([i for i, d in self.D.items() if self.root(i)], np.eye(4), [], units, set())
        loose, closed = [], []
        for faces in units:
            q, c = sew(self.B, faces, self.tol, tol, False)
            loose += q
            closed += c
        if loose:                                           # faces of different groups may close a shell together
            closed += sew(self.B, loose, self.tol, tol, True)[1]
        if closed:                                          # all at once: a shell inside another one is a cavity
            self.B.groups.append((True, closed))
        if not self.B.groups:
            raise ValueError("IGES: no solids or surfaces found" + (" (" + "; ".join(self.B.notes) + ")" if self.B.notes else ""))
        return self.B

    def root(self, i):
        """Tell whether an entity is a shape of its own.

        Parameters
        ----------
        i : int
            Entity number.

        Returns
        -------
        bool
            False for entities of other types and for those that are part of another entity.
        """
        if not hasattr(self, "below"):                      # what other entities are made of, whatever the status says
            self.below = set()
            for k, d in self.D.items():
                a = self.e(k)[1] if k in self._p else []
                n = self.count(a, {402: 0, 308: 2}[d["t"]]) if d["t"] in (402, 308) else 0
                r = {186: lambda: [self.i(a, 0)] + [self.i(a, 3 + 2 * j) for j in range(self.count(a, 2))], 144: lambda: [self.i(a, 0)], 143: lambda: [self.i(a, 1)], 140: lambda: [self.i(a, 4)],
                     402: lambda: [self.i(a, 1 + j) for j in range(n)] if d["form"] in (1, 7, 14, 15) else [], 308: lambda: [self.i(a, 3 + j) for j in range(n)],
                     510: lambda: [self.i(a, 0)], 514: lambda: [self.i(a, 1 + 2 * j) for j in range(self.count(a, 0))]}.get(d["t"], list)()
                self.below.update(r)
        d = self.D[i]
        return d["t"] in (186, 514, 510, 144, 143, 402, 408, 128, 114, 118, 120, 122) and i not in self.below and (d["t"] in (186, 144, 143, 402, 408, 514, 510) or d["sub"] in ("00", "02"))

    def collect(self, ids, M, tags, units, seen):
        """Read a list of entities, with groups (type 402) and instances of subfigures (type 408).

        Solids and shells are added to the result, trimmed surfaces to ``units``.

        Parameters
        ----------
        ids : list of int
            Entity numbers.
        M : numpy.ndarray
            Placement, shape (4, 4).
        tags : list of str
            Tags of the groups above.
        units : list
            Lists of faces that belong together, extended in place.
        seen : set
            Entities above these, which stop a cycle in the file.
        """
        faces, single = [], []
        for i in ids:
            d, a = self.e(i)
            if d["blank"] or i in seen:
                continue
            t = d["t"]
            self.M = M
            if t == 186:
                tg = self.name(i, 3 + 2 * self.i(a, 2)) + tags
                self.inside(d)
                g = self.shell(self.i(a, 0), self.i(a, 1) == 1, tg)
                for k in range(self.count(a, 2)):
                    g += self.shell(self.i(a, 3 + 2 * k), self.i(a, 4 + 2 * k) == 1, tg)
                self.B.groups.append((True, g))
            elif t == 514:
                self.B.groups.append((False, self.shell(i, True, tags)))
            elif t == 510:
                single += self.shell(i, True, tags, [(i, 1)])
            elif t in (144, 143, 128, 114, 118, 120, 122):
                faces.append(self.trimmed_face(i, tags))
            elif t == 402 and d["form"] in (1, 7, 14, 15):
                self.collect([self.i(a, 1 + j) for j in range(self.count(a, 0))], M, self.name(i, 1 + self.i(a, 0)) + tags, units, seen | {i})
            elif t == 408:
                _, b = self.e(a[0])
                q = np.eye(4)
                q[:3, :3] *= _num(a[4]) if len(a) > 4 and a[4] else 1.0
                q[:3, 3] = self.f(a[1:4])
                S = np.diag([self.L] * 3 + [1.0])
                q = M @ S @ self.matrix(d["m"]) @ q @ np.linalg.inv(S)
                self.collect([self.i(b, 3 + j) for j in range(self.count(b, 2))], q, ([b[1].strip()] if b[1].strip() else []) + tags, units, seen | {i})
        if faces:
            units.append(faces)
        if single:
            self.B.groups.append((False, single))


def _same_knots(A, B):
    """Two splines on common degree and knots."""
    A, B = ((p, *_clamped(p, K, H)) for p, K, H in (A, B))
    if A[0] != B[0]:
        lo, hi = (A, B) if A[0] < B[0] else (B, A)
        if lo[0] != 1 or len(lo[2]) != 2:
            raise ValueError("IGES: rulings between splines of different degree are not supported yet")
        p = hi[0]
        n = np.arange(p + 1)[:, None] / p
        lo = p, np.r_[[0.0] * (p + 1), [1.0] * (p + 1)], lo[2][0] * (1 - n) + lo[2][1] * n
        A, B = (lo, hi) if A[0] < B[0] else (hi, lo)
    p, K, G = A
    q, L, H = B
    for x in np.unique(np.r_[K, L]):
        n = max((K == x).sum(), (L == x).sum())
        for _ in range(int(n - (K == x).sum())):
            K, G = _once(p, K, G, x)
        for _ in range(int(n - (L == x).sum())):
            L, H = _once(p, L, H, x)
    return p, K, G, H


def _once(p, K, H, x):
    s = int(np.searchsorted(K, x, "right")) - 1
    m = int((K == x).sum())
    Q = np.array([H[i] if i <= s - p else H[i - 1] if i > s - m else (lambda w: w * H[i] + (1 - w) * H[i - 1])((x - K[i]) / (K[i + p] - K[i])) for i in range(len(H) + 1)])
    return np.insert(K, s + 1, x), Q


def gap(s, X):
    r"""Signed distances of points from a surface.

    Parameters
    ----------
    s : dict
        Surface, see the notes of :mod:`structcad.step_in`.
    X : numpy.ndarray
        Points, shape (n, 3).

    Returns
    -------
    numpy.ndarray
        Distances, shape (n,), positive on the side of the chart normal.

    Notes
    -----
    The distance from a cone with the radius :math:`a + b h` at the height :math:`h` is
    :math:`(r - a - b h)/\sqrt{1 + b^2}`; those from the other simple surfaces are similar. For a spline surface the distance is
    an estimate: the distance from the tangent plane at the nearest of 81 x 81 points.
    """
    if s["type"] == "nurbs":
        q = [np.linspace(0, 1, 81) for _ in range(2)]
        w = np.array(s["w"]) if s["w"] else np.ones(s["nu"] * s["nv"])
        H = np.c_[np.array(s["cp"]) * w[:, None], w].reshape(s["nu"], s["nv"], 4)
        A, B = (_basis(p, k, t) for p, k, t in ((s["pu"], s["ku"], q[0]), (s["pv"], s["kv"], q[1])))
        P = np.einsum("ai,bj,ijx->abx", A, B, H)
        P = P[..., :3] / P[..., 3:]
        N = np.cross(np.gradient(P, axis=0), np.gradient(P, axis=1)).reshape(-1, 3)
        P = P.reshape(-1, 3)
        N = N / np.maximum(np.linalg.norm(N, axis=1), 1e-300)[:, None]
        i = [int(np.argmin(((P - x)**2).sum(1))) for x in X]
        return ((X - P[i]) * N[i]).sum(1) - s.get("off", 0.0)
    Y = X - np.array(s["o"])
    h = Y @ np.array(s["ez"])
    r = np.linalg.norm(Y - np.outer(h, s["ez"]), axis=1)
    if s["type"] == "plane":
        return h
    if s["type"] == "cone":
        return (r - s["a"] - s["b"] * h) / sqrt(1 + s["b"]**2)
    return np.hypot(r, h) - s["a"] if s["type"] == "sphere" else np.hypot(r - s["a"], h) - s["b"]


def _basis(p, K, t):
    """Values of the basis functions of a spline: a row per parameter."""
    n = len(K) - p - 1
    return np.array([_deboor(p, K, np.eye(n), x) for x in t])


def _deboor(p, K, H, t):
    s = int(np.clip(np.searchsorted(K, t, "right") - 1, p, len(H) - 1))
    d = [H[s - p + j] for j in range(p + 1)]
    for r in range(1, p + 1):
        for j in range(p, r - 1, -1):
            w = (t - K[s - p + j]) / (K[s + 1 + j - r] - K[s - p + j])
            d[j] = (1 - w) * d[j - 1] + w * d[j]
    return d[p]


# ---------------------------------------------------------------- sewing
def _clusters(X, t):
    """Label of the group of points that are closer than t to each other (chains included)."""
    n, up = len(X), list(range(len(X)))

    def top(i):
        while up[i] != i:
            up[i] = up[up[i]]
            i = up[i]
        return i
    o = np.argsort(X[:, 0])
    Y = X[o]
    hi = np.searchsorted(Y[:, 0], Y[:, 0] + t, "right")
    for i in range(n):
        if hi[i] > i + 1:
            for j in np.nonzero(((Y[i + 1:hi[i]] - Y[i])**2).sum(1) <= t * t)[0]:
                a, b = top(o[i]), top(o[i + 1 + j])
                if a != b:
                    up[max(a, b)] = min(a, b)
    r = np.array([top(i) for i in range(n)])
    return np.unique(r, return_inverse=True)[1].reshape(-1)


def _join(faces, t):
    """Common vertices and edges of the faces for the tolerance t: (vertices, edges [piece, v0, v1], uses per loop, open edges)."""
    P = [p for f in faces for l in f["loops"] for p in l]
    if not P:
        return np.zeros((0, 3)), [], [[[] for l in f["loops"]] for f in faces], 0, [], 0.0
    F = np.linspace(0, 1, 33)
    G = [p.point_at(F) for p in P]
    X = np.concatenate([[g[0], g[-1]] for g in G])
    v = _clusters(X, t)
    V = np.array([X[v == i].mean(0) for i in range(v.max() + 1)])
    cut = []                                                # pieces divided at the vertices of others
    for k, (p, g) in enumerate(zip(P, G)):
        a, b = v[2 * k], v[2 * k + 1]
        ln = np.linalg.norm(np.diff(g, axis=0), axis=1).sum()
        if a == b and ln < 4 * t:
            cut.append([])
            continue
        sag = np.linalg.norm(np.diff(g, axis=0), axis=1).max() + t
        c = np.nonzero(((V > g.min(0) - sag) & (V < g.max(0) + sag)).all(1))[0]
        s = []
        for i in c:
            if i in (a, b):
                continue
            f, d = nearest(p, V[i], F, g)
            if d <= t and min(f, 1 - f) * ln > t:
                s.append((f, i))
        s = [(0.0, a)] + sorted(s) + [(1.0, b)]
        cut.append([(Piece(p.c, p.t0 + (p.t1 - p.t0) * f0, p.t0 + (p.t1 - p.t0) * f1), i, j) for (f0, i), (f1, j) in zip(s, s[1:]) if i != j or f1 - f0 > 0.5])
    E, use, at, k, miss = [], [], {}, 0, 0.0
    for f in faces:
        use.append([])
        for l in f["loops"]:
            u = []
            for _ in l:
                for p, i, j in cut[k]:
                    hit = None
                    for e in at.get((min(i, j), max(i, j)), []):
                        q, g = E[e][0], E[e][3]
                        m = p.point_at([0.5, 0.25])
                        z = max(nearest(q, x, F, g)[1] for x in m)
                        if z <= 3 * t:
                            miss = max(miss, z)
                            if i != j:
                                same = E[e][1] == i
                            else:                           # closed: compare the sense at a quarter
                                same = np.linalg.norm(m[1] - q.point_at(nearest(q, m[1], F, g)[0])[0]) <= 3 * t and nearest(q, m[1], F, g)[0] < nearest(q, p.point_at(0.6)[0], F, g)[0]
                            hit = (e, bool(same))
                            break
                    if hit is None:
                        E.append((p, i, j, p.point_at(F)))
                        at.setdefault((min(i, j), max(i, j)), []).append(len(E) - 1)
                        hit = (len(E) - 1, True)
                    u.append(hit)
                k += 1
            use[-1].append(u)
    n = np.zeros(len(E), int)
    for f in use:
        for l in f:
            for e, _ in l:
                n[e] += 1
    return V, E, use, int((n == 1).sum()) + int((n > 2).sum()), _gaps(V, E, use), max([miss] + [np.linalg.norm(V[i] - x) for p, i, j, g in E for i, x in ((i, g[0]), (j, g[-1]))])


def _gaps(V, E, use):
    """Places where an outline is not closed: [(size, point)]."""
    out = []
    for f in use:
        for l in f:
            for (e, w), (g, z) in zip(l, l[1:] + l[:1]):
                a, b = V[E[e][2 if w else 1]], V[E[g][1 if z else 2]]
                if np.linalg.norm(a - b) > 0:
                    out.append((np.linalg.norm(a - b), a))
    return out


def sew(B, faces, ftol, tol, last):
    """Join faces along their outlines and add them to the data.

    Parameters
    ----------
    B : Brep
        Data to extend.
    faces : list of dict
        Faces of :meth:`Iges.trimmed_face`.
    ftol : float
        Resolution stated in the file.
    tol : float or None
        Largest distance of edges that are joined. None or 0 tries several values.
    last : bool
        If False, open shells are returned and not added.

    Returns
    -------
    rest : list of dict
        Faces of open shells, if ``last`` is False.
    closed : list of int
        Numbers of the added faces of closed shells.

    Raises
    ------
    ValueError
        If an outline has a gap larger than the tolerance.

    Notes
    -----
    Without ``tol`` the values tried are the resolution of the file, within :math:`10^{-7}` and :math:`10^{-4}` of the size, and
    :math:`10^{-6}`, :math:`10^{-5}` and :math:`10^{-4}` of the size. The first one without gaps and open edges is taken, or
    else the one with the fewest gaps and then the fewest open edges.

    Neighbours must use their common edge in opposite directions. The faces of a shell are turned, from the first one on, until
    this holds.
    """
    X = np.concatenate([p.point_at(np.linspace(0, 1, 5)) for f in faces for l in f["loops"] for p in l] + [np.zeros((0, 3))])
    size = np.linalg.norm(np.ptp(X, axis=0)) if len(X) else 1.0
    best = None
    for t in ([tol] if tol else sorted({min(max(ftol, 1e-7 * size), 1e-4 * size)} | {q * size for q in (1e-6, 1e-5, 1e-4) if q * size > ftol})):
        J = _join(faces, t)
        if best is None or (len(J[4]), J[3]) < (len(best[0][4]), best[0][3]):
            best = J, t
        if J[3] == 0 and not J[4]:
            break
    (V, E, use, _, gaps, miss), t = best
    B.miss = max(getattr(B, "miss", 0.0), miss)
    if gaps:
        g, x = max(gaps, key=lambda q: q[0])
        raise ValueError(f"IGES: an outline in the file has a gap of {g:.1e} at ({', '.join(f'{y:.4g}' for y in x)}), more than the sewing tolerance of {t:.1e}: "
                         "the file is inaccurate there; a larger tol may help")
    if t > 2e-5 * size and not tol:
        B.note(f"faces were sewn with a tolerance of {t:.1e} ({t / size:.0e} of the size)")
    at = {}
    for i, f in enumerate(use):
        for l in f:
            for e, w in l:
                at.setdefault(e, []).append((i, w))
    seen, flip, rest, closed = {}, {}, [], []
    for i0 in range(len(faces)):
        if i0 in seen:
            continue
        part, seen[i0], flip[i0], good = [i0], True, False, True
        for i in part:                                      # neighbours use a common edge in opposite directions
            for l in use[i]:
                for e, w in l:
                    q = at[e]
                    good = good and len(q) == 2
                    for j, x in q:
                        if j == i:
                            continue
                        z = flip[i] ^ (x == w)
                        if j not in seen:
                            seen[j], flip[j] = True, z
                            part.append(j)
                        elif len(q) == 2 and flip[j] != z:
                            good = False
        if not good and not last:
            rest += [faces[i] for i in part]
            continue
        me, mv, ids = {}, {}, []

        def vert(k):
            if k not in mv:
                B.verts.append(V[k].tolist())
                mv[k] = len(B.verts) - 1
            return mv[k]
        for i in part:
            f, loops = faces[i], []
            for l in use[i]:
                o = []
                for e, w in l:
                    if e not in me:
                        p = E[e][0]
                        B.edges.append((B.curve(p.c), vert(E[e][1]), vert(E[e][2]), p.t1 > p.t0))
                        me[e] = len(B.edges) - 1
                    o.append((me[e], w))
                if o:
                    loops.append([(e, not w) for e, w in o[::-1]] if flip[i] else o)
            B.faces.append((B.surf(f["s"]), f["up"] != flip[i], loops, f["tags"]))
            ids.append(len(B.faces) - 1)
        if good:
            closed += ids
        else:
            B.groups.append((False, ids))
    return rest, closed


def _solids(text, units):
    """Data and largest distance of a vertex from its edge of a file with solids only, read by the kernel; None for any other file, which :class:`Iges` reads."""
    more = []

    def reader():                                           # for the curves and surfaces that the kernel does not know
        if not more:
            more.append(Iges(text, units))
        return more[0]
    try:
        data = _core.BRep()
        s = _core.IgesSolids(data, text.encode("latin-1"), reader)
        sep, end, _, L, _ = _header(s.header, units)
        s.read(sep, end, L)
    except Exception:                                       # damaged files too: the messages are those of the reader in Python
        return None
    b = Brep(data)
    if more:
        b.notes = more[0].B.notes
    return b, s.miss


def read_iges(path, units="mm", tol=None):
    """Read an IGES file into plain data.

    Parameters
    ----------
    path : str or path-like
        File in the fixed ASCII format.
    units : {"mm", "cm", "m", "um", "in", "ft"}, optional
        Unit of the result, ``"mm"`` by default.
    tol : float, optional
        Tolerance for sewing, see :func:`sew`.

    Returns
    -------
    Brep
        Data for the kernel, with the additional attribute ``tol``.

    Raises
    ------
    ValueError
        If the file cannot be read, if the unit is unknown, or if the content is not supported.

    See Also
    --------
    structcad.api.Model.read_iges : Read a file into a shape.
    """
    if units not in _LENGTH:
        raise ValueError(f"unknown unit {units!r} (use {', '.join(_LENGTH)})")
    with open(path, encoding="latin-1") as f:
        text = f.read()
    b, miss = _solids(text, units) or (None, 0.0)
    if b is None:
        s = Iges(text, units)
        b = _reading(s, lambda: s.read(tol))
        miss = s.miss
    b = finished(b, 2 * max(miss, getattr(b, "miss", 0.0)))  # what the edges need; the resolution in files means little
    if miss > 100 * b.tol:
        b.note(f"the file is inaccurate: a vertex lies {miss:.1e} away from its edge")
    return b
