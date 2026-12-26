"""Bodies as weighted points: volume, centroid and inertia of simple solids by Gauss rules, without a CAD kernel. Every function returns (weights, points);
`body` adds them, and a minus sign (`less`) takes one away. All rules are exact for the second moments of straight bodies; curved limits (`column`) converge
exponentially, because they are smooth."""
import numpy as np

pi = np.pi


def gauss(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (b - a)/2*x + (a + b)/2, (b - a)/2*w


def product(X, Y, Z, weight=None):
    """Points and weights of a product of three rules."""
    x, y, z = np.meshgrid(X[0], Y[0], Z[0], indexing="ij")
    w = X[1][:, None, None]*Y[1][None, :, None]*Z[1][None, None, :]
    return w.ravel(), np.stack([x.ravel(), y.ravel(), z.ravel()], 1)


def box(a, b, c, o=(0, 0, 0)):
    return product(*(gauss(q, q + s, 2) for q, s in zip(o, (a, b, c))))


def turn(P, axis):
    """Coordinates (x, y, z) with z along the axis number `axis`; right-handed."""
    return P if axis == 2 else P[:, [2, 0, 1]] if axis == 0 else P[:, [1, 2, 0]]


def cylinder(r, h, o=(0, 0, 0), axis=2, inner=0., start=0., end=2*pi):
    (R, wr), (t, wt), (z, wz) = gauss(inner, r, 4), gauss(start, end, 24), gauss(0, h, 2)
    w, P = product((R, wr*R), (t, wt), (z, wz))
    return w, turn(np.stack([P[:, 0]*np.cos(P[:, 1]), P[:, 0]*np.sin(P[:, 1]), P[:, 2]], 1), axis) + np.array(o)


def triangles(P):
    """Signed rule on a closed polygon, exact to degree 6: weights and points in the plane (positive for a polygon that runs to the left)."""
    P = np.asarray(P, float)
    x, w = gauss(0, 1, 5)
    u, v = (q.ravel() for q in np.meshgrid(x, x, indexing="ij"))
    W = np.outer(w*x, w).ravel()                                         # square to triangle: a + u ((b - a) + v (c - b))
    out = []
    for b, c in zip(P[1:-1], P[2:]):
        a = P[0]
        J = (b[0] - a[0])*(c[1] - a[1]) - (b[1] - a[1])*(c[0] - a[0])
        out.append((W*J, a + u[:, None]*((b - a) + v[:, None]*(c - b))))
    return np.concatenate([o[0] for o in out]), np.concatenate([o[1] for o in out])


def prism(P, h, o=(0, 0, 0), axis=2):
    """Polygon in the plane normal to an axis (coordinates in the order of a right-handed frame), extruded by h."""
    w, Q = triangles(P)
    z, wz = gauss(0, h, 2)
    X = np.concatenate([np.column_stack([Q, np.full(len(Q), q)]) for q in z])
    s = np.sign(w.sum())
    return s*np.concatenate([w*q for q in wz]), turn(X, axis) + np.array(o)


def revolved(P, angle=2*pi, start=0.):
    """Polygon (radius, z) turned about the z axis."""
    w, Q = triangles(P)
    w = w*Q[:, 0]*np.sign(w.sum())
    t, wt = gauss(start, start + angle, 24)
    X = np.concatenate([np.column_stack([Q[:, 0]*np.cos(a), Q[:, 0]*np.sin(a), Q[:, 1]]) for a in t])
    return np.concatenate([w*q for q in wt]), X


def column(r, low, high, inner=0., n=40):
    """Between two heights low(x, y) and high(x, y) over a disk or ring about the origin."""
    R, wr = gauss(inner, r, n)
    t = 2*pi*np.arange(4*n)/(4*n)
    x, y = np.outer(R, np.cos(t)).ravel(), np.outer(R, np.sin(t)).ravel()
    return _between(np.repeat(wr*R, 4*n)*2*pi/(4*n), x, y, low, high)


def strip(x0, x1, y0, y1, low, high, n=40):
    """Between two heights over y0 < y < y1 and x0(y) < x < x1(y)."""
    Y, wy = gauss(y0, y1, n)
    x, w = gauss(0, 1, n)
    a, b = np.broadcast_to(x0(Y), Y.shape), np.broadcast_to(x1(Y), Y.shape)
    X = a[:, None] + (b - a)[:, None]*x
    return _between((wy[:, None]*(b - a)[:, None]*w).ravel(), X.ravel(), np.repeat(Y, n), low, high)


def _between(w, x, y, low, high):
    a, b = np.broadcast_to(low(x, y), x.shape), np.broadcast_to(high(x, y), x.shape)
    z, wz = gauss(0, 1, 3)
    return np.concatenate([w*q*(b - a) for q in wz]), np.concatenate([np.column_stack([x, y, a + q*(b - a)]) for q in z])


def ball(r, o=(0, 0, 0), low=None, high=None):
    """Ball, or its part between two heights (relative to the centre)."""
    z, wz = gauss(-r if low is None else low, r if high is None else high, 4)
    s, ws = gauss(0, 1, 4)
    t = 2*pi*np.arange(8)/8
    w, P = product((s, ws*s), (t, np.full(8, pi/4)), (z, wz))
    q = np.sqrt(r*r - P[:, 2]**2)
    return w*q*q, np.stack([q*P[:, 0]*np.cos(P[:, 1]), q*P[:, 0]*np.sin(P[:, 1]), P[:, 2]], 1) + np.array(o)


def moved(B, o=(0, 0, 0), A=np.eye(3)):
    """Rotated by the matrix A, then moved by o."""
    return B[0], B[1] @ np.asarray(A).T + np.array(o)


def less(B):
    return -B[0], B[1]


def body(*parts):
    w, X = np.concatenate([p[0] for p in parts]), np.concatenate([p[1] for p in parts])
    V = w.sum()
    g = w @ X/V
    Y = X - g
    J = (w[:, None]*Y).T @ Y
    return dict(volume=V, centroid=g, inertia=np.trace(J)*np.eye(3) - J)


def about(axis, a):
    c, s = np.cos(a), np.sin(a)
    i, j = (axis + 1) % 3, (axis + 2) % 3
    A = np.eye(3)
    A[i, i] = A[j, j] = c
    A[j, i], A[i, j] = s, -s
    return A
