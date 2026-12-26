"""Shaded pictures of shapes for the documentation: triangles and exact normals from structcad.gltf, drawn with a depth buffer in numpy."""
import numpy as np
from structcad.gltf import tessellate
from structcad.io import color_of, parse_color

GREY, EDGE = '#bfc6d1', np.array([0.13, 0.16, 0.2])


def camera(view):
    """Rows: right, up and towards the eye, for an elevation and an azimuth in degrees."""
    e, a = np.radians(view)
    z = np.array([np.cos(e)*np.cos(a), np.cos(e)*np.sin(a), np.sin(e)])
    x = np.array([-np.sin(a), np.cos(a), 0.])
    return np.array([x, np.cross(z, x), z])


def picture(parts, view=(28, -55), width=700, height=None, deflection=None, edge=1.3, margin=0.03, box=None):
    """Image (height, width, 3) of the parts in parallel projection.

    parts : a shape, or a list of (shape, colours) with colours a {tag: colour} dict or one colour; box : corners (2, 3) that must fit, instead of
    those of the parts, so that several pictures have one scale. Points of the last picture are placed with `picture.project`.
    """
    parts = parts if isinstance(parts, list) else [(parts, None)]
    R, k = camera(view), 2                                           # k x k samples per pixel
    data = []
    for s, colors in parts:
        one = colors if isinstance(colors, str) else GREY
        tags = colors if isinstance(colors, dict) else None
        if s.dim >= 2:
            F = tessellate(s, deflection, 0.2)
            info = {f.index: f for f in s.faces}
            data.append(([(F.nodes[v], n, t, parse_color(color_of(info[f].tags, tags) or one)) for f, t, v, n in F.faces],
                         [F.nodes[i] for i in F.edges.values()], EDGE, edge))
        else:
            lines = [np.array([e.point_at(q) for q in ([0, 1] if e.type == 'line' else np.linspace(0, 1, 97))]) for e in s.edges]
            data.append(([], lines, np.array(parse_color(one if colors else '#13161a')), 2*edge))
    if box is None:
        P = np.concatenate([x for f, l, _, _ in data for x in [q[0] for q in f] + l])@R.T
    else:
        P = np.array([[box[i][0], box[j][1], box[h][2]] for i in (0, 1) for j in (0, 1) for h in (0, 1)])@R.T
    lo, hi = P.min(0), P.max(0)
    pad = margin*(hi - lo)[:2].max()
    lo, hi = lo - pad, hi + pad
    if height is None:
        height = int(np.ceil(width*(hi - lo)[1]/(hi - lo)[0]))
    scale = min(width/(hi - lo)[0], height/(hi - lo)[1])*k
    W, H = width*k, height*k
    mid = (lo + hi)/2

    def place(X):
        q = np.atleast_2d(X)@R.T
        return np.c_[W/2 + (q[:, 0] - mid[0])*scale, H/2 - (q[:, 1] - mid[1])*scale, q[:, 2]*scale]
    picture.project = lambda X: place(X)[:, :2]/k
    depth, image = np.full((H, W), -np.inf), np.ones((H, W, 3))
    light = np.array([0.25, 0.45, 0.86])
    for faces, _, _, _ in data:
        for X, N, T, color in faces:
            q, n = place(X), N@R.T
            for a, b, c in T:
                p = q[[a, b, c]]
                d = (p[1, 0] - p[0, 0])*(p[2, 1] - p[0, 1]) - (p[2, 0] - p[0, 0])*(p[1, 1] - p[0, 1])
                if abs(d) < 1e-9:
                    continue
                x0, y0 = np.maximum(np.floor(p[:, :2].min(0) - 0.5), 0).astype(int)
                x1, y1 = np.minimum(np.ceil(p[:, :2].max(0) + 0.5), [W, H]).astype(int)
                x, y = np.meshgrid(np.arange(x0, x1) + 0.5, np.arange(y0, y1) + 0.5)
                u = ((x - p[0, 0])*(p[2, 1] - p[0, 1]) - (p[2, 0] - p[0, 0])*(y - p[0, 1]))/d
                v = ((p[1, 0] - p[0, 0])*(y - p[0, 1]) - (x - p[0, 0])*(p[1, 1] - p[0, 1]))/d
                z = p[0, 2] + u*(p[1, 2] - p[0, 2]) + v*(p[2, 2] - p[0, 2])
                old = depth[y0:y1, x0:x1]
                on = (u >= -1e-9) & (v >= -1e-9) & (u + v <= 1 + 1e-9) & (z > old)
                if not on.any():
                    continue
                m = n[a] + u[on][:, None]*(n[b] - n[a]) + v[on][:, None]*(n[c] - n[a])
                m = m/np.maximum(np.linalg.norm(m, axis=1), 1e-12)[:, None]
                m = m*np.where(m[:, 2:] < 0, -1., 1.)                # sheets are lit from both sides
                old[on] = z[on]
                image[y0:y1, x0:x1][on] = np.array(color)*(0.5 + 0.55*np.clip(m@light, 0, 1))[:, None]
    for _, wires, color, w in data:
        r = w*k/2
        off = np.array([(i, j) for i in range(-int(r) - 1, int(r) + 2) for j in range(-int(r) - 1, int(r) + 2) if i*i + j*j <= r*r + 0.3])
        for X in wires:
            q = place(X)
            for a, b in zip(q, q[1:]):
                n = max(2, int(np.abs(b - a)[:2].max()*1.5) + 1)
                s = a + np.linspace(0, 1, n)[:, None]*(b - a)
                i, j = s[:, 0].astype(int), s[:, 1].astype(int)
                ok = (i > 0) & (i < W - 1) & (j > 0) & (j < H - 1)
                s, i, j = s[ok], i[ok], j[ok]
                # an edge is seen if nothing lies clearly in front of the farthest neighbouring sample
                low = np.min([depth[j + dj, i + di] for di in (-1, 0, 1) for dj in (-1, 0, 1)], axis=0)
                see = s[:, 2] > low - 0.004*max(W, H)
                for di, dj in off:
                    x, y = np.clip(i[see] + di, 0, W - 1), np.clip(j[see] + dj, 0, H - 1)
                    image[y, x] = color
    return np.clip(image.reshape(height, k, width, k, 3).mean((1, 3)), 0, 1)
