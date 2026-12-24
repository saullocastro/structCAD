"""Figures of the guide. Run in any directory: python figures.py [name ...]"""
import glob
import os
import re
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                                   # noqa: E402
import numpy as np                                                # noqa: E402
from matplotlib.collections import PolyCollection                 # noqa: E402
from mpl_toolkits.mplot3d.art3d import (Line3DCollection,         # noqa: E402
                                        Poly3DCollection)

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.join(here, '..', '..', '..')
sys.path.insert(0, os.path.join(root, 'python'))
import structcad as sc                                            # noqa: E402

FILL, LINE, BLUE, ORANGE = '#cce3fd', '#2370cd', '#257de0', '#f47230'
BLUES = matplotlib.colors.LinearSegmentedColormap.from_list(
    'blues', ['#e4f0fe', '#338ced', '#0e3d7e'])
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9,
                     'axes.spines.top': False, 'axes.spines.right': False})


def corners(mesh, X=None):
    """Corner points of the surface elements, one array per element type."""
    X = mesh.nodes if X is None else X
    return [X[c[:, :3 if k.startswith('tri') else 4]]
            for k, c in mesh.surface_cells.items()]


def outside(mesh, X):
    """Triangles around the tetrahedra, and their unit normals outwards."""
    T = np.vstack([c[:, :4] for c in mesh.solid_cells.values()])
    F = np.vstack([T[:, f] for f in ((0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 3, 1),
                                     (1, 2, 3, 0))])
    _, first, count = np.unique(np.sort(F[:, :3], axis=1), axis=0,
                                return_index=True, return_counts=True)
    F = F[first[count == 1]]
    N = np.cross(X[F[:, 1]] - X[F[:, 0]], X[F[:, 2]] - X[F[:, 0]])
    N /= np.linalg.norm(N, axis=1)[:, None]
    N[np.einsum('ij,ij->i', N, X[F[:, 3]] - X[F[:, 0]]) > 0] *= -1
    return F[:, :3], N


def solid(ax, mesh, X=None, color=None, view=(30, -60), zoom=1., lw=0.3):
    X = mesh.nodes if X is None else X
    e, a = np.radians(view)
    towards = np.array([np.cos(e)*np.cos(a), np.cos(e)*np.sin(a), np.sin(e)])
    T, N = outside(mesh, X)
    seen = N @ towards > 0          # matplotlib only sorts by depth
    T, N = T[seen], N[seen]
    light = np.clip(N @ [.27, -.53, .8], 0, 1)[:, None]
    shade = (1 - light)*matplotlib.colors.to_rgb('#8dbcf2') \
        + light*matplotlib.colors.to_rgb('#e4f0fe')
    ax.add_collection3d(Poly3DCollection(
        X[T], facecolor=shade if color is None else color(T),
        edgecolor=LINE if color is None else 'white', linewidth=lw,
        clip_on=False))
    frame(ax, X, view, zoom)


def frame(ax, X, view, zoom=1.):
    lo, hi = X.min(0), X.max(0)
    size = np.maximum(hi - lo, 1e-3*(hi - lo).max())
    ax.set(xlim=(lo[0], lo[0] + size[0]), ylim=(lo[1], lo[1] + size[1]),
           zlim=(lo[2], lo[2] + size[2]))
    ax.set_box_aspect(size, zoom=zoom)
    ax.view_init(*view)
    ax.set_axis_off()


def flat(ax, polygons, face=FILL, edge=LINE, lw=0.4):
    for P in polygons:
        ax.add_collection(PolyCollection(P[:, :, :2], facecolor=face,
                                         edgecolor=edge, linewidth=lw))
    ax.set_aspect('equal')
    ax.autoscale_view()
    ax.set_axis_off()


def space(n, width=9., height=3.):
    return plt.subplots(1, n, figsize=(width, height),
                        subplot_kw=dict(projection='3d'))


def overview():
    m = sc.Model(r=10.)
    part = m.box(100, 60, 8) - m.cylinder(m['r'], 8, origin=(50, 30, 0))
    mesh = part.mesh(7.)
    speed = np.linalg.norm(mesh.sensitivity('r'), axis=1)
    fig, axs = space(3)
    view = dict(view=(42, -60), zoom=1.)
    solid(axs[0], mesh, **view)
    solid(axs[1], mesh, color=lambda c: BLUES(speed[c].mean(1)), **view)
    solid(axs[2], mesh, X=mesh.morph(r=17.), **view)
    for ax, t in zip(axs, ('mesh, $r = 10$', r'$|\partial X/\partial r|$',
                           'moved to $r = 17$')):
        ax.set_title(t)
    bar = fig.colorbar(plt.cm.ScalarMappable(plt.Normalize(0, 1), BLUES),
                       ax=axs[1], orientation='horizontal', shrink=0.6,
                       pad=0.02, aspect=30)
    bar.outline.set_visible(False)


def charts():
    m = sc.Model()
    shapes = [m.sphere(1.), m.cone(1., 0, 1.6), m.torus(2., .8)]
    fig, axs = space(3)
    # the charts of the table in 03_geometry.rst
    t = np.linspace(-1, 1, 41)
    n = 9

    def sphere(u, v):
        q = u*u + v*v
        return np.array([2*u, 2*v, 1 - q])/(1 + q)

    def cone(u, v, a=0.5):
        s, th = np.hypot(u, v), np.arctan2(v, u)/np.sin(a)
        return np.array([s*np.sin(a)*np.cos(th), s*np.sin(a)*np.sin(th),
                         -s*np.cos(a)])

    def torus(u, v):
        r = 2 + .8*np.cos(v)
        return np.array([r*np.cos(u), r*np.sin(u), .8*np.sin(v)])

    def draw(ax, lines, view, title, zoom=1.05):
        ax.add_collection3d(Line3DCollection(lines[0], color=BLUE, lw=1))
        ax.add_collection3d(Line3DCollection(lines[1], color=ORANGE, lw=1))
        frame(ax, np.vstack(lines[0] + lines[1]), view, zoom)
        ax.set_title(title)

    def inside(f, u, v, keep):
        P = f(u, v).T
        return P[keep(u, v)]

    disk = lambda u, v: u*u + v*v <= 1 + 1e-12                    # noqa: E731
    ends = [np.sqrt(1 - c*c) for c in np.linspace(-.9, .9, n)]
    lines = ([sphere(0*t + c, e*t).T
              for c, e in zip(np.linspace(-.9, .9, n), ends)],
             [sphere(e*t, 0*t + c).T
              for c, e in zip(np.linspace(-.9, .9, n), ends)])
    draw(axs[0], lines, (35, -60), 'hemisphere')
    # half of the cone: a sector of the plane with the angle pi sin(a)
    w = np.pi*np.sin(.5)
    keep = lambda u, v: disk(u, v) & (np.arctan2(v, u) >= 0) \
        & (np.arctan2(v, u) <= w)                                 # noqa: E731
    f = np.linspace(-1, 1, 801)
    lines = ([inside(cone, 0*f + c, f, keep)
              for c in np.linspace(-.9, .9, 13)],
             [inside(cone, f, 0*f + c, keep)
              for c in np.linspace(0.02, .98, 9)])
    lines = tuple([q for q in part if len(q) > 1] for part in lines)
    draw(axs[1], lines, (20, 40), 'half of a cone, developed')
    s = np.linspace(0, 2*np.pi, 61)
    lines = ([torus(0*s + c, s).T for c in np.linspace(0, np.pi, 13)],
             [torus(s/2, 0*s + c).T
              for c in np.linspace(0, 2*np.pi, 12, endpoint=False)])
    draw(axs[2], lines, (35, -110), 'half torus', .95)
    # the lines must lie on the surfaces of the kernel
    assert [len(q.faces) for q in shapes] == [2, 3, 4]
    axs[1].text2D(0.5, -0.06, 'blue: $u$ constant,  orange: $v$ constant',
                  transform=axs[1].transAxes, ha='center')


def implicit():
    m = sc.Model(R=1., r=.6)
    s = m.cylinder(m['R'], 3.2, origin=(0, 0, -1.6)) \
        + m.cylinder(m['r'], 2., axis=(1, 0, 0))
    mesh = s.mesh(.16)
    fig, ax = space(1, 5., 4.)
    ax.computed_zorder = False
    c = np.vstack([c[:, :3] for c in mesh.surface_cells.values()])
    ax.add_collection3d(Poly3DCollection(
        mesh.nodes[c], facecolor=FILL, edgecolor='#9cc3f0', linewidth=0.3))
    edges = [e for e in s.edges if e.type == 'intersection']
    v = mesh.sensitivity('r')
    towards = np.array([np.cos(np.radians(25))*np.cos(np.radians(-50)),
                        np.cos(np.radians(25))*np.sin(np.radians(-50)),
                        np.sin(np.radians(25))])
    for e in edges:
        if e.midpoint[1] > 0:                   # behind the horizontal cylinder
            continue
        for k in mesh.cells_of(e).values():
            ax.add_collection3d(Line3DCollection(
                mesh.nodes[k] + .02*towards, color=ORANGE, lw=2, zorder=5))
        i = mesh.nodes_of(e)
        P = mesh.nodes[i] + .02*towards
        ax.quiver(*P.T, *(0.35*v[i]).T, color='black', lw=0.9,
                  arrow_length_ratio=0.3, zorder=6)
    frame(ax, mesh.nodes, (25, -50), 1.05)


def booleans():
    m = sc.Model()
    a = m.rect(4, 2, origin=(0, -1, 0))
    b = m.disk((4, 0, 0), .8)
    # fuse: without the edges that divide the sheet
    shapes = [(a + b).unify(), a - b, a & b, a | b]
    fig, axs = plt.subplots(1, 4, figsize=(9, 2.1), sharex=True, sharey=True)
    for ax, s, t in zip(axs, shapes, ('fuse  a + b', 'cut  a $-$ b',
                                      'common  a & b', 'fragment  a | b')):
        mesh = s.mesh(.35)
        colors = ['#cce3fd', '#fde3d5', '#dedede']
        for k, f in enumerate(s.faces):
            for c in mesh.cells_of(f).values():
                flat(ax, [mesh.nodes[c[:, :3]]], face=colors[k],
                     edge='#555555', lw=0.4)
        x = np.linspace(0, 2*np.pi, 100)
        ax.plot([0, 4, 4, 0, 0], [-1, -1, 1, 1, -1], color='#999999', lw=0.7,
                zorder=0)
        ax.plot(4 + .8*np.cos(x), .8*np.sin(x), color='#999999', lw=0.7,
                zorder=0)
        ax.set(xlim=(-.1, 4.9), ylim=(-1.1, 1.1), title=t)
    plt.tight_layout()


def features():
    m = sc.Model()
    shapes = [
        m.box(4, 2, 1.4).fillet(.3),
        m.box(4, 2, 1.4).shell(.3, open='zmax'),
        m.sweep(m.rect(.8, .5, origin=(-.4, -.25, 0)),
                m.wire(m.polyline([(0, 0, 0), (0, 0, 2), (2, 0, 2)]),
                       m.arc((2, 0, 1), 1., 0, np.pi/2, normal=(0, 1, 0),
                             xdir=(0, 0, 1)))),
        m.loft([m.disk((0, 0, 0), 1.), m.disk((.3, 0, 1.2), .5),
                m.disk((1.2, 0, 2.4), .7)])]
    fig, axs = space(4, 9., 2.6)
    for ax, s, z in zip(axs, shapes, (1., 1., 1., 1.)):
        solid(ax, s.mesh(.3), view=(42, -58), zoom=z, lw=0.2)
    plt.subplots_adjust(0, 0, 1, 1, 0.02, 0)


def sizes():
    m = sc.Model()
    s = m.rect(4, 2) - m.disk((1.6, 1, 0), .4)
    hole = {e: .06 for e in s.edges if e.type == 'circle'}
    fig, axs = plt.subplots(1, 3, figsize=(9, 1.9))
    for ax, mesh, t in zip(axs, (
            s.mesh(.3, angle=None), s.mesh(.3, angle=.15),
            s.mesh(.3, element='quad', sizes=hole)),
            ('angle=None', 'angle=0.15', "element='quad', sizes={hole: 0.06}")):
        flat(ax, corners(mesh))
        ax.set_title(t)
    plt.tight_layout()


def gradients():
    def plate(x):
        m = sc.Model(x=x)
        return m.rect(2, 2) - m.disk((m['x'], 1, 0), .5)

    def area(x):
        c = np.clip(x, 0, .5)
        return 4 - .25*(np.pi - np.arccos(c/.5)) - c*np.sqrt(.25 - c*c)
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.2), width_ratios=(1, 1.5))
    mesh = plate(.9).mesh(.2, angle=.3)
    v = mesh.sensitivity('x')
    flat(axs[0], corners(mesh), edge='#9cc3f0')
    axs[0].quiver(*mesh.nodes[:, :2].T, *v[:, :2].T, color='black',
                  scale=9, width=0.005)
    x = np.linspace(0, .9, 400)
    ax = axs[1]
    ax.plot(x, area(x), color=BLUE, lw=2)
    for a in (.1, .3, .45, .7):
        q = plate(a).measure()
        d = np.array([-.07, .07])
        assert abs(q['measure'] - area(a)) < 1e-10
        ax.plot(a + d, q['measure'] + q['d_measure'][0]*d, color='black',
                lw=1.2)
        ax.plot(a, q['measure'], 'o', color='black', ms=5)
    ax.axvline(.5, color='#999999', lw=0.8, ls='--')
    ax.text(.51, 3.58, 'the hole reaches the edge')
    ax.set(xlabel='position of the hole $x$', ylabel='area')
    ax.grid(True, lw=0.3)
    plt.tight_layout()


def green():
    fig, ax = plt.subplots(figsize=(5, 3.2))
    t = np.linspace(0, 2*np.pi, 201)
    u = 3.1 + 1.7*np.cos(t) + .15*np.cos(3*t)
    v = 1.6 + 1.2*np.sin(t)
    a, b = 3.3 + .55*np.cos(t), 1.6 - .45*np.sin(t)
    ax.fill(u, v, facecolor=FILL, edgecolor=LINE, lw=1.5)
    ax.fill(a, b, facecolor='white', edgecolor=LINE, lw=1.5)
    for x, y, k in ((u, v, 25), (u, v, 75), (a, b, 25), (a, b, 75)):
        d = 4
        ax.annotate('', (x[k + d], y[k + d]), (x[k - d], y[k - d]),
                    arrowprops=dict(arrowstyle='-|>', color=LINE, lw=0,
                                    mutation_scale=18))
    y = 1.75
    hits = []
    for p, q in ((u, v), (a, b)):
        for k in range(200):
            if (q[k] - y)*(q[k + 1] - y) < 0:
                s = (y - q[k])/(q[k + 1] - q[k])
                hits.append((p[k] + s*(p[k + 1] - p[k]),
                             1 if q[k + 1] > q[k] else -1))
    hits.sort(reverse=True)
    for i, (x, sign) in enumerate(hits):
        z = y - .07*i
        ax.plot([.8, x], [z, z], color=BLUE if sign > 0 else ORANGE, lw=1.6)
        ax.annotate('$+$' if sign > 0 else r'$-$', (x, y), xytext=(4, 5),
                    textcoords='offset points')
    ax.axvline(.8, color='black', lw=0.8)
    ax.text(.8, 3.02, '$u_r$', ha='center')
    ax.set(xlabel='$u$', ylabel='$v$', xlim=(.3, 5.2), ylim=(.2, 3),
           xticks=[], yticks=[], aspect='equal')
    plt.tight_layout()


def esp():
    """Largest relative difference of the velocities, per model."""
    path = os.path.join(root, 'verification', 'esp', 'results',
                        'compare_esp.txt')
    worst, method = {}, {}
    for line in open(path):
        w = line.split()
        if len(w) > 6 and w[2] in ('analytic', 'finite_dif'):
            d = [float(x) for x in w[4:7] if x != 'nan']
            worst[w[0]] = max([worst.get(w[0], 0)] + d)
            method[w[0]] = w[2]
    names = sorted(worst, key=worst.get, reverse=True)
    fig, ax = plt.subplots(figsize=(6.5, 2.9))
    for i, n in enumerate(names):
        x = max(worst[n], 1e-17)
        ax.plot([1e-17, x], [i, i], color='#cccccc', lw=1, zorder=1)
        ax.plot(x, i, 'o', color=BLUE, ms=7)
        ax.annotate('0' if worst[n] == 0 else '%.0e' % worst[n], (x, i),
                    xytext=(8, -3), textcoords='offset points')
    ax.set_yticks(range(len(names)), names)
    ax.set(xscale='log', xlim=(1e-17, 1e-2),
           xlabel='largest difference / largest velocity')
    ax.grid(True, axis='x', lw=0.3)
    plt.tight_layout()


if __name__ == '__main__':
    every = dict(overview=overview, charts=charts, implicit=implicit,
                 booleans=booleans, features=features, sizes=sizes,
                 gradients=gradients, green=green, esp=esp)
    for name in sys.argv[1:] or every:
        every[name]()
        plt.savefig(os.path.join(here, 'fig_%s.png' % name), dpi=130,
                    bbox_inches='tight', pad_inches=0.05)
        plt.close('all')
    used = set()
    for path in glob.glob(os.path.join(here, '*.rst')):
        used |= set(re.findall(r'fig_(\w+)\.png', open(path).read()))
    assert used <= set(every), used - set(every)
