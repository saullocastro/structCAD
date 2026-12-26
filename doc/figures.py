"""Figures of the guide and of the feature pages. Run in any directory: python figures.py [name ...]

Needs matplotlib. The figures of the guide go to source/guide/, those of the feature pages to source/.
"""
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
root = os.path.join(here, '..')
sys.path[:0] = [os.path.join(root, 'python'), here]
import structcad as sc                                            # noqa: E402
from render import picture                                        # noqa: E402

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


def start():
    """A bracket, its mesh and the speed of its nodes for the height of the upright wall."""
    from structcad.render import Scene
    m = sc.Model(L=90., W=60., h=70., t=10., R=12.)
    part = m.box(m['L'], m['W'], m['t']) + m.box(m['t'], m['W'], m['h'])
    part = part.fillet(m['R'], lambda e: abs(e.midpoint[0] - m['t'].value) + abs(e.midpoint[2] - m['t'].value) < 1e-6)
    part = part - m.cylinder(14, m['t'], origin=(0, m['W']/2, m['h'] - 26), axis=(1, 0, 0))
    part = part.hole(5.5, (m['L'] - 18, 14, m['t'])).hole(5.5, (m['L'] - 18, m['W'] - 14, m['t']))
    mesh = part.mesh(6., order=2)
    speed = np.linalg.norm(mesh.sensitivity('h'), axis=1)
    S = Scene(view=(24, -38), ground=True).add(part, color='#b9c9dc')
    S.add(mesh, color='#dfe4ea', at=(95, 122, 0)).add(mesh, field=speed, elements=True, limits=(0, 1), legend='speed', at=(190, 244, 0))
    image = S.render(1500).pixels
    ax = plt.figure(figsize=(1500/130, 1500/130*image.shape[0]/image.shape[1])).add_axes((0, 0, 1, 1))
    ax.imshow(image, interpolation='none')
    ax.axis('off')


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
    b = m.disk(.8, (4, 0, 0))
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
                       m.arc(1., 0, np.pi/2, (2, 0, 1), normal=(0, 1, 0), xdir=(0, 0, 1)))),
        m.loft([m.disk(1.), m.disk(.5, (.3, 0, 1.2)),
                m.disk(.7, (1.2, 0, 2.4))])]
    fig, axs = space(4, 9., 2.6)
    for ax, s, z in zip(axs, shapes, (1., 1., 1., 1.)):
        solid(ax, s.mesh(.3), view=(42, -58), zoom=z, lw=0.2)
    plt.subplots_adjust(0, 0, 1, 1, 0.02, 0)


def sizes():
    m = sc.Model()
    s = m.rect(4, 2) - m.disk(.4, (1.6, 1, 0))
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
        return m.rect(2, 2) - m.disk(.5, (m['x'], 1, 0))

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


def row(parts, titles, view=(28, -55), size=(9., 2.6), **kw):
    """Shaded pictures side by side; parts: arguments of picture."""
    fig, axs = plt.subplots(1, len(parts), figsize=size)
    views = view if isinstance(view, list) else [view]*len(parts)
    for ax, p, t, v in zip(np.atleast_1d(axs), parts, titles, views):
        ax.imshow(picture(p, v, 760, **kw))
        ax.set_title(t)
        ax.set_axis_off()
    plt.tight_layout()
    return axs


def blends():
    m = sc.Model()
    b = m.box(4, 3, 2)
    top = lambda e: e.midpoint[2] > 1.99                          # noqa: E731
    corner = lambda e: sum(abs(x - y) for x, y in zip(e.midpoint, (4, 0, 2))) < 2.1   # noqa: E731
    step = b - m.box(2.4, 1.6, 1.1, origin=(1.6, 0, .9))
    at = np.array([1.6, 1.6, 2])                                  # one concave edge goes down, two convex ones run along the top

    def meet(e):
        return min(np.linalg.norm(np.array(v.point) - at) for v in e.vertices) < 1e-9
    blue = {'fillet': '#6aabf1', 'chamfer': '#f2a27c'}
    row([[(b.fillet(.5, corner), blue)], [(b.chamfer(.5, corner), blue)],
         [(b.fillet((.15, .8), top, between=((0, 0, 0), (4, 0, 0))), blue)],
         [(step.fillet(.35, meet), blue)]],
        ['three fillets', 'three chamfers', 'radius from 0.15 to 0.8', 'one concave, two convex'])


def draft():
    m = sc.Model()
    part = m.box(4, 3, 1.6) + m.cylinder(.7, 1.2, origin=(2, 1.5, 1.6))
    walls = lambda f: abs(f.normal[2]) < .5                       # noqa: E731
    parts = [part] + [part.draft(sc.rad(12), walls, ((0, 0, z), (0, 0, 1))) for z in (0, 1.6)]
    axs = row(parts, ['upright walls', 'neutral plane at the bottom', 'neutral plane at the step'], (14, -62), box=((-.4, -.4, 0), (4.4, 3.4, 2.8)))
    for ax, z, s in zip(axs[1:], (0, 1.6), parts[1:]):
        picture(s, (14, -62), 760, box=((-.4, -.4, 0), (4.4, 3.4, 2.8)))
        P = picture.project(np.array([(0, 0, z), (4, 0, z), (4, 3, z)]))
        ax.plot(*P.T, color=ORANGE, lw=2)


def offsets():
    m = sc.Model()
    u = m.polyline([(0, 0, 0), (3, 0, 0), (3, 2, 0), (2, 2, 0), (2, .5, 0), (1, .5, 0), (1, 2, 0), (0, 2, 0)], closed=True)
    bent = m.spline([(0, 0, 0), (1, 1.1, 0), (2.2, .25, 0), (3.4, 1.3, 0)])
    fig, axs = plt.subplots(1, 3, figsize=(9, 2.6))

    def draw(ax, w, **kw):
        for e in w.edges:
            ax.plot(*np.array([e.point_at(q) for q in np.linspace(0, 1, 60)])[:, :2].T, **kw)
    for d in (.12, .24, -.12, -.2, -.3, -.4):
        draw(axs[0], u.offset_wire(d), color=BLUE if d > 0 else ORANGE, lw=1.2)
    for joint, c in (('round', BLUE), ('sharp', ORANGE)):
        draw(axs[1], u.offset_wire(.3, joint), color=c, lw=1.2)
    for d in (.15, .3, .45, .6):
        draw(axs[2], bent.offset_wire(-d), color=BLUE, lw=1.2)
        draw(axs[2], bent.offset_wire(d), color=ORANGE, lw=1.2)
    for ax, w, t in zip(axs, (u, u, bent), ('outwards and inwards', 'round and sharp joints', 'both sides of an open spline')):
        draw(ax, w, color='black', lw=2)
        ax.set(title=t, aspect='equal')
        ax.set_axis_off()
    plt.tight_layout()


def fill():
    m = sc.Model()
    tube = m.circle(1).extrude(3) - m.cylinder(.8, 2, origin=(0, 0, 1.5), axis=(1, 0, 0))
    hole = lambda e: .5 < e.midpoint[2] < 2.5                     # noqa: E731
    colors = {'fill': '#6aabf1'}
    row([[(tube, None)]] + [[(tube.fill_hole(hole, continuity=c), colors)] for c in (0, 1, 2)],
        ['open', 'continuity=0', 'continuity=1', 'continuity=2'], (18, -30), (9, 3.2))


def distances():
    m = sc.Model()
    a, b = m.torus(1.6, .5), m.cylinder(.35, 3, origin=(3.1, -1.2, .6), axis=(-.15, 1, .25))
    d = a.distance(b)
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.1), width_ratios=(1.25, 1))
    axs[0].imshow(picture([(a, None), (b, '#9dc8f7')], (35, -75), 900))
    P = picture.project(np.array(d.points))
    axs[0].plot(*P.T, 'o-', color=ORANGE, ms=5, lw=2)
    axs[0].annotate('%.3f' % d.value, P.mean(0), xytext=(-14, 26), textcoords='offset points', color='black',
                    arrowprops=dict(arrowstyle='-', lw=.6))
    axs[0].set_axis_off()
    axs[0].set_title('nearest points of a torus and a cylinder')
    # wall thickness of a tapered section, both measures from the kernel
    s = m.polygon([(0, 0, 0), (4, 0, 0), (4, .5, 0), (0, 2, 0)]).extrude(4)
    x = np.array([(1.6, 0, 2.)])
    ray, ball = (s.thickness(x, k) for k in ('ray', 'ball'))
    ax = axs[1]
    ax.fill([0, 4, 4, 0], [0, 0, .5, 2], facecolor=FILL, edgecolor=LINE, lw=1.5)
    ax.plot(*np.array([ray.foot[0], ray.opposite[0]])[:, :2].T, color=ORANGE, lw=2)
    r = ball.value[0]/2
    t = np.linspace(0, 2*np.pi, 100)
    ax.plot(1.6 + r*np.cos(t), r + r*np.sin(t), color='black', lw=1.2)
    ax.plot(1.6, 0, 'o', color='black', ms=5)
    ax.annotate('ray %.3f' % ray.value[0], ray.opposite[0][:2], xytext=(12, 8), textcoords='offset points')
    ax.annotate('ball %.3f' % ball.value[0], (1.6 + r, r), xytext=(5, -4), textcoords='offset points')
    ax.set(aspect='equal', title='two measures of the thickness at one point')
    ax.set_axis_off()
    plt.tight_layout()


def triangles():
    m = sc.Model(L=60., W=40., t=6., r=8.)
    plate = m.box(m['L'], m['W'], m['t']) - m.cylinder(m['r'], m['t'], origin=(30, 20, 0)).tag('hole')
    pin = m.cylinder(3, 16)
    up = [pin.translate(10, 10, -5), pin.translate(50, 30, -5)]
    fig, axs = plt.subplots(1, 3, figsize=(9, 2.7), width_ratios=(1.4, 1, 1))
    axs[0].imshow(picture([(plate, {'hole': '#e0764f'})] + [(p, '#6aabf1') for p in up], (35, -60), 900))
    axs[0].set_title('an assembly, colours by tag')
    from structcad.gltf import tessellate
    for ax, d in zip(axs[1:], (.5, .05)):
        F = tessellate(m.sphere(10), d, 1.)
        T = np.vstack([F.nodes[v][t] for _, t, v, _ in F.faces])
        n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
        T = T[n[:, 2] > 0]
        flat(ax, [T])
        ax.set_title('deflection %g: %d triangles' % (d, sum(len(t) for _, t, _, _ in F.faces)))
    for ax in axs:
        ax.set_axis_off()
    plt.tight_layout()


def frames():
    m = sc.Model()
    n = 25
    path = m.spline([(np.cos(t), np.sin(t), .28*t) for t in np.linspace(0, 1.6*np.pi, n)])
    flat_ = m.rect(.5, .1, origin=(.75, 0, -.05), normal=(0, -1, 0), xdir=(1, 0, 0))
    # a section normal to the start of the path
    t = np.array(path.edges[0].tangent_at(0))
    t /= np.linalg.norm(t)
    e = np.array([1., 0, 0])
    e -= e@t*t
    e /= np.linalg.norm(e)
    up = np.cross(t, e)
    P = np.array([1., 0, 0])
    sec = m.polygon([tuple(P + a*.25*e + b*.05*up) for a, b in ((-1, -1), (1, -1), (1, 1), (-1, 1))])
    turned = [m.sweep(sec, path), m.sweep(flat_, path, frame=(0, 0, 1)), m.sweep(sec, path, twist=2*np.pi)]
    kink = m.polyline([(0, 0, 0), (2, 0, 0), (2, 1.6, 0)])
    pipe = m.disk(.3, normal=(1, 0, 0))
    bends = [m.sweep(pipe, kink), m.sweep(pipe, kink, corners='round'), m.sweep(pipe, kink, bend=.7)]
    fig, axs = plt.subplots(2, 3, figsize=(9, 5))
    names = ["frame='minimal'", 'frame=(0, 0, 1)', 'twist=2*pi', "corners='mitre'", "corners='round'", 'bend=0.7']
    for ax, s, t in zip(axs.flat, turned + bends, names):
        ax.imshow(picture(s, (35, -60) if s in turned else (55, -100), 760))
        ax.set_title(t)
        ax.set_axis_off()
    plt.tight_layout()


def lofts():
    m = sc.Model()
    base, mid, end = m.rect(2, 2, origin=(-1, -1, 0)), m.disk(.6, (0, 0, 1.5)), m.disk(.8, (.6, 0, 3))
    ring = lambda R, r, z: m.disk(R, (0, 0, z)) - m.disk(r, (0, 0, z))       # noqa: E731
    hollow = m.loft([ring(1, .8, 0), ring(.5, .35, 1.5), ring(.8, .65, 3)]) - m.box(2, 2, 4, origin=(0, -2, -.5))
    row([m.loft([base, mid, end], ruled=True), m.loft([base, mid, end]),
         m.loft([m.rect(2, 2, origin=(-1, -1, 0)), m.point((.4, 0, 2.6))]), hollow],
        ['ruled=True', 'smooth', 'to a point', 'sections with holes, cut open'], (22, -50), (9, 3.1))


def details():
    m = sc.Model()
    plate = m.box(3, 2, 1)
    drilled = plate.hole(.25, (.8, 1, 1), counterbore=(.5, .4)).hole(.25, (2.2, 1, 1), countersink=(.5, np.pi/2), depth=.6) \
        - m.box(4, 1, 2, origin=(-.5, 0, -.5))
    corner = m.box(3, 1.4, .3) + m.box(.3, 1.4, 2)
    rib = corner.rib(m.line((.3, .7, 1.7), (2.4, .7, .3)), .2, (-1, 0, -1))
    groove = m.box(3, 1.4, 1).groove(m.line((-1, .7, 1), (2.2, .7, 1)), .4, (0, 0, -.35))
    ball = m.sphere(1, (0, 0, 2.2))
    leg = m.disk(.45).extrude(4).until(ball)
    row([drilled, rib, groove, [(ball, None), (leg, '#6aabf1')]],
        ['holes, cut open', 'rib', 'groove', 'leg up to a ball'], [(25, -65), (28, -55), (28, -55), (10, -55)], (9, 2.7))


def vanish():
    m = sc.Model()
    plate = m.box(20, 12, 6) + m.cylinder(1, 3, origin=(5, 6, 6)) + m.box(2, 12, 4, origin=(12, 0, 6))
    case = m.box(20, 12, 9) - m.box(7, 8, 9, origin=(2, 2, 4)) - m.box(7, 8, 9, origin=(11, 2, 4))
    half = lambda s: s & m.box(60, 36, 60, origin=(-20, 6, -20))
    row([[(half(s), None)] for s in (plate, plate.offset(-1.2), case, case.offset(-1.2))],
        ['plate, boss and rib', 'offset by -1.2', 'two pockets', 'offset by -1.2'], [(25, -65)] * 4, (9, 2.7))


def shaded(things, titles, view, size, share=None):
    """Meshes and shapes side by side, drawn by structcad.render; things: lists of (thing, options of Scene.add)."""
    from structcad.render import Scene
    fig, axs = plt.subplots(1, len(things), figsize=size, gridspec_kw=dict(width_ratios=share))
    for ax, parts, t in zip(axs, things, titles):
        S = Scene(view=view)
        for what, options in parts:
            S.add(what, **options)
        ax.imshow(np.asarray(S.render(900).pixels))
        ax.set_title(t)
        ax.set_axis_off()
    plt.tight_layout()


def parts():
    """The five parts of five_parts.rst, made by the code on that page."""
    import doctest
    made = {}
    with open(os.path.join(here, 'source', 'five_parts.rst'), encoding='utf-8') as f:
        for e in doctest.DocTestParser().get_examples(f.read()):
            if 'mesh' not in e.source:
                exec(e.source, made)
    names = dict(crank='crankshaft', safe='flanged elbow', nut='threaded nut', frame='machined frame', girder='corrugated web')
    turn = dict(safe=lambda s: s.rotate(np.pi/2, axis=(1, 0, 0)))
    shaded([[(turn.get(k, lambda s: s)(made[k]), dict(color='#b9c9dc'))] for k in names], list(names.values()), (30, -50), (13, 3))


def wide():
    m = sc.Model()
    near = lambda f: lambda e: all(abs(f(*e.point_at(t))) < 1e-6 for t in (.1, .5, .8))     # noqa: E731
    step = m.box(40, 30, 10) + m.box(20, 30, 3, origin=(0, 0, 10))
    boss = m.cylinder(20, 6) + m.cylinder(8, 4, origin=(0, 0, 6))
    cham = (m.box(40, 30, 8) + m.box(16, 30, 12, origin=(0, 0, 8))).chamfer(2.5, near(lambda x, y, z: abs(x - 16) + abs(z - 20)))
    corner = near(lambda x, y, z: abs(x - 20) + abs(z - 10))
    blue = {'fillet': '#6aabf1'}
    row([step, [(step.fillet(5, corner), blue)],
         [(boss.fillet(6, near(lambda x, y, z: abs(np.hypot(x, y) - 8) + abs(z - 6))), blue)],
         [(cham.fillet(11, near(lambda x, y, z: abs(x - 16) + abs(z - 8))), blue)]],
        ['a step of 3', 'radius 5', 'boss of 4, radius 6', 'over a chamfer, radius 11'], (28, 40))


def beside():
    m = sc.Model()
    plate = m.box(80, 60, 10) + m.box(10, 60, 30, origin=(0, 0, 10))
    foot = lambda e: abs(e.midpoint[0] - 10) + abs(e.midpoint[2] - 10) < 1e-6               # noqa: E731
    hole = plate - m.cylinder(3, 60, origin=(15.5, 30, -5))
    slot = plate - m.box(80, 8, 60, origin=(12, 26, -5))
    boss = plate + m.cylinder(6, 12, origin=(17, 30, 10))
    row([hole, *[[(s.fillet(5, foot), {'fillet': '#6aabf1'})] for s in (hole, slot, boss)]],
        ['hole beside the wall', 'the fillet runs through it', 'a slot', 'a boss'], (32, -50))


def quads():
    m = sc.Model()
    s = m.rect(4, 2.4) - m.disk(.4, (1.4, 1.2, 0))
    rim = [e for e in s.edges if e.type == 'circle']
    fig, axs = plt.subplots(1, 3, figsize=(9, 2.1))
    for ax, mesh, t in zip(axs, (s.mesh(.25, element='quad'), s.mesh(.25, element='quad', rows={e: (4, .05, 1.2) for e in rim}),
                                 s.mesh(.5, element='quad', sizes={e: .06 for e in rim}, growth=1.15)),
                           ("element='quad'", 'rows={rim: (4, 0.05, 1.2)}', 'sizes={rim: 0.06}, growth=1.15')):
        flat(ax, corners(mesh))
        ax.set_title(t)
    plt.tight_layout()


def hexahedra():
    from structcad.mesh import swept_parts
    m = sc.Model()
    flange = m.cylinder(1., 1.5) + m.cylinder(2., .3) - m.cylinder(.7, 1.5)
    flange = flange.cut(*[m.cylinder(.15, 1., origin=(1.5*np.cos(a), 1.5*np.sin(a), -.5)) for a in np.arange(6)*np.pi/3])
    plies = (m.box(3, 2, .6) - m.cylinder(.4, .6, origin=(1.5, 1, 0))).mesh(.25, element='hex', layers={0: [.05, .05, .1, .1, .1, .1, .05, .05]})
    two = m.fragment([m.box(2, 2, .5), m.box(2, 2, 1, origin=(0, 0, .5)) - m.sphere(.8, (2, 0, 1.5))])
    mixed = two.mesh(.25, element={0: 'hex', 1: 'tet'})
    shaded([[(swept_parts(flange).mesh(.15, element='hex'), dict(elements=1.))], [(plies, dict(elements=1.))], [(mixed, dict(elements=1.))]],
           ['swept_parts(flange), hexahedra', 'layers with the heights of plies', 'hexahedra below, tetrahedra above'], (32, -50), (9, 2.6))


def shells():
    from structcad.shellmodel import shell_model
    m = sc.Model()
    part = m.box(90, 60, 3).fuse(m.box(34, 60, 3, origin=(0, 0, 3)), m.box(90, 3, 26, origin=(0, 28.5, 0)))
    fig = plt.figure(figsize=(9, 2.5))
    ax = fig.add_subplot(1, 4, 1)
    ax.imshow(picture(part, (24, -58), 760))
    ax.set_title('the solid')
    ax.set_axis_off()
    for k, joints in enumerate(('offset', 'links', 'strip')):
        M = shell_model(part, joints=joints).mesh(6.)
        ax = fig.add_subplot(1, 4, k + 2, projection='3d')
        for name, c in M.cells.items():
            t = np.broadcast_to(np.asarray(M.thickness[name]).reshape(len(c), -1).mean(1), len(c))
            ax.add_collection3d(Poly3DCollection(M.nodes[c], facecolor=np.where(t[:, None] > 4, matplotlib.colors.to_rgb('#f7c3a1'), matplotlib.colors.to_rgb(FILL)), edgecolor=LINE, linewidth=.3, clip_on=False))
        frame(ax, M.nodes, (24, -58), 1.05)
        ax.set_title("joints='%s'" % joints)
    plt.tight_layout()


if __name__ == '__main__':
    guide = dict(overview=overview, charts=charts, implicit=implicit,
                 booleans=booleans, features=features, sizes=sizes,
                 gradients=gradients, green=green, esp=esp, quads=quads, hexahedra=hexahedra)
    pages = dict(start=start, blends=blends, draft=draft, offsets=offsets, fill=fill, distances=distances,
                 triangles=triangles, frames=frames, lofts=lofts, details=details, vanish=vanish, wide=wide, parts=parts, beside=beside, shells=shells)
    every = {**guide, **pages}
    for name in sys.argv[1:] or every:
        every[name]()
        folder = os.path.join(here, 'source', 'guide' if name in guide else '')
        plt.savefig(os.path.join(folder, 'fig_%s.png' % name), dpi=130,
                    bbox_inches='tight', pad_inches=0.05)
        plt.close('all')
    # every figure that a page shows must be made here
    for folder, made in ((os.path.join(here, 'source', 'guide'), guide), (os.path.join(here, 'source'), pages)):
        for path in set(glob.glob(os.path.join(folder, '*.rst'))) - {os.path.join(folder, n) for n in ('speed_opencascade.rst', 'speed_tables.rst')}:     # its figures: verification/speed
            used = set(re.findall(r'figure:: fig_(\w+)\.png', open(path).read()))
            assert used <= set(made), (path, used - set(made))
