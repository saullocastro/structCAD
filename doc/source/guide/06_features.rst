Fillets, offsets, shells, sweeps and lofts
==========================================

.. figure:: fig_features.png
    :width: 100%

    A block with all edges rounded, a box opened and hollowed, a mitred sweep and
    a loft.

Fillets
-------

The fillet of an edge is the surface that a ball of radius :math:`r` leaves when
it rolls along the edge and touches both faces.

**Exact fillets.** For a straight edge between planes this is a cylinder, for a
circular edge between coaxial faces a torus, and at a corner a sphere. These are
used where possible (``method='exact'``).

**General fillets.** For all other edges the centre :math:`C` of the ball is found
first. It lies at the distance :math:`r` from both faces, so it is an implicit vertex
(:doc:`04_topology`) of the two faces moved by :math:`r` and a section plane. The
section of the blend is the circular arc between the contact points :math:`l`
and :math:`r_c`. As a rational curve of degree 2 it has a middle control point
:math:`M` with the weight :math:`w`:

.. math::
    :label: fea_arc

    a = l - c, \quad b = r_c - c, \quad q = a \cdot a, \quad k = a \cdot b

.. math::
    :label: fea_mid

    M = c + (a + b) \, \frac{q}{q + k}, \qquad
    w = \sqrt{\tfrac{1}{2} \left( 1 + \frac{k}{q} \right)}

For a constant radius :math:`c = C`. If the radius varies along the path, the ball
touches the blend along another circle, whose centre is

.. math::
    :label: fea_var

    c = C - C' \, \frac{r \, r'}{|C'|^2}

with derivatives along the path of the centres. All of this is made of
expressions. A rational surface of degree 9 along the path and 2 across it
interpolates the sections. Their number is increased until the error halfway
between them is below :math:`10^{-9}` of the size.

.. code-block:: python

    >>> import numpy as np
    >>> import structcad as sc
    >>> m = sc.Model(L=4., W=2., H=1., r=.2)
    >>> block = m.box(m['L'], m['W'], m['H'])
    >>> s = block.fillet(m['r'])
    >>> a, b, c, r = 3.6, 1.6, .6, .2                    # inner box and ball
    >>> V = a*b*c + 2*r*(a*b + b*c + c*a) + np.pi*r**2*(a + b + c) + 4/3*np.pi*r**3
    >>> abs(s.volume/V - 1) < 1e-11
    True

This is the formula of Steiner for a convex body with a layer of thickness
:math:`r` around it. It holds for every convex solid with all its edges rounded.

Two or three filleted edges of equal, constant radius may meet at a corner of
three faces. ``fillet(radius=(r1, r2), between=(p1, p2))`` varies the radius
linearly from one point to another.

.. note::

    Keep the radius below half of the thickness. Above it, the roundings of two
    opposite edges overlap. This is not always refused: the block above with
    ``r=0.6`` gives a closed solid with a sharp ridge at mid-height, on which no
    ball of that radius has rolled.

``chamfer(length, edges, length2)`` cuts straight edges between planes and
circular edges between coaxial faces.

Offsets and shells
------------------

``offset(d)`` moves every face outwards by :math:`d`. Corners stay sharp, or get pipes and
spheres with ``joints='round'``; faces may vanish and gaps may close
(:doc:`../offset`). Planes stay planes, and cylinders, cones, spheres and tori change their radii. A NURBS face keeps its
control points and stores the distance (:doc:`03_geometry`). Where a sharp edge
moves outwards, the neighbouring faces must reach further than before. A NURBS
patch is then continued with the same polynomials.

``shell(t, open)`` makes a hollow solid. The faces selected by ``open`` are
removed, the wall lies inside, or outside with ``outward=True``:

.. code-block:: python

    >>> m = sc.Model(t=.1)
    >>> tray = m.box(4, 2, 1).shell(m['t'], open='zmax')
    >>> print('%.6f %.6f' % (tray.volume, 4*2*1 - 3.8*1.8*.9))
    1.844000 1.844000
    >>> print('%.6f' % tray.measure()['d_measure'][0])
    16.920000

The last value is
:math:`\partial V/\partial t = 2(W - 2t)(H - t) + 2(L - 2t)(H - t)
+ (L - 2t)(W - 2t)`.

``thicken(t, side)`` makes a solid from a sheet, which is its middle surface or
one of its sides.

Offsets are refused with a message where the wall is thicker than the radius of
curvature allows.

Sweeps
------

``sweep(section, path)`` moves a face or a wire along a path. The section keeps its
angle to the path and does not turn about it; frames with this property are called
rotation minimising [Wang2008]_. Lines give extrusions, arcs give surfaces of
revolution, both exact. Splines are followed to :math:`10^{-9}` of the length of the
path.

At a kink the two parts must end on a common surface. Let :math:`x` be the position
from the corner, :math:`n_i` the unit normals of the two parts of the path,
:math:`k_i` their curvatures and :math:`u` the distance of a point of the section from
the path. The point then moves on two lines or circles, which meet where

.. math::
    :label: fea_mitre

    n_i \cdot x - \tfrac{1}{2} k_i |x|^2 = u - \tfrac{1}{2} k_i u^2,
    \qquad i = 1, 2

With straight parts, :math:`k_i = 0`, this is the plane that bisects the angle.

.. code-block:: python

    >>> square = m.rect(.2, .2, origin=(-.1, -.1, 0))
    >>> path = m.polyline([(0, 0, 0), (0, 0, 2), (3, 0, 2)])
    >>> print('%.6f' % m.sweep(square, path).volume)        # 0.2*0.2*(2 + 3)
    0.200000

Lofts
-----

``loft(sections)`` passes a surface through sections with equal numbers of edges.
With ``ruled=True`` consecutive sections are joined by straight lines; otherwise
splines run through corresponding points. Points of equal curve parameter
correspond to each other. If the sections are splines themselves, their
breakpoints move with the design. They belong to the shape, so every section is cut
at the breakpoints of all others, with the breakpoints as expressions.

.. code-block:: python

    >>> m = sc.Model(tip=1.)
    >>> S = [m.rect(2, 1), m.rect(m['tip'], .5, origin=(.5, .25, 3))]
    >>> wing = m.loft(S, ruled=True)
    >>> print('%.6f' % wing.volume)
    3.500000
    >>> print('%.6f' % wing.measure()['d_measure'][0])
    1.000000

The section at the height :math:`3 \eta` has the sides
:math:`2 - (2 - c) \eta` and :math:`1 - \eta/2` with :math:`c` for ``tip``, so
:math:`\partial V/\partial c = 3 \int_0^1 \eta (1 - \eta/2) \, \mathrm{d}\eta = 1`.
The notebook :doc:`../notebooks/ex_wing_box` uses lofts for a wing box.

References
----------

.. [Wang2008] Wang, W., Jüttler, B., Zheng, D., Liu, Y. (2008). Computation of
   rotation minimizing frames. ACM Transactions on Graphics, 27(1), 1-18.
   `doi:10.1145/1330511.1330513 <https://doi.org/10.1145/1330511.1330513>`_
