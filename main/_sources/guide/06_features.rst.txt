Solids from curves, and changes of solids
=========================================

This chapter shows which operations there are and what each is good for. Each group
has a page of its own with the theory and the choices to make.

.. figure:: fig_features.png
    :width: 100%

    A block with all edges rounded, a box opened and hollowed, a mitred sweep and
    a loft.

.. list-table::
    :header-rows: 1
    :widths: 50 26 24

    * - Task
      - Methods
      - Page
    * - Move a section along a line, about an axis or along a path; join sections
      - ``extrude``, ``revolve``, ``sweep``, ``loft``
      - :doc:`../sweeps_lofts_features`
    * - Drill holes, add ribs, cut grooves, end at another body
      - ``hole``, ``rib``, ``groove``, ``until``, ``extrude_to``
      - :doc:`../sweeps_lofts_features`
    * - Round or cut edges
      - ``fillet``, ``chamfer``
      - :doc:`../blends`
    * - Give walls a slope for casting or moulding
      - ``draft``
      - :doc:`../draft`
    * - Draw parallel outlines, fit curves and surfaces to points, close holes
      - ``offset_wire``, ``approximate``, ``coons``, ``gordon``, ``fill``
      - :doc:`../curves_fill`
    * - Make walls of constant thickness
      - ``offset``, ``shell``, ``thicken``
      - below

Sections that move
------------------

A loft shows how a dimension enters a shape. The chord of the tip is a
parameter here:

.. code-block:: python

    >>> import numpy as np
    >>> import structcad as sc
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
Sections may have holes. A hollow section lofts to a hollow solid without a Boolean:

.. code-block:: python

    >>> ring = lambda z, R: m.disk((0, 0, z), R) - m.disk((0, 0, z), R/2)
    >>> tube = m.loft([ring(0, 1.), ring(2, 1.)])
    >>> print('%.6f %.6f' % (tube.volume, 2*np.pi*(1 - .25)))
    4.712389 4.712389

The notebook :doc:`../notebooks/ex_wing_box` uses lofts for a wing box.

Rounded edges
-------------

.. code-block:: python

    >>> m = sc.Model(L=4., W=2., H=1., r=.2)
    >>> block = m.box(m['L'], m['W'], m['H'])
    >>> s = block.fillet(m['r'])
    >>> a, b, c, r = 3.6, 1.6, .6, .2                    # inner box and ball
    >>> V = a*b*c + 2*r*(a*b + b*c + c*a) + np.pi*r**2*(a + b + c) + 4/3*np.pi*r**3
    >>> abs(s.volume/V - 1) < 1e-11
    True

This is the formula of Steiner for a convex body with a layer of thickness
:math:`r` around it. It holds for every convex solid with all its edges rounded.

.. warning::

    Keep the radius below half of the thickness. Above it, the roundings of two
    opposite edges overlap. This is not always refused: the block above with
    ``r=0.6`` gives a closed solid with a sharp ridge at mid-height, on which no
    ball of that radius has rolled.

Offsets and shells
------------------

``offset(d)`` moves every face outwards by :math:`d`. Corners stay sharp, or get pipes and
spheres with ``joints='round'``; faces may vanish and gaps may close
(:doc:`../offset`). Planes stay planes, and cylinders, cones, spheres and tori change their radii. A NURBS face keeps its
control points and stores the distance (:doc:`03_geometry`). Where a sharp edge
moves outwards, the neighbouring faces must reach further than before. A NURBS
patch is then continued with the same polynomials.

``shell(t, open)`` makes a hollow solid. The faces selected by ``open`` are
removed. The wall lies inside, or outside with ``outward=True``:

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

``thicken(t, side)`` makes a solid from a sheet, which becomes its middle surface or
one of its sides.

All three keep the topology. They are refused with a message where the wall is thicker than
the radius of curvature allows, or where an edge would vanish.

The order of operations
-----------------------

1. Make the outline and the solids, and join them.
2. Add the draft, because it needs walls that still end at sharp edges.
3. Round and chamfer edges.
4. Hollow the part. The walls inside then follow the roundings, whose convex radii must be larger than the
   thickness of the wall.
5. Drill the holes, all in one call (:doc:`05_booleans`).

Rules that select faces and edges are evaluated at every rebuild, on the shape as it is at
that step. A tag given early is therefore safer than a rule that counts on the
position of a face (:doc:`02_parameters`).
