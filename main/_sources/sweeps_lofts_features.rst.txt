Sweeps, lofts and features
==========================

A *sweep* moves a section along a path. A *loft* joins given sections. A *feature*, such as a hole, a rib or a groove,
changes a body that exists.

Which one to use
----------------

- The section keeps its shape, or only turns and scales: :meth:`.Model.sweep`. For a straight line and a circle,
  :meth:`.Model.extrude` and :meth:`.Model.revolve` do the same and need no path.
- The section changes from one given shape to another: :meth:`.Model.loft`. If the way between them matters, give a ``spine``.
- The end of an extrusion depends on another body: :meth:`.Shape.extrude_to` for the surface of one face,
  :meth:`.Shape.until` for a whole body.

A sheet from a wire has the normals of all its faces on one side, whatever the directions of the curves in the wire. A pressure on a vessel of revolution therefore has
one sign. The first face decides which side it is, and the direction in which a line is drawn does not change it: a disk revolved about z looks along z, a cylinder outwards. Sheets that are revolved one by one
and joined afterwards can therefore disagree along their common edge, as the floor and the wall of a tank do; :meth:`.Shape.orient` turns those that need it.

The frame of a sweep
--------------------

.. figure:: fig_frames.png
    :width: 100%

    Top: one flat section on one rising path, with three frames. Bottom: three ways round a kink.

A path fixes the tangent of the section but not its rotation about the tangent. ``frame`` makes this choice.

.. list-table::
    :header-rows: 1
    :widths: 18 42 40

    * - Argument
      - Rotation about the tangent
      - Typical use
    * - ``'minimal'``
      - none [Wang2008]_
      - pipes, cables, stiffeners
    * - ``'frenet'``
      - follows the curvature vector
      - helical springs
    * - ``(x, y, z)``
      - this direction stays in the plane of the section
      - ramps, rails, stringers that stay upright
    * - ``'fixed'``
      - the section is only moved, not turned
      - mouldings with a constant horizontal section
    * - ``guide=wire``
      - towards a second wire
      - ducts and fairings between two curves

If the section is perpendicular to the path and its centroid lies on it, the volume is the area times the length of the path (the
rule of Pappus), whatever the twist. This is a good check. With the upright and the fixed frame the section is in general not perpendicular to the
path, so the volume is smaller.

A section that is not perpendicular is easily made by mistake: a disk upright at the start of a helix leans by the pitch angle, and the wire
gets thinner by the cosine of this angle. For round bars and tubes give the radius, or the outer and the inner radius, instead of a face. The section then stands on the
start of the path, perpendicular to it:

.. code-block:: python

    >>> import numpy as np
    >>> import structcad as sc
    >>> m = sc.Model(R=20., d=4.)
    >>> spring = m.sweep(m['d']/2, m.helix(m['R'], pitch=10, turns=6))
    >>> print('%.9f' % (spring.volume/(np.pi*2**2*6*np.hypot(2*np.pi*20, 10))))      # Pappus
    1.000000000
    >>> pipe = m.sweep((30, 25), m.arc(100, 0, np.pi/2, (0, 0, 0)))
    >>> print('%.9f' % (pipe.volume/(np.pi*(30**2 - 25**2)*50*np.pi)))
    1.000000000

The legs of a spring are tangent to its helix: ``m.helix(12, pitch=5, turns=4).extend(40, 40)`` adds them. Lines from computed numbers would not stay tangent when the
radius changes, and the sweep refuses them.

The Frenet frame does not exist where the path is straight: a straight part takes the frame of the curved part beside it. At a point of inflection, where the frame would jump, the sweep is refused. A closed path in space does not
bring the minimal frame back to its start: the angle that is missing is a property of the path.
``twist='close'`` distributes it over the length.

Kinks
-----

At a kink the two parts are extended until they meet (``corners='miter'``), the outer side is revolved about the kink
(``'round'``), or the path is rounded first (``bend=radius``).

For a mitre the two parts must end on a common surface. Let :math:`x` be the position from the corner, :math:`n_i` the
unit normals of the two parts of the path, :math:`k_i` their curvatures and :math:`u` the distance of a point of the section from the
path. The point then moves on two lines or circles, which meet where

.. math::
    :label: fea_mitre

    n_i \cdot x - \tfrac{1}{2} k_i |x|^2 = u - \tfrac{1}{2} k_i u^2,
    \qquad i = 1, 2

Between straight parts, :math:`k_i = 0`, this is the plane that bisects the angle. Next to an arc it is curved.

.. code-block:: python

    >>> import numpy as np
    >>> import structcad as sc
    >>> m = sc.Model(r=.1)
    >>> disc = m.disk(m['r'], normal=(1, 0, 0))
    >>> path = m.polyline([(0, 0, 0), (2, 0, 0), (2, 3, 0)])
    >>> print('%.6f %.6f' % (m.sweep(disc, path).volume, np.pi*.1**2*5))
    0.157080 0.157080

If the path also leaves the plane of the kink, the corners of a section on one side do not meet those on the other. Then only
sections without corners, such as pipes, have a common edge. Others are refused.

Lofts
-----

.. figure:: fig_lofts.png
    :width: 100%

    A square, a circle and a larger circle joined by straight lines and by one smooth surface; a loft that ends in a point; and a
    hollow section.

A loft joins points at the same place of all sections, so the place of the first point matters. Sections with the same
number of edges are joined edge by edge. Otherwise corners are carried over at equal fractions of the length. Other
programs use other rules, so volumes of the same sections can differ between programs by a percent.

At its ends a smooth loft can leave tangent to neighbouring faces (``tangents``). This removes the crease, where stress would
otherwise concentrate.

If the sections are splines themselves, their knots move with the design. They belong to the shape, so every section is
cut at the knots of all others, with the knots as expressions.

Features
--------

.. figure:: fig_details.png
    :width: 100%

    A counterbored and a countersunk hole, a rib, a groove, and a cylinder that ends at a ball.

.. code-block:: python

    >>> m = sc.Model(t=.1)
    >>> corner = m.box(3, 1, .2) + m.box(.2, 1, 2)
    >>> profile = m.line((.2, .5, 1.2), (1.7, .5, .2))
    >>> s = corner.rib(profile, m['t'], (-1, 0, -1))
    >>> v = s.measure()                          # the rib is a triangle of the area 0.75
    >>> print('%.6f %.6f' % (v['measure'] - corner.volume, v['d_measure'][0]))
    0.075000 0.750000

A rib needs only its free side: the web between this profile and the body is found by itself. The profile may begin or end along the direction, as the flat top of a gusset does. A hole through the whole body
needs no depth, so it stays a through hole when the plate gets thicker.

Limits
------

- Sweeps along splines and laws of twist or scale are interpolated, not exact: to some :math:`10^{-11}` of the length of the path.
- A loft that ends in a point off its axis has a pole, a side of the chart that is a single point. Quadratic tetrahedra
  next to it can be inverted, and the mesh warns of them. Cones on their axis do not have this problem.
- Ribs and grooves follow planar profiles. For others, fuse or subtract a sweep.

The notebook :doc:`notebooks/sweeps_lofts_features` compares examples of all kinds with known volumes.

References
----------

.. [Wang2008] Wang, W., Jüttler, B., Zheng, D., Liu, Y. (2008). Computation of
   rotation minimizing frames. ACM Transactions on Graphics, 27(1), 1-18.
   `doi:10.1145/1330511.1330513 <https://doi.org/10.1145/1330511.1330513>`_
