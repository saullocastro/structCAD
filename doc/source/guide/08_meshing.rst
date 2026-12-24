Meshing
=======

A mesh is made from low to high dimension: first the vertices, then the edges, the
faces, and the solids. Each step keeps the nodes of the step before, so meshes of
neighbouring parts fit together.

.. list-table::
    :header-rows: 1
    :widths: 20 25 25 30

    * - ``element``
      - linear
      - quadratic
      - for
    * - (edges)
      - ``line2``
      - ``line3``
      - wires and edges, beams
    * - ``'tri'``
      - ``tri3``
      - ``tri6``
      - sheets
    * - ``'quad'``
      - ``quad4``
      - ``quad8``, ``quad9``
      - sheets, all quadrilateral
    * - ``'tet'``
      - ``tet4``
      - ``tet10``
      - all solids
    * - ``'wedge'``
      - ``wedge6``
      - ``wedge15``
      - solids that can be swept
    * - ``'hex'``
      - ``hex8``
      - ``hex20``
      - solids that can be swept

.. code-block:: python

    >>> import numpy as np
    >>> import structcad as sc
    >>> m = sc.Model(L=4.)
    >>> b = m.box(m['L'], 2., 1.)
    >>> for element in ('tet', 'wedge', 'hex'):
    ...     M = b.mesh(.5, element=element, order=2)
    ...     print(*M.cells, abs(M.measure() - 8) < 1e-12)
    tet10 True
    wedge15 True
    hex20 True

Element size
------------

The size wanted at a point is the smallest of

- the ``size`` of the mesh and the ``sizes`` given for a face, an edge, a vertex or
  a tag;
- where the geometry is curved, ``angle`` divided by the largest curvature. An
  element then spans at most this angle, 0.35 rad (20 degrees) if not given.

Sizes may not jump. Along an edge with the arc length :math:`s`, and in a similar way
inside a face,

.. math::
    :label: msh_growth

    h(s_1) \le h(s_2) + (\gamma - 1) \, |s_1 - s_2|

with :math:`\gamma` the argument ``growth``, 1.35 if not given.

.. figure:: fig_sizes.png
    :width: 100%

    The same plate with a uniform size, with a smaller ``angle``, and with
    quadrilaterals and a smaller size on the hole.

Edges
-----

An edge of length :math:`\ell` gets about

.. math::
    :label: msh_edge

    n = \int_0^{\ell} \frac{\mathrm{d}s}{h(s)}

elements, rounded to an integer, and its nodes lie where this integral has equal
steps. The argument ``counts`` sets :math:`n` for chosen edges.

Triangles
---------

A face is meshed in its chart. The nodes of its edges are joined by a Delaunay
triangulation, new nodes are inserted where triangles are too large, and the result is
improved by moving nodes and flipping edges. Lengths and angles are measured in
space, or with the metric of the surface as long as the triangles are still large
against the curvature.

Quadrilaterals
--------------

For ``element='quad'`` the face is meshed with triangles of twice the size. Pairs of
triangles are joined to quadrilaterals. Then every quadrilateral is divided into
four and every triangle that is left into three. The mesh has only quadrilaterals, and
no triangles in difficult corners. Faces with four edges listed in ``mapped`` get a
regular grid.

Hexahedra and wedges
--------------------

A solid is *sweepable* if two opposite faces have the same outline and the faces between
them have four edges. The mesh of the first face is copied to the second one,
in layers. For other solids ``'hex'`` stops with a message, and ``'wedge'`` gives
tetrahedra. Dividing a solid with ``fragment`` often makes its parts sweepable.

Tetrahedra
----------

The nodes of the surface are joined by a Delaunay tetrahedralisation, one node after
another [Bowyer1981]_ [Watson1981]_, with exact tests of orientation
[Shewchuk1997]_. Edges and triangles of the surface that are missing are recovered,
so the surface mesh is kept as it is. Nodes are then inserted inside, and the shape of
the tetrahedra is improved.

If a part cannot be meshed at the given size, the size is reduced where the
difficulty is, up to five times. Then an error is raised.

Quadratic elements
------------------

With ``order=2`` every element edge gets a node at its middle:

- on a CAD edge at the point with equal distance to both ends, and on a face
  halfway between them in the chart, so the node lies on the exact geometry;
- inside a solid at the mean of the two ends in space.

The error of a boundary made of chords falls with :math:`h^2`, that of parabolas
through points of the curve with :math:`h^4`. The notebook
:doc:`../notebooks/ex_meshes` measures both rates.

A curved element that is much larger than the wall can turn inside out. The mesh
is then made again with 0.7 times the ``angle``, up to four times. If inverted elements
remain, a warning says how many.

Checks
------

``quality()`` gives, for each type of element, the smallest ratio

.. math::
    :label: msh_quality

    \frac{\min_e \det J}{\max_e |\det J|}

over the nodes and integration points of an element, the number of elements where it
is not positive (``inverted``), and the extreme angles. In a mesh of a surface an
element counts as inverted where its normal points against the exact normal of the
face, so elements that ``morph`` has folded over are found too:

.. code-block:: python

    >>> q = b.mesh(.5, element='hex').quality()['hex8']
    >>> sorted(q)
    ['inverted', 'min_jacobian_ratio', 'n']
    >>> q['inverted']
    0

.. warning::

    For triangles and quadrilaterals in space :math:`\det J` is replaced by the area
    :math:`|X_{,\xi} \times X_{,\eta}|`, which is never negative. A sheet mesh that
    folds over itself after a large ``morph`` is therefore **not** reported.
    Compare ``mesh.measure(X)`` with the area of the rebuilt shape: folded elements
    make it larger.

``measure()`` integrates the elements themselves. The difference to the volume of
the shape is the error of the discretisation.

Limits
------

- Keep the size below about twice the thickness of a wall. With larger tetrahedra
  the dihedral angles, those between two faces of an element, become very small. ``part.min_thickness(h)`` finds the
  thinnest wall (:doc:`../distance`).
- Sheets inside a solid are not yet kept by the mesh of the solid.
- All-quadrilateral surfaces cannot be combined with tetrahedra.

References
----------

.. [Bowyer1981] Bowyer, A. (1981). Computing Dirichlet tessellations. The Computer
   Journal, 24(2), 162-166. `doi:10.1093/comjnl/24.2.162
   <https://doi.org/10.1093/comjnl/24.2.162>`_

.. [Watson1981] Watson, D. F. (1981). Computing the n-dimensional Delaunay
   tessellation with application to Voronoi polytopes. The Computer Journal, 24(2),
   167-172. `doi:10.1093/comjnl/24.2.167
   <https://doi.org/10.1093/comjnl/24.2.167>`_

.. [Shewchuk1997] Shewchuk, J. R. (1997). Adaptive precision floating-point
   arithmetic and fast robust geometric predicates. Discrete & Computational
   Geometry, 18, 305-363. `doi:10.1007/PL00009321
   <https://doi.org/10.1007/PL00009321>`_
