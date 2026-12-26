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
      - sheets, quadrilaterals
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

A rounding much smaller than the mesh would need very many elements to satisfy ``angle``. A lower limit
therefore holds for the size that follows from the curvature. By default it is a tenth of the size that applies
to the face, or :math:`\sqrt{A}/20` for a small face of the area :math:`A`, but not less than ``size/40``. Smaller
``sizes`` given for a place are kept. A warning names the faces where an element turns by more
than one radian because of the limit, and another one the faces whose curvature multiplies the number of elements.
``min_size`` sets the limit, and 0 removes it:

.. code-block:: python

    >>> import warnings
    >>> rod = m.box(20., 20., 5.).fillet(.02, lambda e: abs(e.tangent[2]) > .9)
    >>> with warnings.catch_warnings(record=True) as w:
    ...     warnings.simplefilter('always')
    ...     coarse, fine = (rod.mesh(4., min_size=h) for h in (None, .01))
    >>> len(fine.nodes) > 10*len(coarse.nodes)
    True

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

For ``element='quad'`` a triangulation gives the sizes, and a field of directions that follows the borders gives the
orientation. Points are placed one element apart along these directions, joined to triangles, and pairs of triangles become
quadrilaterals, as in [Remacle2013]_. The remaining triangles are moved towards each other until they
join, and the quadrilaterals are improved. A face with four sides and suitable numbers of nodes gets a grid. A triangle stays only where
no convex quadrilateral fits, as in the tip between two circles that touch. ``counts`` may be odd.

.. figure:: fig_quads.png
    :width: 100%

    A plate with a hole. Left: only the size is given. Middle: four rows of elements around the hole. Right: a small size at the hole, from which the elements
    grow slowly up to the size of the plate.

Rows along edges
----------------

Beside a hole or a weld the stress is read from rows of elements with a known height. ``rows`` gives, for edges or tags,
the number of rows and the height of the first one. Here three rows with the heights 0.05, 0.05 and 0.05:

.. code-block:: python

    >>> hole = m.rect(4., 3.) - m.disk(.5, (2., 1.5, 0))
    >>> rim = [e for e in hole.edges if e.type == 'circle']
    >>> M = hole.mesh(.3, element='quad', rows={e: (3, .05, 1.) for e in rim})
    >>> r = np.linalg.norm(M.nodes - [2, 1.5, 0], axis=1)
    >>> bool(all((abs(r - x) < 1e-9).any() for x in (.5, .55, .6, .65)))
    True

A third number is the ratio of the heights of neighbouring rows. Rows that do not fit between the edges are refused.

Hexahedra and wedges
--------------------

A solid is *sweepable* if two opposite faces have the same outline and the faces between
them have four edges. The mesh of the first face is copied to the second one,
in layers. The first side may consist of several faces, for example a plate with the
outline of a load. In a stack, the mesh goes from one solid to the next. For other
solids ``'hex'`` stops with a message that gives the reason, and ``'wedge'`` gives
tetrahedra.

.. figure:: fig_hexahedra.png
    :width: 100%

    A flange divided into parts that can be swept, a laminate with one layer for each ply, and hexahedra joined to tetrahedra by pyramids.

``layers`` sets the layers of a solid: a number, a number with the ratio of neighbouring heights, or a list of heights, as for the plies of a laminate:

.. code-block:: python

    >>> M = m.box(2., 1., .5).mesh(.5, element='hex', layers={0: [.1, .15, .25]})
    >>> print(*(float(z) for z in np.unique(M.nodes[:, 2].round(9))))
    0.0 0.1 0.25 0.5

``swept_parts`` divides a solid with bosses, flanges or ribs into parts that can be swept, along the planes and cylinders of its own faces. It
returns a shape with the same parameters. Other cuts are given as sheets:

.. code-block:: python

    >>> from structcad.mesh import swept_parts
    >>> tee = m.box(4., 2., .3) + m.box(4., .3, 1.5, origin=(0, .85, 0))
    >>> parts = swept_parts(tee)
    >>> print(*parts.mesh(.3, element='hex').cells, abs(parts.volume - tee.volume) < 1e-12)
    hex8 True

Hexahedra beside tetrahedra
---------------------------

``element`` may give the element of each solid, by its number. Where hexahedra meet tetrahedra, pyramids stand on the
quadrilaterals [Bedrosian1992]_, so that no node hangs on a side:

.. code-block:: python

    >>> two = m.fragment([m.box(1., 1., .5), m.box(1., 1., 1., origin=(0, 0, .5))])
    >>> print(*sorted(two.mesh(.3, element={0: 'hex', 1: 'tet'}).cells))
    hex8 pyramid5 tet4

A constant strain is reproduced exactly by such meshes, linear and quadratic. The notebook :doc:`../notebooks/ex_quads_and_hexahedra` shows all of this on a
stiffened panel and a flange.

Tetrahedra
----------

The nodes of the surface are joined by a Delaunay tetrahedralisation, one node after
another [Bowyer1981]_ [Watson1981]_, with exact tests of orientation
[Shewchuk1997]_. Edges and triangles of the surface that are missing are recovered,
so the surface mesh is kept as it is. Nodes are then inserted inside, and the shape of
the tetrahedra is improved.

Away from the surface the size grows with ``growth``, up to ``inner`` times ``size``. The
default of 1.25 gives about 0.6 times the elements of ``inner=1``.
For a hollow sphere under pressure and a bar in bending, both with known stresses, the
error in the energy norm is 1 to 10 % smaller than on Gmsh's Delaunay meshes with the same
number of unknowns, and the smallest dihedral angle is 25 to 29 degrees instead of
12 to 17.

If a part cannot be meshed at the given size, the size is reduced where the
difficulty is, up to nine times. Then an error is raised. A frequent reason is a notch close
to a curved face: the flat triangles of the face cut through the wall between them.

Supports and loads
------------------

Tags lead from the geometry to the nodes. Give a tag to a tool before a Boolean, or to the faces that a rule selects; both stay with the shape in later operations and in a rebuild.
``nodes_of`` gives the nodes of a face, :func:`structcad.structural.nodal_loads` the forces at the nodes, and an exported file has a set of nodes for every tag:

.. code-block:: python

    >>> from structcad.structural import nodal_loads
    >>> beam = sc.Model(h=3.)
    >>> foot = beam.box(4., 2., .5) - beam.cylinder(.3, .5, origin=(3., 1., 0)).tag('bolt')
    >>> part = (foot + beam.box(.5, 2., beam['h'])).tag('load', lambda f: f.centroid[2] > beam['h'].value - 1e-9)
    >>> M = part.mesh(.5, order=2)
    >>> held = np.unique(np.concatenate([M.nodes_of(f) for f in part.faces_with('bolt')]))
    >>> bool(np.allclose(np.hypot(*(M.nodes[held, :2] - [3., 1.]).T), .3))
    True
    >>> F = nodal_loads(M, on='load', force=(0, 0, -10.))      # a force per area; the face is 0.5 x 2
    >>> print('%.6f' % F.sum(0)[2])
    -10.000000

Sheets, edges and vertices inside a solid
-----------------------------------------

A stiffener that ends inside a solid, a bonded layer or a line of sensors is joined to
the solid by ``fragment``. The mesh of the solid then has their nodes, and the
triangles of a sheet are faces of the tetrahedra on both of its sides:

.. code-block:: python

    >>> block = m.box(m['L'], 2., 1.)
    >>> web = m.line((0, 1, .5), (m['L'], 1, .5)).extrude((0, 0, 2.))
    >>> M = block.fragment(web).mesh(.5)
    >>> shared = np.intersect1d(M.solid_cells['tet4'], M.surface_cells['tri3'])
    >>> bool(((M.nodes[shared][:, 2] > .6) & (abs(M.nodes[shared][:, 1] - 1) < 1e-9)).any())
    True

To do so the mesher recovers the triangles of the sheet like those of the surface, and
cuts the tetrahedral mesh open along them: each side has its own copy of the nodes
until the mesh is finished. Hexahedra and wedges need a sheet with four edges that runs from
one end of the sweep to the other.

Thin walls
----------

A tetrahedron of the size :math:`h` that fills a wall of the thickness :math:`t` has a
dihedral angle of about

.. math::
    :label: msh_thin

    \alpha \approx \arctan \frac{t}{h}

Moving nodes cannot change this. The mesher measures the thickness from each triangle to the
opposite face. If :math:`h > 2t` it uses smaller elements there, down to a tenth of ``size``. With
``thin='sweep'`` it fills the solid with wedges through the thickness, if the solid
can be swept. A warning says which. ``report`` gives the smallest dihedral angle of the final mesh:

.. code-block:: python

    >>> import warnings
    >>> plate = m.box(6., 6., .2)
    >>> with warnings.catch_warnings():
    ...     warnings.simplefilter('ignore')
    ...     for thin in (None, 'refine'):
    ...         print(plate.mesh(1., thin=thin).report['solids'][0]['smallest_dihedral'] > 18)
    False
    True

One layer of linear tetrahedra is too stiff in bending. ``through=n`` asks for :math:`n` layers: every way along sides of
elements from one face of the wall to the other has at least :math:`n` sides, except next to the rim from 3 layers on. The
number of elements grows with :math:`n^3`, so wedges or quadratic elements are often the better choice:

.. code-block:: python

    >>> with warnings.catch_warnings():
    ...     warnings.simplefilter('ignore')
    ...     n = [len(plate.mesh(1., through=k).cells['tet4']) for k in (1, 2)]
    >>> n[1] > 4 * n[0]
    True

Towards a sharp edge the thickness goes to zero at every size, so there is no refinement. A blunt edge, such as the trailing edge
of a blade, is refined like a wall.

Periodic meshes
---------------

A unit cell or a sector of a rotor needs equal meshes on opposite sides, so that the unknowns of partner nodes can be
tied. ``periodic`` lists the pairs, as faces or tags, and for sheets also as edges:

.. code-block:: python

    >>> cell = m.box(1., 1., 1.) - m.cylinder(.3, 1., origin=(.5, .5, 0))
    >>> M = cell.mesh(.2, periodic=[('xmin', 'xmax'), ('ymin', 'ymax')])
    >>> i, j = M.periodic[0].T
    >>> bool(np.allclose(M.nodes[j] - M.nodes[i], (1, 0, 0)))
    True

The second side is not meshed: it gets the moved nodes and elements of the first. By default the motion is the translation
between the centres. A rotation is given as ``(angle, axis)`` or ``(angle, axis, origin)``. Sides that the motion does not take to each
other are refused, also if only an edge or a vertex differs. The notebook :doc:`../notebooks/unit_cell` computes the conductivity of a
pattern of holes with such a mesh.

Quadratic elements
------------------

With ``order=2`` every element edge gets a node at its middle:

- on a CAD edge at the point with equal distance to both ends, and on a face
  halfway between them in the chart, so the node lies on the exact geometry;
- inside a solid at the mean of the two ends in space.

The error of a boundary made of chords falls with :math:`h^2`, that of parabolas
through points of the curve with :math:`h^4`. The notebook
:doc:`../notebooks/ex_meshes` measures both rates.

A tetrahedron that is good with straight sides can become flat when its sides on the
surface are bent. If three of them leave a corner in the same smooth surface, their
tangents lie in one plane, and :math:`\det J` is zero there. A single element like this
can spoil the stress at a node: in the fan blade of :doc:`../notebooks/show_fan_blade`
one with an angle of 2 degrees gave 260 MPa instead of 155. The elements next to
curved surfaces are therefore improved a second time, with the angles of the curved
element at all its nodes. Only the inside changes; the nodes on the surface stay.

In 95 solids with curved faces the median of the smallest angle in a mesh is 20 degrees, against
12 for Gmsh at the same sizes. Without its optimiser of high order elements 36 of these Gmsh meshes had
inverted elements, here none (``verification/mesh_quality``).

A curved element that is much larger than the wall can turn inside out. The mesh
is then made again with 0.7 times the ``angle``, up to four times, and with a smaller size if
the angle has no influence. If inverted elements remain, a warning says how many.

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
    :math:`|X_{,\xi} \times X_{,\eta}|`, which is never negative, in most finite element
    programs. They do not notice a sheet mesh that folds over itself after a large ``morph``:
    look at ``inverted`` in ``mesh.quality(X)`` before you use the nodes.

``measure()`` integrates the elements themselves. The difference to the volume of
the shape is the error of the discretisation.

Limits
------

- Walls thinner than a tenth of ``size`` still get flat tetrahedra, because the refinement stops
  at a tenth of it. Use a smaller size, wedges, or shell elements. ``part.min_thickness(h)`` finds the
  thinnest wall (:doc:`../distance`).
- Parts that meet at a small angle give tetrahedra with that angle.
- A trailing edge much thinner than a tenth of ``size`` gives flat tetrahedra, because elements get no smaller than that
  by themselves. Give the edge a smaller size in ``sizes``.
- A face that ends in a cusp, for example the end of a fillet next to another face in the same plane, gives
  quadratic elements with a ratio :eq:`msh_quality` of about 0.03 at any size.
- Hexahedra cannot follow a sheet that ends between the source and the target of a sweep, or
  that lies across it.
- Beside hexahedra only tetrahedra can be chosen, not wedges, and thin walls are not refined in such a mesh.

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

.. [Remacle2013] Remacle, J.-F., Henrotte, F., Carrier-Baudouin, T., Bechet, E., Marchandise, E., Geuzaine, C.,
   Mouton, T. (2013). A frontal Delaunay quad mesh generator using the L-infinity norm. International Journal for
   Numerical Methods in Engineering, 94(5), 494-512. `doi:10.1002/nme.4458
   <https://doi.org/10.1002/nme.4458>`_

.. [Bedrosian1992] G. Bedrosian, "Shape functions and integration formulas for three-dimensional finite element analysis", *International Journal for Numerical Methods in Engineering* 35(1), 95-108, 1992. doi:10.1002/nme.1620350106
