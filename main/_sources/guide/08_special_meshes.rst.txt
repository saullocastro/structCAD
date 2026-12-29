Meshes for particular tasks
===========================

The mesher of :doc:`08_meshing` needs only a size. This chapter is about the cases where the analysis asks for more.

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Task
      - Argument of :meth:`.Shape.mesh`
    * - Rows of elements of a known height beside a hole or a weld
      - ``rows``
    * - Hexahedra or wedges, plies of a laminate
      - ``element``, ``layers``
    * - Hexahedra in some solids, tetrahedra in the others
      - ``element={0: 'hex', 1: 'tet'}``
    * - Thin walls
      - ``thin``, ``through``
    * - Equal meshes on opposite sides
      - ``periodic``
    * - Nodes on a sheet or a line inside a solid
      - none: join them with :meth:`.Shape.fragment`

.. code-block:: python

    >>> import numpy as np
    >>> import structcad as sc
    >>> m = sc.Model(L=4.)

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
returns a shape with the same parameters. A bar or tube swept along a path of several pieces, such as a line and an arc, is divided where the pieces meet;
its seams may be anywhere. But make the seams of the pieces of a solid bar equal, or at least 20 degrees apart: both seams have to be lines of the mesh, and between two that are close to each other lies a narrow strip of thin elements. In
a round bar whose seams differ by 0.06 to 5 degrees the smallest scaled Jacobian is 0.05 to 0.08 and a fifth of the hexahedra lie below 0.2 (all are valid); with equal seams it is 0.3 to 0.7, and in a tube always above 0.35. ``sweep`` along the whole path
gives all pieces the same seam. A deformed tube with a thickness is divided along its seams. If a deformed part cannot be divided, divide it first and deform the parts: ``swept_parts(part).deformed(field)``. Other cuts are given as planes, faces or solids:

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

Towards a sharp edge the thickness goes to zero at every size, so there is no refinement. A blunt edge, such as the trailing edge
of a blade, is refined like a wall.

One layer of linear tetrahedra is too stiff in bending. ``through=n`` asks for :math:`n` layers: every way along sides of
elements from one face of the wall to the other has at least :math:`n` sides, except next to the rim from 3 layers on. The
number of elements grows with :math:`n^3`, so wedges or quadratic elements are often the better choice:

.. code-block:: python

    >>> with warnings.catch_warnings():
    ...     warnings.simplefilter('ignore')
    ...     n = [len(plate.mesh(1., through=k).cells['tet4']) for k in (1, 2)]
    >>> n[1] > 4 * n[0]
    True

Walls thinner than a tenth of ``size`` still get flat tetrahedra, because the refinement stops there: use a smaller size, wedges, or shell elements (:doc:`../structural`). ``part.min_thickness(h)`` finds the thinnest wall (:doc:`../distance`).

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

Limits
------

- Hexahedra cannot follow a sheet that ends between the source and the target of a sweep, or
  that lies across it.
- Beside hexahedra only tetrahedra can be chosen, not wedges, and thin walls are not refined in such a mesh.
- Nodal fields, deformed meshes and the Abaqus format with quadratic elements do not know pyramids.

References
----------

.. [Bedrosian1992] G. Bedrosian, "Shape functions and integration formulas for three-dimensional finite element analysis", *International Journal for Numerical Methods in Engineering* 35(1), 95-108, 1992. doi:10.1002/nme.1620350106
