Meshing
=======

This chapter explains how a mesh is made and how its quality is checked. :doc:`08_special_meshes` has the meshes for particular tasks: rows beside a
hole, hexahedra, thin walls, sheets inside a solid, periodic cells.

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

The number of elements on an edge is rounded up, so elements are rather smaller than ``size`` than larger. In a model with many narrow parts this adds up. ``rounding="nearest"`` takes the nearest number; sides can
then be up to 1.5 times as long as ``size``:

.. code-block:: python

    >>> foot = sc.Model().rect(300., 20.)
    >>> [len(foot.mesh(15., element="quad", rounding=r).cells["quad4"]) for r in ("up", "nearest")]
    [40, 20]

Where the size on an edge follows from the curvature or from a thin wall, the number stays. Free meshes of triangles and tetrahedra change little, as ``size`` itself rules inside of them.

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

Where the size should follow a function of the place, for instance an estimate of the error, give it as ``field``: a function that takes points (n, 3)
and returns n sizes, or values on a regular grid. It counts together with the other sizes.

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
join, and the quadrilaterals are improved. A face with four sides and suitable numbers of nodes gets a grid. So does the web of a
frame: a plane ring between two parallel lines, or a strip whose long sides are divided by ribs, is filled with rows of elements at
right angles. With notches or holes in it the web gets a free mesh again. Equal plane faces, such as the copies made by
``repeat``, have equal meshes. A triangle stays only where
no convex quadrilateral fits, as in the tip between two circles that touch. ``counts`` may be odd.

.. figure:: fig_quads.png
    :width: 100%

    A plate with a hole. Left: only the size is given. Middle: four rows of elements around the hole. Right: a small size at the hole, from which the elements
    grow slowly up to the size of the plate.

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
error in the energy norm is 6 to 16 % smaller than on Gmsh's Delaunay meshes with the same
number of unknowns, and the smallest dihedral angle is 23 to 28 degrees instead of
12 to 17.

If a part cannot be meshed at the given size, the size is reduced where the
difficulty is, up to nine times. Then an error is raised. A frequent reason is a notch close
to a curved face: the flat triangles of the face cut through the wall between them.

Supports and loads
------------------

Tags lead from the geometry to the nodes. Give a tag to a tool before a Boolean, or to the faces that a rule selects; both stay with the shape in later operations and in a rebuild.
``nodes_of`` gives the nodes of a face, :func:`structcad.structural.nodal_loads` the forces at the nodes, and an exported file has a set of nodes for every tag that was given
(:doc:`07_import_export` says which names are left out):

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

A sheet or a frame is held along an edge. :meth:`structcad.api.Shape.tag_edges` gives such edges a name, which passes through Booleans, copies and rebuilds as that of a face does. If a cut divides the
edge, all pieces have it. In a file for Abaqus the name is a set of nodes, in one for Gmsh a physical group of line elements:

.. code-block:: python

    >>> wall = sc.Model(L=4.)
    >>> plate = wall.rect(wall['L'], 2.).tag_edges('clamped', lambda e: e.midpoint[0] < 1e-9)
    >>> M = (plate - wall.disk(.25, (0, 1, 0))).mesh(.25, sizes={'clamped': .1})
    >>> y = M.nodes[M.nodes_of('clamped'), 1]
    >>> bool((abs(y - 1) > .25 - 1e-9).all()), round(float(np.ptp(y)), 9)      # beside the cut only, from end to end
    (True, 2.0)

Elements of a part, and results for each of them
------------------------------------------------

``cells`` holds all elements of a type in one array. ``rows_of`` says which rows belong to a face, an edge, a solid or a tag, and ``cells_of`` gives these rows themselves. ``sizes`` gives the
length, area or volume of every element, integrated with its own shape functions, so that of a quadratic element is the size of its curved form. With the derivatives of the nodes it
gives those of the sizes as well. Here the mass of two sheets with different thicknesses, and its derivative with respect to the length:

.. code-block:: python

    >>> m = sc.Model(L=4.)
    >>> tee = m.rect(m['L'], 2).tag('skin') | m.rect(m['L'], 1, origin=(0, 1, 0), normal=(0, -1, 0)).tag('web')
    >>> mesh = tee.mesh(.5, element='quad')
    >>> area, d_area = mesh.sizes(dX=mesh.jacobian())
    >>> t = {'skin': .2, 'web': .1}
    >>> mass = sum(t[k] * area[q][r].sum() for k in t for q, r in mesh.rows_of(k).items())
    >>> d_mass = sum(t[k] * d_area[q][r, 0].sum() for k in t for q, r in mesh.rows_of(k).items())
    >>> print('%.6f %.6f' % (mass, d_mass))
    2.000000 0.500000

``normals_at`` gives the unit normals of the exact surface of a face, not those of the elements, and the distances of the points from it. By default the points are the nodes on the face.
A shell element with a normal at each node needs them, and a search for contact or for parts that face each other needs both:

.. code-block:: python

    >>> tube = m.circle(2.).extrude(3).mesh(.5)
    >>> f = tube.shape.faces[0]
    >>> n, d = tube.normals_at(f, [(0, 2.5, 1), (0, 2., 1)])
    >>> print(abs(n[:, 1]).round(9), d.round(9))
    [1. 1.] [0.5 0. ]

The surface is asked without the borders of the face. A plane or a cylinder has no end, but a spline surface ends with its splines. For a point beyond the end the distance is that to the
nearest point on the end, and the normal is the one there, which does not point to the given point. ``feet=True`` returns the nearest points too, and so tells both cases apart. Here one point
lies above a curved sheet, and one 0.3 beyond its end:

.. code-block:: python

    >>> sheet = m.spline([(0, 0, 0), (1, 0, .2), (2, 0, 0)]).extrude((0, 1, 0)).mesh(.2)
    >>> x = [(1, .5, .7), (1, 1.3, .2)]
    >>> n, d, foot = sheet.normals_at(sheet.shape.faces[0], x, feet=True)
    >>> print(d.round(9), abs(((x - foot) * n).sum(1)).round(9))      # the distance, and its part along the normal
    [0.5 0.3] [0.5 0. ]

A look-up by a face or a name, or of the normals at a point, takes the same time in a large model as in a small one.

A mesh without a shape
----------------------

:func:`structcad.mesh.from_arrays` makes a mesh of nodes, elements and named sets that come from somewhere else. Everything that needs only these works as usual, with the names of the sets in the place of the tags:
sizes, quality, rows, files, pictures. What needs the shape is refused with the name of the function; :class:`structcad.mesh.ArrayMesh` has both lists.

.. code-block:: python

    >>> from structcad.mesh import from_arrays
    >>> X = [(0, 0, 0), (2, 0, 0), (2, 1, 0), (0, 1, 0), (3, 0, 0)]
    >>> plain = from_arrays(X, {'quad4': [(0, 1, 2, 3)], 'tri3': [(1, 4, 2)]}, sets={'skin': {'quad4': [0]}, 'support': [0, 3]})
    >>> plain, plain.sizes()['tri3'].tolist(), plain.nodes_of('skin').tolist()
    (<ArrayMesh 5 nodes, 1 quad4, 1 tri3>, [0.5], [0, 1, 2, 3])
    >>> plain.morph()
    Traceback (most recent call last):
    ...
    ValueError: morph: this mesh was made by from_arrays() and has no shape, which is needed here

``plain.show()`` gives a view with a colour for each set of elements, and takes ``field``, ``displacements`` and ``vectors`` as for every mesh. Of solid elements the outside is shown.
:meth:`structcad.render.Scene.add` draws the same as a picture.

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
can spoil the stress at a node: in an earlier mesh of the blade of :doc:`../notebooks/show_fan_blade`
one with an angle of 2 degrees gave 260 MPa instead of 155. The elements next to
curved surfaces are therefore improved a second time, with the angles of the curved
element at all its nodes. Only the inside changes; the nodes on the surface stay.

In 95 solids with curved faces that both programs mesh the median of the smallest angle in a mesh is 20 degrees, against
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

In explicit dynamics the smallest height of an element sets the time step of the whole model. ``heights()`` lists it for every element:

.. code-block:: python

    >>> web = m.rect(300., 100.)
    >>> for x in (75., 225.):
    ...     web = web - m.disk(25., (x, 50., 0.))
    >>> h = [web.mesh(15., element="quad", angle=a, effort=e).heights()["quad4"].min() for a, e in ((.35, 1), (.7, 1), (.7, 2))]
    >>> bool(h[0] < h[1] <= h[2] < 15)
    True

Beside holes it is smaller than ``size`` for two reasons. The first is the curvature: with ``angle=0.35`` the elements on the edge of a hole of the radius :math:`r` are :math:`0.35 r` long, and those beside them hardly
higher. A larger ``angle`` helps where the exact shape of the hole does not matter. The second are nodes with three or five elements, which every mesh of quadrilaterals around a hole has. ``effort=2`` tries more
connections there; it takes several times as long. A strip between a hole and an edge that is narrower than ``size`` stays as it is.

Elements with a corner below 45 or above 135 degrees get other connections where that leaves fewer of them. Abaqus applies these limits to the angle at the integration points and names such elements distorted. Some can stay in a narrow strip between an opening and an edge, because all their nodes
lie on the borders. A size that is a few per cent different moves these nodes and often removes them.

.. warning::

    For triangles and quadrilaterals in space :math:`\det J` is replaced by the area
    :math:`|X_{,\xi} \times X_{,\eta}|`, which is never negative, in most finite element
    programs. They do not notice a sheet mesh that folds over itself after a large ``morph``:
    look at ``inverted`` in ``mesh.quality(X)`` before you use the nodes.

``measure()`` integrates the elements themselves. The difference to the volume of
the shape is the error of the discretisation.

Limits
------

- Parts that meet at a small angle give tetrahedra with that angle.
- A trailing edge much thinner than a tenth of ``size`` gives flat tetrahedra, because elements get no smaller than that
  by themselves. Give the edge a smaller size in ``sizes``.
- A face that ends in a cusp, for example the end of a fillet next to another face in the same plane, gives
  quadratic elements with a ratio :eq:`msh_quality` of about 0.03 at any size.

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
