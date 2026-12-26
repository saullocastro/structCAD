Triangle meshes to exact shapes
===============================

An STL file has only triangles. A hole in it is a polygon, and its radius is nowhere to be found. ``structCAD`` looks for the surfaces that the points
came from, and builds a normal shape from them. It can be cut, rounded, meshed and exported, and its dimensions can become parameters.

.. list-table::
    :header-rows: 1
    :widths: 55 45

    * - Task
      - Method
    * - Read a file
      - :meth:`.Model.read_stl`, :meth:`.Model.read_obj`, :meth:`.Model.read_gltf`
    * - Use nodes and triangles, for example of a topology optimisation
      - :meth:`.Model.from_triangles`
    * - Look at a mesh only: holes, orientation, edges with three triangles
      - :func:`structcad.mesh_in.read_triangles`
    * - Give a thickness, a radius or a position another value or a parameter
      - :meth:`.Shape.dimension`
    * - Take away holes, bosses and blends
      - :meth:`.Shape.defeature`

From triangles to surfaces
--------------------------

Here a plate with a hole becomes triangles and comes back:

.. code-block:: python

    >>> import math
    >>> import structcad as sc
    >>> plate = sc.Model().box(40, 30, 5).fillet(4, lambda e: abs(e.midpoint[2] - 2.5) < 1)
    >>> plate = plate - plate.model.cylinder(6, 5, origin=(15, 15, 0))
    >>> mesh = plate.tessellate(0.1)
    >>> m = sc.Model(t=5.0, r=6.0)
    >>> s = m.from_triangles(mesh.nodes, mesh.triangles)
    >>> found = s.info['recognition']
    >>> found.counts()
    {'plane': 6, 'cylinder': 5}
    >>> abs(s.volume / plate.volume - 1) < 1e-9
    True

The points lie on the true surface, but the triangles do not: they cut the corner by the deflection of the mesh. So surfaces are fitted to the
points, and a coarse mesh gives the same radius as a fine one. The triangles only say which points belong together, and on which side the
material is.

Two fitted surfaces that ought to be tangent never are, quite. A fillet would miss its plane by a rounding error, and there would be no edge. The surfaces
are therefore changed together, as little as possible, until neighbours are exactly tangent and corners of four faces have one common point.

How sure is it?
---------------

Every face has its dimensions with a standard deviation, and a list of doubts:

.. code-block:: python

    >>> hole = max((f for f in found.faces if f.kind == 'cylinder'), key=lambda f: f.radius)
    >>> '%.6f' % hole.radius, hole.radius_error < 1e-6, hole.sure
    ('6.000000', True, True)

The standard deviation describes the scatter of the points. It says nothing about a wrong kind of surface. Six facets around an axis can be a coarse
cylinder or a hexagonal bar: both pass through all the points. Such cases are in ``doubts``, and you decide. ``info["messages"]`` lists everything that
was changed or left open. Read it. If the faces found do not close to a sound shape, you get plane triangles instead, and a message.

What it can do was measured with parts whose exact shape is known:

.. list-table::
    :header-rows: 1
    :widths: 40 60

    * - Points
      - Result
    * - exact, deflection 1/200 to 1/10000 of the size
      - all faces; volume and area within :math:`3 \cdot 10^{-8}`, the rounding of an STL file
    * - with noise
      - all faces, while the standard deviation is below 1/200 of the smallest radius (1/80 for parts without corners where several blends meet)
    * - more noise than that
      - faces are missing or divided, with a message, or plane triangles are returned

Noise
-----

Scanned points have errors. Give ``tol`` as 4.5 times their standard deviation, or 3.2 times if the errors are spread evenly between limits. Each part below was meshed with triangles of
1/40 of its size and disturbed with 30 different sets of random numbers for each amount of noise. The table shows the largest one tried (steps of a factor 2) at which every one of the 30 came back with exactly the right faces:

.. list-table::
    :header-rows: 1
    :widths: 40 20 20 20

    * - Part
      - noise / size
      - noise / smallest radius
      - at twice the noise
    * - block with a boss and its fillet
      - 4e-4
      - 1/81
      - 27 of 30
    * - plate with a conical boss and its fillet
      - 4e-4
      - 1/76
      - 22 of 30
    * - flange with six holes and a fillet at its neck
      - 4e-4
      - 1/75
      - 29 of 30
    * - block with all edges rounded
      - 4e-4
      - 1/93
      - 0 of 30
    * - panel with three ribs and fillets
      - 4e-4
      - 1/63
      - 0 of 30
    * - plate with rounded corners and a rounded border, holes
      - 1e-4
      - 1/199
      - 27 of 30
    * - cylinder on an inclined plane, blend left as triangles
      - 1e-4
      - 1/281
      - 22 of 30
    * - thin rib with rounded foot, top only 1/107 of the size wide
      - 5e-5
      - 1/280
      - 29 of 30

Beyond that the result is not right any more, but it says so: a message names the faces that may hide another one or be parts of one, or the shape keeps the triangles. The blend between a
cylinder and an inclined plane is none of the five kinds. Tori can imitate it within the noise; they do not touch each other along their edges, which gives them away.

Free surfaces
-------------

A wing skin is none of the five kinds. Its triangles stay plane faces, which is exact for the file but not for the wing. ``rest="spline"`` puts a spline surface
through smooth regions with four sides, within ``rest_tol`` of the points. A coarse mesh does not know the shape between its points, so the volume can be off by more than
that: 0.5 % for a wing from 96 triangles, 0.03 % from 434.

Dimensions become parameters
----------------------------

A recognised shape has numbers only. ``dimension`` replaces one of them by an expression:

.. code-block:: python

    >>> flat = lambda z: lambda f: f.type == 'plane' and abs(f.normal[2]) > .9 and abs(f.centroid[2] - z) < 1e-3
    >>> part = s.dimension(m['t'], flat(0), to=flat(5))
    >>> part = part.dimension(m['r'], hole.name)
    >>> V = part.measure()
    >>> area = 1200 - (4 - math.pi) * 16 - 36 * math.pi
    >>> [round(x, 4) for x in V['d_measure']] == [round(x, 4) for x in (area, -60 * math.pi)]
    True
    >>> thick = part.rebuild(t=8.0)
    >>> round(max(v.point[2] for v in thick.vertices) - min(v.point[2] for v in thick.vertices), 6)
    8.0

The moved face takes along the blends that continue it. Walls along the direction become longer; other neighbours are intersected again. What
cannot change this way is the topology: if an edge would vanish, the method says so, with its place.

Order matters as in a sketch with dimensions. Each call measures the present shape, and the ones after it move whole features, so give the dimensions that place other things
first.

Without the small features
--------------------------

Small holes and blends cost many elements and often do not matter for the stiffness:

.. code-block:: python

    >>> plain = part.defeature(size=13)
    >>> len(plain.faces), round(plain.volume, 4)
    (6, 6000.0)
    >>> len(plain.info['removed'])
    5

The neighbours are continued until they meet. Where they do not meet in one clear way, the feature is kept and listed in ``info["kept"]``.

Files from others
-----------------

A file can be damaged, or made to do damage. Sizes, counts and indices are checked before memory is used, a glTF file can load data only from its own folder, and an error message
names the line or the byte. STL and OBJ files have no unit.

The notebook :doc:`notebooks/mesh_import` runs these steps with known values.
