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
      - all faces, while ``tol`` (4 to 5 standard deviations) is below about 1/50 to 1/90 of the smallest radius
    * - more noise than that
      - small blends are lost, and mostly plane triangles are returned

Free surfaces
-------------

A wing skin is none of the five kinds. Its triangles stay plane faces, which is exact for the file but not for the wing. ``rest="spline"`` puts a spline surface
through smooth regions with four sides, within ``rest_tol`` of the points. A coarse mesh does not know the shape between its points, so the volume can be off by more than
that: 0.5 % for a wing from 96 triangles, 0.03 % from 434.

Dimensions become parameters
----------------------------

A recognised shape has numbers only. ``dimension`` replaces one of them by an expression:

.. code-block:: python

    >>> flat = lambda z: lambda f: f.type == 'plane' and abs(f.normal[2]) > .9 and abs(f.center[2] - z) < 1e-3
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
