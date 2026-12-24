Import and export
=================

Formats
-------

.. list-table::
    :header-rows: 1
    :widths: 25 20 55

    * - Format
      - Direction
      - Content
    * - STEP
      - in and out
      - solids and sheets with exact surfaces, assemblies, names, colours, layers
    * - IGES
      - in and out
      - solids, or loose trimmed surfaces, which are sewn when they are read; names, assemblies;
        colours only out
    * - glTF, OBJ, VRML
      - out
      - triangles with the normals of the exact surfaces, colours, assemblies
    * - STL
      - out
      - triangles only, closed for a solid
    * - Abaqus ``.inp``, Nastran ``.bdf``, Gmsh ``.msh``, ``.vtk``
      - out
      - meshes; ``.inp`` with a node set per tag, ``.msh`` with a physical
        group per tag

The extension of the file name selects the format. :doc:`../export` helps to choose one, and
describes tags, colours, assemblies and the number of triangles.

Export of shapes
----------------

In STEP and IGES files planes, cylinders, cones, spheres, tori and NURBS are written as what they
are. Two things have no exact form that other programs read reliably:

- the offset of a NURBS face is written as a spline of degree 7, accurate to
  :math:`10^{-9}` of the size;
- an intersection edge is written as a cubic spline, with points added until it is
  within :math:`10^{-8}` of the length of the edge. The two surfaces are exact.

Import
------

A file has numbers and no parameters. An imported shape therefore has no derivatives
of its own; they start with the features added to it:

.. code-block:: python

    >>> import os, tempfile
    >>> import numpy as np
    >>> import structcad as sc
    >>> folder = tempfile.TemporaryDirectory()
    >>> path = os.path.join(folder.name, 'block.step')
    >>> _ = sc.Model().box(4, 2, 1).export(path)
    >>> m = sc.Model(q=.1)
    >>> block = m.read_step(path)
    >>> print('%.6f' % block.volume)
    8.000000
    >>> upright = lambda e: abs(e.tangent()[2]) > .99
    >>> V = block.fillet(m['q'], upright).measure()
    >>> print('%.6f %.6f' % (V['d_measure'][0], -(4 - np.pi)*2*.1))
    -0.171681 -0.171681

Lengths are converted to millimetres unless another unit is asked for. The names in
the file become tags of the faces, also those of a STEP file that structCAD wrote:

.. code-block:: python

    >>> print('%.3e' % sc.Model().read_step(path, units='m').volume)
    8.000e-09
    >>> len(block.faces_with('zmax'))
    1
    >>> folder.cleanup()

After reading, surfaces get the regular charts of :doc:`03_geometry`: closed faces are
divided, spheres get a chart whose far pole is not on the face, and a cone that
reaches its tip is developed.

Files are not exact
-------------------

Edges in a file often lie beside their faces, by the tolerance of the program that
wrote them. If the distance is more than :math:`10^{-10}` of the size, structCAD
replaces the edge by the intersection of the two faces, and warns that it did.

IGES files with trimmed surfaces have no topology at all. Edges are sewn where they
meet within a tolerance, the smallest one between :math:`10^{-7}` and
:math:`10^{-4}` of the size that leaves the fewest open edges. ``read_iges(path,
tol=...)`` sets it. A face whose outline has a larger gap is refused, with the size
and the place of the gap.

So check an imported part before using it: the number of solids, the volume, and
the warnings. A gap left open gives a sheet and not a solid. ``check()`` lists the
defects of a shape with their places, and ``heal()`` sews faces with a tolerance of your choice:

.. code-block:: python

    >>> m = sc.Model()
    >>> wall = m.rect(2, 1).outline().extrude(1)
    >>> loose = m.collect([wall, m.rect(2, 1), m.rect(2, 1, origin=(0, 0, 1))])
    >>> len(loose.solids), {d.kind for d in loose.check()}
    (0, {'unsewn edge'})
    >>> box = loose.heal()
    >>> len(box.solids), box.check(), '%.6f' % box.volume
    (1, [], '2.000000')

The page :doc:`../distance` explains what healing can repair, and what it cannot.

Export of meshes
----------------

.. code-block:: python

    >>> mesh = sc.Model().box(4, 2, 1).mesh(1., element='hex')
    >>> with tempfile.TemporaryDirectory() as d:
    ...     name = mesh.export(os.path.join(d, 'block.inp'))
    ...     with open(name) as file:
    ...         text = file.read()
    >>> 'NSET=ZMAX' in text.upper()
    True

The numbering of the nodes in an element follows Abaqus and VTK. The names of the
elements can be replaced, for example ``export(path, types={'quad4': 'S4'})``.
Fields such as a sensitivity are written with
``export('part.vtk', point_data={'dXdr': dXdr})``.

A complete example is :doc:`../notebooks/ex_import_export`.
