Import and export
=================

Formats
-------

.. list-table::
    :header-rows: 1
    :widths: 18 12 36 34

    * - Format
      - Direction
      - Content
      - Use it for
    * - STEP
      - in and out
      - solids and sheets with exact surfaces, assemblies, names, colours, layers
      - every exchange of geometry, if there is a choice
    * - IGES
      - in and out
      - solids, or loose trimmed surfaces, which are sewn when they are read; assemblies, names, layers with numbers; colours only out
      - older programs; ``solids=144`` for those that know no solids
    * - glTF
      - in and out
      - triangles with the normals of the exact surfaces, assemblies, names, colours, tags
      - web pages, presentations
    * - OBJ, VRML
      - OBJ in and out, VRML out
      - triangles with normals, names, colours
      - rendering programs
    * - STL
      - in and out
      - triangles only, closed for a solid
      - printing
    * - scview
      - out
      - triangles, exact measures, parameters, meshes with fields
      - looking at a model in the browser (:doc:`../web_viewer`)
    * - Abaqus ``.inp``, Nastran ``.bdf``, Gmsh ``.msh``, ``.vtk``
      - out
      - meshes; ``.inp`` with sets of nodes and elements per tag, ``.bdf`` with property numbers per tag, ``.msh`` with a physical group per tag
      - the analysis

Triangles that are read become exact faces where this is possible (:doc:`../mesh_import`).
The extension of the file name selects the format. :doc:`../export`
describes tags, colours, assemblies and the number of triangles.

Export of shapes
----------------

In STEP and IGES files planes, cylinders, cones, spheres, tori and NURBS are written as what they
are. So are the edges: the rim of a drilled hole is a circle in the file, and an oblique cut
through a cylinder or cone an ellipse. Two things have no exact form that other programs read reliably:

- the offset of a NURBS face is written as a spline of degree 7, accurate to
  :math:`10^{-9}` of the size;
- the intersection of two curved surfaces is in general no spline. It is written as a spline of degree 5,
  divided until it is within :math:`10^{-9}` of the length of the edge. The two surfaces are exact.

The functions that write the files return what they did with the edges. Here a pin goes through a block, and
a thinner pin meets a thicker one:

.. code-block:: python

    >>> import os, tempfile
    >>> import structcad as sc
    >>> from structcad.io import write_step
    >>> m = sc.Model()
    >>> block = m.box(4, 4, 1) - m.cylinder(.5, 1, origin=(2, 2, 0))
    >>> pins = m.cylinder(1, 4) + m.cylinder(.6, 3, origin=(0, 0, 2), axis=(1, 0, 0))
    >>> with tempfile.TemporaryDirectory() as d:
    ...     a = write_step(block, os.path.join(d, 'a.step'))
    ...     b = write_step(pins, os.path.join(d, 'b.step'))
    >>> a['edges'], a['error']
    ({'line': 14, 'circle': 4, 'ellipse': 0, 'spline': 0}, 0.0)
    >>> b['fitted'], b['error'] < 1e-8
    (4, True)

``error`` is the largest distance found between a curve in the file and the edge, in the units of the model.
A warning names the edge if the distance is more than :math:`10^{-7}` of its length.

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
    >>> upright = lambda e: abs(e.tangent[2]) > .99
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

``sc.read_step(path)`` and ``sc.read_iges(path)`` do the same in a new model, which is ``shape.model``.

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

A tag gives the set of its nodes, for supports and loads. A tag of faces in a sheet, of edges in a wire, or of a whole solid also gives the set of its elements with the same name, for sections
and materials. Extrusions, revolutions, sweeps and lofts name their faces ``side``, ``start`` and ``end`` themselves. Such a set would go through all parts made in this way, so it is left out of the file
unless somebody gave the same name with ``tag``, or a file that was read has it, also one that structCAD wrote: a file does not say who gave a name. ``mesh.export('part.inp', sets='all')`` writes these sets too, also for ``.msh``. In a Nastran file the tags choose the property numbers:

.. code-block:: python

    >>> m = sc.Model()
    >>> tee = m.rect(40, 20).tag('skin').fragment(m.rect(40, 12, origin=(0, 10, 0), normal=(0, -1, 0)).tag('web'))
    >>> mesh = tee.mesh(4., element='quad')
    >>> with tempfile.TemporaryDirectory() as d:
    ...     name = mesh.export(os.path.join(d, 'tee.inp'), types={'quad4': 'S4'})
    ...     with open(name) as file:
    ...         sets = [line.strip() for line in file if line.startswith('*ELSET')]
    ...     name = mesh.export(os.path.join(d, 'tee.bdf'), pid={'skin': 1, 'web': 2})
    >>> sets
    ['*ELSET, ELSET=skin', '*ELSET, ELSET=web']

Sections, materials, loads and supports themselves are not written: add them to the file, or include it in another one.

The numbering of the nodes in an element follows Abaqus and VTK. The names of the
elements can be replaced, for example ``export(path, types={'quad4': 'S4'})``.
Fields such as a sensitivity are written with
``export('part.vtk', point_data={'dXdr': dXdr})``.

A program that adds something to the file, such as sections, loads or ties, or that reads results by their numbers, has to know how it was written.
:func:`structcad.io.numbering` gives the numbers of the nodes and elements and the sets with their names in the file:

.. code-block:: python

    >>> from structcad.io import numbering
    >>> k = numbering(mesh)                                       # of an .inp file; '.bdf', '.vtk' and '.msh' are possible too
    >>> print('*SHELL SECTION, ELSET=%s, MATERIAL=AL' % k['element_set_names']['web'])
    *SHELL SECTION, ELSET=web, MATERIAL=AL
    >>> first = mesh.rows_of('web')['quad4'][0]                   # a row of mesh.cells['quad4']
    >>> k['elements']['quad4'][first] in k['element_sets']['web']
    True

Abaqus drops blanks and the case of letters in a name, and a comma ends it, unless the name stands in quotation marks. The names of the sets are written so that they are read as they were given.
A mesh has no materials; ``numbering`` gives the names of yours in the right form, and refuses those that Abaqus does not take:

.. code-block:: python

    >>> numbering(mesh, materials=['AL', 'Steel, S355'])['material_names']
    {'AL': 'AL', 'Steel, S355': '"Steel, S355"'}

A complete example is :doc:`../notebooks/ex_import_export`.
