Exchange with other programs
============================

A structural model rarely stays in one program. This page says which file to choose, what survives the way there and
back, and how accurate it is. How files are read is described in :doc:`guide/07_import_export`.
The functions are described in the API: :func:`structcad.io.export`, :func:`structcad.io.write_step`, :func:`structcad.iges_out.write_iges`,
:func:`structcad.gltf.write_gltf`, :func:`structcad.view.show`, :func:`structcad.tess.tessellate`.

Exact and faceted files
-----------------------

STEP and IGES hold the exact surfaces and curves. glTF, OBJ, VRML and STL hold triangles. They are for pictures and
printing, not for further design.

.. list-table::
    :header-rows: 1
    :widths: 14 30 26 30

    * - File
      - Content
      - Names, colours
      - Use it for
    * - STEP
      - solids, sheets, topology, assemblies
      - names, colours, layers
      - every exchange of geometry, if there is a choice
    * - IGES
      - solids, or loose trimmed surfaces, assemblies
      - names, colours, layers with numbers
      - older programs; ``solids=144`` for those that know no solids
    * - glTF
      - triangles with normals, assemblies
      - names, colours, tags
      - web pages, presentations
    * - OBJ, VRML
      - triangles with normals
      - names, colours
      - rendering programs
    * - STL
      - triangles
      - none
      - printing
    * - scview
      - triangles, exact measures, parameters, meshes with fields
      - names, colours, tags
      - looking at a model in the browser, see :doc:`web_viewer`

The parameters stay behind: a file holds the shape at the current values. Read it back and its dimensions are numbers.

:meth:`.Shape.export` chooses the format by the extension. The options are those of
:func:`structcad.io.write_step`, :func:`structcad.iges_out.write_iges`, :func:`structcad.gltf.write_gltf` and
their neighbours.

Topology or loose surfaces
--------------------------

A STEP file and the IGES entity 186 say which faces share an edge. The IGES entities 144 and 143 do not: every face brings its own copy of its
outline, and the reader has to find out which copies are the same edge. This is *sewing*, and it needs a tolerance
(:doc:`distance`). structCAD writes lines, circles, ellipses and splines without error, and other intersection curves within
about :math:`10^{-9}` of their length, so the copies agree far better than any usual tolerance.

An outline can be given twice, in space and in the parameters of the surface. The two should agree, but a program uses only
one of them, and files exist where they differ. structCAD writes both from the same edge.

Tags, colours, layers
---------------------

A tag is a name on faces. Booleans and fillets pass it on, and it becomes a set of nodes in a mesh. A colour is a tag ``'color=#rrggbb'`` and a
layer a tag ``'layer=NAME'``, so they follow the same way:

.. code-block:: python

    >>> import structcad as sc
    >>> m = sc.Model()
    >>> pin = m.cylinder(3, 16).tag('pin').tag('color=#2060c0')
    >>> part = m.box(20, 20, 5, origin=(-10, -10, 0)) + pin
    >>> sorted({t for f in part.faces for t in f.tags if '=' in t})
    ['color=#2060c0']

For a single file, ``colors={'hole': '#c03020'}`` colours by tag without changing the model.

Assemblies
----------

:class:`structcad.io.Assembly` places shapes by rotations and translations. A bolt that is used twenty times is stored
once in the file. Mirrored placements are refused, because STEP has only rigid ones; mirror the shape itself.
Placements can also follow from constraints, see :doc:`placing_parts`. Dimensions, tolerances and materials in STEP files are described in :doc:`step_annotations`.

How many triangles
------------------

.. figure:: fig_triangles.png
    :width: 100%

    An assembly of three parts with two different shapes, and a ball of radius 10 with two deflections.

A chord of the length :math:`h` over an arc of the radius :math:`r` leaves it by about

.. math::
    :label: exp_deflection

    d = \frac{h^2}{8 r}

the *deflection*, and turns by the angle :math:`h / r`. The deflection limits the error of the silhouette, the angle keeps
small radii round. A triangle has an area of about :math:`h^2`, so the number of triangles grows with :math:`1/d`: ten times as accurate
means ten times as many. Shading depends on the normals more than on the number of triangles. structCAD writes the normals of the
exact surface, so a coarse model still looks smooth.

Looking at a model
------------------

``shape.show()``, ``assembly.show()`` and ``mesh.show()`` give an interactive view in a notebook, and ``.export('view.html')``
writes it as a page that works without a network. ``.export('view.scview')`` writes a smaller file for the viewer on the web (:doc:`web_viewer`), which needs no installation. The face or edge under the pointer is named with its tags, which is the quickest way to find out what
a rule should select. ``mesh.show(param='r')`` draws the velocity of the nodes for a parameter.

:meth:`structcad.api.Shape.tessellate` makes these triangles, for all four formats and for the viewer. They may be long and thin: along a cylinder one triangle is as good as many, so
planes, cylinders and cones get points on their edges only. A finite element needs a good shape instead, which is the task of :meth:`structcad.api.Shape.mesh`.

It is not enough to measure the distance at a few points, since the largest one may lie between them. For most surfaces structCAD computes an upper bound for every triangle: over a small triangle
a surface is nearly a parabola, whose largest height is known, and the third derivatives limit what the parabola misses. ``deviation`` is the largest bound. On offsets of free-form surfaces and
along free-form edges it is measured. See :func:`structcad.tess.tessellate` for the details.

Still pictures
--------------

A report needs a picture instead of a view. :class:`structcad.render.Scene` collects shapes, assemblies and meshes and draws them, without a display or a graphics card::

    from structcad.render import Scene

    picture = Scene(view=(30, -60), background="studio", ground=True).add(part, color="#b9c9dc").render(1200)
    picture.export("part.png")
    Scene().add(mesh, field=stress, limits=(0, 200), legend="stress (MPa)", displacements=20*U).render(1000)

Every sample of the picture looks for the nearest triangle, and then asks how much of the sky the point sees. Corners and gaps see little of it and become dark, which shows
the depth of a part better than a single lamp. This takes a few seconds for a picture; use ``render(500, quality=0.5)`` while you look for the best view. The :doc:`gallery` shows the results.

The notebook :doc:`notebooks/export_and_view` contains such views and reads all files back.
