Exchange with other programs
============================

A structural model rarely stays in one program. This page says which file to choose, what survives the way there and back, and how accurate it is.
The functions are described in the API: :func:`structcad.io.export`, :func:`structcad.io.write_step`, :func:`structcad.iges_out.write_iges`,
:func:`structcad.gltf.write_gltf`, :func:`structcad.view.show`, :func:`structcad.tess.tessellate`.

Exact and faceted files
-----------------------

STEP and IGES hold the exact surfaces and curves. glTF, OBJ, VRML and STL hold triangles; they are for pictures and printing, not for further design.

.. list-table::
    :header-rows: 1

    * - File
      - Content
      - Names, colours
      - Use it for
    * - STEP
      - solids, sheets, topology, assemblies
      - names, colours, layers
      - every exchange of geometry, if there is a choice
    * - IGES
      - solids, or loose trimmed surfaces
      - names, colours, numbered levels
      - older programs; ``solids=144`` for those that know no solids
    * - glTF
      - triangles with normals, assemblies
      - names, colours, tags as extras
      - web pages, presentations
    * - OBJ, VRML
      - triangles with normals
      - names, colours
      - rendering programs
    * - STL
      - triangles
      - none
      - printing

The parameters stay behind: a file holds the shape at the current values. Read it back and its dimensions are numbers.

Topology or loose surfaces
--------------------------

A boundary representation is a set of surfaces and the statement which edges they share. A STEP file and the IGES entity 186 carry this statement. The IGES
entities 144 and 143 do not: every face brings its own copy of its outline, and the reader has to find out which copies are the same edge. This is
*sewing*, and it needs a tolerance. structCAD writes lines, circles, ellipses and splines without error and intersection curves within 1e-8 of
their length, so the copies agree far better than any sewing tolerance.

An outline can be given twice, in space and in the parameters of the surface. The two should agree, but a program uses only one of them, and files exist
where they differ. structCAD writes both from the same edge.

Tags, colours, layers
---------------------

Tags are the names of structCAD: they are given to faces, kept through Booleans and fillets, and become node sets of a mesh. A colour is a tag
``"color=#rrggbb"`` and a layer a tag ``"layer=NAME"``, so they follow the same way. For a single file, ``colors={"hole": "#c03020"}`` colours by tag without
changing the model.

Assemblies
----------

:class:`structcad.Assembly` places shapes by rotations and translations. A bolt that is used twenty times is stored once. Mirrored placements are refused, because STEP has
only rigid ones; mirror the shape itself.

How many triangles
------------------

A chord of length :math:`h` over an arc of radius :math:`r` leaves it by :math:`h^2 / (8 r)`, the *deflection*, and turns by the angle :math:`h / r`. The deflection limits
the error of the silhouette, the angle keeps small radii round. The number of triangles grows with the inverse of the deflection. Shading depends on the normals more than on
the number of triangles: structCAD writes the normals of the exact surface, so a coarse model still looks smooth.

:meth:`structcad.api.Shape.tessellate` makes these triangles, for all four formats and for the viewer. They may be long and thin: along a cylinder one triangle is as good as many, so
planes, cylinders and cones get points on their edges only. A finite element needs a good shape instead, which is the task of :meth:`structcad.api.Shape.mesh`.

It is not enough to measure the distance at a few points, since the largest one may lie between them. For most surfaces structCAD computes an upper bound for every triangle: over a small triangle
a surface is nearly a parabola, whose largest height is known, and the third derivatives limit what the parabola misses. ``deviation`` is the largest bound. On offsets of free-form surfaces and
along free-form edges it is measured. See :func:`structcad.tess.tessellate` for the details.

Worked example: ``notebooks/export_and_view.ipynb``.
