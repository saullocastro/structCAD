Limits
======

What structCAD does not do, or refuses, in one place. A call that cannot be answered stops with a message that names the face, the edge or the number
concerned. The pages in the right column explain the limits; :doc:`../project/coverage` has the complete list, operation by operation.

What it is not
--------------

- **No finite element solver.** structCAD gives nodes, elements, sets, loads and derivatives. The analysis is done by another program.
- **No drawing with the mouse, no feature tree.** Parts are written in Python. The viewer shows them and moves their parameters.
- **Not version 1.** Names can change between releases; the change log lists this first.
- **Not on several computers.** One process; parts of the mesher use several threads.

Geometry
--------

.. list-table::
    :header-rows: 1
    :widths: 22 56 22

    * - Subject
      - Limit
      - Page
    * - Rebuild
      - a shape made with coordinates that were computed on another one, as ``vertex.expr`` where a cut made the vertex, can be meshed and differentiated, but not rebuilt. The corners of a box and other points with coordinates of their own do not count
      - :doc:`02_parameters`
    * - Counts
      - a number of holes or ribs is not a parameter with a derivative: change it in the Python function that makes the part
      - :doc:`02_parameters`
    * - Booleans
      - closed intersection curves smaller than a facet can be missed; spline faces that nearly touch in many places can be refused. A spline profile that touches the axis of its revolution between its ends gives a solid that cannot be cut through that point; end the spline there. Circles and ellipses may touch the axis anywhere, but about half of the cuts that miss this point by 0.1 to 1 % of the radius are refused, and one that misses it by less can be refused, can take minutes, or gives volumes that are right to about :math:`3 \cdot 10^{-7}` only; let it go through the point
      - :doc:`05_booleans`, :doc:`../nearly_touching`
    * - Fillets, chamfers
      - some corners of more than three edges (between planes at any radius, with curved edges only at large ones), a radius with no room, features beside the edge that cannot be continued through the blend
      - :doc:`../blends`
    * - Offsets, shells
      - where faces vanish: some round joints at edges and faces that bend as sharply as the distance, some spline faces, and mixed directions. ``shell`` has sharp joints only. A wrong solid without a message is rare but not excluded (none in 1892 random parts without splines, so up to 2 in 1000 are possible): compare the volume or a section of a part that matters
      - :doc:`../offset`
    * - Draft
      - walls that are normal to the pull direction somewhere, upright steps in the parting line, walls that run into a hole, a boss or another wall, angles at which an edge vanishes
      - :doc:`../draft`
    * - Sweeps, lofts
      - Frenet frames at an inflection; sections with corners at a kink that leaves its plane; kinks with several sections. No end slopes for lofts of sections with holes. ``loft`` warns when the body crosses itself, but can miss a crossing that is hardly there: ``check()`` finds it
      - :doc:`../sweeps_lofts_features`
    * - Threads
      - :meth:`.Shape.thread` marks them or cuts them; no rounded roots, tolerances or tapered threads
      - :doc:`../sheet_metal_and_details`
    * - Details, welds
      - no gears, no Woodruff keys, no grooves for moving O-rings; welds without excess metal and penetration, butt welds only V, HV, X and I between equal ends
      - :doc:`../sheet_metal_and_details`, :doc:`../welds`
    * - Sheet metal
      - flanges at straight edges only; ``unfold`` refuses cones, parts without a plane wall such as tubes, bends that close a ring, sharp folds, varying thickness and blanks that overlap
      - :doc:`../sheet_metal_and_details`
    * - Filling
      - corners that turn inwards, more than 128 corners (8 with ``continuity=2``), curves inside the patch
      - :doc:`../curves_fill`
    * - Scaling
      - different factors along the axes only for planes, lines and splines
      - :meth:`.Shape.scale`

Import and export
-----------------

.. list-table::
    :header-rows: 1
    :widths: 22 56 22

    * - Subject
      - Limit
      - Page
    * - Parameters
      - a file has none: the derivatives of an imported part begin with the features added to it, or with :meth:`.Shape.dimension`
      - :doc:`07_import_export`
    * - Formats
      - no import of VRML, of triangles in STEP files, or of compressed glTF (Draco); no native files of CAD programs
      - :doc:`../export`
    * - Repair
      - ``heal`` closes gaps and holes; it does not repair wrong surfaces
      - :doc:`../distance`
    * - Triangles, points
      - noise above a limit gives a message or plane triangles; splines near points need the points in rows
      - :doc:`../mesh_import`, :doc:`../curves_fill`
    * - Annotations
      - none on edges, no composite tolerances, no datum targets, no graphic annotations
      - :doc:`../step_annotations`
    * - Drawings
      - no stepped or aligned sections, no automatic dimensioning of a whole part, no thin lines along a thread seen from the side
      - :doc:`../making_drawings`

Meshes and gradients
--------------------

.. list-table::
    :header-rows: 1
    :widths: 22 56 22

    * - Subject
      - Limit
      - Page
    * - Hexahedra
      - only in solids that can be swept, or are divided into such parts; there is no mesher for hexahedra in any solid. A bent tube has to be divided with :func:`structcad.mesh.swept_parts` first. A solid with a sheet across the direction of the sweep is refused
      - :doc:`08_special_meshes`
    * - Pyramids
      - no nodal fields, no deformed meshes, no Abaqus file with quadratic ones
      - :doc:`08_special_meshes`
    * - Faces that touch
      - a line where a solid touches itself, as at a bore tangent to a wall, is an edge of all its faces, and is meshed. Refused, with the place, are some solids in which two curved faces meet at about a degree or less, or a face ends :math:`10^{-9}` of the size beside another one: 7 of 4541 random solids after 20 Booleans
      - :doc:`../nearly_touching`
    * - Thin walls
      - flat tetrahedra in walls thinner than a tenth of ``size``
      - :doc:`08_special_meshes`
    * - Refinement by error
      - no estimate of the error is made; sizes can follow a function of yours (``field``)
      - :doc:`08_meshing`
    * - Topology
      - a derivative holds within one topology. Where a face appears or vanishes there is none, and a warning names the parameter
      - :ref:`degenerate-topology`
    * - Second derivatives
      - only first derivatives with respect to the parameters are given
      - :doc:`09_gradients`
    * - Shell models
      - no mixed models of solids and shells; walls that are not thin are left out with a warning. Steep slanted steps are joined only by offsets (``joints="offset"``); about 1 % of random panels is refused
      - :doc:`../structural`
    * - Stiffened panels
      - ready-made panels are flat; ribs, spars and stringers of a wing are sheets, ribs with round holes but without cut-outs for the stringers
      - :doc:`../structural`
    * - Assemblies
      - rigid parts: no contact forces, no joints with limits, no motion over time
      - :doc:`../placing_parts`

Accuracy
--------

:doc:`11_verification` says what error to expect, and which results have no independent check. Everything closer than :math:`10^{-7}` of the size counts as touching,
so details smaller than this are lost, and a part should not lie a thousand times its size away from the origin.
