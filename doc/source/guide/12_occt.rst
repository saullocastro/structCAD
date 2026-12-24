Comparison with OpenCASCADE
===========================

OpenCASCADE (OCCT) is the open-source CAD kernel that most free programs use. It covers
much more geometry than structCAD. structCAD contains no code from it and uses it only as
a reference (:doc:`11_verification`). This chapter helps to decide which of the two
fits a task.

Different aims
--------------

.. list-table::
    :header-rows: 1
    :widths: 24 38 38

    * -
      - OCCT
      - structCAD
    * - Numbers in the geometry
      - plain numbers
      - expressions of design parameters
    * - Derivatives
      - none with respect to parameters
      - of mass properties and of all nodes
    * - Change of a parameter
      - the program builds the shape again
      - ``morph`` or ``rebuild``
    * - Closed faces
      - one face with a seam
      - two or more faces, no seam
    * - Poles and cone tips
      - degenerated edges
      - regular charts
    * - Tolerance
      - stored with every vertex, edge and face, and can grow
      - one for the decisions, :math:`10^{-7}` of the size
    * - Triangulation
      - for display
      - finite elements, linear and quadratic

Because closed faces are divided, the two programs count faces differently: a plate
with a round hole has 7 faces in OCCT and 8 in structCAD.

Names
-----

.. list-table::
    :header-rows: 1
    :widths: 58 42

    * - OCCT
      - structCAD
    * - ``BRepPrimAPI_MakeBox``
      - ``m.box``
    * - ``BRepPrimAPI_MakePrism``, ``BRepPrimAPI_MakeRevol``
      - ``extrude``, ``revolve``
    * - ``BRepAlgoAPI_Fuse``, ``BRepAlgoAPI_Cut``
      - ``+``, ``-``
    * - ``BRepAlgoAPI_BuilderAlgo``
      - ``|`` or ``fragment``
    * - ``ShapeUpgrade_UnifySameDomain``
      - ``unify``
    * - ``BRepFilletAPI_MakeFillet``, ``BRepFilletAPI_MakeChamfer``
      - ``fillet``, ``chamfer``
    * - ``BRepOffsetAPI_DraftAngle``
      - ``draft``
    * - ``BRepOffsetAPI_MakeThickSolid``
      - ``shell``
    * - ``BRepOffsetAPI_MakeOffset``
      - ``offset_wire``
    * - ``BRepOffsetAPI_MakeFilling``
      - ``fill``, ``fill_hole``
    * - ``GeomAPI_PointsToBSpline``
      - ``approximate``
    * - ``BRepOffsetAPI_MakePipeShell``
      - ``sweep``
    * - ``BRepOffsetAPI_ThruSections``
      - ``loft``
    * - ``brepgprop``
      - ``measure``, ``volume``, ``area``, ``inertia``
    * - ``BRepClass3d_SolidClassifier``
      - ``contains``
    * - ``BRepExtrema_DistShapeShape``
      - ``distance``
    * - ``BRepBuilderAPI_Sewing``, ``BRepCheck_Analyzer``
      - ``heal``, ``check``
    * - ``STEPControl_Reader``, ``IGESControl_Reader``
      - ``read_step``, ``read_iges``
    * - ``STEPControl_Writer``, ``IGESControl_Writer``, ``RWGltf_CafWriter``
      - ``export``

What only OCCT has
------------------

- drawings with hidden lines removed;
- fillets at some more corners, for example a convex and a concave one beside a sharp third edge
  (structCAD refuses them), and chamfers at corners of more than three edges;
- drafted spheres, tori and general splines;
- repair of wrong surfaces and of outlines that cross themselves;
- import of glTF, OBJ, VRML and STL, tolerances and notes in STEP files;
- a framework for applications.

The complete list, with the limits of each operation, is in
:doc:`../project/coverage`.

Time
----

.. list-table::
    :header-rows: 1
    :widths: 52 16 16 16

    * - Building the shape and integrating its volume, ms
      - OCCT
      - structCAD
      - ratio
    * - Block with a hole
      - 3.0
      - 2.6
      - 0.9
    * - Panel with 40 stiffeners, fused
      - 56
      - 15
      - 0.3
    * - Two cylinders, fused
      - 34
      - 38
      - 1.1
    * - Torus with an oblique hole
      - 55
      - 83
      - 1.5
    * - Plate, 25 holes, one by one
      - 112
      - 140
      - 1.2
    * - Plate, 100 holes, one by one
      - 1080
      - 1710
      - 1.6
    * - Plate, 100 holes in one call
      - 168
      - 210
      - 1.2
    * - Plate, 400 holes in one call
      - 750
      - 930
      - 1.2
    * - Two cylinders, joint rounded
      - 33
      - 78
      - 2.4
    * - Loft through 5 spline sections
      - 14
      - 43
      - 3.1
    * - The same loft with 3 holes
      - 142
      - 625
      - 4.4
    * - Block, 12 edges rounded
      - 8.3
      - 45
      - 5.4

These are the best of up to five runs of ``verification/speed/bench.py`` on 24 December
2026, one program after the other, on a shared computer with other work on it, so
differences below about 10 % mean nothing. The times contain more than OCCT computes:
the shapes of structCAD carry their expressions, and the volumes are integrated to about
:math:`10^{-11}`.

Three things follow. Give all tools of a Boolean in one call. Expect splines and blends to take two to five times as long as in OCCT: with many spline faces
that are only looked at and never differentiated, OCCT is the better choice. In return, the smallest distance between
two shapes was found three to four times faster than by OCCT in the median of the cases in ``verification/distance``.

Working with both
-----------------

STEP is the way from one to the other. A part designed in another program can be read,
and features with parameters added (:doc:`07_import_export`). In the other
direction, exported files are checked by reading them with OCCT: validity, volume and
area. 45 of 45 also come back unchanged into structCAD.
