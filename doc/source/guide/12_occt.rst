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
    * - ``StlAPI_Reader``, ``RWGltf_CafReader``, ``RWObj_CafReader``
      - ``read_stl``, ``read_gltf``, ``read_obj``
    * - ``BRepAlgoAPI_Defeaturing``
      - ``defeature``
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

:doc:`speed_opencascade` compares the times of both programs, operation by operation,
with the errors of the results and the reasons for the differences.

Working with both
-----------------

STEP is the way from one to the other. A part designed in another program can be read,
and features with parameters added (:doc:`07_import_export`). In the other
direction, exported files are checked by reading them with OCCT: validity, volume and
area. 45 of 45 also come back unchanged into structCAD.
