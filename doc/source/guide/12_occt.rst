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
    * - ``BRepOffsetAPI_MakeThickSolid``
      - ``shell``
    * - ``BRepOffsetAPI_MakePipeShell``
      - ``sweep``
    * - ``BRepOffsetAPI_ThruSections``
      - ``loft``
    * - ``brepgprop``
      - ``measure``, ``volume``, ``area``, ``inertia``
    * - ``BRepClass3d_SolidClassifier``
      - ``contains``
    * - ``STEPControl_Reader``, ``IGESControl_Reader``
      - ``read_step``, ``read_iges``

What only OCCT has
------------------

- filling of holes with surfaces, patches with any number of sides, draft of faces;
- distance between two shapes;
- repair of bad shapes;
- fillets at corners with varying radius or with convex and concave edges together;
- sweeps with guide curves, round corners or twist;
- offset of wires; export to IGES, glTF, OBJ;
- hidden lines, viewer, assemblies with colours.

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
      - 3.0
      - 1.0
    * - Panel with 40 stiffeners, fused
      - 54
      - 63
      - 1.2
    * - Two cylinders, fused
      - 34
      - 38
      - 1.1
    * - Plate, 25 holes, one by one
      - 112
      - 168
      - 1.5
    * - Torus with an oblique hole
      - 55
      - 93
      - 1.7
    * - Plate, 100 holes, one by one
      - 1080
      - 1890
      - 1.7
    * - Loft through 5 spline sections
      - 14
      - 62
      - 4.4
    * - Block, 12 edges rounded
      - 8
      - 56
      - 7
    * - The same loft with 3 holes
      - 142
      - 1740
      - 12
    * - Two cylinders, joint rounded
      - 32
      - 428
      - 13
    * - Plate, 100 holes fused first, then cut
      - 168
      - 8850
      - 53

These are the best of up to five runs of ``verification/speed/bench.py`` in December
2026, one program after the other, on a shared computer with other work on it. A
second series differed by less than 10 %, except for the block, where it varied by a
factor of two. The last line comes from a single run. The times contain more than OCCT computes:
the shapes of structCAD carry their expressions, and the volumes are integrated to about
:math:`10^{-11}`.

Two things follow. Cut many holes one by one, and do not fuse them first. And if
a model with many spline faces is only looked at and never differentiated, OCCT is
faster.

Working with both
-----------------

STEP is the way from one to the other. A part designed in another program can be read,
and features with parameters added (:doc:`07_import_export`). In the other
direction, exported files are checked by reading them with OCCT: validity, volume and
area. 45 of 45 also come back unchanged into structCAD.
