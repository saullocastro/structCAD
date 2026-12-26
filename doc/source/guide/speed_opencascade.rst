.. Written by verification/speed/page.py from verification/speed/results/asm-small.json. Do not edit: change page.py or reasons.py and run it again.

Speed compared with OpenCASCADE
===============================

This page compares the running times of structCAD and OpenCASCADE (OCCT) for the operations that both have, and checks every result against a value that comes from neither. All numbers and figures are written by a program from one series of measurements; :doc:`12_occt` compares the two kernels in other respects.

Of the 171 cases that both kernels solve correctly, structCAD is faster in 157, OCCT in 8, and 6 differ by less than 10 %. The cases were chosen to cover the operations, not to be typical of a model, so these counts say less than the single lines.

.. figure:: fig_speed_ratios.png

    Time of structCAD divided by the time of OCCT, logarithmic. Of cases with several sizes only the largest is shown.

How it was measured
-------------------

- Each kernel runs in one process and one thread, on the same computer; one kernel after the other, on the same core.
  In no case above 10 ms did the processor time exceed 1.00 times the elapsed time, so no second thread was at work.
- Loading the libraries and preparing the input (tools, sections, selected edges) are not counted. Every repetition starts from
  nothing, in structCAD with a new model.
- A case is repeated up to 25 times within a time limit, one below a millisecond up to 400 times; the longest cases run once. The tables give best and median times. Ratios are those of the
  best times, structCAD divided by OCCT: above 1, OCCT is faster.
- OCCT is used as its documentation recommends: one Boolean operation with all tools instead of many operations. The options are the
  defaults: ``SetRunParallel(False)``, ``SetFuzzyValue(0)``, ``SetNonDestructive(False)``, ``SetGlue(BOPAlgo_GlueOff)``,
  ``SetUseOBB(False)``, ``SetCheckInverted(True)``; the history is recorded.
- structCAD is used with plain numbers. It records the recipe and the expressions of the coordinates in any case, which OCCT does not do.
- "Error" is the larger relative error of volume and area, or the relative error of the value that is asked for. The reference is a closed formula, or an
  integral written from the definition of the shape and evaluated without a CAD kernel (``verification/speed/exact.py``). Evaluated on two grids, these integrals
  differ by at most 6e-09. A result with an error above 1e-04 is marked **wrong** and gets no ratio.

.. list-table::
    :header-rows: 1
    :widths: 20 80

    * - Item
      - Value
    * - Processor
      - Intel(R) Xeon(R) Gold 5218 CPU @ 2.30GHz
    * - System
      - Linux-3.10.0-1160.119.1.el7.x86_64-x86_64-with-glibc2.17, 188 GB of memory
    * - structCAD
      - commit ``c779dffbd``, GCC: (GNU) 11.2.1; GCC: (GNU) 4.8.5, ``-O2 -fno-math-errno -ffp-contract=off -std=gnu++17 -fPIC -fvisibility=hidden -flto=auto -fno-fat-lto-objects``
    * - OCCT
      - 8.0.1 (package novtk_h6e372de_101), GCC: (conda-forge gcc 15.3.0-4) 15.3.0; called through pythonocc 8.0.1.2
    * - Date
      - 2026-12-26 10:16, one node of queue asm-small

OCCT is called from Python, which costs something for every call. The same OCCT cases written in C++ (``overhead.cpp``) show how much. It matters only for single primitives; structCAD is called from Python as well.

.. list-table::
    :header-rows: 1
    :widths: 46 18 18 18

    * - OCCT case, best time in ms
      - C++
      - Python
      - Python / C++
    * - box
      - 0.034
      - 0.041
      - 1.20
    * - cylinder
      - 0.012
      - 0.025
      - 2.01
    * - block - cylinder
      - 2.35
      - 2.41
      - 1.02
    * - plate, holes one by one (10 holes)
      - 34.6
      - 35.2
      - 1.02
    * - plate, holes together (10 holes)
      - 14.3
      - 14.7
      - 1.03
    * - mass properties, plate (10 holes)
      - 9.34
      - 9.71
      - 1.04
    * - plate, holes one by one (100 holes)
      - 1495
      - 1495
      - 1.00
    * - plate, holes together (100 holes)
      - 154
      - 157
      - 1.02
    * - mass properties, plate (100 holes)
      - 91.8
      - 94.0
      - 1.02
    * - block, 12 edges rounded
      - 8.06
      - 8.23
      - 1.02

Growth with the size
--------------------

.. figure:: fig_speed_sizes.png

    Best times against the number of holes in a plate.

Exponent :math:`e` of :math:`t \sim n^e` between the last two sizes that were run. 1 means proportional to the size, 2 four times the time for twice the size.

.. list-table::
    :header-rows: 1
    :widths: 40 12 14 17 17

    * - Case
      - OCCT
      - structCAD
      - Largest size, OCCT
      - Largest size, structCAD
    * - plate, holes one by one
      - 2.3
      - 1.8
      - 1000
      - 1000
    * - plate, holes together
      - 1.6
      - 1.1
      - 3000
      - 3000
    * - panel, stiffeners together
      - 2.4
      - 1.1
      - 3000
      - 3000
    * - pipe with branches, together
      - 1.1
      - 1.0
      - 1000
      - 1000
    * - row of cubes, general fuse
      - 1.2
      - 1.1
      - 1000
      - 1000
    * - hole rims rounded
      - 2.2
      - 1.2
      - 1000
      - 1000
    * - hole rims chamfered
      - 2.2
      - 1.2
      - 1000
      - 1000
    * - wing, loft
      - 1.0
      - 1.0
      - 320
      - 320
    * - star, extruded
      - 1.0
      - 1.2
      - 1000
      - 1000
    * - star, revolved
      - 1.0
      - 1.2
      - 1000
      - 1000
    * - interpolated spline
      - 0.9
      - 0.9
      - 1000
      - 1000
    * - mass properties, plate
      - 1.0
      - 1.1
      - 3000
      - 3000
    * - points to a torus, distances
      - 1.0
      - 0.8
      - 1000
      - 1000
    * - points in a plate with 100 holes
      - 0.9
      - 1.0
      - 1000
      - 1000
    * - plate cut by a plane
      - 1.3
      - 1.1
      - 1000
      - 1000
    * - STEP, write
      - 1.9
      - 1.2
      - 3000
      - 3000
    * - STEP, read
      - 2.1
      - 1.0
      - 3000
      - 3000
    * - IGES, write
      - 1.1
      - 1.0
      - 1000
      - 1000
    * - IGES, read
      - 1.8
      - 1.0
      - 1000
      - 1000
    * - plate with n holes, other radius
      - 1.6
      - 1.1
      - 3000
      - 3000
    * - panel with n stiffeners, other thickness
      - 2.3
      - 1.0
      - 3000
      - 3000
    * - mass properties, panel
      - 1.0
      - 1.0
      - 3000
      - 3000
    * - plate with n holes, checked
      - 2.1
      - 1.1
      - 3000
      - 3000
    * - panel with n stiffeners, checked
      - 1.7
      - 1.1
      - 3000
      - 3000
    * - triangles, plate
      - 1.6
      - 1.2
      - 1000
      - 1000
    * - derivatives of a volume
      - 2.0
      - 1.9
      - 64
      - 64

The times of all cases, with their errors, are in :doc:`speed_tables`.

Where OCCT is faster, and why
-----------------------------

All cases in which OCCT is faster by more than 10 %, with the size that has the largest ratio, in the order of the ratio. The reasons were found by counting the instructions of each kernel function (``verification/speed/where.py``).

.. list-table::
    :header-rows: 1
    :widths: 32 10 58

    * - Case
      - Ratio
      - Where structCAD spends the time
    * - IGES, write, wing with 3 holes
      - 1.59
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - pocket larger floor
      - 1.38
      - the corner patches: about a third of the time makes their control points as expressions, which carry the derivatives, a fifth checks that they are smooth and free of folds, and a tenth that no other face is in their way; OCCT makes neither derivatives nor these checks
    * - mass properties, torus with a skew hole
      - 1.36
      - more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges
    * - IGES, read, wing with 3 holes
      - 1.31
      - triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - corner three radii
      - 1.20
      - the corner patches: about a third of the time makes their control points as expressions, which carry the derivatives, a fifth checks that they are smooth and free of folds, and a tenth that no other face is in their way; OCCT makes neither derivatives nor these checks
    * - STEP, read, wing with 3 holes
      - 1.14
      - triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - STEP, write, wing with 3 holes
      - 1.14
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - cylinder, wall drafted
      - 1.11
      - the general way for any wall: vertices and edges are solved again on the new surfaces, outlines are tested for crossings, and pairs of faces are proved to stay apart, which OCCT does not do; no single step stands out

Results that are wrong or missing
---------------------------------

.. list-table::
    :header-rows: 1
    :widths: 36 14 50

    * - Case
      - Kernel
      - What happened
    * - wing, offset inwards
      - OCCT
      - message: the result is an empty shape
    * - wing, hollow, open at the tip
      - OCCT
      - wrong: volume 0.19289, relative error 3e+01
    * - boss tangent to side
      - OCCT
      - message: OpenCASCADE Error [Standard_ProgramError]: TopOpeBRepDS_DataStructure::Point (in BRepBuilderAPI_MakeShape::Build)
    * - shell open through blend
      - OCCT
      - wrong: volume 118352, relative error 4e+00
    * - bent sheet one side
      - OCCT
      - wrong: volume 5289.27, relative error 1e-1
    * - offset blends vanish
      - OCCT
      - wrong: volume 74627.9, relative error 4e-2
    * - boss tangent to side
      - structCAD
      - message: fillet: the radius is too large: the fillet leaves the neighbouring face, at the edge at (32.9289, 2.92893, 8)
    * - step convex concave
      - structCAD
      - message: fillet: convex and concave filleted edges meet at a corner with a sharp third edge: fillet that edge too, or use several steps

The hollow wing is a loft of three sections with walls of 0.001 for a chord of 1. OCCT reports no error and returns the full wing unchanged. The independent value is the volume of the wing less that of its cavity, which is bounded by the parallel surfaces at the distance of the wall.

What OCCT does not have
-----------------------

OCCT has no derivatives with respect to the numbers that define a shape. The usual substitute is a central difference: two more shapes for every parameter. The case is a plate with a radius of its own for every hole, and the derivatives of the volume with respect to all radii. The structCAD times contain the building of the shape, and those of OCCT all shapes that are needed.

.. list-table::
    :header-rows: 1
    :widths: 14 21 21 10 17 17

    * - Parameters
      - OCCT, differences
      - structCAD, exact
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - 1
      - 7.73 / 8.15
      - 3.82 / 4.09
      - 0.49
      - 5e-12
      - 3e-13
    * - 4
      - 87.8 / 88.9
      - 11.2 / 12.0
      - 0.13
      - 5e-12
      - 3e-13
    * - 16
      - 1266 / 1274
      - 69.3 / 69.9
      - 0.05
      - 6e-12
      - 3e-13
    * - 64
      - 20149 / 20271
      - 951 / 957
      - 0.05
      - 1e-11
      - 3e-13

A finite element mesh can follow a change of a parameter with the same elements. The alternative, also in structCAD, is to rebuild the shape and mesh it again. The case is a block with a hole and four parameters, with quadratic tetrahedra; the radius of the hole changes by 10 %. Best times in ms:

.. list-table::
    :header-rows: 1
    :widths: 12 17 17 17 17 17

    * - Nodes
      - Mesh
      - Morph
      - One derivative of the nodes
      - Adjoint product
      - Rebuild and mesh
    * - 3,418
      - 31.1
      - 1.36
      - 2.63
      - 2.33
      - 29.5
    * - 4,380
      - 37.0
      - 1.64
      - 3.25
      - 2.73
      - 35.6
    * - 7,424
      - 53.9
      - 2.80
      - 5.61
      - 4.31
      - 53.8
    * - 16,377
      - 104
      - 7.29
      - 15.4
      - 9.45
      - 104

Repeating the measurements
--------------------------

``verification/speed/bench.sub`` builds one commit and runs everything on a node of a cluster; the head of ``bench.py`` lists the single steps. ``page.py`` then writes this page and the tables. All measured values, with those not shown here, are in ``verification/speed/results/asm-small.json``.
