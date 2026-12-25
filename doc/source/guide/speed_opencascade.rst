.. Written by verification/speed/page.py from verification/speed/results/asm-small.json. Do not edit: change page.py or reasons.py and run it again.

Speed compared with OpenCASCADE
===============================

This page compares the running times of structCAD and OpenCASCADE (OCCT) for the operations that both have, and checks every result against a value that comes from neither. All numbers and figures are written by a program from one series of measurements; :doc:`12_occt` compares the two kernels in other respects.

Of the 137 cases that both kernels solve correctly, structCAD is faster in 95, OCCT in 32, and 10 differ by less than 10 %. The cases were chosen to cover the operations, not to be typical of a model, so these counts say less than the single lines.

.. figure:: fig_speed_ratios.png

    Time of structCAD divided by the time of OCCT, logarithmic. Of cases with several sizes only the largest is shown.

How it was measured
-------------------

- Each kernel runs in one process and one thread, on the same computer; one kernel after the other, on the same core.
  In no case above 10 ms did the processor time exceed 1.00 times the elapsed time, so no second thread was at work.
- Loading the libraries and preparing the input (tools, sections, selected edges) are not counted. Every repetition starts from
  nothing, in structCAD with a new model.
- A case is repeated up to 25 times within a time limit; the longest cases run once. The tables give best and median times. Ratios are those of the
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
      - commit ``4a478c058``, GCC: (GNU) 11.2.1; GCC: (GNU) 4.8.5, ``-O2 -std=gnu++17 -fPIC -fvisibility=hidden -flto=auto -fno-fat-lto-objects``
    * - OCCT
      - 8.0.1 (package novtk_h6e372de_101), GCC: (conda-forge gcc 15.3.0-4) 15.3.0; called through pythonocc 8.0.1.2
    * - Date
      - 2026-12-25 02:00, one node of queue asm-small

OCCT is called from Python, which costs something for every call. The same OCCT cases written in C++ (``overhead.cpp``) show how much. It matters only for single primitives; structCAD is called from Python as well.

.. list-table::
    :header-rows: 1
    :widths: 46 18 18 18

    * - OCCT case, best time in ms
      - C++
      - Python
      - Python / C++
    * - box
      - 0.060
      - 0.043
      - 0.73
    * - cylinder
      - 0.020
      - 0.038
      - 1.88
    * - block - cylinder
      - 2.53
      - 2.71
      - 1.07
    * - plate, holes one by one (10 holes)
      - 37.9
      - 45.5
      - 1.20
    * - plate, holes together (10 holes)
      - 15.8
      - 16.1
      - 1.02
    * - mass properties, plate (10 holes)
      - 9.86
      - 9.91
      - 1.01
    * - plate, holes one by one (100 holes)
      - 1879
      - 1895
      - 1.01
    * - plate, holes together (100 holes)
      - 196
      - 196
      - 1.00
    * - mass properties, plate (100 holes)
      - 111
      - 93.1
      - 0.84
    * - block, 12 edges rounded
      - 8.95
      - 8.72
      - 0.97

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
      - 2.1
      - 1000
      - 1000
    * - plate, holes together
      - 1.3
      - 1.7
      - 1000
      - 1000
    * - panel, stiffeners together
      - 2.3
      - 2.1
      - 1000
      - 1000
    * - pipe with branches, together
      - 1.1
      - 1.4
      - 1000
      - 1000
    * - row of cubes, general fuse
      - 1.2
      - 1.8
      - 1000
      - 1000
    * - hole rims rounded
      - 2.2
      - 1.0
      - 1000
      - 1000
    * - hole rims chamfered
      - 2.3
      - 1.1
      - 1000
      - 1000
    * - wing, loft
      - 1.0
      - 0.8
      - 320
      - 320
    * - star, extruded
      - 1.1
      - 1.2
      - 1000
      - 1000
    * - star, revolved
      - 1.1
      - 1.2
      - 1000
      - 1000
    * - interpolated spline
      - 1.0
      - 1.0
      - 1000
      - 1000
    * - mass properties, plate
      - 1.1
      - 1.1
      - 1000
      - 1000
    * - points to a torus, distances
      - 1.0
      - 0.7
      - 1000
      - 1000
    * - points in a plate with 100 holes
      - 1.0
      - 1.0
      - 1000
      - 1000
    * - plate cut by a plane
      - 1.3
      - 1.4
      - 1000
      - 1000
    * - STEP, write
      - 1.6
      - 1.0
      - 1000
      - 1000
    * - STEP, read
      - 1.7
      - 1.0
      - 1000
      - 1000
    * - IGES, write
      - 1.1
      - 1.0
      - 1000
      - 1000
    * - IGES, read
      - 1.7
      - 1.0
      - 1000
      - 1000
    * - triangles, plate
      - 1.6
      - 1.3
      - 1000
      - 1000
    * - derivatives of a volume
      - 2.0
      - 1.8
      - 64
      - 64

Times by topic
--------------

Times in milliseconds, best / median.

Primitives
~~~~~~~~~~

Time for one primitive, averaged over 20 in a row.

.. list-table::
    :header-rows: 1
    :widths: 34 19 19 8 10 10

    * - Case
      - OCCT
      - structCAD
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - box
      - 0.043 / 0.045
      - 0.124 / 0.147
      - 2.86
      - < 1e-14
      - < 1e-14
    * - cylinder
      - 0.038 / 0.048
      - 0.165 / 0.186
      - 4.34
      - < 1e-14
      - < 1e-14
    * - cone
      - 0.038 / 0.046
      - 0.127 / 0.173
      - 3.31
      - < 1e-14
      - < 1e-14
    * - sphere
      - 0.035 / 0.036
      - 0.023 / 0.029
      - 0.64
      - < 1e-14
      - < 1e-14
    * - torus
      - 0.033 / 0.038
      - 0.237 / 0.283
      - 7.26
      - < 1e-14
      - < 1e-14

Booleans of two bodies: simple
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
    :header-rows: 1
    :widths: 34 19 19 8 10 10

    * - Case
      - OCCT
      - structCAD
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - block - cylinder
      - 2.71 / 4.61
      - 1.60 / 2.45
      - 0.59
      - < 1e-14
      - < 1e-14
    * - box + box, one corner inside
      - 4.39 / 6.24
      - 0.516 / 0.528
      - 0.12
      - < 1e-14
      - < 1e-14
    * - box & sphere
      - 22.7 / 34.4
      - 5.88 / 9.37
      - 0.26
      - 1e-10
      - < 1e-14

Booleans of two bodies: skew
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
    :header-rows: 1
    :widths: 34 19 19 8 10 10

    * - Case
      - OCCT
      - structCAD
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - cylinder + skew cylinder
      - 42.8 / 49.1
      - 6.76 / 7.72
      - 0.16
      - 1e-10
      - < 1e-14
    * - torus - skew cylinder
      - 68.6 / 76.6
      - 19.7 / 22.6
      - 0.29
      - 9e-10
      - 2e-13
    * - cone - skew cylinder
      - 37.5 / 43.5
      - 5.95 / 6.92
      - 0.16
      - 7e-11
      - < 1e-14
    * - sphere - cylinder off the centre
      - 49.9 / 55.3
      - 6.99 / 7.59
      - 0.14
      - 2e-11
      - < 1e-14

Booleans of two bodies: tangent
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Bodies that touch along a line or a circle.

.. list-table::
    :header-rows: 1
    :widths: 34 19 19 8 10 10

    * - Case
      - OCCT
      - structCAD
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - equal cylinders, crossing
      - 10.9 / 12.7
      - 8.31 / 9.58
      - 0.76
      - 3e-10
      - < 1e-14
    * - block + boss tangent to its sides
      - 5.56 / 6.46
      - 3.96 / 4.50
      - 0.71
      - < 1e-14
      - < 1e-14
    * - cylinder + sphere as its cap
      - 3.01 / 3.33
      - 6.46 / 7.72
      - 2.14
      - < 1e-14
      - < 1e-14

Booleans of two bodies: coplanar faces
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Bodies that share planes or a cylinder.

.. list-table::
    :header-rows: 1
    :widths: 34 19 19 8 10 10

    * - Case
      - OCCT
      - structCAD
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - box + box, faces touching
      - 1.72 / 2.31
      - 0.295 / 0.299
      - 0.17
      - < 1e-14
      - < 1e-14
    * - box + box, three common planes
      - 4.06 / 4.87
      - 0.481 / 0.533
      - 0.12
      - < 1e-14
      - < 1e-14
    * - identical boxes
      - 2.40 / 2.80
      - 0.414 / 0.420
      - 0.17
      - < 1e-14
      - < 1e-14
    * - cylinder + cylinder, stacked
      - 1.52 / 1.69
      - 5.27 / 5.63
      - 3.47
      - < 1e-14
      - < 1e-14

Booleans of many bodies
~~~~~~~~~~~~~~~~~~~~~~~

"Together" is one operation with all tools, as the documentation of OCCT recommends. "One by one" cuts the holes in turn.

.. list-table::
    :header-rows: 1
    :widths: 34 19 19 8 10 10

    * - Case
      - OCCT
      - structCAD
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - plate, holes one by one (10 holes)
      - 45.5 / 57.1
      - 20.2 / 23.1
      - 0.45
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (100 holes)
      - 1895 / 1901
      - 738 / 746
      - 0.39
      - < 1e-14
      - 4e-14
    * - plate, holes one by one (400 holes)
      - 33160 / 33160
      - 11571 / 11636
      - 0.35
      - < 1e-14
      - 5e-13
    * - plate, holes one by one (1000 holes)
      - 264285 / 264285
      - 80547 / 80547
      - 0.30
      - 5e-14
      - 5e-13
    * - plate, holes together (10 holes)
      - 16.1 / 18.8
      - 14.6 / 17.3
      - 0.91
      - < 1e-14
      - < 1e-14
    * - plate, holes together (100 holes)
      - 196 / 200
      - 184 / 190
      - 0.94
      - < 1e-14
      - 4e-14
    * - plate, holes together (400 holes)
      - 994 / 1000
      - 1075 / 1093
      - 1.08
      - < 1e-14
      - 4e-13
    * - plate, holes together (1000 holes)
      - 3364 / 3435
      - 5090 / 5197
      - 1.51
      - 5e-14
      - 6e-13
    * - panel, stiffeners together (10 stiffeners)
      - 12.6 / 14.9
      - 2.16 / 2.81
      - 0.17
      - < 1e-14
      - < 1e-14
    * - panel, stiffeners together (100 stiffeners)
      - 251 / 272
      - 46.1 / 50.9
      - 0.18
      - 3e-14
      - 2e-14
    * - panel, stiffeners together (400 stiffeners)
      - 2465 / 2489
      - 582 / 587
      - 0.24
      - 7e-14
      - 8e-14
    * - panel, stiffeners together (1000 stiffeners)
      - 19730 / 19911
      - 3867 / 3968
      - 0.20
      - 1e-13
      - 1e-13
    * - pipe with branches, together (10 branches)
      - 154 / 160
      - 27.4 / 31.1
      - 0.18
      - 1e-9
      - < 1e-14
    * - pipe with branches, together (100 branches)
      - 1620 / 1627
      - 300 / 304
      - 0.19
      - 2e-9
      - 4e-14
    * - pipe with branches, together (400 branches)
      - 6877 / 6929
      - 1415 / 1423
      - 0.21
      - 2e-9
      - 1e-13
    * - pipe with branches, together (1000 branches)
      - 18497 / 18535
      - 4946 / 5005
      - 0.27
      - 2e-9
      - 1e-13
    * - row of cubes, general fuse (10 cubes)
      - 9.85 / 10.7
      - 2.84 / 3.40
      - 0.29
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (100 cubes)
      - 147 / 172
      - 42.8 / 48.8
      - 0.29
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (400 cubes)
      - 695 / 764
      - 369 / 380
      - 0.53
      - 2e-14
      - < 1e-14
    * - row of cubes, general fuse (1000 cubes)
      - 2003 / 2118
      - 1870 / 2042
      - 0.93
      - 6e-14
      - 3e-14
    * - wing - 3 holes
      - 90.0 / 91.4
      - 76.5 / 79.3
      - 0.85
      - 6e-10
      - 4e-13

Fillets and chamfers
~~~~~~~~~~~~~~~~~~~~

The edges are selected before the clock starts.

.. list-table::
    :header-rows: 1
    :widths: 34 19 19 8 10 10

    * - Case
      - OCCT
      - structCAD
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - block, 12 edges rounded
      - 8.72 / 9.89
      - 0.380 / 0.405
      - 0.04
      - 2e-14
      - < 1e-14
    * - crossing cylinders, joint rounded
      - 9.12 / 10.6
      - 33.7 / 37.3
      - 3.69
      - 9e-7
      - < 1e-14
    * - hole rims rounded (10 holes)
      - 6.63 / 7.41
      - 1.82 / 2.20
      - 0.28
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (100 holes)
      - 190 / 194
      - 24.2 / 27.1
      - 0.13
      - < 1e-14
      - 3e-14
    * - hole rims rounded (400 holes)
      - 2625 / 2717
      - 112 / 115
      - 0.04
      - < 1e-14
      - 1e-13
    * - hole rims rounded (1000 holes)
      - 20489 / 20489
      - 291 / 304
      - 0.01
      - 4e-14
      - 1e-13
    * - block, 4 edges chamfered
      - 2.40 / 2.91
      - 0.120 / 0.142
      - 0.05
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (10 holes)
      - 5.62 / 6.27
      - 1.72 / 2.07
      - 0.31
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (100 holes)
      - 178 / 183
      - 19.6 / 21.9
      - 0.11
      - < 1e-14
      - 3e-14
    * - hole rims chamfered (400 holes)
      - 2545 / 2626
      - 100 / 102
      - 0.04
      - 3e-14
      - 2e-13
    * - hole rims chamfered (1000 holes)
      - 20250 / 20696
      - 270 / 278
      - 0.01
      - 7e-14
      - 1e-13

Drafts, offsets and shells
~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
    :header-rows: 1
    :widths: 34 19 19 8 10 10

    * - Case
      - OCCT
      - structCAD
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - box, 4 walls drafted
      - 0.511 / 0.575
      - 0.167 / 0.173
      - 0.33
      - < 1e-14
      - < 1e-14
    * - cylinder, wall drafted
      - 0.268 / 0.310
      - 2.23 / 2.26
      - 8.35
      - < 1e-14
      - < 1e-14
    * - block with a hole, offset
      - 3.25 / 3.84
      - 1.16 / 1.18
      - 0.36
      - < 1e-14
      - < 1e-14
    * - wing, offset inwards
      - refused
      - 70.4 / 74.9
      -
      -
      - 5e-13
    * - box, open at the top
      - 4.04 / 4.18
      - 0.269 / 0.278
      - 0.07
      - < 1e-14
      - < 1e-14
    * - cylinder, open at the top
      - 1.22 / 1.40
      - 1.26 / 1.27
      - 1.04
      - < 1e-14
      - < 1e-14
    * - wing, hollow, open at the tip
      - 500 / 514 **wrong**
      - 64.9 / 69.2
      -
      - 3e+01
      - 1e-11

Lofts, sweeps and curves
~~~~~~~~~~~~~~~~~~~~~~~~

Both kernels get the same control points, so the shapes are the same. Interpolating a spline is measured by itself, in the last rows.

.. list-table::
    :header-rows: 1
    :widths: 34 19 19 8 10 10

    * - Case
      - OCCT
      - structCAD
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - wing, loft (5 sections)
      - 3.66 / 4.18
      - 1.03 / 1.22
      - 0.28
      - 5e-14
      - < 1e-14
    * - wing, loft (20 sections)
      - 8.68 / 8.97
      - 2.74 / 3.19
      - 0.32
      - 5e-14
      - < 1e-14
    * - wing, loft (80 sections)
      - 28.2 / 31.3
      - 6.57 / 7.74
      - 0.23
      - 5e-14
      - < 1e-14
    * - wing, loft (320 sections)
      - 118 / 121
      - 20.4 / 23.4
      - 0.17
      - 5e-14
      - 1e-14
    * - frustum, ruled loft
      - 0.620 / 0.781
      - 0.284 / 0.337
      - 0.46
      - < 1e-14
      - < 1e-14
    * - pipe with a bend
      - 0.841 / 0.949
      - 1.96 / 2.43
      - 2.34
      - < 1e-14
      - < 1e-14
    * - tube along a spline
      - 2.66 / 3.13
      - 18.8 / 20.5
      - 7.06
      - 1e-6
      - 8e-14
    * - spring, 5 turns
      - 24.2 / 26.6
      - 113 / 118
      - 4.66
      - 2e-6
      - 2e-13
    * - star, extruded (10 corners)
      - 0.365 / 0.453
      - 0.134 / 0.138
      - 0.37
      - < 1e-14
      - < 1e-14
    * - star, extruded (100 corners)
      - 2.89 / 3.44
      - 0.866 / 1.05
      - 0.30
      - < 1e-14
      - < 1e-14
    * - star, extruded (400 corners)
      - 11.2 / 13.2
      - 3.79 / 4.56
      - 0.34
      - < 1e-14
      - < 1e-14
    * - star, extruded (1000 corners)
      - 30.1 / 36.1
      - 11.2 / 14.0
      - 0.37
      - 2e-14
      - 2e-14
    * - star, revolved (10 corners)
      - 0.800 / 0.857
      - 0.400 / 0.479
      - 0.50
      - < 1e-14
      - < 1e-14
    * - star, revolved (100 corners)
      - 6.79 / 8.15
      - 3.20 / 3.48
      - 0.47
      - < 1e-14
      - < 1e-14
    * - star, revolved (400 corners)
      - 27.8 / 31.1
      - 13.4 / 15.5
      - 0.48
      - 1e-5
      - < 1e-14
    * - star, revolved (1000 corners)
      - 75.1 / 82.6
      - 40.9 / 45.5
      - 0.54
      - 7e-7
      - < 1e-14
    * - interpolated spline (10 points)
      - 0.172 / 0.176
      - 0.072 / 0.075
      - 0.42
      - < 1e-14
      - < 1e-14
    * - interpolated spline (100 points)
      - 0.595 / 0.610
      - 0.644 / 0.665
      - 1.08
      - < 1e-14
      - < 1e-14
    * - interpolated spline (400 points)
      - 2.00 / 2.35
      - 2.14 / 2.21
      - 1.07
      - < 1e-14
      - < 1e-14
    * - interpolated spline (1000 points)
      - 4.86 / 5.07
      - 5.51 / 6.85
      - 1.13
      - < 1e-14
      - < 1e-14

Mass properties
~~~~~~~~~~~~~~~

Volume, centroid and second moments of a finished shape. OCCT is asked for a relative tolerance of 1e-9; structCAD always integrates until the result changes by less than about 1e-11.

.. list-table::
    :header-rows: 1
    :widths: 34 19 19 8 10 10

    * - Case
      - OCCT
      - structCAD
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - mass properties, torus with a skew hole
      - 8.87 / 10.6
      - 21.2 / 24.6
      - 2.38
      - 2e-10
      - < 1e-14
    * - mass properties, joint rounded
      - 18.5 / 20.8
      - 67.8 / 71.7
      - 3.67
      - 9e-7
      - < 1e-14
    * - mass properties, block rounded
      - 3.44 / 3.80
      - 5.73 / 6.66
      - 1.67
      - 2e-14
      - < 1e-14
    * - mass properties, wing
      - 9.62 / 11.1
      - 7.96 / 9.46
      - 0.83
      - < 1e-14
      - < 1e-14
    * - mass properties, wing with 3 holes
      - 61.7 / 64.7
      - 67.5 / 73.1
      - 1.09
      - 5e-10
      - < 1e-14
    * - mass properties, plate (10 holes)
      - 9.91 / 10.6
      - 1.62 / 1.96
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 93.1 / 105
      - 16.5 / 18.9
      - 0.18
      - < 1e-14
      - 1e-14
    * - mass properties, plate (400 holes)
      - 378 / 396
      - 73.8 / 84.3
      - 0.19
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 1025 / 1038
      - 197 / 216
      - 0.19
      - < 1e-14
      - 7e-14

Without a tolerance, OCCT uses a fixed rule. It is usually faster, but nothing tells how far it is off; the largest error here is 2e-01:

.. list-table::
    :header-rows: 1
    :widths: 40 22 22 16

    * - Case
      - OCCT, fixed rule
      - structCAD
      - Error of the fixed rule
    * - mass properties, torus with a skew hole
      - 4.63 / 5.76
      - 21.2 / 24.6
      - 4e-6
    * - mass properties, joint rounded
      - 26.1 / 29.4
      - 67.8 / 71.7
      - 1e-6
    * - mass properties, block rounded
      - 2.89 / 3.21
      - 5.73 / 6.66
      - < 1e-14
    * - mass properties, wing
      - 0.536 / 0.644
      - 7.96 / 9.46
      - 2e-1
    * - mass properties, wing with 3 holes
      - 7.63 / 8.72
      - 67.5 / 73.1
      - 8e-2
    * - mass properties, plate (10 holes)
      - 1.34 / 1.39
      - 1.62 / 1.96
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 12.4 / 14.9
      - 16.5 / 18.9
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 48.6 / 52.6
      - 73.8 / 84.3
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 138 / 138
      - 197 / 216
      - < 1e-14

Distances and points
~~~~~~~~~~~~~~~~~~~~

Points are given all at once to structCAD for distances, and one after the other in all other cases. The shape is loaded into the OCCT algorithms once.

.. list-table::
    :header-rows: 1
    :widths: 34 19 19 8 10 10

    * - Case
      - OCCT
      - structCAD
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - skew cylinders, distance
      - 0.795 / 0.849
      - 1.47 / 1.48
      - 1.84
      - < 1e-14
      - < 1e-14
    * - torus and sphere, distance
      - 1.27 / 1.31
      - 6.29 / 7.09
      - 4.96
      - 1e-14
      - < 1e-14
    * - wing and sphere, distance
      - 4.72 / 5.51
      - 24.6 / 29.2
      - 5.21
      - < 1e-14
      - < 1e-14
    * - plate with 100 holes and sphere, distance
      - 14.6 / 15.7
      - 63.9 / 69.9
      - 4.39
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (10 points)
      - 1.55 / 1.61
      - 5.22 / 6.31
      - 3.36
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (100 points)
      - 14.9 / 16.4
      - 6.96 / 8.00
      - 0.47
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (400 points)
      - 59.7 / 63.5
      - 12.5 / 14.7
      - 0.21
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (1000 points)
      - 154 / 159
      - 23.1 / 26.0
      - 0.15
      - 2e-14
      - 3e-14
    * - points in a plate with 100 holes (10 points)
      - 8.22 / 9.40
      - 3.54 / 4.36
      - 0.43
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (100 points)
      - 31.1 / 34.3
      - 24.9 / 30.2
      - 0.80
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (400 points)
      - 109 / 112
      - 111 / 114
      - 1.01
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (1000 points)
      - 263 / 270
      - 271 / 279
      - 1.03
      - < 1e-14
      - < 1e-14

Sections by a plane
~~~~~~~~~~~~~~~~~~~

The common part of a plane face and a solid: a face, not only its outline.

.. list-table::
    :header-rows: 1
    :widths: 34 19 19 8 10 10

    * - Case
      - OCCT
      - structCAD
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - plate cut by a plane (10 holes)
      - 8.75 / 10.4
      - 4.30 / 4.87
      - 0.49
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (100 holes)
      - 77.2 / 83.3
      - 50.9 / 55.5
      - 0.66
      - < 1e-14
      - 6e-14
    * - plate cut by a plane (400 holes)
      - 413 / 428
      - 276 / 283
      - 0.67
      - 1e-14
      - 7e-13
    * - plate cut by a plane (1000 holes)
      - 1391 / 1432
      - 1008 / 1021
      - 0.72
      - 1e-14
      - 4e-14
    * - torus cut by a plane
      - 1.64 / 2.05
      - 5.94 / 7.14
      - 3.61
      - < 1e-14
      - < 1e-14
    * - wing cut by a plane
      - 29.7 / 33.6
      - 7.35 / 8.36
      - 0.25
      - 6e-8
      - 2e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - plate cut by a plane (10 holes)
      - 6.45 / 7.34
    * - plate cut by a plane (100 holes)
      - 57.4 / 63.0
    * - plate cut by a plane (400 holes)
      - 266 / 274
    * - plate cut by a plane (1000 holes)
      - 780 / 782
    * - torus cut by a plane
      - 1.27 / 1.55
    * - wing cut by a plane
      - 81.9 / 85.5

Files
~~~~~

Files are on the local disk. Both kernels read the files that OCCT wrote; every written file is read back by its own kernel and checked.

.. list-table::
    :header-rows: 1
    :widths: 34 19 19 8 10 10

    * - Case
      - OCCT
      - structCAD
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - STEP, write (10 holes)
      - 5.58 / 8.39
      - 3.23 / 3.89
      - 0.58
      - < 1e-14
      - < 1e-14
    * - STEP, write (100 holes)
      - 51.4 / 59.3
      - 25.3 / 29.0
      - 0.49
      - < 1e-14
      - 4e-14
    * - STEP, write (400 holes)
      - 378 / 394
      - 108 / 111
      - 0.29
      - < 1e-14
      - 5e-13
    * - STEP, write (1000 holes)
      - 1577 / 1587
      - 283 / 292
      - 0.18
      - 4e-14
      - 5e-13
    * - STEP, write, wing with 3 holes
      - 6.35 / 7.64
      - 19.8 / 22.0
      - 3.11
      - 6e-10
      - 3e-13
    * - STEP, read (10 holes)
      - 15.6 / 18.2
      - 13.8 / 15.8
      - 0.89
      - < 1e-14
      - < 1e-14
    * - STEP, read (100 holes)
      - 148 / 155
      - 124 / 127
      - 0.84
      - < 1e-14
      - 4e-14
    * - STEP, read (400 holes)
      - 1014 / 1020
      - 498 / 500
      - 0.49
      - < 1e-14
      - 2e-13
    * - STEP, read (1000 holes)
      - 4950 / 5104
      - 1276 / 1302
      - 0.26
      - 4e-14
      - 5e-13
    * - STEP, read, wing with 3 holes
      - 18.4 / 21.6
      - 47.5 / 54.1
      - 2.58
      - 6e-10
      - 3e-13
    * - IGES, write (10 holes)
      - 3.07 / 3.59
      - 6.46 / 8.18
      - 2.11
      - < 1e-14
      - < 1e-14
    * - IGES, write (100 holes)
      - 21.0 / 26.6
      - 58.5 / 62.7
      - 2.78
      - < 1e-14
      - 4e-14
    * - IGES, write (400 holes)
      - 116 / 116
      - 238 / 244
      - 2.05
      - < 1e-14
      - 5e-13
    * - IGES, write (1000 holes)
      - 318 / 323
      - 605 / 623
      - 1.90
      - 4e-14
      - 5e-13
    * - IGES, write, wing with 3 holes
      - 4.64 / 5.22
      - 27.8 / 32.1
      - 5.99
      - 1e-9
      - 2e-11
    * - IGES, read (10 holes)
      - 13.2 / 14.7
      - 21.5 / 23.5
      - 1.63
      - < 1e-14
      - < 1e-14
    * - IGES, read (100 holes)
      - 129 / 131
      - 184 / 188
      - 1.43
      - < 1e-14
      - 4e-14
    * - IGES, read (400 holes)
      - 900 / 906
      - 733 / 738
      - 0.81
      - < 1e-14
      - 2e-13
    * - IGES, read (1000 holes)
      - 4437 / 4524
      - 1840 / 1858
      - 0.41
      - 4e-14
      - 5e-13
    * - IGES, read, wing with 3 holes
      - 14.9 / 17.2
      - 52.6 / 56.9
      - 3.53
      - 1e-9
      - 2e-10

Sizes of the written files in kB:

.. list-table::
    :header-rows: 1
    :widths: 50 25 25

    * - Case
      - OCCT
      - structCAD
    * - STEP, write (10 holes)
      - 52
      - 23
    * - STEP, write (100 holes)
      - 394
      - 199
    * - STEP, write (400 holes)
      - 1,588
      - 813
    * - STEP, write (1000 holes)
      - 3,985
      - 2,073
    * - STEP, write, wing with 3 holes
      - 108
      - 78
    * - IGES, write (10 holes)
      - 57
      - 61
    * - IGES, write (100 holes)
      - 447
      - 507
    * - IGES, write (400 holes)
      - 1,749
      - 2,001
    * - IGES, write (1000 holes)
      - 4,364
      - 5,002
    * - IGES, write, wing with 3 holes
      - 86
      - 99

Triangles for display
~~~~~~~~~~~~~~~~~~~~~

Both kernels get the same largest distance from the surface, and 0.35 rad between neighbouring normals. The errors are those of the volume inside the triangles; they show what the deflection costs, not a mistake.

.. list-table::
    :header-rows: 1
    :widths: 34 19 19 8 10 10

    * - Case
      - OCCT
      - structCAD
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - triangles, torus (deflection 0.05)
      - 31.9 / 37.4
      - 3.55 / 4.23
      - 0.11
      - 9e-3
      - 2e-2
    * - triangles, torus (deflection 0.01)
      - 82.6 / 89.0
      - 5.55 / 6.45
      - 0.07
      - 5e-3
      - 6e-3
    * - triangles, torus (deflection 0.002)
      - 516 / 529
      - 22.1 / 24.6
      - 0.04
      - 1e-3
      - 1e-3
    * - triangles, torus (deflection 0.0005)
      - 5822 / 5834
      - 93.3 / 94.6
      - 0.02
      - 3e-4
      - 3e-4
    * - triangles, plate (10 holes)
      - 15.6 / 17.9
      - 1.04 / 1.29
      - 0.07
      - 2e-3
      - 8e-3
    * - triangles, plate (100 holes)
      - 383 / 385
      - 10.4 / 14.1
      - 0.03
      - 2e-3
      - 8e-3
    * - triangles, plate (400 holes)
      - 2800 / 2807
      - 50.5 / 54.3
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (1000 holes)
      - 11698 / 11734
      - 166 / 169
      - 0.01
      - 2e-3
      - 8e-3
    * - triangles, wing with 3 holes
      - 246 / 252
      - 3.47 / 4.28
      - 0.01
      - 7e-3
      - 4e-3
    * - triangles, block rounded
      - 7.00 / 8.16
      - 0.847 / 0.867
      - 0.12
      - 6e-4
      - 2e-3

The number of triangles differs, because structCAD makes them with its finite element mesher:

.. list-table::
    :header-rows: 1
    :widths: 50 25 25

    * - Case
      - Triangles, OCCT
      - Triangles, structCAD
    * - triangles, torus (deflection 0.05)
      - 4,032
      - 1,300
    * - triangles, torus (deflection 0.01)
      - 9,330
      - 3,450
    * - triangles, torus (deflection 0.002)
      - 36,442
      - 15,730
    * - triangles, torus (deflection 0.0005)
      - 134,270
      - 61,500
    * - triangles, plate (10 holes)
      - 1,492
      - 772
    * - triangles, plate (100 holes)
      - 14,812
      - 7,612
    * - triangles, plate (400 holes)
      - 59,212
      - 30,412
    * - triangles, plate (1000 holes)
      - 148,012
      - 76,012
    * - triangles, wing with 3 holes
      - 14,150
      - 390
    * - triangles, block rounded
      - 1,060
      - 652

Where OCCT is faster, and why
-----------------------------

All cases in which OCCT is faster by more than 10 %, with the size that has the largest ratio, in the order of the ratio. The reasons were found by counting the instructions of each kernel function (``verification/speed/where.py``).

.. list-table::
    :header-rows: 1
    :widths: 32 10 58

    * - Case
      - Ratio
      - Where structCAD spends the time
    * - cylinder, wall drafted
      - 8.35
      - the check that the drafted walls do not run into each other, which counts the turns of all facets around sample points on both sides of the walls
    * - torus
      - 7.26
      - checking that the outline does not cross itself, and laying it out in the charts of the new faces; OCCT makes primitives without these checks
    * - tube along a spline
      - 7.06
      - triangulating the new faces to check that they do not cross, and projections on the new spline surfaces; OCCT approximates the tube more coarsely, see the errors
    * - IGES, write, wing with 3 holes
      - 5.99
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - wing and sphere, distance
      - 5.21
      - dividing pairs of triangles until the lower bound proves that no nearer points exist; OCCT gives no bound
    * - torus and sphere, distance
      - 4.96
      - preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result
    * - spring, 5 turns
      - 4.66
      - triangulating the new faces to check that they do not cross, and projections on the new spline surfaces; OCCT approximates the tube more coarsely, see the errors
    * - plate with 100 holes and sphere, distance
      - 4.39
      - preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result
    * - cylinder
      - 4.34
      - checking that the outline does not cross itself, and laying it out in the charts of the new faces; OCCT makes primitives without these checks
    * - crossing cylinders, joint rounded
      - 3.69
      - solving for the path of the rolling ball at the stations of a spline that is accurate to 1e-9 of the size, and projecting its outline; the fillet of OCCT is approximated more coarsely, see the errors
    * - mass properties, joint rounded
      - 3.67
      - triangulating the faces, to check the volume in a second way; the integral itself is the smaller part
    * - torus cut by a plane
      - 3.61
      - triangulating the torus, with which the intersection curves are searched; OCCT has a formula for the circles
    * - IGES, read, wing with 3 holes
      - 3.53
      - projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - cylinder + cylinder, stacked
      - 3.47
      - comparing the coincident circles by closest points along both of them, as for general curves
    * - points to a torus, distances (10 points)
      - 3.36
      - preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result. For many points this is done once, and structCAD is faster
    * - cone
      - 3.31
      - checking that the outline does not cross itself, and laying it out in the charts of the new faces; OCCT makes primitives without these checks
    * - STEP, write, wing with 3 holes
      - 3.11
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - box
      - 2.86
      - the recipe, the expressions of the coordinates and the Python interface; OCCT stores numbers
    * - IGES, write (100 holes)
      - 2.78
      - writing the text of the entities, in Python; the edges are lines and circles in both kernels
    * - STEP, read, wing with 3 holes
      - 2.58
      - projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - mass properties, torus with a skew hole
      - 2.38
      - more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges
    * - pipe with a bend
      - 2.34
      - triangulating the new faces, which structCAD does at once to check them and to search intersections later; OCCT builds only the faces, and triangulates when asked
    * - cylinder + sphere as its cap
      - 2.14
      - comparing the coincident circles by closest points along both of them, as for general curves
    * - skew cylinders, distance
      - 1.84
      - preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result
    * - mass properties, block rounded
      - 1.67
      - triangulating the faces, to check the volume in a second way; the integral itself is the smaller part
    * - IGES, read (10 holes)
      - 1.63
      - reading the text and building the entities in Python, and the general checks of the kernel
    * - plate, holes together (1000 holes)
      - 1.51
      - intersections of plane and cylinder are searched and followed in general, with the distances of facet corners from the other surface; OCCT has closed formulas for pairs of simple surfaces
    * - interpolated spline (1000 points)
      - 1.13
      - the equations are solved with expressions, which carry the derivatives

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
      - 8.49 / 10.0
      - 5.40 / 5.47
      - 0.64
      - 5e-12
      - 3e-13
    * - 4
      - 101 / 102
      - 16.8 / 19.1
      - 0.17
      - 5e-12
      - 3e-13
    * - 16
      - 1435 / 1439
      - 103 / 105
      - 0.07
      - 6e-12
      - 3e-13
    * - 64
      - 23173 / 23230
      - 1226 / 1231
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
    * - 3,390
      - 181
      - 1.42
      - 5.73
      - 3.25
      - 127
    * - 4,407
      - 187
      - 1.73
      - 7.23
      - 3.95
      - 167
    * - 7,410
      - 318
      - 3.40
      - 13.1
      - 6.08
      - 311
    * - 16,204
      - 728
      - 9.82
      - 41.1
      - 14.4
      - 738

Repeating the measurements
--------------------------

``verification/speed/bench.sub`` builds one commit and runs everything on a node of a cluster; the head of ``bench.py`` lists the single steps. ``page.py`` then writes this page. All measured values, with those not shown here, are in ``verification/speed/results/asm-small.json``.
