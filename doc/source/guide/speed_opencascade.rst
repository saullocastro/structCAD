.. Written by verification/speed/page.py from verification/speed/results/asm-small.json. Do not edit: change page.py or reasons.py and run it again.

Speed compared with OpenCASCADE
===============================

This page compares the running times of structCAD and OpenCASCADE (OCCT) for the operations that both have, and checks every result against a value that comes from neither. All numbers and figures are written by a program from one series of measurements; :doc:`12_occt` compares the two kernels in other respects.

Of the 137 cases that both kernels solve correctly, structCAD is faster in 95, OCCT in 37, and 5 differ by less than 10 %. The cases were chosen to cover the operations, not to be typical of a model, so these counts say less than the single lines.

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
      - commit ``b376b8730``, GCC: (GNU) 11.2.1; GCC: (GNU) 4.8.5, ``-O2 -std=gnu++17 -fPIC -fvisibility=hidden -flto=auto -fno-fat-lto-objects``
    * - OCCT
      - 8.0.1 (package novtk_h6e372de_101), GCC: (conda-forge gcc 15.3.0-4) 15.3.0; called through pythonocc 8.0.1.2
    * - Date
      - 2026-12-24 22:32, one node of queue asm-small

OCCT is called from Python, which costs something for every call. The same OCCT cases written in C++ (``overhead.cpp``) show how much. It matters only for single primitives; structCAD is called from Python as well.

.. list-table::
    :header-rows: 1
    :widths: 46 18 18 18

    * - OCCT case, best time in ms
      - C++
      - Python
      - Python / C++
    * - box
      - 0.046
      - 0.043
      - 0.93
    * - cylinder
      - 0.020
      - 0.028
      - 1.41
    * - block - cylinder
      - 2.54
      - 3.22
      - 1.27
    * - plate, holes one by one (10 holes)
      - 36.0
      - 43.1
      - 1.20
    * - plate, holes together (10 holes)
      - 15.3
      - 15.6
      - 1.02
    * - mass properties, plate (10 holes)
      - 9.84
      - 10.1
      - 1.03
    * - plate, holes one by one (100 holes)
      - 1644
      - 1697
      - 1.03
    * - plate, holes together (100 holes)
      - 172
      - 173
      - 1.00
    * - mass properties, plate (100 holes)
      - 98.3
      - 95.4
      - 0.97
    * - block, 12 edges rounded
      - 8.87
      - 8.85
      - 1.00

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
      - 1.4
      - 1.7
      - 1000
      - 1000
    * - panel, stiffeners together
      - 2.1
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
      - 1.9
      - 1000
      - 1000
    * - hole rims rounded
      - 2.2
      - 1.1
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
      - 1.0
      - 0.9
      - 1000
      - 1000
    * - mass properties, plate
      - 1.0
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
      - 1.1
      - 1000
      - 1000
    * - plate cut by a plane
      - 1.3
      - 1.4
      - 1000
      - 1000
    * - STEP, write
      - 1.6
      - 1.1
      - 1000
      - 1000
    * - STEP, read
      - 1.8
      - 1.0
      - 1000
      - 1000
    * - IGES, write
      - 1.2
      - 1.0
      - 1000
      - 1000
    * - IGES, read
      - 1.7
      - 1.0
      - 1000
      - 1000
    * - triangles, plate
      - 1.7
      - 1.2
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
      - 0.043 / 0.044
      - 0.121 / 0.123
      - 2.80
      - < 1e-14
      - < 1e-14
    * - cylinder
      - 0.028 / 0.030
      - 0.198 / 0.200
      - 7.00
      - < 1e-14
      - < 1e-14
    * - cone
      - 0.033 / 0.033
      - 0.129 / 0.131
      - 3.95
      - < 1e-14
      - < 1e-14
    * - sphere
      - 0.032 / 0.032
      - 0.024 / 0.029
      - 0.74
      - < 1e-14
      - < 1e-14
    * - torus
      - 0.026 / 0.030
      - 0.237 / 0.280
      - 9.19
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
      - 3.22 / 3.61
      - 1.62 / 1.85
      - 0.50
      - < 1e-14
      - < 1e-14
    * - box + box, one corner inside
      - 4.29 / 6.99
      - 0.336 / 0.405
      - 0.08
      - < 1e-14
      - < 1e-14
    * - box & sphere
      - 22.7 / 26.2
      - 6.07 / 6.15
      - 0.27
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
      - 43.8 / 47.1
      - 6.54 / 7.23
      - 0.15
      - 1e-10
      - < 1e-14
    * - torus - skew cylinder
      - 66.9 / 72.8
      - 19.1 / 22.3
      - 0.29
      - 9e-10
      - 2e-13
    * - cone - skew cylinder
      - 38.7 / 41.7
      - 6.65 / 6.69
      - 0.17
      - 7e-11
      - < 1e-14
    * - sphere - cylinder off the centre
      - 48.1 / 51.4
      - 7.00 / 8.14
      - 0.15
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
      - 10.8 / 11.2
      - 8.00 / 9.33
      - 0.74
      - 3e-10
      - 8e-13
    * - block + boss tangent to its sides
      - 5.39 / 6.42
      - 4.02 / 4.71
      - 0.75
      - < 1e-14
      - < 1e-14
    * - cylinder + sphere as its cap
      - 2.96 / 3.02
      - 6.40 / 7.41
      - 2.16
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
      - 1.73 / 1.74
      - 0.228 / 0.265
      - 0.13
      - < 1e-14
      - < 1e-14
    * - box + box, three common planes
      - 4.06 / 4.09
      - 0.412 / 0.415
      - 0.10
      - < 1e-14
      - < 1e-14
    * - identical boxes
      - 2.35 / 2.39
      - 0.408 / 0.412
      - 0.17
      - < 1e-14
      - < 1e-14
    * - cylinder + cylinder, stacked
      - 1.52 / 1.76
      - 4.91 / 5.65
      - 3.23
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
      - 43.1 / 57.5
      - 20.2 / 29.3
      - 0.47
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (100 holes)
      - 1697 / 1761
      - 721 / 730
      - 0.42
      - < 1e-14
      - 4e-14
    * - plate, holes one by one (400 holes)
      - 29255 / 29255
      - 11231 / 11435
      - 0.38
      - < 1e-14
      - 5e-13
    * - plate, holes one by one (1000 holes)
      - 230488 / 230488
      - 79750 / 79750
      - 0.35
      - 5e-14
      - 5e-13
    * - plate, holes together (10 holes)
      - 15.6 / 16.2
      - 14.6 / 15.4
      - 0.94
      - < 1e-14
      - < 1e-14
    * - plate, holes together (100 holes)
      - 173 / 178
      - 173 / 184
      - 1.00
      - < 1e-14
      - 4e-14
    * - plate, holes together (400 holes)
      - 879 / 891
      - 1044 / 1068
      - 1.19
      - < 1e-14
      - 4e-13
    * - plate, holes together (1000 holes)
      - 3029 / 3106
      - 4936 / 5011
      - 1.63
      - 5e-14
      - 6e-13
    * - panel, stiffeners together (10 stiffeners)
      - 12.3 / 13.0
      - 2.26 / 2.45
      - 0.18
      - < 1e-14
      - < 1e-14
    * - panel, stiffeners together (100 stiffeners)
      - 218 / 247
      - 45.5 / 51.3
      - 0.21
      - 3e-14
      - 2e-14
    * - panel, stiffeners together (400 stiffeners)
      - 2203 / 2232
      - 570 / 580
      - 0.26
      - 7e-14
      - 8e-14
    * - panel, stiffeners together (1000 stiffeners)
      - 14468 / 14766
      - 3885 / 3922
      - 0.27
      - 1e-13
      - 1e-13
    * - pipe with branches, together (10 branches)
      - 146 / 149
      - 27.3 / 31.6
      - 0.19
      - 1e-9
      - < 1e-14
    * - pipe with branches, together (100 branches)
      - 1523 / 1566
      - 290 / 302
      - 0.19
      - 2e-9
      - 9e-14
    * - pipe with branches, together (400 branches)
      - 6458 / 6459
      - 1356 / 1363
      - 0.21
      - 2e-9
      - 3e-13
    * - pipe with branches, together (1000 branches)
      - 17690 / 18109
      - 4998 / 5247
      - 0.28
      - 2e-9
      - 3e-13
    * - row of cubes, general fuse (10 cubes)
      - 9.63 / 10.5
      - 2.85 / 3.43
      - 0.30
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (100 cubes)
      - 138 / 160
      - 42.0 / 51.7
      - 0.30
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (400 cubes)
      - 658 / 737
      - 366 / 396
      - 0.56
      - 2e-14
      - < 1e-14
    * - row of cubes, general fuse (1000 cubes)
      - 1932 / 2049
      - 2043 / 2049
      - 1.06
      - 6e-14
      - 3e-14
    * - wing - 3 holes
      - 85.5 / 88.2
      - 75.4 / 82.7
      - 0.88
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
      - 8.85 / 9.00
      - 0.382 / 0.459
      - 0.04
      - 2e-14
      - < 1e-14
    * - crossing cylinders, joint rounded
      - 9.03 / 9.38
      - 34.4 / 40.0
      - 3.82
      - 9e-7
      - < 1e-14
    * - hole rims rounded (10 holes)
      - 6.57 / 6.80
      - 1.84 / 2.19
      - 0.28
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (100 holes)
      - 179 / 186
      - 24.1 / 26.2
      - 0.13
      - < 1e-14
      - 3e-14
    * - hole rims rounded (400 holes)
      - 2468 / 2527
      - 112 / 124
      - 0.05
      - < 1e-14
      - 1e-13
    * - hole rims rounded (1000 holes)
      - 18599 / 18954
      - 307 / 315
      - 0.02
      - 4e-14
      - 1e-13
    * - block, 4 edges chamfered
      - 2.41 / 2.44
      - 0.138 / 0.141
      - 0.06
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (10 holes)
      - 5.56 / 5.88
      - 1.72 / 2.03
      - 0.31
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (100 holes)
      - 167 / 169
      - 20.4 / 24.3
      - 0.12
      - < 1e-14
      - 3e-14
    * - hole rims chamfered (400 holes)
      - 2337 / 2399
      - 106 / 108
      - 0.05
      - 3e-14
      - 2e-13
    * - hole rims chamfered (1000 holes)
      - 18590 / 18831
      - 279 / 287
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
      - 0.555 / 0.583
      - 0.178 / 0.180
      - 0.32
      - < 1e-14
      - < 1e-14
    * - cylinder, wall drafted
      - 0.266 / 0.315
      - 4.69 / 5.26
      - 18
      - < 1e-14
      - < 1e-14
    * - block with a hole, offset
      - 3.30 / 4.44
      - 1.23 / 1.37
      - 0.37
      - < 1e-14
      - < 1e-14
    * - wing, offset inwards
      - refused
      - 67.9 / 72.1
      -
      -
      - 5e-13
    * - box, open at the top
      - 4.06 / 5.33
      - 0.239 / 0.274
      - 0.06
      - < 1e-14
      - < 1e-14
    * - cylinder, open at the top
      - 1.30 / 1.79
      - 1.48 / 1.49
      - 1.14
      - < 1e-14
      - < 1e-14
    * - wing, hollow, open at the tip
      - 468 / 473 **wrong**
      - 63.5 / 68.0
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
      - 3.76 / 4.46
      - 1.59 / 1.84
      - 0.42
      - 5e-14
      - < 1e-14
    * - wing, loft (20 sections)
      - 8.95 / 9.31
      - 2.77 / 3.25
      - 0.31
      - 5e-14
      - < 1e-14
    * - wing, loft (80 sections)
      - 28.6 / 31.1
      - 6.74 / 7.82
      - 0.24
      - 5e-14
      - < 1e-14
    * - wing, loft (320 sections)
      - 113 / 118
      - 19.8 / 23.0
      - 0.17
      - 5e-14
      - 1e-14
    * - frustum, ruled loft
      - 0.632 / 0.695
      - 0.281 / 0.289
      - 0.44
      - < 1e-14
      - < 1e-14
    * - pipe with a bend
      - 0.850 / 0.876
      - 2.24 / 2.26
      - 2.64
      - < 1e-14
      - < 1e-14
    * - tube along a spline
      - 2.82 / 3.21
      - 18.6 / 21.0
      - 6.59
      - 1e-6
      - 8e-14
    * - spring, 5 turns
      - 24.2 / 26.2
      - 108 / 115
      - 4.46
      - 2e-6
      - 2e-13
    * - star, extruded (10 corners)
      - 0.363 / 0.383
      - 0.145 / 0.190
      - 0.40
      - < 1e-14
      - < 1e-14
    * - star, extruded (100 corners)
      - 2.94 / 3.07
      - 0.850 / 1.02
      - 0.29
      - < 1e-14
      - < 1e-14
    * - star, extruded (400 corners)
      - 11.4 / 12.7
      - 3.83 / 4.49
      - 0.34
      - < 1e-14
      - < 1e-14
    * - star, extruded (1000 corners)
      - 29.8 / 33.7
      - 11.3 / 13.4
      - 0.38
      - 2e-14
      - 2e-14
    * - star, revolved (10 corners)
      - 0.831 / 0.848
      - 0.404 / 0.466
      - 0.49
      - < 1e-14
      - < 1e-14
    * - star, revolved (100 corners)
      - 6.91 / 7.26
      - 3.18 / 3.58
      - 0.46
      - < 1e-14
      - < 1e-14
    * - star, revolved (400 corners)
      - 28.1 / 29.6
      - 13.1 / 16.3
      - 0.47
      - 1e-5
      - < 1e-14
    * - star, revolved (1000 corners)
      - 72.3 / 78.1
      - 39.4 / 45.2
      - 0.54
      - 7e-7
      - < 1e-14
    * - interpolated spline (10 points)
      - 0.074 / 0.087
      - 0.063 / 0.066
      - 0.86
      - < 1e-14
      - < 1e-14
    * - interpolated spline (100 points)
      - 0.524 / 0.531
      - 0.584 / 0.631
      - 1.11
      - < 1e-14
      - < 1e-14
    * - interpolated spline (400 points)
      - 1.98 / 1.99
      - 2.48 / 2.50
      - 1.26
      - < 1e-14
      - < 1e-14
    * - interpolated spline (1000 points)
      - 5.01 / 5.26
      - 5.60 / 6.54
      - 1.12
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
      - 9.11 / 10.6
      - 21.6 / 25.0
      - 2.37
      - 2e-10
      - < 1e-14
    * - mass properties, joint rounded
      - 19.0 / 22.1
      - 64.1 / 72.4
      - 3.37
      - 9e-7
      - < 1e-14
    * - mass properties, block rounded
      - 3.53 / 4.11
      - 5.74 / 6.72
      - 1.63
      - 2e-14
      - < 1e-14
    * - mass properties, wing
      - 9.87 / 11.3
      - 8.13 / 8.94
      - 0.82
      - < 1e-14
      - < 1e-14
    * - mass properties, wing with 3 holes
      - 56.9 / 64.0
      - 65.1 / 71.5
      - 1.14
      - 5e-10
      - 1e-14
    * - mass properties, plate (10 holes)
      - 10.1 / 10.2
      - 1.62 / 1.96
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 95.4 / 97.6
      - 16.7 / 19.8
      - 0.18
      - < 1e-14
      - 1e-14
    * - mass properties, plate (400 holes)
      - 387 / 403
      - 76.4 / 82.7
      - 0.20
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 988 / 1001
      - 200 / 215
      - 0.20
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
      - 4.93 / 5.71
      - 21.6 / 25.0
      - 4e-6
    * - mass properties, joint rounded
      - 26.8 / 31.0
      - 64.1 / 72.4
      - 1e-6
    * - mass properties, block rounded
      - 2.96 / 3.43
      - 5.74 / 6.72
      - < 1e-14
    * - mass properties, wing
      - 0.548 / 0.642
      - 8.13 / 8.94
      - 2e-1
    * - mass properties, wing with 3 holes
      - 7.60 / 8.00
      - 65.1 / 71.5
      - 8e-2
    * - mass properties, plate (10 holes)
      - 1.37 / 1.37
      - 1.62 / 1.96
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 12.4 / 12.8
      - 16.7 / 19.8
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 51.8 / 52.2
      - 76.4 / 82.7
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 130 / 135
      - 200 / 215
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
      - 0.846 / 0.866
      - 1.48 / 1.49
      - 1.75
      - < 1e-14
      - < 1e-14
    * - torus and sphere, distance
      - 1.31 / 1.48
      - 6.52 / 6.71
      - 4.99
      - 1e-14
      - < 1e-14
    * - wing and sphere, distance
      - 5.04 / 5.21
      - 25.2 / 28.1
      - 5.00
      - < 1e-14
      - < 1e-14
    * - plate with 100 holes and sphere, distance
      - 14.8 / 16.5
      - 60.0 / 69.8
      - 4.06
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (10 points)
      - 1.59 / 1.61
      - 5.32 / 6.23
      - 3.34
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (100 points)
      - 14.8 / 15.4
      - 7.04 / 8.28
      - 0.47
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (400 points)
      - 59.4 / 61.8
      - 12.6 / 14.7
      - 0.21
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (1000 points)
      - 152 / 159
      - 23.2 / 27.0
      - 0.15
      - 2e-14
      - 3e-14
    * - points in a plate with 100 holes (10 points)
      - 8.12 / 8.64
      - 3.75 / 4.43
      - 0.46
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (100 points)
      - 32.0 / 33.3
      - 25.9 / 30.4
      - 0.81
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (400 points)
      - 103 / 109
      - 100 / 113
      - 0.97
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (1000 points)
      - 261 / 266
      - 268 / 282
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
      - 8.65 / 9.01
      - 4.32 / 5.09
      - 0.50
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (100 holes)
      - 72.5 / 78.2
      - 50.8 / 58.1
      - 0.70
      - < 1e-14
      - 6e-14
    * - plate cut by a plane (400 holes)
      - 390 / 397
      - 281 / 288
      - 0.72
      - 1e-14
      - 7e-13
    * - plate cut by a plane (1000 holes)
      - 1286 / 1339
      - 1017 / 1060
      - 0.79
      - 1e-14
      - 4e-14
    * - torus cut by a plane
      - 1.70 / 1.71
      - 5.86 / 6.85
      - 3.45
      - < 1e-14
      - < 1e-14
    * - wing cut by a plane
      - 29.2 / 31.1
      - 7.54 / 8.84
      - 0.26
      - 6e-8
      - 4e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - plate cut by a plane (10 holes)
      - 6.26 / 6.52
    * - plate cut by a plane (100 holes)
      - 54.0 / 57.7
    * - plate cut by a plane (400 holes)
      - 247 / 252
    * - plate cut by a plane (1000 holes)
      - 728 / 750
    * - torus cut by a plane
      - 1.31 / 1.32
    * - wing cut by a plane
      - 76.0 / 78.9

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
      - 5.52 / 5.89
      - 3.22 / 4.74
      - 0.58
      - < 1e-14
      - < 1e-14
    * - STEP, write (100 holes)
      - 48.1 / 51.9
      - 26.0 / 30.0
      - 0.54
      - < 1e-14
      - 4e-14
    * - STEP, write (400 holes)
      - 347 / 355
      - 113 / 115
      - 0.33
      - < 1e-14
      - 5e-13
    * - STEP, write (1000 holes)
      - 1501 / 1509
      - 297 / 301
      - 0.20
      - 4e-14
      - 5e-13
    * - STEP, write, wing with 3 holes
      - 6.19 / 6.76
      - 19.4 / 22.7
      - 3.13
      - 6e-10
      - 3e-13
    * - STEP, read (10 holes)
      - 15.1 / 15.8
      - 13.7 / 16.1
      - 0.90
      - < 1e-14
      - < 1e-14
    * - STEP, read (100 holes)
      - 138 / 140
      - 124 / 133
      - 0.90
      - < 1e-14
      - 4e-14
    * - STEP, read (400 holes)
      - 895 / 922
      - 520 / 532
      - 0.58
      - < 1e-14
      - 2e-13
    * - STEP, read (1000 holes)
      - 4557 / 4650
      - 1317 / 1343
      - 0.29
      - 4e-14
      - 5e-13
    * - STEP, read, wing with 3 holes
      - 17.9 / 18.6
      - 48.6 / 53.8
      - 2.71
      - 6e-10
      - 3e-13
    * - IGES, write (10 holes)
      - 2.89 / 3.05
      - 6.94 / 8.03
      - 2.40
      - < 1e-14
      - < 1e-14
    * - IGES, write (100 holes)
      - 20.1 / 21.8
      - 57.1 / 64.1
      - 2.84
      - < 1e-14
      - 4e-14
    * - IGES, write (400 holes)
      - 98.0 / 101
      - 242 / 252
      - 2.48
      - < 1e-14
      - 5e-13
    * - IGES, write (1000 holes)
      - 305 / 309
      - 603 / 633
      - 1.98
      - 4e-14
      - 5e-13
    * - IGES, write, wing with 3 holes
      - 4.58 / 4.90
      - 27.6 / 31.3
      - 6.03
      - 1e-9
      - 2e-11
    * - IGES, read (10 holes)
      - 13.1 / 15.3
      - 21.7 / 23.6
      - 1.66
      - < 1e-14
      - < 1e-14
    * - IGES, read (100 holes)
      - 125 / 130
      - 184 / 188
      - 1.47
      - < 1e-14
      - 4e-14
    * - IGES, read (400 holes)
      - 889 / 893
      - 724 / 736
      - 0.82
      - < 1e-14
      - 2e-13
    * - IGES, read (1000 holes)
      - 4355 / 4391
      - 1816 / 1830
      - 0.42
      - 4e-14
      - 5e-13
    * - IGES, read, wing with 3 holes
      - 14.9 / 16.6
      - 52.7 / 59.0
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
      - 31.7 / 34.9
      - 3.57 / 4.05
      - 0.11
      - 9e-3
      - 2e-2
    * - triangles, torus (deflection 0.01)
      - 77.6 / 82.3
      - 5.90 / 6.11
      - 0.08
      - 5e-3
      - 6e-3
    * - triangles, torus (deflection 0.002)
      - 484 / 492
      - 22.5 / 23.2
      - 0.05
      - 1e-3
      - 1e-3
    * - triangles, torus (deflection 0.0005)
      - 5398 / 5500
      - 87.7 / 91.8
      - 0.02
      - 3e-4
      - 3e-4
    * - triangles, plate (10 holes)
      - 15.2 / 15.9
      - 1.08 / 1.16
      - 0.07
      - 2e-3
      - 8e-3
    * - triangles, plate (100 holes)
      - 348 / 355
      - 11.5 / 12.8
      - 0.03
      - 2e-3
      - 8e-3
    * - triangles, plate (400 holes)
      - 2639 / 2647
      - 53.4 / 64.2
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (1000 holes)
      - 12168 / 12203
      - 157 / 175
      - 0.01
      - 2e-3
      - 8e-3
    * - triangles, wing with 3 holes
      - 232 / 237
      - 3.77 / 3.88
      - 0.02
      - 7e-3
      - 4e-3
    * - triangles, block rounded
      - 6.82 / 7.06
      - 0.849 / 0.861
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
      - 1,292
    * - triangles, torus (deflection 0.01)
      - 9,330
      - 3,450
    * - triangles, torus (deflection 0.002)
      - 36,442
      - 15,726
    * - triangles, torus (deflection 0.0005)
      - 134,270
      - 61,496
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
      - 18
      - the check that the drafted walls do not run into each other, which counts the turns of all facets around sample points on both sides of the walls
    * - torus
      - 9.19
      - checking that the outline does not cross itself, and laying it out in the charts of the new faces; OCCT makes primitives without these checks
    * - cylinder
      - 7.00
      - checking that the outline does not cross itself, and laying it out in the charts of the new faces; OCCT makes primitives without these checks
    * - tube along a spline
      - 6.59
      - triangulating the new faces to check that they do not cross, and projections on the new spline surfaces; OCCT approximates the tube more coarsely, see the errors
    * - IGES, write, wing with 3 holes
      - 6.03
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - wing and sphere, distance
      - 5.00
      - dividing pairs of triangles until the lower bound proves that no nearer points exist; OCCT gives no bound
    * - torus and sphere, distance
      - 4.99
      - preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result
    * - spring, 5 turns
      - 4.46
      - triangulating the new faces to check that they do not cross, and projections on the new spline surfaces; OCCT approximates the tube more coarsely, see the errors
    * - plate with 100 holes and sphere, distance
      - 4.06
      - preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result
    * - cone
      - 3.95
      - checking that the outline does not cross itself, and laying it out in the charts of the new faces; OCCT makes primitives without these checks
    * - crossing cylinders, joint rounded
      - 3.82
      - solving for the path of the rolling ball at the stations of a spline that is accurate to 1e-9 of the size, and projecting its outline; the fillet of OCCT is approximated more coarsely, see the errors
    * - IGES, read, wing with 3 holes
      - 3.53
      - projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - torus cut by a plane
      - 3.45
      - triangulating the torus, with which the intersection curves are searched; OCCT has a formula for the circles
    * - mass properties, joint rounded
      - 3.37
      - triangulating the faces, to check the volume in a second way; the integral itself is the smaller part
    * - points to a torus, distances (10 points)
      - 3.34
      - preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result. For many points this is done once, and structCAD is faster
    * - cylinder + cylinder, stacked
      - 3.23
      - comparing the coincident circles by closest points along both of them, as for general curves
    * - STEP, write, wing with 3 holes
      - 3.13
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - IGES, write (100 holes)
      - 2.84
      - writing the text of the entities, in Python; the edges are lines and circles in both kernels
    * - box
      - 2.80
      - the recipe, the expressions of the coordinates and the Python interface; OCCT stores numbers
    * - STEP, read, wing with 3 holes
      - 2.71
      - projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - pipe with a bend
      - 2.64
      - triangulating the new faces, which structCAD does at once to check them and to search intersections later; OCCT builds only the faces, and triangulates when asked
    * - mass properties, torus with a skew hole
      - 2.37
      - more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges
    * - cylinder + sphere as its cap
      - 2.16
      - comparing the coincident circles by closest points along both of them, as for general curves
    * - skew cylinders, distance
      - 1.75
      - preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result
    * - IGES, read (10 holes)
      - 1.66
      - reading the text and building the entities in Python, and the general checks of the kernel
    * - plate, holes together (1000 holes)
      - 1.63
      - intersections of plane and cylinder are searched and followed in general, with the distances of facet corners from the other surface; OCCT has closed formulas for pairs of simple surfaces
    * - mass properties, block rounded
      - 1.63
      - triangulating the faces, to check the volume in a second way; the integral itself is the smaller part
    * - interpolated spline (400 points)
      - 1.26
      - the equations are solved with expressions, which carry the derivatives
    * - mass properties, wing with 3 holes
      - 1.14
      - more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges
    * - cylinder, open at the top
      - 1.14
      - checking that the moved walls do not run into each other, with triangles of all faces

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
      - 8.55 / 10.3
      - 5.23 / 6.18
      - 0.61
      - 5e-12
      - 3e-13
    * - 4
      - 95.1 / 98.4
      - 16.9 / 19.8
      - 0.18
      - 5e-12
      - 3e-13
    * - 16
      - 1373 / 1393
      - 101 / 108
      - 0.07
      - 6e-12
      - 3e-13
    * - 64
      - 22718 / 23107
      - 1246 / 1254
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
    * - 4,055
      - 181
      - 1.72
      - 7.15
      - 3.52
      - 153
    * - 5,674
      - 245
      - 2.33
      - 10.2
      - 4.79
      - 228
    * - 11,885
      - 561
      - 6.22
      - 28.0
      - 9.60
      - 557
    * - 27,642
      - 1355
      - 20.9
      - 105
      - 28.3
      - 1385

Repeating the measurements
--------------------------

``verification/speed/bench.sub`` builds one commit and runs everything on a node of a cluster; the head of ``bench.py`` lists the single steps. ``page.py`` then writes this page. All measured values, with those not shown here, are in ``verification/speed/results/asm-small.json``.
