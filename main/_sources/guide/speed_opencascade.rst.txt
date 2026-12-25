.. Written by verification/speed/page.py from verification/speed/results/asm-small.json. Do not edit: change page.py or reasons.py and run it again.

Speed compared with OpenCASCADE
===============================

This page compares the running times of structCAD and OpenCASCADE (OCCT) for the operations that both have, and checks every result against a value that comes from neither. All numbers and figures are written by a program from one series of measurements; :doc:`12_occt` compares the two kernels in other respects.

Of the 137 cases that both kernels solve correctly, structCAD is faster in 115, OCCT in 16, and 6 differ by less than 10 %. The cases were chosen to cover the operations, not to be typical of a model, so these counts say less than the single lines.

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
      - commit ``49cd66a09``, GCC: (GNU) 11.2.1; GCC: (GNU) 4.8.5, ``-O2 -fno-math-errno -std=gnu++17 -fPIC -fvisibility=hidden -flto=auto -fno-fat-lto-objects``
    * - OCCT
      - 8.0.1 (package novtk_h6e372de_101), GCC: (conda-forge gcc 15.3.0-4) 15.3.0; called through pythonocc 8.0.1.2
    * - Date
      - 2026-12-25 12:14, one node of queue asm-small

OCCT is called from Python, which costs something for every call. The same OCCT cases written in C++ (``overhead.cpp``) show how much. It matters only for single primitives; structCAD is called from Python as well.

.. list-table::
    :header-rows: 1
    :widths: 46 18 18 18

    * - OCCT case, best time in ms
      - C++
      - Python
      - Python / C++
    * - box
      - 0.062
      - 0.045
      - 0.71
    * - cylinder
      - 0.023
      - 0.028
      - 1.23
    * - block - cylinder
      - 3.83
      - 2.68
      - 0.70
    * - plate, holes one by one (10 holes)
      - 38.9
      - 37.7
      - 0.97
    * - plate, holes together (10 holes)
      - 15.3
      - 15.1
      - 0.98
    * - mass properties, plate (10 holes)
      - 10.0
      - 10.1
      - 1.01
    * - plate, holes one by one (100 holes)
      - 1668
      - 1593
      - 0.95
    * - plate, holes together (100 holes)
      - 169
      - 166
      - 0.98
    * - mass properties, plate (100 holes)
      - 96.3
      - 97.7
      - 1.01
    * - block, 12 edges rounded
      - 8.63
      - 8.77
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
      - 2.2
      - 2.0
      - 1000
      - 1000
    * - plate, holes together
      - 1.4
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
      - 1.5
      - 1000
      - 1000
    * - row of cubes, general fuse
      - 1.1
      - 1.9
      - 1000
      - 1000
    * - hole rims rounded
      - 2.2
      - 1.1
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
      - 1.0
      - 1.0
      - 1000
      - 1000
    * - mass properties, plate
      - 1.0
      - 1.1
      - 1000
      - 1000
    * - points to a torus, distances
      - 1.0
      - 0.9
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
      - 1.8
      - 1.1
      - 1000
      - 1000
    * - IGES, write
      - 1.2
      - 1.0
      - 1000
      - 1000
    * - IGES, read
      - 1.8
      - 1.0
      - 1000
      - 1000
    * - triangles, plate
      - 1.6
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
      - 0.045 / 0.059
      - 0.116 / 0.122
      - 2.61
      - < 1e-14
      - < 1e-14
    * - cylinder
      - 0.028 / 0.039
      - 0.079 / 0.080
      - 2.83
      - < 1e-14
      - < 1e-14
    * - cone
      - 0.028 / 0.042
      - 0.117 / 0.120
      - 4.12
      - < 1e-14
      - < 1e-14
    * - sphere
      - 0.028 / 0.035
      - 0.020 / 0.021
      - 0.74
      - < 1e-14
      - < 1e-14
    * - torus
      - 0.026 / 0.034
      - 0.136 / 0.143
      - 5.32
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
      - 2.68 / 2.83
      - 1.33 / 1.38
      - 0.49
      - < 1e-14
      - < 1e-14
    * - box + box, one corner inside
      - 4.35 / 5.12
      - 0.326 / 0.338
      - 0.08
      - < 1e-14
      - < 1e-14
    * - box & sphere
      - 23.0 / 25.2
      - 4.07 / 4.21
      - 0.18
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
      - 44.5 / 46.6
      - 4.36 / 4.50
      - 0.10
      - 1e-10
      - < 1e-14
    * - torus - skew cylinder
      - 68.6 / 70.5
      - 11.9 / 12.2
      - 0.17
      - 9e-10
      - 2e-13
    * - cone - skew cylinder
      - 39.2 / 40.4
      - 4.12 / 4.25
      - 0.11
      - 7e-11
      - < 1e-14
    * - sphere - cylinder off the centre
      - 49.8 / 50.6
      - 4.40 / 4.55
      - 0.09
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
      - 10.5 / 10.9
      - 10.5 / 11.0
      - 1.00
      - 3e-10
      - < 1e-14
    * - block + boss tangent to its sides
      - 5.28 / 5.55
      - 3.80 / 3.85
      - 0.72
      - < 1e-14
      - < 1e-14
    * - cylinder + sphere as its cap
      - 2.86 / 3.06
      - 2.74 / 2.78
      - 0.96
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
      - 1.71 / 1.73
      - 0.226 / 0.263
      - 0.13
      - < 1e-14
      - < 1e-14
    * - box + box, three common planes
      - 3.90 / 4.04
      - 0.405 / 0.422
      - 0.10
      - < 1e-14
      - < 1e-14
    * - identical boxes
      - 2.28 / 2.37
      - 0.404 / 0.414
      - 0.18
      - < 1e-14
      - < 1e-14
    * - cylinder + cylinder, stacked
      - 1.45 / 1.52
      - 1.63 / 1.86
      - 1.12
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
      - 37.7 / 38.4
      - 18.0 / 18.8
      - 0.48
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (100 holes)
      - 1593 / 1644
      - 654 / 670
      - 0.41
      - < 1e-14
      - 4e-14
    * - plate, holes one by one (400 holes)
      - 29186 / 29186
      - 10177 / 10207
      - 0.35
      - < 1e-14
      - 5e-13
    * - plate, holes one by one (1000 holes)
      - 222793 / 222793
      - 63653 / 63653
      - 0.29
      - 5e-14
      - 5e-13
    * - plate, holes together (10 holes)
      - 15.1 / 15.9
      - 12.4 / 12.5
      - 0.82
      - < 1e-14
      - < 1e-14
    * - plate, holes together (100 holes)
      - 166 / 172
      - 141 / 146
      - 0.85
      - < 1e-14
      - 4e-14
    * - plate, holes together (400 holes)
      - 853 / 862
      - 864 / 884
      - 1.01
      - < 1e-14
      - 4e-13
    * - plate, holes together (1000 holes)
      - 2995 / 3071
      - 4256 / 4467
      - 1.42
      - 5e-14
      - 6e-13
    * - panel, stiffeners together (10 stiffeners)
      - 11.9 / 13.0
      - 2.18 / 2.24
      - 0.18
      - < 1e-14
      - < 1e-14
    * - panel, stiffeners together (100 stiffeners)
      - 216 / 248
      - 43.7 / 47.5
      - 0.20
      - 3e-14
      - 2e-14
    * - panel, stiffeners together (400 stiffeners)
      - 2193 / 2232
      - 522 / 525
      - 0.24
      - 7e-14
      - 8e-14
    * - panel, stiffeners together (1000 stiffeners)
      - 17556 / 17965
      - 3458 / 3535
      - 0.20
      - 1e-13
      - 1e-13
    * - pipe with branches, together (10 branches)
      - 153 / 157
      - 18.2 / 18.5
      - 0.12
      - 1e-9
      - < 1e-14
    * - pipe with branches, together (100 branches)
      - 1589 / 1608
      - 187 / 189
      - 0.12
      - 2e-9
      - 4e-14
    * - pipe with branches, together (400 branches)
      - 6669 / 6713
      - 924 / 935
      - 0.14
      - 2e-9
      - 2e-13
    * - pipe with branches, together (1000 branches)
      - 18476 / 18747
      - 3538 / 3652
      - 0.19
      - 2e-9
      - 5e-13
    * - row of cubes, general fuse (10 cubes)
      - 10.0 / 10.7
      - 2.85 / 2.89
      - 0.29
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (100 cubes)
      - 142 / 172
      - 42.1 / 46.2
      - 0.30
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (400 cubes)
      - 689 / 754
      - 339 / 353
      - 0.49
      - 2e-14
      - < 1e-14
    * - row of cubes, general fuse (1000 cubes)
      - 1976 / 2093
      - 1854 / 1858
      - 0.94
      - 6e-14
      - 3e-14
    * - wing - 3 holes
      - 89.2 / 91.7
      - 30.5 / 30.9
      - 0.34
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
      - 8.77 / 9.11
      - 0.333 / 0.513
      - 0.04
      - 2e-14
      - < 1e-14
    * - crossing cylinders, joint rounded
      - 9.06 / 9.61
      - 7.31 / 12.2
      - 0.81
      - 9e-7
      - < 1e-14
    * - hole rims rounded (10 holes)
      - 6.57 / 6.88
      - 1.58 / 2.52
      - 0.24
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (100 holes)
      - 180 / 187
      - 16.7 / 20.9
      - 0.09
      - < 1e-14
      - 3e-14
    * - hole rims rounded (400 holes)
      - 2494 / 2577
      - 85.0 / 86.7
      - 0.03
      - < 1e-14
      - 1e-13
    * - hole rims rounded (1000 holes)
      - 18614 / 18894
      - 243 / 266
      - 0.01
      - 4e-14
      - 1e-13
    * - block, 4 edges chamfered
      - 2.39 / 2.51
      - 0.115 / 0.121
      - 0.05
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (10 holes)
      - 5.64 / 5.90
      - 1.42 / 1.52
      - 0.25
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (100 holes)
      - 166 / 169
      - 15.1 / 16.4
      - 0.09
      - < 1e-14
      - 3e-14
    * - hole rims chamfered (400 holes)
      - 2469 / 2620
      - 77.9 / 81.6
      - 0.03
      - 3e-14
      - 2e-13
    * - hole rims chamfered (1000 holes)
      - 19192 / 19349
      - 225 / 239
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
      - 0.601 / 0.631
      - 0.243 / 0.247
      - 0.40
      - < 1e-14
      - < 1e-14
    * - cylinder, wall drafted
      - 0.333 / 0.356
      - 2.05 / 2.06
      - 6.16
      - < 1e-14
      - < 1e-14
    * - block with a hole, offset
      - 3.25 / 4.63
      - 1.31 / 1.33
      - 0.40
      - < 1e-14
      - < 1e-14
    * - wing, offset inwards
      - refused
      - 26.6 / 29.9
      -
      -
      - 5e-13
    * - box, open at the top
      - 4.03 / 4.12
      - 0.219 / 0.228
      - 0.05
      - < 1e-14
      - < 1e-14
    * - cylinder, open at the top
      - 1.20 / 1.33
      - 0.995 / 1.00
      - 0.83
      - < 1e-14
      - < 1e-14
    * - wing, hollow, open at the tip
      - 464 / 469 **wrong**
      - 24.4 / 24.7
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
      - 3.72 / 3.80
      - 0.482 / 0.590
      - 0.13
      - 5e-14
      - < 1e-14
    * - wing, loft (20 sections)
      - 8.89 / 9.25
      - 0.814 / 0.881
      - 0.09
      - 5e-14
      - < 1e-14
    * - wing, loft (80 sections)
      - 28.8 / 29.4
      - 2.71 / 2.89
      - 0.09
      - 5e-14
      - < 1e-14
    * - wing, loft (320 sections)
      - 111 / 114
      - 10.7 / 11.9
      - 0.10
      - 5e-14
      - 1e-14
    * - frustum, ruled loft
      - 0.626 / 0.643
      - 0.255 / 0.270
      - 0.41
      - < 1e-14
      - < 1e-14
    * - pipe with a bend
      - 0.858 / 0.921
      - 0.338 / 0.397
      - 0.39
      - < 1e-14
      - < 1e-14
    * - tube along a spline
      - 2.87 / 2.92
      - 4.11 / 4.47
      - 1.43
      - 1e-6
      - 8e-14
    * - spring, 5 turns
      - 24.7 / 24.8
      - 11.3 / 11.5
      - 0.46
      - 2e-6
      - 2e-13
    * - star, extruded (10 corners)
      - 0.372 / 0.394
      - 0.125 / 0.129
      - 0.34
      - < 1e-14
      - < 1e-14
    * - star, extruded (100 corners)
      - 2.91 / 3.03
      - 0.851 / 0.863
      - 0.29
      - < 1e-14
      - < 1e-14
    * - star, extruded (400 corners)
      - 11.4 / 12.5
      - 3.79 / 3.87
      - 0.33
      - < 1e-14
      - < 1e-14
    * - star, extruded (1000 corners)
      - 29.5 / 33.3
      - 10.9 / 11.4
      - 0.37
      - 2e-14
      - 2e-14
    * - star, revolved (10 corners)
      - 0.830 / 0.851
      - 0.312 / 0.320
      - 0.38
      - < 1e-14
      - < 1e-14
    * - star, revolved (100 corners)
      - 7.01 / 7.18
      - 2.45 / 2.58
      - 0.35
      - < 1e-14
      - < 1e-14
    * - star, revolved (400 corners)
      - 28.3 / 28.9
      - 10.5 / 11.0
      - 0.37
      - 1e-5
      - < 1e-14
    * - star, revolved (1000 corners)
      - 72.1 / 76.6
      - 30.7 / 32.8
      - 0.43
      - 7e-7
      - < 1e-14
    * - interpolated spline (10 points)
      - 0.073 / 0.075
      - 0.043 / 0.045
      - 0.58
      - < 1e-14
      - < 1e-14
    * - interpolated spline (100 points)
      - 0.531 / 0.539
      - 0.405 / 0.420
      - 0.76
      - < 1e-14
      - < 1e-14
    * - interpolated spline (400 points)
      - 2.05 / 2.07
      - 1.72 / 1.77
      - 0.84
      - < 1e-14
      - < 1e-14
    * - interpolated spline (1000 points)
      - 5.09 / 5.13
      - 4.41 / 4.60
      - 0.87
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
      - 9.14 / 9.54
      - 10.6 / 11.0
      - 1.16
      - 2e-10
      - < 1e-14
    * - mass properties, joint rounded
      - 18.6 / 19.1
      - 15.1 / 15.2
      - 0.81
      - 9e-7
      - < 1e-14
    * - mass properties, block rounded
      - 3.44 / 3.55
      - 4.13 / 4.14
      - 1.20
      - 2e-14
      - < 1e-14
    * - mass properties, wing
      - 9.71 / 10.0
      - 5.49 / 5.52
      - 0.57
      - < 1e-14
      - < 1e-14
    * - mass properties, wing with 3 holes
      - 59.5 / 63.6
      - 45.0 / 45.6
      - 0.76
      - 5e-10
      - < 1e-14
    * - mass properties, plate (10 holes)
      - 10.1 / 10.8
      - 1.58 / 1.67
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 97.7 / 101
      - 15.3 / 16.3
      - 0.16
      - < 1e-14
      - 1e-14
    * - mass properties, plate (400 holes)
      - 406 / 409
      - 62.7 / 69.6
      - 0.15
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 1003 / 1011
      - 165 / 186
      - 0.16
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
      - 4.93 / 4.96
      - 10.6 / 11.0
      - 4e-6
    * - mass properties, joint rounded
      - 26.4 / 27.2
      - 15.1 / 15.2
      - 1e-6
    * - mass properties, block rounded
      - 2.88 / 2.96
      - 4.13 / 4.14
      - < 1e-14
    * - mass properties, wing
      - 0.546 / 0.553
      - 5.49 / 5.52
      - 2e-1
    * - mass properties, wing with 3 holes
      - 7.61 / 8.04
      - 45.0 / 45.6
      - 8e-2
    * - mass properties, plate (10 holes)
      - 1.36 / 1.37
      - 1.58 / 1.67
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 12.7 / 13.0
      - 15.3 / 16.3
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 52.9 / 54.3
      - 62.7 / 69.6
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 127 / 131
      - 165 / 186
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
      - 0.864 / 0.871
      - 0.085 / 0.112
      - 0.10
      - < 1e-14
      - < 1e-14
    * - torus and sphere, distance
      - 1.31 / 1.32
      - 0.123 / 0.157
      - 0.09
      - 1e-14
      - < 1e-14
    * - wing and sphere, distance
      - 4.91 / 5.09
      - 6.61 / 6.74
      - 1.35
      - < 1e-14
      - < 1e-14
    * - plate with 100 holes and sphere, distance
      - 15.0 / 15.3
      - 1.72 / 1.92
      - 0.11
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (10 points)
      - 1.59 / 1.63
      - 0.132 / 0.135
      - 0.08
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (100 points)
      - 15.2 / 15.4
      - 0.348 / 0.355
      - 0.02
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (400 points)
      - 60.8 / 61.4
      - 1.01 / 1.02
      - 0.02
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (1000 points)
      - 152 / 155
      - 2.36 / 2.39
      - 0.02
      - 2e-14
      - 2e-14
    * - points in a plate with 100 holes (10 points)
      - 8.33 / 9.16
      - 3.49 / 4.02
      - 0.42
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (100 points)
      - 32.6 / 34.5
      - 25.7 / 27.5
      - 0.79
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (400 points)
      - 110 / 114
      - 101 / 106
      - 0.92
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (1000 points)
      - 268 / 277
      - 250 / 258
      - 0.93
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
      - 12.3 / 12.8
      - 4.16 / 4.30
      - 0.34
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (100 holes)
      - 74.0 / 75.7
      - 48.0 / 49.0
      - 0.65
      - < 1e-14
      - 6e-14
    * - plate cut by a plane (400 holes)
      - 376 / 389
      - 247 / 248
      - 0.66
      - 1e-14
      - 7e-13
    * - plate cut by a plane (1000 holes)
      - 1290 / 1291
      - 879 / 884
      - 0.68
      - 1e-14
      - 4e-14
    * - torus cut by a plane
      - 1.69 / 1.74
      - 4.01 / 4.03
      - 2.38
      - < 1e-14
      - < 1e-14
    * - wing cut by a plane
      - 30.1 / 31.1
      - 3.91 / 3.93
      - 0.13
      - 6e-8
      - 2e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - plate cut by a plane (10 holes)
      - 9.08 / 9.42
    * - plate cut by a plane (100 holes)
      - 55.2 / 56.3
    * - plate cut by a plane (400 holes)
      - 242 / 246
    * - plate cut by a plane (1000 holes)
      - 721 / 735
    * - torus cut by a plane
      - 1.31 / 1.33
    * - wing cut by a plane
      - 77.6 / 78.7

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
      - 5.51 / 5.61
      - 1.27 / 1.42
      - 0.23
      - < 1e-14
      - < 1e-14
    * - STEP, write (100 holes)
      - 47.5 / 49.9
      - 8.65 / 9.39
      - 0.18
      - < 1e-14
      - 4e-14
    * - STEP, write (400 holes)
      - 337 / 353
      - 40.3 / 42.5
      - 0.12
      - < 1e-14
      - 5e-13
    * - STEP, write (1000 holes)
      - 1497 / 1527
      - 105 / 119
      - 0.07
      - 4e-14
      - 5e-13
    * - STEP, write, wing with 3 holes
      - 6.39 / 6.67
      - 8.28 / 8.55
      - 1.30
      - 6e-10
      - 3e-13
    * - STEP, read (10 holes)
      - 15.9 / 16.4
      - 5.70 / 5.91
      - 0.36
      - < 1e-14
      - < 1e-14
    * - STEP, read (100 holes)
      - 141 / 144
      - 48.3 / 48.7
      - 0.34
      - < 1e-14
      - 4e-14
    * - STEP, read (400 holes)
      - 928 / 940
      - 188 / 191
      - 0.20
      - < 1e-14
      - 2e-13
    * - STEP, read (1000 holes)
      - 4777 / 4892
      - 493 / 500
      - 0.10
      - 4e-14
      - 5e-13
    * - STEP, read, wing with 3 holes
      - 18.3 / 19.0
      - 23.1 / 23.7
      - 1.26
      - 6e-10
      - 3e-13
    * - IGES, write (10 holes)
      - 2.99 / 3.09
      - 2.34 / 2.51
      - 0.78
      - < 1e-14
      - < 1e-14
    * - IGES, write (100 holes)
      - 21.0 / 22.5
      - 12.8 / 13.5
      - 0.61
      - < 1e-14
      - 4e-14
    * - IGES, write (400 holes)
      - 104 / 106
      - 43.8 / 51.8
      - 0.42
      - < 1e-14
      - 5e-13
    * - IGES, write (1000 holes)
      - 298 / 316
      - 113 / 133
      - 0.38
      - 4e-14
      - 5e-13
    * - IGES, write, wing with 3 holes
      - 4.53 / 4.71
      - 8.38 / 8.50
      - 1.85
      - 1e-9
      - 2e-11
    * - IGES, read (10 holes)
      - 12.9 / 13.3
      - 5.53 / 5.65
      - 0.43
      - < 1e-14
      - < 1e-14
    * - IGES, read (100 holes)
      - 118 / 119
      - 49.4 / 49.8
      - 0.42
      - < 1e-14
      - 4e-14
    * - IGES, read (400 holes)
      - 814 / 821
      - 199 / 200
      - 0.24
      - < 1e-14
      - 2e-13
    * - IGES, read (1000 holes)
      - 4074 / 4103
      - 496 / 504
      - 0.12
      - 4e-14
      - 5e-13
    * - IGES, read, wing with 3 holes
      - 14.9 / 15.5
      - 22.1 / 22.2
      - 1.48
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
      - 31.7 / 32.7
      - 2.96 / 2.97
      - 0.09
      - 9e-3
      - 2e-2
    * - triangles, torus (deflection 0.01)
      - 78.3 / 79.2
      - 4.99 / 5.01
      - 0.06
      - 5e-3
      - 6e-3
    * - triangles, torus (deflection 0.002)
      - 458 / 464
      - 19.6 / 19.7
      - 0.04
      - 1e-3
      - 1e-3
    * - triangles, torus (deflection 0.0005)
      - 5289 / 5306
      - 76.5 / 77.1
      - 0.01
      - 3e-4
      - 3e-4
    * - triangles, plate (10 holes)
      - 15.4 / 15.7
      - 0.934 / 0.958
      - 0.06
      - 2e-3
      - 8e-3
    * - triangles, plate (100 holes)
      - 337 / 338
      - 8.84 / 10.8
      - 0.03
      - 2e-3
      - 8e-3
    * - triangles, plate (400 holes)
      - 2516 / 2531
      - 39.8 / 44.3
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (1000 holes)
      - 10438 / 10496
      - 124 / 134
      - 0.01
      - 2e-3
      - 8e-3
    * - triangles, wing with 3 holes
      - 225 / 230
      - 2.86 / 2.88
      - 0.01
      - 7e-3
      - 4e-3
    * - triangles, block rounded
      - 6.99 / 7.45
      - 0.755 / 0.765
      - 0.11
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
      - 6.16
      - the check that the drafted walls do not run into each other, which OCCT does not make: it counts the turns of all facets around sample points on both sides of the walls
    * - torus
      - 5.32
      - the recipe, the expressions of the dimensions and laying the outlines out in the charts of the new faces; OCCT stores numbers
    * - cone
      - 4.12
      - the recipe, the expressions of the dimensions and laying the outlines out in the charts of the new faces; OCCT stores numbers
    * - cylinder
      - 2.83
      - the recipe, the expressions of the dimensions and laying the outlines out in the charts of the new faces; OCCT stores numbers
    * - box
      - 2.61
      - the recipe, the expressions of the coordinates and the Python interface; OCCT stores numbers
    * - torus cut by a plane
      - 2.38
      - triangulating the torus, with which the intersection curves are searched; OCCT has a formula for the circles
    * - IGES, write, wing with 3 holes
      - 1.85
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - IGES, read, wing with 3 holes
      - 1.48
      - triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - tube along a spline
      - 1.43
      - interpolating the sections with expressions, which carry the derivatives, by spline surfaces that are halved until the error is below 1e-11 of the length of the path; OCCT approximates the tube more coarsely, see the errors
    * - plate, holes together (1000 holes)
      - 1.42
      - intersections of plane and cylinder are searched and followed in general, with the distances of facet corners from the other surface; OCCT has closed formulas for pairs of simple surfaces
    * - wing and sphere, distance
      - 1.35
      - triangulating the wing and bounding how far its triangles lie from the surface, to prove that no nearer points exist; OCCT gives no bound
    * - STEP, write, wing with 3 holes
      - 1.30
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - STEP, read, wing with 3 holes
      - 1.26
      - triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - mass properties, block rounded
      - 1.20
      - the integral itself, refined until it changes by less than the tolerance, and the triangles of all faces, to check the volume in a second way
    * - mass properties, torus with a skew hole
      - 1.16
      - more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges
    * - cylinder + cylinder, stacked
      - 1.12
      - triangulating the faces, with which contacts between them are searched and the parts inside the other body are found; the common circles themselves are recognised at once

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
      - 8.62 / 9.76
      - 4.76 / 4.77
      - 0.55
      - 5e-12
      - 3e-13
    * - 4
      - 99.5 / 103
      - 15.1 / 15.3
      - 0.15
      - 5e-12
      - 3e-13
    * - 16
      - 1307 / 1312
      - 85.6 / 86.0
      - 0.07
      - 6e-12
      - 3e-13
    * - 64
      - 21109 / 21374
      - 1040 / 1043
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
      - 134
      - 1.36
      - 5.45
      - 3.15
      - 114
    * - 4,407
      - 170
      - 1.71
      - 6.99
      - 3.74
      - 151
    * - 7,410
      - 285
      - 3.14
      - 12.3
      - 5.76
      - 275
    * - 16,204
      - 650
      - 8.21
      - 38.0
      - 12.6
      - 644

Repeating the measurements
--------------------------

``verification/speed/bench.sub`` builds one commit and runs everything on a node of a cluster; the head of ``bench.py`` lists the single steps. ``page.py`` then writes this page. All measured values, with those not shown here, are in ``verification/speed/results/asm-small.json``.
