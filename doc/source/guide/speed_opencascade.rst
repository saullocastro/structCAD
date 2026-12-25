.. Written by verification/speed/page.py from verification/speed/results/asm-small.json. Do not edit: change page.py or reasons.py and run it again.

Speed compared with OpenCASCADE
===============================

This page compares the running times of structCAD and OpenCASCADE (OCCT) for the operations that both have, and checks every result against a value that comes from neither. All numbers and figures are written by a program from one series of measurements; :doc:`12_occt` compares the two kernels in other respects.

Of the 137 cases that both kernels solve correctly, structCAD is faster in 96, OCCT in 33, and 8 differ by less than 10 %. The cases were chosen to cover the operations, not to be typical of a model, so these counts say less than the single lines.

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
      - commit ``bfd11e9d1``, GCC: (GNU) 11.2.1; GCC: (GNU) 4.8.5, ``-O2 -std=gnu++17 -fPIC -fvisibility=hidden -flto=auto -fno-fat-lto-objects``
    * - OCCT
      - 8.0.1 (package novtk_h6e372de_101), GCC: (conda-forge gcc 15.3.0-4) 15.3.0; called through pythonocc 8.0.1.2
    * - Date
      - 2026-12-25 03:37, one node of queue asm-small

OCCT is called from Python, which costs something for every call. The same OCCT cases written in C++ (``overhead.cpp``) show how much. It matters only for single primitives; structCAD is called from Python as well.

.. list-table::
    :header-rows: 1
    :widths: 46 18 18 18

    * - OCCT case, best time in ms
      - C++
      - Python
      - Python / C++
    * - box
      - 0.042
      - 0.044
      - 1.05
    * - cylinder
      - 0.016
      - 0.027
      - 1.71
    * - block - cylinder
      - 2.56
      - 2.72
      - 1.06
    * - plate, holes one by one (10 holes)
      - 44.8
      - 37.3
      - 0.83
    * - plate, holes together (10 holes)
      - 15.8
      - 15.7
      - 0.99
    * - mass properties, plate (10 holes)
      - 10.2
      - 9.93
      - 0.98
    * - plate, holes one by one (100 holes)
      - 1878
      - 1838
      - 0.98
    * - plate, holes together (100 holes)
      - 190
      - 185
      - 0.97
    * - mass properties, plate (100 holes)
      - 109
      - 106
      - 0.98
    * - block, 12 edges rounded
      - 8.82
      - 8.76
      - 0.99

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
      - 2.3
      - 2.0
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
      - 2.2
      - 1.2
      - 1000
      - 1000
    * - wing, loft
      - 1.0
      - 0.8
      - 320
      - 320
    * - star, extruded
      - 1.0
      - 1.1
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
      - 0.9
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
      - 1.1
      - 1000
      - 1000
    * - STEP, read
      - 1.7
      - 1.0
      - 1000
      - 1000
    * - IGES, write
      - 1.1
      - 1.1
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
      - 0.044 / 0.068
      - 0.121 / 0.125
      - 2.76
      - < 1e-14
      - < 1e-14
    * - cylinder
      - 0.027 / 0.045
      - 0.166 / 0.174
      - 6.09
      - < 1e-14
      - < 1e-14
    * - cone
      - 0.028 / 0.037
      - 0.130 / 0.132
      - 4.66
      - < 1e-14
      - < 1e-14
    * - sphere
      - 0.035 / 0.042
      - 0.022 / 0.029
      - 0.64
      - < 1e-14
      - < 1e-14
    * - torus
      - 0.032 / 0.034
      - 0.241 / 0.281
      - 7.49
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
      - 2.72 / 3.32
      - 1.58 / 1.86
      - 0.58
      - < 1e-14
      - < 1e-14
    * - box + box, one corner inside
      - 4.51 / 5.21
      - 0.344 / 0.401
      - 0.08
      - < 1e-14
      - < 1e-14
    * - box & sphere
      - 22.7 / 26.8
      - 6.02 / 6.96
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
      - 47.4 / 62.8
      - 6.21 / 7.39
      - 0.13
      - 1e-10
      - < 1e-14
    * - torus - skew cylinder
      - 69.7 / 76.5
      - 19.3 / 21.4
      - 0.28
      - 9e-10
      - 2e-13
    * - cone - skew cylinder
      - 39.7 / 44.5
      - 5.82 / 6.22
      - 0.15
      - 7e-11
      - < 1e-14
    * - sphere - cylinder off the centre
      - 50.3 / 56.0
      - 6.73 / 7.70
      - 0.13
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
      - 12.5 / 16.4
      - 7.93 / 9.47
      - 0.63
      - 3e-10
      - < 1e-14
    * - block + boss tangent to its sides
      - 5.27 / 8.68
      - 3.94 / 4.14
      - 0.75
      - < 1e-14
      - < 1e-14
    * - cylinder + sphere as its cap
      - 2.99 / 3.96
      - 6.42 / 7.28
      - 2.15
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
      - 1.80 / 2.12
      - 0.225 / 0.269
      - 0.12
      - < 1e-14
      - < 1e-14
    * - box + box, three common planes
      - 4.10 / 5.05
      - 0.410 / 0.420
      - 0.10
      - < 1e-14
      - < 1e-14
    * - identical boxes
      - 2.31 / 2.55
      - 0.406 / 0.487
      - 0.18
      - < 1e-14
      - < 1e-14
    * - cylinder + cylinder, stacked
      - 1.46 / 1.62
      - 4.77 / 4.95
      - 3.26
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
      - 37.3 / 43.7
      - 22.1 / 28.8
      - 0.59
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (100 holes)
      - 1838 / 1873
      - 742 / 747
      - 0.40
      - < 1e-14
      - 4e-14
    * - plate, holes one by one (400 holes)
      - 31727 / 31727
      - 11566 / 11598
      - 0.36
      - < 1e-14
      - 5e-13
    * - plate, holes one by one (1000 holes)
      - 253229 / 253229
      - 82144 / 82144
      - 0.32
      - 5e-14
      - 5e-13
    * - plate, holes together (10 holes)
      - 15.7 / 17.5
      - 14.3 / 15.9
      - 0.91
      - < 1e-14
      - < 1e-14
    * - plate, holes together (100 holes)
      - 185 / 188
      - 172 / 181
      - 0.93
      - < 1e-14
      - 4e-14
    * - plate, holes together (400 holes)
      - 934 / 940
      - 970 / 1002
      - 1.04
      - < 1e-14
      - 4e-13
    * - plate, holes together (1000 holes)
      - 3224 / 3292
      - 4601 / 4976
      - 1.43
      - 5e-14
      - 6e-13
    * - panel, stiffeners together (10 stiffeners)
      - 12.3 / 14.2
      - 2.20 / 2.33
      - 0.18
      - < 1e-14
      - < 1e-14
    * - panel, stiffeners together (100 stiffeners)
      - 244 / 268
      - 45.9 / 50.1
      - 0.19
      - 3e-14
      - 2e-14
    * - panel, stiffeners together (400 stiffeners)
      - 2376 / 2423
      - 565 / 570
      - 0.24
      - 7e-14
      - 8e-14
    * - panel, stiffeners together (1000 stiffeners)
      - 19067 / 19307
      - 3672 / 3681
      - 0.19
      - 1e-13
      - 1e-13
    * - pipe with branches, together (10 branches)
      - 156 / 160
      - 25.6 / 28.4
      - 0.16
      - 1e-9
      - < 1e-14
    * - pipe with branches, together (100 branches)
      - 1664 / 1666
      - 286 / 289
      - 0.17
      - 2e-9
      - 4e-14
    * - pipe with branches, together (400 branches)
      - 7012 / 7092
      - 1342 / 1345
      - 0.19
      - 2e-9
      - 1e-13
    * - pipe with branches, together (1000 branches)
      - 19519 / 19763
      - 4702 / 4879
      - 0.24
      - 2e-9
      - 1e-13
    * - row of cubes, general fuse (10 cubes)
      - 9.96 / 11.9
      - 2.84 / 3.42
      - 0.29
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (100 cubes)
      - 151 / 181
      - 43.2 / 49.0
      - 0.29
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (400 cubes)
      - 733 / 817
      - 373 / 407
      - 0.51
      - 2e-14
      - < 1e-14
    * - row of cubes, general fuse (1000 cubes)
      - 2111 / 2254
      - 2167 / 2174
      - 1.03
      - 6e-14
      - 3e-14
    * - wing - 3 holes
      - 93.9 / 97.6
      - 77.4 / 81.3
      - 0.82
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
      - 8.76 / 9.05
      - 0.405 / 0.476
      - 0.05
      - 2e-14
      - < 1e-14
    * - crossing cylinders, joint rounded
      - 9.15 / 9.38
      - 7.60 / 8.92
      - 0.83
      - 9e-7
      - < 1e-14
    * - hole rims rounded (10 holes)
      - 6.58 / 6.78
      - 2.52 / 2.97
      - 0.38
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (100 holes)
      - 173 / 177
      - 29.7 / 34.2
      - 0.17
      - < 1e-14
      - 3e-14
    * - hole rims rounded (400 holes)
      - 2380 / 2388
      - 151 / 154
      - 0.06
      - < 1e-14
      - 1e-13
    * - hole rims rounded (1000 holes)
      - 18191 / 19584
      - 407 / 414
      - 0.02
      - 4e-14
      - 1e-13
    * - block, 4 edges chamfered
      - 2.46 / 3.18
      - 0.126 / 0.141
      - 0.05
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (10 holes)
      - 5.79 / 6.70
      - 2.36 / 2.87
      - 0.41
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (100 holes)
      - 184 / 189
      - 27.0 / 33.4
      - 0.15
      - < 1e-14
      - 3e-14
    * - hole rims chamfered (400 holes)
      - 2634 / 2693
      - 136 / 146
      - 0.05
      - 3e-14
      - 2e-13
    * - hole rims chamfered (1000 holes)
      - 20562 / 20562
      - 401 / 407
      - 0.02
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
      - 0.434 / 0.511
      - 0.190 / 0.222
      - 0.44
      - < 1e-14
      - < 1e-14
    * - cylinder, wall drafted
      - 0.257 / 0.333
      - 2.16 / 2.52
      - 8.39
      - < 1e-14
      - < 1e-14
    * - block with a hole, offset
      - 3.18 / 3.66
      - 1.18 / 1.38
      - 0.37
      - < 1e-14
      - < 1e-14
    * - wing, offset inwards
      - refused
      - 70.7 / 75.3
      -
      -
      - 5e-13
    * - box, open at the top
      - 4.03 / 4.34
      - 0.233 / 0.278
      - 0.06
      - < 1e-14
      - < 1e-14
    * - cylinder, open at the top
      - 1.24 / 1.39
      - 1.28 / 1.28
      - 1.03
      - < 1e-14
      - < 1e-14
    * - wing, hollow, open at the tip
      - 502 / 509 **wrong**
      - 69.3 / 70.1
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
      - 3.67 / 4.40
      - 1.02 / 1.12
      - 0.28
      - 5e-14
      - < 1e-14
    * - wing, loft (20 sections)
      - 8.49 / 10.0
      - 2.78 / 3.16
      - 0.33
      - 5e-14
      - < 1e-14
    * - wing, loft (80 sections)
      - 28.2 / 33.3
      - 6.74 / 7.72
      - 0.24
      - 5e-14
      - < 1e-14
    * - wing, loft (320 sections)
      - 119 / 124
      - 21.7 / 22.1
      - 0.18
      - 5e-14
      - 1e-14
    * - frustum, ruled loft
      - 0.608 / 0.617
      - 0.274 / 0.335
      - 0.45
      - < 1e-14
      - < 1e-14
    * - pipe with a bend
      - 0.892 / 1.10
      - 1.89 / 2.26
      - 2.12
      - < 1e-14
      - < 1e-14
    * - tube along a spline
      - 2.79 / 3.24
      - 18.6 / 20.4
      - 6.65
      - 1e-6
      - 8e-14
    * - spring, 5 turns
      - 24.3 / 27.2
      - 112 / 114
      - 4.60
      - 2e-6
      - 2e-13
    * - star, extruded (10 corners)
      - 0.367 / 0.451
      - 0.127 / 0.136
      - 0.35
      - < 1e-14
      - < 1e-14
    * - star, extruded (100 corners)
      - 2.89 / 3.39
      - 0.863 / 1.03
      - 0.30
      - < 1e-14
      - < 1e-14
    * - star, extruded (400 corners)
      - 12.2 / 13.6
      - 3.88 / 4.56
      - 0.32
      - < 1e-14
      - < 1e-14
    * - star, extruded (1000 corners)
      - 30.9 / 35.0
      - 11.1 / 13.9
      - 0.36
      - 2e-14
      - 2e-14
    * - star, revolved (10 corners)
      - 0.845 / 0.997
      - 0.383 / 0.462
      - 0.45
      - < 1e-14
      - < 1e-14
    * - star, revolved (100 corners)
      - 6.97 / 7.99
      - 3.16 / 3.76
      - 0.45
      - < 1e-14
      - < 1e-14
    * - star, revolved (400 corners)
      - 27.4 / 31.9
      - 13.4 / 16.1
      - 0.49
      - 1e-5
      - < 1e-14
    * - star, revolved (1000 corners)
      - 73.8 / 82.8
      - 39.4 / 45.6
      - 0.53
      - 7e-7
      - < 1e-14
    * - interpolated spline (10 points)
      - 0.084 / 0.106
      - 0.062 / 0.065
      - 0.74
      - < 1e-14
      - < 1e-14
    * - interpolated spline (100 points)
      - 0.505 / 0.532
      - 0.521 / 0.612
      - 1.03
      - < 1e-14
      - < 1e-14
    * - interpolated spline (400 points)
      - 1.97 / 2.03
      - 2.19 / 2.49
      - 1.11
      - < 1e-14
      - < 1e-14
    * - interpolated spline (1000 points)
      - 4.91 / 5.89
      - 5.65 / 6.13
      - 1.15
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
      - 8.96 / 10.6
      - 20.9 / 24.8
      - 2.33
      - 2e-10
      - < 1e-14
    * - mass properties, joint rounded
      - 18.1 / 20.8
      - 20.9 / 23.8
      - 1.16
      - 9e-7
      - < 1e-14
    * - mass properties, block rounded
      - 3.44 / 4.12
      - 5.90 / 6.75
      - 1.72
      - 2e-14
      - < 1e-14
    * - mass properties, wing
      - 9.21 / 11.5
      - 8.19 / 9.56
      - 0.89
      - < 1e-14
      - < 1e-14
    * - mass properties, wing with 3 holes
      - 61.0 / 66.5
      - 70.0 / 73.0
      - 1.15
      - 5e-10
      - < 1e-14
    * - mass properties, plate (10 holes)
      - 9.93 / 11.8
      - 1.59 / 1.90
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 106 / 109
      - 16.6 / 19.7
      - 0.16
      - < 1e-14
      - 1e-14
    * - mass properties, plate (400 holes)
      - 428 / 436
      - 70.1 / 79.9
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 1097 / 1102
      - 188 / 208
      - 0.17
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
      - 4.83 / 5.77
      - 20.9 / 24.8
      - 4e-6
    * - mass properties, joint rounded
      - 26.6 / 30.0
      - 20.9 / 23.8
      - 1e-6
    * - mass properties, block rounded
      - 2.88 / 3.44
      - 5.90 / 6.75
      - < 1e-14
    * - mass properties, wing
      - 0.540 / 0.646
      - 8.19 / 9.56
      - 2e-1
    * - mass properties, wing with 3 holes
      - 7.63 / 9.11
      - 70.0 / 73.0
      - 8e-2
    * - mass properties, plate (10 holes)
      - 1.34 / 1.60
      - 1.59 / 1.90
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 12.4 / 14.8
      - 16.6 / 19.7
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 53.9 / 61.6
      - 70.1 / 79.9
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 142 / 147
      - 188 / 208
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
      - 1.01 / 1.11
      - 1.47 / 1.48
      - 1.46
      - < 1e-14
      - < 1e-14
    * - torus and sphere, distance
      - 1.36 / 1.52
      - 6.35 / 7.51
      - 4.67
      - 1e-14
      - < 1e-14
    * - wing and sphere, distance
      - 4.91 / 5.70
      - 25.0 / 28.4
      - 5.09
      - < 1e-14
      - < 1e-14
    * - plate with 100 holes and sphere, distance
      - 14.6 / 16.5
      - 62.1 / 69.5
      - 4.26
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (10 points)
      - 1.54 / 1.57
      - 5.34 / 5.97
      - 3.48
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (100 points)
      - 14.4 / 16.5
      - 6.87 / 7.89
      - 0.48
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (400 points)
      - 62.3 / 66.3
      - 12.3 / 14.5
      - 0.20
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (1000 points)
      - 159 / 168
      - 23.1 / 26.5
      - 0.15
      - 2e-14
      - 3e-14
    * - points in a plate with 100 holes (10 points)
      - 8.05 / 9.52
      - 3.55 / 4.22
      - 0.44
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (100 points)
      - 32.7 / 37.5
      - 26.9 / 30.1
      - 0.82
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (400 points)
      - 114 / 117
      - 112 / 117
      - 0.98
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (1000 points)
      - 268 / 283
      - 279 / 288
      - 1.04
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
      - 8.56 / 10.5
      - 4.27 / 4.77
      - 0.50
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (100 holes)
      - 80.4 / 84.9
      - 50.0 / 55.2
      - 0.62
      - < 1e-14
      - 6e-14
    * - plate cut by a plane (400 holes)
      - 418 / 422
      - 277 / 282
      - 0.66
      - 1e-14
      - 7e-13
    * - plate cut by a plane (1000 holes)
      - 1373 / 1412
      - 1003 / 1004
      - 0.73
      - 1e-14
      - 4e-14
    * - torus cut by a plane
      - 1.66 / 1.71
      - 5.94 / 6.66
      - 3.58
      - < 1e-14
      - < 1e-14
    * - wing cut by a plane
      - 29.9 / 34.9
      - 6.98 / 8.11
      - 0.23
      - 6e-8
      - 2e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - plate cut by a plane (10 holes)
      - 6.30 / 7.63
    * - plate cut by a plane (100 holes)
      - 57.7 / 62.1
    * - plate cut by a plane (400 holes)
      - 263 / 269
    * - plate cut by a plane (1000 holes)
      - 780 / 782
    * - torus cut by a plane
      - 1.28 / 1.33
    * - wing cut by a plane
      - 82.3 / 84.8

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
      - 5.49 / 6.54
      - 3.13 / 3.77
      - 0.57
      - < 1e-14
      - < 1e-14
    * - STEP, write (100 holes)
      - 49.2 / 57.0
      - 24.5 / 29.2
      - 0.50
      - < 1e-14
      - 4e-14
    * - STEP, write (400 holes)
      - 377 / 384
      - 110 / 112
      - 0.29
      - < 1e-14
      - 5e-13
    * - STEP, write (1000 holes)
      - 1601 / 1603
      - 297 / 297
      - 0.19
      - 4e-14
      - 5e-13
    * - STEP, write, wing with 3 holes
      - 6.60 / 6.96
      - 19.0 / 22.6
      - 2.88
      - 6e-10
      - 3e-13
    * - STEP, read (10 holes)
      - 15.6 / 17.7
      - 13.9 / 15.9
      - 0.89
      - < 1e-14
      - < 1e-14
    * - STEP, read (100 holes)
      - 154 / 159
      - 125 / 131
      - 0.81
      - < 1e-14
      - 4e-14
    * - STEP, read (400 holes)
      - 1033 / 1046
      - 518 / 522
      - 0.50
      - < 1e-14
      - 2e-13
    * - STEP, read (1000 holes)
      - 5114 / 5260
      - 1323 / 1324
      - 0.26
      - 4e-14
      - 5e-13
    * - STEP, read, wing with 3 holes
      - 18.3 / 20.8
      - 48.7 / 53.2
      - 2.67
      - 6e-10
      - 3e-13
    * - IGES, write (10 holes)
      - 3.05 / 3.61
      - 6.73 / 8.19
      - 2.21
      - < 1e-14
      - < 1e-14
    * - IGES, write (100 holes)
      - 21.0 / 24.6
      - 58.1 / 60.9
      - 2.77
      - < 1e-14
      - 4e-14
    * - IGES, write (400 holes)
      - 119 / 121
      - 233 / 241
      - 1.96
      - < 1e-14
      - 5e-13
    * - IGES, write (1000 holes)
      - 328 / 334
      - 621 / 626
      - 1.89
      - 4e-14
      - 5e-13
    * - IGES, write, wing with 3 holes
      - 4.58 / 5.51
      - 27.6 / 31.7
      - 6.03
      - 1e-9
      - 2e-11
    * - IGES, read (10 holes)
      - 12.9 / 15.1
      - 21.8 / 23.6
      - 1.69
      - < 1e-14
      - < 1e-14
    * - IGES, read (100 holes)
      - 126 / 129
      - 184 / 188
      - 1.46
      - < 1e-14
      - 4e-14
    * - IGES, read (400 holes)
      - 889 / 890
      - 731 / 738
      - 0.82
      - < 1e-14
      - 2e-13
    * - IGES, read (1000 holes)
      - 4424 / 4440
      - 1847 / 1848
      - 0.42
      - 4e-14
      - 5e-13
    * - IGES, read, wing with 3 holes
      - 14.7 / 17.0
      - 56.3 / 59.8
      - 3.84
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
      - 30.5 / 32.0
      - 3.51 / 4.10
      - 0.12
      - 9e-3
      - 2e-2
    * - triangles, torus (deflection 0.01)
      - 80.8 / 86.2
      - 5.81 / 6.59
      - 0.07
      - 5e-3
      - 6e-3
    * - triangles, torus (deflection 0.002)
      - 508 / 515
      - 21.8 / 25.5
      - 0.04
      - 1e-3
      - 1e-3
    * - triangles, torus (deflection 0.0005)
      - 5561 / 5603
      - 94.9 / 98.7
      - 0.02
      - 3e-4
      - 3e-4
    * - triangles, plate (10 holes)
      - 15.0 / 17.1
      - 1.07 / 1.24
      - 0.07
      - 2e-3
      - 8e-3
    * - triangles, plate (100 holes)
      - 359 / 365
      - 10.7 / 13.8
      - 0.03
      - 2e-3
      - 8e-3
    * - triangles, plate (400 holes)
      - 2675 / 2678
      - 54.4 / 56.6
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (1000 holes)
      - 11424 / 11549
      - 164 / 179
      - 0.01
      - 2e-3
      - 8e-3
    * - triangles, wing with 3 holes
      - 247 / 255
      - 3.69 / 3.99
      - 0.01
      - 7e-3
      - 4e-3
    * - triangles, block rounded
      - 6.81 / 7.59
      - 0.858 / 1.00
      - 0.13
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
      - 8.39
      - the check that the drafted walls do not run into each other, which counts the turns of all facets around sample points on both sides of the walls
    * - torus
      - 7.49
      - checking that the outline does not cross itself, and laying it out in the charts of the new faces; OCCT makes primitives without these checks
    * - tube along a spline
      - 6.65
      - triangulating the new faces to check that they do not cross, and projections on the new spline surfaces; OCCT approximates the tube more coarsely, see the errors
    * - cylinder
      - 6.09
      - checking that the outline does not cross itself, and laying it out in the charts of the new faces; OCCT makes primitives without these checks
    * - IGES, write, wing with 3 holes
      - 6.03
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - wing and sphere, distance
      - 5.09
      - dividing pairs of triangles until the lower bound proves that no nearer points exist; OCCT gives no bound
    * - torus and sphere, distance
      - 4.67
      - preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result
    * - cone
      - 4.66
      - checking that the outline does not cross itself, and laying it out in the charts of the new faces; OCCT makes primitives without these checks
    * - spring, 5 turns
      - 4.60
      - triangulating the new faces to check that they do not cross, and projections on the new spline surfaces; OCCT approximates the tube more coarsely, see the errors
    * - plate with 100 holes and sphere, distance
      - 4.26
      - preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result
    * - IGES, read, wing with 3 holes
      - 3.84
      - projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - torus cut by a plane
      - 3.58
      - triangulating the torus, with which the intersection curves are searched; OCCT has a formula for the circles
    * - points to a torus, distances (10 points)
      - 3.48
      - preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result. For many points this is done once, and structCAD is faster
    * - cylinder + cylinder, stacked
      - 3.26
      - comparing the coincident circles by closest points along both of them, as for general curves
    * - STEP, write, wing with 3 holes
      - 2.88
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - IGES, write (100 holes)
      - 2.77
      - writing the text of the entities, in Python; the edges are lines and circles in both kernels
    * - box
      - 2.76
      - the recipe, the expressions of the coordinates and the Python interface; OCCT stores numbers
    * - STEP, read, wing with 3 holes
      - 2.67
      - projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - mass properties, torus with a skew hole
      - 2.33
      - more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges
    * - cylinder + sphere as its cap
      - 2.15
      - comparing the coincident circles by closest points along both of them, as for general curves
    * - pipe with a bend
      - 2.12
      - triangulating the new faces, which structCAD does at once to check them and to search intersections later; OCCT builds only the faces, and triangulates when asked
    * - mass properties, block rounded
      - 1.72
      - triangulating the faces, to check the volume in a second way; the integral itself is the smaller part
    * - IGES, read (10 holes)
      - 1.69
      - reading the text and building the entities in Python, and the general checks of the kernel
    * - skew cylinders, distance
      - 1.46
      - preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result
    * - plate, holes together (1000 holes)
      - 1.43
      - intersections of plane and cylinder are searched and followed in general, with the distances of facet corners from the other surface; OCCT has closed formulas for pairs of simple surfaces
    * - mass properties, joint rounded
      - 1.16
      - triangulating the faces, to check the volume in a second way; the integral itself is the smaller part
    * - interpolated spline (1000 points)
      - 1.15
      - the equations are solved with expressions, which carry the derivatives
    * - mass properties, wing with 3 holes
      - 1.15
      - more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges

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
      - 8.76 / 9.72
      - 5.16 / 5.94
      - 0.59
      - 5e-12
      - 3e-13
    * - 4
      - 104 / 106
      - 16.8 / 19.3
      - 0.16
      - 5e-12
      - 3e-13
    * - 16
      - 1472 / 1485
      - 104 / 107
      - 0.07
      - 6e-12
      - 3e-13
    * - 64
      - 23917 / 23918
      - 1252 / 1261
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
      - 147
      - 1.36
      - 5.30
      - 3.22
      - 126
    * - 4,407
      - 190
      - 1.99
      - 6.93
      - 4.61
      - 168
    * - 7,410
      - 316
      - 3.11
      - 12.7
      - 5.69
      - 308
    * - 16,204
      - 722
      - 8.60
      - 39.2
      - 13.1
      - 727

Repeating the measurements
--------------------------

``verification/speed/bench.sub`` builds one commit and runs everything on a node of a cluster; the head of ``bench.py`` lists the single steps. ``page.py`` then writes this page. All measured values, with those not shown here, are in ``verification/speed/results/asm-small.json``.
