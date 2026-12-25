.. Written by verification/speed/page.py from verification/speed/results/asm-small.json. Do not edit: change page.py or reasons.py and run it again.

Speed compared with OpenCASCADE
===============================

This page compares the running times of structCAD and OpenCASCADE (OCCT) for the operations that both have, and checks every result against a value that comes from neither. All numbers and figures are written by a program from one series of measurements; :doc:`12_occt` compares the two kernels in other respects.

Of the 137 cases that both kernels solve correctly, structCAD is faster in 108, OCCT in 21, and 8 differ by less than 10 %. The cases were chosen to cover the operations, not to be typical of a model, so these counts say less than the single lines.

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
      - commit ``761a049b9``, GCC: (GNU) 11.2.1; GCC: (GNU) 4.8.5, ``-O2 -std=gnu++17 -fPIC -fvisibility=hidden -flto=auto -fno-fat-lto-objects``
    * - OCCT
      - 8.0.1 (package novtk_h6e372de_101), GCC: (conda-forge gcc 15.3.0-4) 15.3.0; called through pythonocc 8.0.1.2
    * - Date
      - 2026-12-25 05:54, one node of queue asm-small

OCCT is called from Python, which costs something for every call. The same OCCT cases written in C++ (``overhead.cpp``) show how much. It matters only for single primitives; structCAD is called from Python as well.

.. list-table::
    :header-rows: 1
    :widths: 46 18 18 18

    * - OCCT case, best time in ms
      - C++
      - Python
      - Python / C++
    * - box
      - 0.035
      - 0.046
      - 1.29
    * - cylinder
      - 0.014
      - 0.033
      - 2.37
    * - block - cylinder
      - 2.59
      - 2.83
      - 1.09
    * - plate, holes one by one (10 holes)
      - 52.3
      - 40.8
      - 0.78
    * - plate, holes together (10 holes)
      - 17.5
      - 16.2
      - 0.93
    * - mass properties, plate (10 holes)
      - 10.1
      - 9.73
      - 0.96
    * - plate, holes one by one (100 holes)
      - 1935
      - 1744
      - 0.90
    * - plate, holes together (100 holes)
      - 200
      - 188
      - 0.94
    * - mass properties, plate (100 holes)
      - 115
      - 93.4
      - 0.81
    * - block, 12 edges rounded
      - 8.97
      - 8.79
      - 0.98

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
      - 2.2
      - 1000
      - 1000
    * - plate, holes together
      - 1.3
      - 1.8
      - 1000
      - 1000
    * - panel, stiffeners together
      - 2.3
      - 2.2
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
      - 2.3
      - 1.2
      - 1000
      - 1000
    * - hole rims chamfered
      - 2.3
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
      - 1.1
      - 1000
      - 1000
    * - mass properties, plate
      - 1.0
      - 1.0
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
      - 1.0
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
      - 0.046 / 0.054
      - 0.115 / 0.167
      - 2.52
      - < 1e-14
      - < 1e-14
    * - cylinder
      - 0.033 / 0.054
      - 0.078 / 0.113
      - 2.38
      - < 1e-14
      - < 1e-14
    * - cone
      - 0.031 / 0.045
      - 0.112 / 0.123
      - 3.61
      - < 1e-14
      - < 1e-14
    * - sphere
      - 0.032 / 0.043
      - 0.020 / 0.021
      - 0.63
      - < 1e-14
      - < 1e-14
    * - torus
      - 0.030 / 0.042
      - 0.142 / 0.143
      - 4.77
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
      - 2.83 / 3.32
      - 1.39 / 1.42
      - 0.49
      - < 1e-14
      - < 1e-14
    * - box + box, one corner inside
      - 4.50 / 5.34
      - 0.327 / 0.395
      - 0.07
      - < 1e-14
      - < 1e-14
    * - box & sphere
      - 24.5 / 26.6
      - 4.36 / 4.40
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
      - 45.6 / 47.7
      - 4.48 / 4.63
      - 0.10
      - 1e-10
      - < 1e-14
    * - torus - skew cylinder
      - 70.0 / 71.7
      - 12.2 / 12.9
      - 0.17
      - 9e-10
      - 2e-13
    * - cone - skew cylinder
      - 40.3 / 40.9
      - 4.24 / 4.35
      - 0.11
      - 7e-11
      - < 1e-14
    * - sphere - cylinder off the centre
      - 52.1 / 53.3
      - 4.59 / 4.75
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
      - 11.8 / 12.7
      - 5.97 / 5.99
      - 0.51
      - 3e-10
      - < 1e-14
    * - block + boss tangent to its sides
      - 5.65 / 6.93
      - 3.77 / 3.90
      - 0.67
      - < 1e-14
      - < 1e-14
    * - cylinder + sphere as its cap
      - 3.08 / 3.67
      - 2.79 / 2.87
      - 0.91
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
      - 1.79 / 2.87
      - 0.221 / 0.263
      - 0.12
      - < 1e-14
      - < 1e-14
    * - box + box, three common planes
      - 4.16 / 6.36
      - 0.399 / 0.424
      - 0.10
      - < 1e-14
      - < 1e-14
    * - identical boxes
      - 2.53 / 3.47
      - 0.395 / 0.477
      - 0.16
      - < 1e-14
      - < 1e-14
    * - cylinder + cylinder, stacked
      - 1.59 / 2.03
      - 1.62 / 1.94
      - 1.02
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
      - 40.8 / 42.1
      - 17.7 / 20.0
      - 0.43
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (100 holes)
      - 1744 / 1758
      - 692 / 702
      - 0.40
      - < 1e-14
      - 4e-14
    * - plate, holes one by one (400 holes)
      - 30524 / 30524
      - 10783 / 10894
      - 0.35
      - < 1e-14
      - 5e-13
    * - plate, holes one by one (1000 holes)
      - 255036 / 255036
      - 77613 / 77613
      - 0.30
      - 5e-14
      - 5e-13
    * - plate, holes together (10 holes)
      - 16.2 / 18.5
      - 12.6 / 13.1
      - 0.78
      - < 1e-14
      - < 1e-14
    * - plate, holes together (100 holes)
      - 188 / 196
      - 151 / 156
      - 0.80
      - < 1e-14
      - 4e-14
    * - plate, holes together (400 holes)
      - 939 / 958
      - 910 / 935
      - 0.97
      - < 1e-14
      - 4e-13
    * - plate, holes together (1000 holes)
      - 3157 / 3252
      - 4705 / 4874
      - 1.49
      - 5e-14
      - 6e-13
    * - panel, stiffeners together (10 stiffeners)
      - 12.8 / 14.0
      - 2.17 / 2.50
      - 0.17
      - < 1e-14
      - < 1e-14
    * - panel, stiffeners together (100 stiffeners)
      - 241 / 265
      - 45.0 / 47.9
      - 0.19
      - 3e-14
      - 2e-14
    * - panel, stiffeners together (400 stiffeners)
      - 2382 / 2444
      - 534 / 555
      - 0.22
      - 7e-14
      - 8e-14
    * - panel, stiffeners together (1000 stiffeners)
      - 20230 / 20395
      - 3900 / 4003
      - 0.19
      - 1e-13
      - 1e-13
    * - pipe with branches, together (10 branches)
      - 164 / 168
      - 18.4 / 19.2
      - 0.11
      - 1e-9
      - < 1e-14
    * - pipe with branches, together (100 branches)
      - 1701 / 1718
      - 192 / 197
      - 0.11
      - 2e-9
      - 4e-14
    * - pipe with branches, together (400 branches)
      - 7260 / 7317
      - 950 / 1001
      - 0.13
      - 2e-9
      - 2e-13
    * - pipe with branches, together (1000 branches)
      - 19826 / 20377
      - 3886 / 3967
      - 0.20
      - 2e-9
      - 5e-13
    * - row of cubes, general fuse (10 cubes)
      - 11.0 / 12.0
      - 2.80 / 3.26
      - 0.25
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (100 cubes)
      - 156 / 185
      - 45.6 / 47.8
      - 0.29
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (400 cubes)
      - 733 / 809
      - 351 / 376
      - 0.48
      - 2e-14
      - < 1e-14
    * - row of cubes, general fuse (1000 cubes)
      - 2074 / 2277
      - 1940 / 2035
      - 0.93
      - 6e-14
      - 3e-14
    * - wing - 3 holes
      - 94.7 / 100
      - 59.3 / 63.3
      - 0.63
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
      - 8.79 / 9.27
      - 0.344 / 0.358
      - 0.04
      - 2e-14
      - < 1e-14
    * - crossing cylinders, joint rounded
      - 9.03 / 9.98
      - 7.08 / 7.59
      - 0.78
      - 9e-7
      - < 1e-14
    * - hole rims rounded (10 holes)
      - 6.62 / 7.50
      - 1.58 / 1.67
      - 0.24
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (100 holes)
      - 190 / 191
      - 17.1 / 18.8
      - 0.09
      - < 1e-14
      - 3e-14
    * - hole rims rounded (400 holes)
      - 2590 / 2655
      - 88.0 / 92.6
      - 0.03
      - < 1e-14
      - 1e-13
    * - hole rims rounded (1000 holes)
      - 20399 / 20399
      - 258 / 262
      - 0.01
      - 4e-14
      - 1e-13
    * - block, 4 edges chamfered
      - 2.45 / 2.81
      - 0.115 / 0.120
      - 0.05
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (10 holes)
      - 5.73 / 6.67
      - 1.48 / 1.57
      - 0.26
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (100 holes)
      - 176 / 181
      - 16.3 / 17.2
      - 0.09
      - < 1e-14
      - 3e-14
    * - hole rims chamfered (400 holes)
      - 2454 / 2537
      - 80.6 / 82.3
      - 0.03
      - 3e-14
      - 2e-13
    * - hole rims chamfered (1000 holes)
      - 20063 / 20455
      - 234 / 240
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
      - 0.628 / 0.669
      - 0.175 / 0.182
      - 0.28
      - < 1e-14
      - < 1e-14
    * - cylinder, wall drafted
      - 0.357 / 0.365
      - 1.54 / 1.59
      - 4.30
      - < 1e-14
      - < 1e-14
    * - block with a hole, offset
      - 3.09 / 4.71
      - 0.960 / 0.985
      - 0.31
      - < 1e-14
      - < 1e-14
    * - wing, offset inwards
      - refused
      - 56.1 / 56.6
      -
      -
      - 5e-13
    * - box, open at the top
      - 3.70 / 3.97
      - 0.212 / 0.220
      - 0.06
      - < 1e-14
      - < 1e-14
    * - cylinder, open at the top
      - 1.15 / 1.20
      - 0.995 / 1.02
      - 0.87
      - < 1e-14
      - < 1e-14
    * - wing, hollow, open at the tip
      - 460 / 462 **wrong**
      - 52.2 / 53.1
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
      - 3.34 / 3.58
      - 0.297 / 0.319
      - 0.09
      - 5e-14
      - < 1e-14
    * - wing, loft (20 sections)
      - 8.22 / 8.66
      - 0.825 / 0.867
      - 0.10
      - 5e-14
      - < 1e-14
    * - wing, loft (80 sections)
      - 27.1 / 28.1
      - 2.74 / 2.86
      - 0.10
      - 5e-14
      - < 1e-14
    * - wing, loft (320 sections)
      - 107 / 108
      - 10.9 / 12.4
      - 0.10
      - 5e-14
      - 1e-14
    * - frustum, ruled loft
      - 0.583 / 0.616
      - 0.223 / 0.240
      - 0.38
      - < 1e-14
      - < 1e-14
    * - pipe with a bend
      - 0.797 / 0.839
      - 0.333 / 0.351
      - 0.42
      - < 1e-14
      - < 1e-14
    * - tube along a spline
      - 2.57 / 2.71
      - 4.22 / 4.35
      - 1.64
      - 1e-6
      - 8e-14
    * - spring, 5 turns
      - 23.0 / 23.8
      - 11.7 / 12.2
      - 0.51
      - 2e-6
      - 2e-13
    * - star, extruded (10 corners)
      - 0.349 / 0.368
      - 0.123 / 0.147
      - 0.35
      - < 1e-14
      - < 1e-14
    * - star, extruded (100 corners)
      - 2.79 / 2.93
      - 0.840 / 0.898
      - 0.30
      - < 1e-14
      - < 1e-14
    * - star, extruded (400 corners)
      - 11.1 / 11.6
      - 3.72 / 3.94
      - 0.34
      - < 1e-14
      - < 1e-14
    * - star, extruded (1000 corners)
      - 28.1 / 31.0
      - 11.0 / 11.8
      - 0.39
      - 2e-14
      - 2e-14
    * - star, revolved (10 corners)
      - 0.772 / 0.815
      - 0.308 / 0.332
      - 0.40
      - < 1e-14
      - < 1e-14
    * - star, revolved (100 corners)
      - 6.55 / 6.91
      - 2.43 / 2.54
      - 0.37
      - < 1e-14
      - < 1e-14
    * - star, revolved (400 corners)
      - 26.4 / 27.6
      - 10.6 / 11.3
      - 0.40
      - 1e-5
      - < 1e-14
    * - star, revolved (1000 corners)
      - 67.1 / 70.3
      - 31.2 / 32.2
      - 0.46
      - 7e-7
      - < 1e-14
    * - interpolated spline (10 points)
      - 0.070 / 0.071
      - 0.044 / 0.047
      - 0.64
      - < 1e-14
      - < 1e-14
    * - interpolated spline (100 points)
      - 0.472 / 0.480
      - 0.473 / 0.494
      - 1.00
      - < 1e-14
      - < 1e-14
    * - interpolated spline (400 points)
      - 1.85 / 1.96
      - 1.82 / 1.87
      - 0.98
      - < 1e-14
      - < 1e-14
    * - interpolated spline (1000 points)
      - 4.61 / 4.87
      - 4.84 / 5.02
      - 1.05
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
      - 8.68 / 9.13
      - 10.4 / 10.8
      - 1.20
      - 2e-10
      - < 1e-14
    * - mass properties, joint rounded
      - 18.0 / 18.8
      - 14.6 / 15.1
      - 0.81
      - 9e-7
      - < 1e-14
    * - mass properties, block rounded
      - 3.42 / 3.48
      - 4.12 / 4.29
      - 1.21
      - 2e-14
      - < 1e-14
    * - mass properties, wing
      - 9.57 / 9.77
      - 6.19 / 6.42
      - 0.65
      - < 1e-14
      - < 1e-14
    * - mass properties, wing with 3 holes
      - 57.5 / 58.7
      - 50.0 / 50.9
      - 0.87
      - 5e-10
      - < 1e-14
    * - mass properties, plate (10 holes)
      - 9.73 / 10.1
      - 1.57 / 1.72
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 93.4 / 95.1
      - 15.7 / 17.5
      - 0.17
      - < 1e-14
      - 1e-14
    * - mass properties, plate (400 holes)
      - 381 / 382
      - 67.7 / 78.6
      - 0.18
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 957 / 959
      - 172 / 195
      - 0.18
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
      - 4.56 / 4.93
      - 10.4 / 10.8
      - 4e-6
    * - mass properties, joint rounded
      - 26.3 / 26.6
      - 14.6 / 15.1
      - 1e-6
    * - mass properties, block rounded
      - 2.87 / 2.94
      - 4.12 / 4.29
      - < 1e-14
    * - mass properties, wing
      - 0.532 / 0.549
      - 6.19 / 6.42
      - 2e-1
    * - mass properties, wing with 3 holes
      - 7.57 / 7.77
      - 50.0 / 50.9
      - 8e-2
    * - mass properties, plate (10 holes)
      - 1.27 / 1.37
      - 1.57 / 1.72
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 11.8 / 12.7
      - 15.7 / 17.5
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 51.0 / 51.4
      - 67.7 / 78.6
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 129 / 129
      - 172 / 195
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
      - 0.839 / 0.869
      - 0.084 / 0.090
      - 0.10
      - < 1e-14
      - < 1e-14
    * - torus and sphere, distance
      - 1.30 / 1.32
      - 0.119 / 0.126
      - 0.09
      - 1e-14
      - < 1e-14
    * - wing and sphere, distance
      - 5.02 / 5.08
      - 8.85 / 9.10
      - 1.76
      - < 1e-14
      - < 1e-14
    * - plate with 100 holes and sphere, distance
      - 14.7 / 15.5
      - 1.56 / 2.27
      - 0.11
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (10 points)
      - 1.59 / 1.60
      - 0.130 / 0.134
      - 0.08
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (100 points)
      - 15.0 / 15.2
      - 0.339 / 0.355
      - 0.02
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (400 points)
      - 61.2 / 62.7
      - 0.990 / 1.02
      - 0.02
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (1000 points)
      - 150 / 154
      - 2.32 / 2.44
      - 0.02
      - 2e-14
      - 2e-14
    * - points in a plate with 100 holes (10 points)
      - 8.27 / 8.94
      - 3.55 / 4.12
      - 0.43
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (100 points)
      - 32.2 / 35.1
      - 26.6 / 27.7
      - 0.83
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (400 points)
      - 105 / 107
      - 102 / 106
      - 0.97
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (1000 points)
      - 251 / 266
      - 248 / 259
      - 0.99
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
      - 8.74 / 9.09
      - 4.32 / 4.58
      - 0.49
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (100 holes)
      - 76.2 / 79.6
      - 51.0 / 53.4
      - 0.67
      - < 1e-14
      - 6e-14
    * - plate cut by a plane (400 holes)
      - 403 / 405
      - 266 / 268
      - 0.66
      - 1e-14
      - 7e-13
    * - plate cut by a plane (1000 holes)
      - 1294 / 1340
      - 943 / 963
      - 0.73
      - 1e-14
      - 4e-14
    * - torus cut by a plane
      - 1.71 / 1.73
      - 4.08 / 4.28
      - 2.38
      - < 1e-14
      - < 1e-14
    * - wing cut by a plane
      - 31.9 / 33.2
      - 5.52 / 5.75
      - 0.17
      - 6e-8
      - 2e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - plate cut by a plane (10 holes)
      - 6.34 / 6.57
    * - plate cut by a plane (100 holes)
      - 56.4 / 58.8
    * - plate cut by a plane (400 holes)
      - 250 / 259
    * - plate cut by a plane (1000 holes)
      - 730 / 732
    * - torus cut by a plane
      - 1.30 / 1.33
    * - wing cut by a plane
      - 77.9 / 79.9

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
      - 5.50 / 6.57
      - 3.07 / 3.34
      - 0.56
      - < 1e-14
      - < 1e-14
    * - STEP, write (100 holes)
      - 51.5 / 54.9
      - 25.3 / 28.3
      - 0.49
      - < 1e-14
      - 4e-14
    * - STEP, write (400 holes)
      - 351 / 352
      - 111 / 115
      - 0.32
      - < 1e-14
      - 5e-13
    * - STEP, write (1000 holes)
      - 1496 / 1497
      - 274 / 276
      - 0.18
      - 4e-14
      - 5e-13
    * - STEP, write, wing with 3 holes
      - 6.46 / 6.82
      - 11.7 / 12.4
      - 1.81
      - 6e-10
      - 3e-13
    * - STEP, read (10 holes)
      - 15.4 / 16.0
      - 12.8 / 14.0
      - 0.83
      - < 1e-14
      - < 1e-14
    * - STEP, read (100 holes)
      - 141 / 142
      - 108 / 114
      - 0.76
      - < 1e-14
      - 4e-14
    * - STEP, read (400 holes)
      - 916 / 937
      - 430 / 438
      - 0.47
      - < 1e-14
      - 2e-13
    * - STEP, read (1000 holes)
      - 4713 / 4881
      - 1106 / 1113
      - 0.23
      - 4e-14
      - 5e-13
    * - STEP, read, wing with 3 holes
      - 18.2 / 18.9
      - 37.4 / 40.0
      - 2.05
      - 6e-10
      - 3e-13
    * - IGES, write (10 holes)
      - 2.98 / 3.12
      - 5.31 / 5.61
      - 1.78
      - < 1e-14
      - < 1e-14
    * - IGES, write (100 holes)
      - 21.4 / 23.0
      - 42.3 / 44.8
      - 1.97
      - < 1e-14
      - 4e-14
    * - IGES, write (400 holes)
      - 106 / 108
      - 172 / 176
      - 1.62
      - < 1e-14
      - 5e-13
    * - IGES, write (1000 holes)
      - 306 / 315
      - 434 / 449
      - 1.42
      - 4e-14
      - 5e-13
    * - IGES, write, wing with 3 holes
      - 4.57 / 4.75
      - 17.1 / 18.7
      - 3.74
      - 1e-9
      - 2e-11
    * - IGES, read (10 holes)
      - 12.9 / 13.6
      - 20.7 / 22.1
      - 1.60
      - < 1e-14
      - < 1e-14
    * - IGES, read (100 holes)
      - 118 / 121
      - 169 / 172
      - 1.43
      - < 1e-14
      - 4e-14
    * - IGES, read (400 holes)
      - 823 / 833
      - 668 / 679
      - 0.81
      - < 1e-14
      - 2e-13
    * - IGES, read (1000 holes)
      - 4094 / 4126
      - 1686 / 1687
      - 0.41
      - 4e-14
      - 5e-13
    * - IGES, read, wing with 3 holes
      - 14.7 / 15.4
      - 42.5 / 45.5
      - 2.90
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
      - 31.9 / 33.1
      - 3.02 / 4.93
      - 0.09
      - 9e-3
      - 2e-2
    * - triangles, torus (deflection 0.01)
      - 78.4 / 80.3
      - 5.25 / 7.52
      - 0.07
      - 5e-3
      - 6e-3
    * - triangles, torus (deflection 0.002)
      - 475 / 481
      - 20.1 / 30.1
      - 0.04
      - 1e-3
      - 1e-3
    * - triangles, torus (deflection 0.0005)
      - 5344 / 5424
      - 88.9 / 120
      - 0.02
      - 3e-4
      - 3e-4
    * - triangles, plate (10 holes)
      - 15.2 / 15.7
      - 0.992 / 1.18
      - 0.07
      - 2e-3
      - 8e-3
    * - triangles, plate (100 holes)
      - 342 / 344
      - 10.1 / 12.4
      - 0.03
      - 2e-3
      - 8e-3
    * - triangles, plate (400 holes)
      - 2556 / 2558
      - 51.5 / 55.3
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (1000 holes)
      - 10773 / 10803
      - 154 / 169
      - 0.01
      - 2e-3
      - 8e-3
    * - triangles, wing with 3 holes
      - 229 / 233
      - 2.96 / 3.44
      - 0.01
      - 7e-3
      - 4e-3
    * - triangles, block rounded
      - 6.87 / 7.08
      - 0.791 / 0.805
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
    * - torus
      - 4.77
      - the recipe, the expressions of the dimensions and laying the outlines out in the charts of the new faces; OCCT stores numbers
    * - cylinder, wall drafted
      - 4.30
      - the check that the drafted walls do not run into each other, which OCCT does not make: it counts the turns of all facets around sample points on both sides of the walls
    * - IGES, write, wing with 3 holes
      - 3.74
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - cone
      - 3.61
      - the recipe, the expressions of the dimensions and laying the outlines out in the charts of the new faces; OCCT stores numbers
    * - IGES, read, wing with 3 holes
      - 2.90
      - projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - box
      - 2.52
      - the recipe, the expressions of the coordinates and the Python interface; OCCT stores numbers
    * - cylinder
      - 2.38
      - the recipe, the expressions of the dimensions and laying the outlines out in the charts of the new faces; OCCT stores numbers
    * - torus cut by a plane
      - 2.38
      - triangulating the torus, with which the intersection curves are searched; OCCT has a formula for the circles
    * - STEP, read, wing with 3 holes
      - 2.05
      - projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - IGES, write (100 holes)
      - 1.97
      - collecting the entities in Python, and points inside the outlines; the edges are lines and circles in both kernels
    * - STEP, write, wing with 3 holes
      - 1.81
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - wing and sphere, distance
      - 1.76
      - triangulating the wing and bounding how far its triangles lie from the surface, to prove that no nearer points exist; OCCT gives no bound
    * - tube along a spline
      - 1.64
      - interpolating the sections with expressions, which carry the derivatives, by spline surfaces that are halved until the error is below 1e-11 of the length of the path; OCCT approximates the tube more coarsely, see the errors
    * - IGES, read (10 holes)
      - 1.60
      - reading the text and building the entities in Python, and the general checks of the kernel
    * - plate, holes together (1000 holes)
      - 1.49
      - intersections of plane and cylinder are searched and followed in general, with the distances of facet corners from the other surface; OCCT has closed formulas for pairs of simple surfaces
    * - mass properties, block rounded
      - 1.21
      - the integral itself, refined until it changes by less than the tolerance, and the triangles of all faces, to check the volume in a second way
    * - mass properties, torus with a skew hole
      - 1.20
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
      - 8.61 / 11.9
      - 4.98 / 5.84
      - 0.58
      - 5e-12
      - 3e-13
    * - 4
      - 95.3 / 97.2
      - 15.6 / 17.9
      - 0.16
      - 5e-12
      - 3e-13
    * - 16
      - 1362 / 1383
      - 95.8 / 97.6
      - 0.07
      - 6e-12
      - 3e-13
    * - 64
      - 22297 / 22302
      - 1175 / 1188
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
      - 146
      - 1.48
      - 5.75
      - 3.13
      - 125
    * - 4,407
      - 188
      - 1.86
      - 7.43
      - 3.67
      - 168
    * - 7,410
      - 316
      - 3.42
      - 13.9
      - 6.09
      - 310
    * - 16,204
      - 739
      - 10.7
      - 44.6
      - 14.1
      - 717

Repeating the measurements
--------------------------

``verification/speed/bench.sub`` builds one commit and runs everything on a node of a cluster; the head of ``bench.py`` lists the single steps. ``page.py`` then writes this page. All measured values, with those not shown here, are in ``verification/speed/results/asm-small.json``.
