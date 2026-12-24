.. Written by verification/speed/page.py from verification/speed/results/shared.json. Do not edit: change page.py or reasons.py and run it again.

Speed compared with OpenCASCADE
===============================

This page compares the running times of structCAD and OpenCASCADE (OCCT) for the operations that both have, and checks every result against a value that comes from neither. All numbers and figures are written by a program from one series of measurements; :doc:`12_occt` compares the two kernels in other respects.

.. note::

    Preliminary: these times were measured on a shared computer, where other programs were running (load average 14). The clock of the processor changes with the load, so short times in particular can be off.

Of the 137 cases that both kernels solve correctly, structCAD is faster in 48, OCCT in 82, and 7 differ by less than 10 %. The cases were chosen to cover the operations, not to be typical of a model, so these counts say less than the single lines.

.. figure:: fig_speed_ratios.png

    Time of structCAD divided by the time of OCCT, logarithmic. Of cases with several sizes only the largest is shown.

How it was measured
-------------------

- Each kernel runs in one process and one thread, on the same computer; the two series ran side by side on different cores.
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
      - AMD EPYC 9354P 32-Core Processor
    * - System
      - Linux-3.10.0-1160.119.1.el7.x86_64-x86_64-with-glibc2.17, 252 GB of memory
    * - structCAD
      - commit ``42cd1b3b7``, GCC: (GNU) 11.2.1; GCC: (GNU) 4.8.5, ``-std=gnu++17 -O2``
    * - OCCT
      - 8.0.1 (package novtk_h6e372de_101), GCC: (conda-forge gcc 15.3.0-4) 15.3.0; called through pythonocc 8.0.1.2
    * - Date
      - 2026-12-24 19:25, first version

OCCT is called from Python, which costs something for every call. The same OCCT cases written in C++ (``overhead.cpp``) show how much. It matters only for single primitives; structCAD is called from Python as well.

.. list-table::
    :header-rows: 1
    :widths: 46 18 18 18

    * - OCCT case, best time in ms
      - C++
      - Python
      - Python / C++
    * - box
      - 0.019
      - 0.024
      - 1.27
    * - cylinder
      - 0.008
      - 0.016
      - 2.02
    * - block - cylinder
      - 1.89
      - 1.76
      - 0.94
    * - plate, holes one by one (10 holes)
      - 24.4
      - 25.3
      - 1.03
    * - plate, holes together (10 holes)
      - 9.91
      - 10.0
      - 1.01
    * - mass properties, plate (10 holes)
      - 7.17
      - 7.14
      - 1.00
    * - plate, holes one by one (100 holes)
      - 999
      - 1008
      - 1.01
    * - plate, holes together (100 holes)
      - 96.4
      - 97.3
      - 1.01
    * - mass properties, plate (100 holes)
      - 68.4
      - 68.2
      - 1.00
    * - block, 12 edges rounded
      - 5.29
      - 5.52
      - 1.04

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
      - 2.1
      - 1000
      - 1000
    * - plate, holes together
      - 1.3
      - 1.3
      - 1000
      - 1000
    * - panel, stiffeners together
      - 1.9
      - 2.0
      - 1000
      - 1000
    * - pipe with branches, together
      - 1.1
      - 1.1
      - 1000
      - 1000
    * - row of cubes, general fuse
      - 1.2
      - 1.7
      - 1000
      - 1000
    * - hole rims rounded
      - 2.1
      - 2.0
      - 1000
      - 1000
    * - hole rims chamfered
      - 2.1
      - 1.0
      - 1000
      - 1000
    * - wing, loft
      - 1.0
      - 1.1
      - 320
      - 320
    * - star, extruded
      - 1.0
      - 1.0
      - 1000
      - 1000
    * - star, revolved
      - 1.0
      - 2.1
      - 1000
      - 1000
    * - interpolated spline
      - 1.0
      - 3.1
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
      - 1.2
      - 1.2
      - 1000
      - 1000
    * - STEP, write
      - 1.6
      - 1.0
      - 1000
      - 1000
    * - STEP, read
      - 1.6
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
      - 1.9
      - 1.1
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
      - 0.024 / 0.024
      - 0.068 / 0.069
      - 2.82
      - < 1e-14
      - < 1e-14
    * - cylinder
      - 0.016 / 0.017
      - 0.241 / 0.245
      - 15
      - < 1e-14
      - < 1e-14
    * - cone
      - 0.017 / 0.017
      - 0.273 / 0.278
      - 16
      - < 1e-14
      - < 1e-14
    * - sphere
      - 0.016 / 0.016
      - 0.429 / 0.438
      - 26
      - < 1e-14
      - < 1e-14
    * - torus
      - 0.015 / 0.016
      - 2.58 / 2.59
      - 169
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
      - 1.76 / 1.77
      - 1.86 / 1.88
      - 1.06
      - < 1e-14
      - < 1e-14
    * - box + box, one corner inside
      - 2.83 / 2.85
      - 0.226 / 0.229
      - 0.08
      - < 1e-14
      - < 1e-14
    * - box & sphere
      - 16.8 / 16.8
      - 4.47 / 4.50
      - 0.27
      - 1e-10
      - 2e-13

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
      - 29.1 / 30.3
      - 9.96 / 9.99
      - 0.34
      - 1e-10
      - < 1e-14
    * - torus - skew cylinder
      - 48.5 / 49.3
      - 15.4 / 15.5
      - 0.32
      - 9e-10
      - 2e-13
    * - cone - skew cylinder
      - 26.6 / 27.4
      - 8.02 / 8.04
      - 0.30
      - 7e-11
      - < 1e-14
    * - sphere - cylinder off the centre
      - 35.0 / 35.4
      - 7.84 / 7.86
      - 0.22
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
      - 7.49 / 7.52
      - 12.1 / 12.2
      - 1.62
      - 3e-10
      - 8e-13
    * - block + boss tangent to its sides
      - 3.57 / 3.59
      - 2.78 / 2.79
      - 0.78
      - < 1e-14
      - < 1e-14
    * - cylinder + sphere as its cap
      - 1.99 / 2.00
      - 4.03 / 4.05
      - 2.02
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
      - 1.07 / 1.09
      - 0.127 / 0.132
      - 0.12
      - < 1e-14
      - < 1e-14
    * - box + box, three common planes
      - 2.50 / 2.52
      - 0.278 / 0.285
      - 0.11
      - < 1e-14
      - < 1e-14
    * - identical boxes
      - 1.45 / 1.47
      - 0.251 / 0.259
      - 0.17
      - < 1e-14
      - < 1e-14
    * - cylinder + cylinder, stacked
      - 1.01 / 1.03
      - 3.23 / 3.25
      - 3.19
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
      - 25.3 / 25.3
      - 31.3 / 31.4
      - 1.24
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (100 holes)
      - 1008 / 1012
      - 1566 / 1651
      - 1.55
      - < 1e-14
      - 4e-14
    * - plate, holes one by one (400 holes)
      - 15784 / 15784
      - 26849 / 26849
      - 1.70
      - < 1e-14
      - 5e-13
    * - plate, holes one by one (1000 holes)
      - 119896 / 119896
      - 183514 / 183514
      - 1.53
      - 5e-14
      - 5e-13
    * - plate, holes together (10 holes)
      - 10.0 / 10.1
      - 16.7 / 16.8
      - 1.66
      - < 1e-14
      - < 1e-14
    * - plate, holes together (100 holes)
      - 97.3 / 97.6
      - 166 / 168
      - 1.70
      - < 1e-14
      - 4e-14
    * - plate, holes together (400 holes)
      - 465 / 466
      - 759 / 759
      - 1.63
      - < 1e-14
      - 6e-13
    * - plate, holes together (1000 holes)
      - 1542 / 1580
      - 2399 / 2400
      - 1.56
      - 5e-14
      - 6e-13
    * - panel, stiffeners together (10 stiffeners)
      - 7.11 / 7.23
      - 1.46 / 1.49
      - 0.21
      - < 1e-14
      - < 1e-14
    * - panel, stiffeners together (100 stiffeners)
      - 106 / 112
      - 24.2 / 25.3
      - 0.23
      - 3e-14
      - 2e-14
    * - panel, stiffeners together (400 stiffeners)
      - 980 / 982
      - 305 / 308
      - 0.31
      - 7e-14
      - 8e-14
    * - panel, stiffeners together (1000 stiffeners)
      - 5644 / 5653
      - 1919 / 1921
      - 0.34
      - 1e-13
      - 1e-13
    * - pipe with branches, together (10 branches)
      - 97.0 / 97.3
      - 32.9 / 33.0
      - 0.34
      - 1e-9
      - < 1e-14
    * - pipe with branches, together (100 branches)
      - 976 / 978
      - 302 / 302
      - 0.31
      - 2e-9
      - 9e-14
    * - pipe with branches, together (400 branches)
      - 4077 / 4095
      - 1266 / 1266
      - 0.31
      - 2e-9
      - 3e-13
    * - pipe with branches, together (1000 branches)
      - 11022 / 11022
      - 3567 / 3567
      - 0.32
      - 2e-9
      - 3e-13
    * - row of cubes, general fuse (10 cubes)
      - 5.78 / 5.84
      - 1.91 / 1.94
      - 0.33
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (100 cubes)
      - 62.4 / 65.9
      - 22.9 / 23.8
      - 0.37
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (400 cubes)
      - 320 / 338
      - 147 / 153
      - 0.46
      - 2e-14
      - < 1e-14
    * - row of cubes, general fuse (1000 cubes)
      - 955 / 1005
      - 693 / 694
      - 0.73
      - 6e-14
      - 3e-14
    * - wing - 3 holes
      - 58.9 / 59.2
      - 351 / 353
      - 5.95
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
      - 5.52 / 5.57
      - 40.2 / 40.3
      - 7.29
      - 2e-14
      - 1e-14
    * - crossing cylinders, joint rounded
      - 5.42 / 5.45
      - 56.4 / 56.6
      - 10
      - 9e-7
      - 2e-12
    * - hole rims rounded (10 holes)
      - 4.19 / 4.26
      - 98.2 / 98.4
      - 23
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (100 holes)
      - 107 / 108
      - 2195 / 2213
      - 20
      - < 1e-14
      - 3e-14
    * - hole rims rounded (400 holes)
      - 1404 / 1421
      - 27587 / 27587
      - 20
      - < 1e-14
      - 1e-13
    * - hole rims rounded (1000 holes)
      - 9310 / 9310
      - 177985 / 177985
      - 19
      - 4e-14
      - 1e-13
    * - block, 4 edges chamfered
      - 1.45 / 1.47
      - 0.961 / 0.973
      - 0.66
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (10 holes)
      - 3.59 / 3.62
      - 14.6 / 14.6
      - 4.06
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (100 holes)
      - 101 / 102
      - 143 / 144
      - 1.42
      - < 1e-14
      - 2e-14
    * - hole rims chamfered (400 holes)
      - 1369 / 1383
      - 584 / 585
      - 0.43
      - 3e-14
      - 4e-13
    * - hole rims chamfered (1000 holes)
      - 9189 / 9189
      - 1522 / 1532
      - 0.17
      - 7e-14
      - 2e-13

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
      - 0.263 / 0.270
      - 0.085 / 0.087
      - 0.32
      - < 1e-14
      - < 1e-14
    * - cylinder, wall drafted
      - 0.168 / 0.171
      - 3.68 / 3.69
      - 22
      - < 1e-14
      - < 1e-14
    * - block with a hole, offset
      - 2.13 / 2.15
      - 0.820 / 0.826
      - 0.38
      - < 1e-14
      - < 1e-14
    * - wing, offset inwards
      - refused
      - 51.8 / 51.9
      -
      -
      - 5e-13
    * - box, open at the top
      - 2.55 / 2.58
      - 0.093 / 0.096
      - 0.04
      - < 1e-14
      - < 1e-14
    * - cylinder, open at the top
      - 0.849 / 0.859
      - 0.729 / 0.739
      - 0.86
      - < 1e-14
      - < 1e-14
    * - wing, hollow, open at the tip
      - 340 / 341 **wrong**
      - 845 / 845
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
      - 2.59 / 2.61
      - 18.0 / 18.1
      - 6.96
      - 5e-14
      - < 1e-14
    * - wing, loft (20 sections)
      - 6.29 / 6.32
      - 66.4 / 66.7
      - 11
      - 5e-14
      - < 1e-14
    * - wing, loft (80 sections)
      - 20.7 / 20.8
      - 286 / 286
      - 14
      - 5e-14
      - < 1e-14
    * - wing, loft (320 sections)
      - 79.5 / 80.5
      - 1284 / 1284
      - 16
      - 5e-14
      - < 1e-14
    * - frustum, ruled loft
      - 0.416 / 0.424
      - 0.634 / 0.645
      - 1.52
      - < 1e-14
      - 1e-14
    * - pipe with a bend
      - 0.577 / 0.587
      - 1.34 / 1.35
      - 2.33
      - < 1e-14
      - < 1e-14
    * - tube along a spline
      - 1.59 / 1.59
      - 23.7 / 23.9
      - 15
      - 1e-6
      - 7e-14
    * - spring, 5 turns
      - 15.0 / 15.0
      - 94.5 / 94.7
      - 6.29
      - 2e-6
      - 2e-13
    * - star, extruded (10 corners)
      - 0.210 / 0.216
      - 0.092 / 0.096
      - 0.44
      - < 1e-14
      - < 1e-14
    * - star, extruded (100 corners)
      - 1.64 / 1.69
      - 0.863 / 0.880
      - 0.53
      - < 1e-14
      - < 1e-14
    * - star, extruded (400 corners)
      - 6.41 / 6.74
      - 3.47 / 3.54
      - 0.54
      - < 1e-14
      - < 1e-14
    * - star, extruded (1000 corners)
      - 16.1 / 16.8
      - 9.07 / 9.31
      - 0.56
      - 2e-14
      - 2e-14
    * - star, revolved (10 corners)
      - 0.531 / 0.540
      - 1.94 / 1.95
      - 3.65
      - < 1e-14
      - < 1e-14
    * - star, revolved (100 corners)
      - 4.59 / 4.66
      - 18.2 / 18.3
      - 3.97
      - < 1e-14
      - < 1e-14
    * - star, revolved (400 corners)
      - 18.2 / 18.5
      - 70.1 / 70.7
      - 3.86
      - 1e-5
      - < 1e-14
    * - star, revolved (1000 corners)
      - 46.2 / 46.8
      - 483 / 484
      - 10
      - 7e-7
      - < 1e-14
    * - interpolated spline (10 points)
      - 0.047 / 0.049
      - 0.024 / 0.025
      - 0.50
      - < 1e-14
      - < 1e-14
    * - interpolated spline (100 points)
      - 0.346 / 0.351
      - 0.731 / 0.745
      - 2.11
      - < 1e-14
      - < 1e-14
    * - interpolated spline (400 points)
      - 1.35 / 1.36
      - 25.9 / 26.0
      - 19
      - < 1e-14
      - < 1e-14
    * - interpolated spline (1000 points)
      - 3.35 / 3.38
      - 455 / 455
      - 136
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
      - 6.66 / 6.68
      - 63.7 / 63.8
      - 9.57
      - 2e-10
      - 5e-14
    * - mass properties, joint rounded
      - 14.1 / 14.1
      - 14.2 / 14.3
      - 1.01
      - 9e-7
      - 2e-12
    * - mass properties, block rounded
      - 2.38 / 2.39
      - 3.31 / 3.34
      - 1.39
      - 2e-14
      - 1e-14
    * - mass properties, wing
      - 7.15 / 7.17
      - 23.3 / 23.4
      - 3.26
      - < 1e-14
      - < 1e-14
    * - mass properties, wing with 3 holes
      - 44.3 / 44.6
      - 254 / 257
      - 5.74
      - 5e-10
      - 1e-14
    * - mass properties, plate (10 holes)
      - 7.14 / 7.18
      - 1.82 / 1.84
      - 0.25
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 68.2 / 68.3
      - 17.6 / 18.0
      - 0.26
      - < 1e-14
      - 1e-14
    * - mass properties, plate (400 holes)
      - 273 / 273
      - 72.3 / 73.9
      - 0.27
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 683 / 685
      - 186 / 195
      - 0.27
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
      - 3.99 / 4.01
      - 63.7 / 63.8
      - 4e-6
    * - mass properties, joint rounded
      - 17.7 / 17.8
      - 14.2 / 14.3
      - 1e-6
    * - mass properties, block rounded
      - 2.31 / 2.32
      - 3.31 / 3.34
      - < 1e-14
    * - mass properties, wing
      - 0.418 / 0.426
      - 23.3 / 23.4
      - 2e-1
    * - mass properties, wing with 3 holes
      - 5.62 / 5.65
      - 254 / 257
      - 8e-2
    * - mass properties, plate (10 holes)
      - 1.09 / 1.11
      - 1.82 / 1.84
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 10.1 / 10.1
      - 17.6 / 18.0
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 40.7 / 40.7
      - 72.3 / 73.9
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 103 / 103
      - 186 / 195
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
      - 0.470 / 0.482
      - 0.503 / 0.513
      - 1.07
      - < 1e-14
      - < 1e-14
    * - torus and sphere, distance
      - 0.806 / 0.814
      - 1.40 / 1.43
      - 1.73
      - 1e-14
      - < 1e-14
    * - wing and sphere, distance
      - 3.11 / 3.16
      - 14.6 / 14.7
      - 4.70
      - < 1e-14
      - < 1e-14
    * - plate with 100 holes and sphere, distance
      - 8.95 / 8.99
      - 23.4 / 24.0
      - 2.62
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (10 points)
      - 0.906 / 0.952
      - 1.25 / 1.26
      - 1.38
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (100 points)
      - 8.69 / 8.75
      - 2.74 / 2.76
      - 0.32
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (400 points)
      - 34.7 / 34.9
      - 7.38 / 7.42
      - 0.21
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (1000 points)
      - 86.3 / 87.2
      - 16.3 / 16.4
      - 0.19
      - 2e-14
      - 3e-14
    * - points in a plate with 100 holes (10 points)
      - 5.04 / 5.16
      - 7.30 / 7.52
      - 1.45
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (100 points)
      - 18.3 / 18.6
      - 72.6 / 73.2
      - 3.96
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (400 points)
      - 60.3 / 61.5
      - 283 / 285
      - 4.69
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (1000 points)
      - 144 / 148
      - 704 / 706
      - 4.88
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
      - 6.34 / 6.39
      - 4.76 / 4.81
      - 0.75
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (100 holes)
      - 47.7 / 48.0
      - 46.0 / 46.5
      - 0.97
      - < 1e-14
      - 6e-14
    * - plate cut by a plane (400 holes)
      - 219 / 221
      - 212 / 213
      - 0.97
      - 1e-14
      - 7e-13
    * - plate cut by a plane (1000 holes)
      - 688 / 701
      - 608 / 609
      - 0.88
      - 1e-14
      - 4e-14
    * - torus cut by a plane
      - 1.17 / 1.17
      - 3.25 / 3.26
      - 2.79
      - < 1e-14
      - < 1e-14
    * - wing cut by a plane
      - 21.4 / 22.2
      - 4.14 / 4.16
      - 0.19
      - 6e-8
      - < 1e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - plate cut by a plane (10 holes)
      - 4.52 / 4.55
    * - plate cut by a plane (100 holes)
      - 35.6 / 35.7
    * - plate cut by a plane (400 holes)
      - 145 / 146
    * - plate cut by a plane (1000 holes)
      - 400 / 405
    * - torus cut by a plane
      - 0.910 / 0.916
    * - wing cut by a plane
      - 49.3 / 49.8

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
      - 3.07 / 3.12
      - 147 / 147
      - 48
      - < 1e-14
      - < 1e-14
    * - STEP, write (100 holes)
      - 24.5 / 24.7
      - 1468 / 1468
      - 60
      - < 1e-14
      - 4e-14
    * - STEP, write (400 holes)
      - 157 / 160
      - 5892 / 5945
      - 38
      - < 1e-14
      - 2e-9
    * - STEP, write (1000 holes)
      - 711 / 717
      - 14880 / 14880
      - 21
      - 4e-14
      - 2e-9
    * - STEP, write, wing with 3 holes
      - 3.99 / 4.08
      - 57.5 / 57.6
      - 14
      - 6e-10
      - 3e-12
    * - STEP, read (10 holes)
      - 9.06 / 9.10
      - 19.7 / 19.9
      - 2.17
      - < 1e-14
      - < 1e-14
    * - STEP, read (100 holes)
      - 77.8 / 78.2
      - 154 / 156
      - 1.98
      - < 1e-14
      - 4e-14
    * - STEP, read (400 holes)
      - 472 / 477
      - 616 / 618
      - 1.31
      - < 1e-14
      - 2e-13
    * - STEP, read (1000 holes)
      - 2114 / 2163
      - 1553 / 1557
      - 0.73
      - 4e-14
      - 5e-13
    * - STEP, read, wing with 3 holes
      - 11.9 / 12.0
      - 322 / 322
      - 27
      - 6e-10
      - 3e-13
    * - IGES, write (10 holes)
      - 1.72 / 1.76
      - 155 / 155
      - 90
      - < 1e-14
      - < 1e-14
    * - IGES, write (100 holes)
      - 11.8 / 12.1
      - 1530 / 1531
      - 129
      - < 1e-14
      - 4e-14
    * - IGES, write (400 holes)
      - 48.4 / 48.6
      - 6126 / 6132
      - 126
      - < 1e-14
      - 2e-9
    * - IGES, write (1000 holes)
      - 133 / 137
      - 15429 / 15429
      - 116
      - 4e-14
      - 2e-9
    * - IGES, write, wing with 3 holes
      - 2.83 / 2.87
      - 62.6 / 64.2
      - 22
      - 1e-9
      - 2e-11
    * - IGES, read (10 holes)
      - 7.51 / 7.56
      - 28.7 / 28.9
      - 3.83
      - < 1e-14
      - < 1e-14
    * - IGES, read (100 holes)
      - 68.1 / 68.6
      - 228 / 230
      - 3.34
      - < 1e-14
      - 4e-14
    * - IGES, read (400 holes)
      - 456 / 457
      - 896 / 905
      - 1.97
      - < 1e-14
      - 2e-13
    * - IGES, read (1000 holes)
      - 2190 / 2194
      - 2232 / 2238
      - 1.02
      - 4e-14
      - 5e-13
    * - IGES, read, wing with 3 holes
      - 9.76 / 9.84
      - 406 / 406
      - 42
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
      - 353
    * - STEP, write (100 holes)
      - 394
      - 3,535
    * - STEP, write (400 holes)
      - 1,588
      - 14,393
    * - STEP, write (1000 holes)
      - 3,985
      - 36,361
    * - STEP, write, wing with 3 holes
      - 108
      - 240
    * - IGES, write (10 holes)
      - 57
      - 362
    * - IGES, write (100 holes)
      - 447
      - 3,512
    * - IGES, write (400 holes)
      - 1,749
      - 14,117
    * - IGES, write (1000 holes)
      - 4,364
      - 35,335
    * - IGES, write, wing with 3 holes
      - 86
      - 256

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
      - 19.0 / 19.1
      - 60.6 / 60.8
      - 3.19
      - 9e-3
      - 2e-2
    * - triangles, torus (deflection 0.01)
      - 45.6 / 46.6
      - 266 / 267
      - 5.84
      - 5e-3
      - 4e-3
    * - triangles, torus (deflection 0.002)
      - 289 / 293
      - 1369 / 1369
      - 4.74
      - 1e-3
      - 8e-4
    * - triangles, torus (deflection 0.0005)
      - 3169 / 3173
      - 18418 / 18418
      - 5.81
      - 3e-4
      - 2e-4
    * - triangles, plate (10 holes)
      - 9.62 / 9.68
      - 84.6 / 85.1
      - 8.80
      - 2e-3
      - 3e-3
    * - triangles, plate (100 holes)
      - 162 / 163
      - 3851 / 3865
      - 24
      - 2e-3
      - 3e-3
    * - triangles, plate (400 holes)
      - 1675 / 1696
      - 23998 / 23998
      - 14
      - 2e-3
      - 3e-3
    * - triangles, plate (1000 holes)
      - 9300 / 9300
      - 67380 / 67380
      - 7.24
      - 2e-3
      - 3e-3
    * - triangles, wing with 3 holes
      - 127 / 128
      - 13060 / 13060
      - 103
      - 7e-3
      - 2e-3
    * - triangles, block rounded
      - 4.00 / 4.06
      - 111 / 111
      - 28
      - 6e-4
      - 1e-3

The number of triangles differs, because structCAD makes them with its finite element mesher:

.. list-table::
    :header-rows: 1
    :widths: 50 25 25

    * - Case
      - Triangles, OCCT
      - Triangles, structCAD
    * - triangles, torus (deflection 0.05)
      - 4,032
      - 3,520
    * - triangles, torus (deflection 0.01)
      - 9,330
      - 10,176
    * - triangles, torus (deflection 0.002)
      - 36,442
      - 49,368
    * - triangles, torus (deflection 0.0005)
      - 134,270
      - 197,210
    * - triangles, plate (10 holes)
      - 1,492
      - 4,460
    * - triangles, plate (100 holes)
      - 14,812
      - 46,494
    * - triangles, plate (400 holes)
      - 59,212
      - 182,880
    * - triangles, plate (1000 holes)
      - 148,012
      - 443,526
    * - triangles, wing with 3 holes
      - 14,150
      - 45,714
    * - triangles, block rounded
      - 1,060
      - 7,540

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
      - 169
      - triangulating the new faces, which structCAD does at once to orient the solid and to search intersections later; OCCT builds only the faces, and triangulates when asked
    * - interpolated spline (1000 points)
      - 136
      - the equations are solved with a full matrix, whose inverse is stored for the derivatives; OCCT uses that the matrix has a narrow band
    * - IGES, write (100 holes)
      - 129
      - circles that come from a Boolean are kept as the intersection of two surfaces, and the writer fits a spline to each of them in Python; OCCT stores and writes circles, so its files are also smaller
    * - triangles, wing with 3 holes
      - 103
      - the finite element mesher, which aims at well-shaped triangles instead of few and starts again until the deflection is kept
    * - STEP, write (100 holes)
      - 60
      - circles that come from a Boolean are kept as the intersection of two surfaces, and the writer fits a spline to each of them in Python; OCCT stores and writes circles, so its files are also smaller
    * - IGES, read, wing with 3 holes
      - 42
      - the volume inside the coarse facets is too uncertain to orient the solid, so the exact volume is integrated for that; evaluating the spline surfaces takes most of it. The reader in Python takes the smaller part
    * - triangles, block rounded
      - 28
      - the finite element mesher, which aims at well-shaped triangles instead of few and starts again until the deflection is kept
    * - STEP, read, wing with 3 holes
      - 27
      - the volume inside the coarse facets is too uncertain to orient the solid, so the exact volume is integrated for that; evaluating the spline surfaces takes most of it. The reader in Python takes the smaller part
    * - sphere
      - 26
      - triangulating the new faces, which structCAD does at once to orient the solid and to search intersections later; OCCT builds only the faces, and triangulates when asked
    * - triangles, plate (100 holes)
      - 24
      - the finite element mesher, which aims at well-shaped triangles instead of few
    * - hole rims rounded (10 holes)
      - 23
      - the fillets are subtracted as solids in one Boolean operation, and each of these solids is made by a revolution; OCCT replaces the edges directly
    * - IGES, write, wing with 3 holes
      - 22
      - the writer fits a spline to every intersection curve, in Python; OCCT stored such splines when it made the Boolean
    * - cylinder, wall drafted
      - 22
      - the check that the drafted walls do not run into each other, which sums the solid angle of all facets at sample points on both sides of the walls
    * - cone
      - 16
      - triangulating the new faces, which structCAD does at once to orient the solid and to search intersections later; OCCT builds only the faces, and triangulates when asked
    * - wing, loft (320 sections)
      - 16
      - the volume inside the coarse facets is too uncertain to orient the solid, so the exact volume is integrated for that; evaluating the spline surfaces takes most of it
    * - tube along a spline
      - 15
      - the exact volume, integrated to orient the solid, and projections on the new spline surfaces; OCCT approximates the tube more coarsely, see the errors
    * - cylinder
      - 15
      - triangulating the new faces, which structCAD does at once to orient the solid and to search intersections later; OCCT builds only the faces, and triangulates when asked
    * - STEP, write, wing with 3 holes
      - 14
      - the writer fits a spline to every intersection curve, in Python; OCCT stored such splines when it made the Boolean
    * - star, revolved (1000 corners)
      - 10
      - triangulating the new faces, which structCAD does at once to orient the solid and to search intersections later; OCCT builds only the faces, and triangulates when asked. For many small faces the exact volume is integrated as well
    * - crossing cylinders, joint rounded
      - 10
      - triangulating the faces of the result, more than solving for the path of the rolling ball. The fillet of OCCT is approximated more coarsely, see the errors
    * - mass properties, torus with a skew hole
      - 9.57
      - more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges
    * - block, 12 edges rounded
      - 7.29
      - the fillets are subtracted as solids in one Boolean operation, which takes nearly all of the time; OCCT replaces the edges directly
    * - spring, 5 turns
      - 6.29
      - the exact volume, integrated to orient the solid, and projections on the new spline surfaces; OCCT approximates the tube more coarsely, see the errors
    * - wing - 3 holes
      - 5.95
      - signed distances of facet corners from the spline surface, each one a search for the closest point, before the intersection is followed
    * - triangles, torus (deflection 0.01)
      - 5.84
      - the finite element mesher, which aims at well-shaped triangles instead of few and starts again until the deflection is kept
    * - mass properties, wing with 3 holes
      - 5.74
      - more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges
    * - points in a plate with 100 holes (1000 points)
      - 4.88
      - the solid angle of all facets is summed for every point; OCCT follows one line through a tree of boxes
    * - wing and sphere, distance
      - 4.70
      - dividing pairs of triangles until the lower bound proves that no nearer points exist; OCCT gives no bound
    * - hole rims chamfered (10 holes)
      - 4.06
      - solving the contact points of the chamfer along the rim, as for a general edge; OCCT knows the cone
    * - IGES, read (10 holes)
      - 3.83
      - the reader, which is written in Python; the kernel takes the smaller part
    * - mass properties, wing
      - 3.26
      - more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges
    * - cylinder + cylinder, stacked
      - 3.19
      - comparing the coincident circles by closest points along both of them, as for general curves
    * - box
      - 2.82
      - the recipe, the expressions of the coordinates and the Python interface; OCCT stores numbers
    * - torus cut by a plane
      - 2.79
      - the intersection curves are searched and followed in general; OCCT has a formula for the circles
    * - plate with 100 holes and sphere, distance
      - 2.62
      - preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result
    * - pipe with a bend
      - 2.33
      - triangulating the new faces, which structCAD does at once to orient the solid and to search intersections later; OCCT builds only the faces, and triangulates when asked
    * - STEP, read (10 holes)
      - 2.17
      - the reader, which is written in Python; the kernel takes the smaller part
    * - cylinder + sphere as its cap
      - 2.02
      - comparing the coincident circles by closest points along both of them, as for general curves
    * - torus and sphere, distance
      - 1.73
      - preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result
    * - plate, holes together (100 holes)
      - 1.70
      - intersections of plane and cylinder are searched and followed in general, with the distances of facet corners from the other surface; OCCT has closed formulas for pairs of simple surfaces
    * - plate, holes one by one (400 holes)
      - 1.70
      - intersections of plane and cylinder are searched and followed in general, with the distances of facet corners from the other surface; OCCT has closed formulas for pairs of simple surfaces. In both kernels every cut goes through all faces again
    * - equal cylinders, crossing
      - 1.62
      - following the two intersection curves point by point through the places where the cylinders are tangent
    * - frustum, ruled loft
      - 1.52
      - triangulating the new faces, which structCAD does at once to orient the solid and to search intersections later; OCCT builds only the faces, and triangulates when asked
    * - mass properties, block rounded
      - 1.39
      - more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges
    * - points to a torus, distances (10 points)
      - 1.38
      - preparing the search: bounds of the deviation and trees of boxes for all facets, made again for every call; the bounds prove the result. For many points this is done once, and structCAD is faster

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
      - 5.72 / 5.75
      - 5.45 / 5.48
      - 0.95
      - 5e-12
      - 3e-13
    * - 4
      - 62.4 / 62.5
      - 18.4 / 18.5
      - 0.29
      - 5e-12
      - 3e-13
    * - 16
      - 881 / 881
      - 104 / 105
      - 0.12
      - 6e-12
      - 3e-13
    * - 64
      - 13776 / 13776
      - 1241 / 1244
      - 0.09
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
      - 101
      - 1.21
      - 4.33
      - 1.96
      - 87.4
    * - 5,674
      - 140
      - 1.66
      - 6.41
      - 2.71
      - 128
    * - 11,885
      - 308
      - 4.34
      - 18.7
      - 6.00
      - 308
    * - 27,642
      - 744
      - 13.5
      - 63.5
      - 16.5
      - 743

Repeating the measurements
--------------------------

``verification/speed/bench.sub`` builds one commit and runs everything on a node of a cluster; the head of ``bench.py`` lists the single steps. ``page.py`` then writes this page. All measured values, with those not shown here, are in ``verification/speed/results/shared.json``.
