.. Written by verification/speed/page.py from verification/speed/results/asm-small.json. Do not edit: change page.py or reasons.py and run it again.

Speed compared with OpenCASCADE
===============================

This page compares the running times of structCAD and OpenCASCADE (OCCT) for the operations that both have, and checks every result against a value that comes from neither. All numbers and figures are written by a program from one series of measurements; :doc:`12_occt` compares the two kernels in other respects.

Of the 171 cases that both kernels solve correctly, structCAD is faster in 152, OCCT in 12, and 7 differ by less than 10 %. The cases were chosen to cover the operations, not to be typical of a model, so these counts say less than the single lines.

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
      - commit ``79bda0e0b``, GCC: (GNU) 11.2.1; GCC: (GNU) 4.8.5, ``-O2 -fno-math-errno -ffp-contract=off -std=gnu++17 -fPIC -fvisibility=hidden -flto=auto -fno-fat-lto-objects``
    * - OCCT
      - 8.0.1 (package novtk_h6e372de_101), GCC: (conda-forge gcc 15.3.0-4) 15.3.0; called through pythonocc 8.0.1.2
    * - Date
      - 2026-12-26 08:07, one node of queue asm-small

OCCT is called from Python, which costs something for every call. The same OCCT cases written in C++ (``overhead.cpp``) show how much. It matters only for single primitives; structCAD is called from Python as well.

.. list-table::
    :header-rows: 1
    :widths: 46 18 18 18

    * - OCCT case, best time in ms
      - C++
      - Python
      - Python / C++
    * - box
      - 0.032
      - 0.041
      - 1.26
    * - cylinder
      - 0.013
      - 0.026
      - 2.08
    * - block - cylinder
      - 2.37
      - 2.39
      - 1.01
    * - plate, holes one by one (10 holes)
      - 33.8
      - 34.2
      - 1.01
    * - plate, holes together (10 holes)
      - 14.1
      - 14.1
      - 1.00
    * - mass properties, plate (10 holes)
      - 9.26
      - 9.27
      - 1.00
    * - plate, holes one by one (100 holes)
      - 1417
      - 1411
      - 1.00
    * - plate, holes together (100 holes)
      - 138
      - 140
      - 1.01
    * - mass properties, plate (100 holes)
      - 87.9
      - 87.8
      - 1.00
    * - block, 12 edges rounded
      - 7.91
      - 8.10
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
      - 1.5
      - 1000
      - 1000
    * - plate, holes together
      - 1.7
      - 1.0
      - 3000
      - 3000
    * - panel, stiffeners together
      - 2.1
      - 1.2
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
      - 1.0
      - 1.0
      - 1000
      - 1000
    * - mass properties, plate
      - 1.0
      - 1.1
      - 3000
      - 3000
    * - points to a torus, distances
      - 1.0
      - 0.9
      - 1000
      - 1000
    * - points in a plate with 100 holes
      - 1.0
      - 0.9
      - 1000
      - 1000
    * - plate cut by a plane
      - 1.3
      - 1.1
      - 1000
      - 1000
    * - STEP, write
      - 1.9
      - 1.1
      - 3000
      - 3000
    * - STEP, read
      - 1.9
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
      - 1.7
      - 1.1
      - 3000
      - 3000
    * - panel with n stiffeners, other thickness
      - 2.1
      - 1.1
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
      - 1.8
      - 1.1
      - 3000
      - 3000
    * - triangles, plate
      - 1.7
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
      - 0.041 / 0.041
      - 0.033 / 0.033
      - 0.80
      - < 1e-14
      - < 1e-14
    * - cylinder
      - 0.026 / 0.026
      - 0.020 / 0.020
      - 0.77
      - < 1e-14
      - < 1e-14
    * - cone
      - 0.026 / 0.027
      - 0.016 / 0.017
      - 0.62
      - < 1e-14
      - < 1e-14
    * - sphere
      - 0.025 / 0.026
      - 0.013 / 0.013
      - 0.50
      - < 1e-14
      - < 1e-14
    * - torus
      - 0.023 / 0.024
      - 0.014 / 0.015
      - 0.61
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
      - 2.39 / 2.40
      - 1.26 / 1.27
      - 0.53
      - < 1e-14
      - < 1e-14
    * - box + box, one corner inside
      - 3.92 / 3.93
      - 0.328 / 0.330
      - 0.08
      - < 1e-14
      - < 1e-14
    * - box & sphere
      - 20.4 / 20.4
      - 3.44 / 3.48
      - 0.17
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
      - 38.6 / 38.7
      - 3.35 / 3.36
      - 0.09
      - 1e-10
      - < 1e-14
    * - torus - skew cylinder
      - 59.0 / 59.0
      - 10.7 / 10.7
      - 0.18
      - 9e-10
      - 2e-13
    * - cone - skew cylinder
      - 33.9 / 33.9
      - 2.96 / 3.07
      - 0.09
      - 7e-11
      - < 1e-14
    * - sphere - cylinder off the centre
      - 43.1 / 43.2
      - 3.38 / 3.48
      - 0.08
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
      - 9.35 / 9.37
      - 4.57 / 4.59
      - 0.49
      - 3e-10
      - < 1e-14
    * - block + boss tangent to its sides
      - 4.85 / 4.86
      - 1.46 / 1.53
      - 0.30
      - < 1e-14
      - < 1e-14
    * - cylinder + sphere as its cap
      - 2.68 / 2.68
      - 2.20 / 2.29
      - 0.82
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
      - 1.57 / 1.58
      - 0.198 / 0.200
      - 0.13
      - < 1e-14
      - < 1e-14
    * - box + box, three common planes
      - 3.63 / 3.64
      - 0.371 / 0.375
      - 0.10
      - < 1e-14
      - < 1e-14
    * - identical boxes
      - 2.16 / 2.17
      - 0.342 / 0.345
      - 0.16
      - < 1e-14
      - < 1e-14
    * - cylinder + cylinder, stacked
      - 1.37 / 1.38
      - 1.41 / 1.51
      - 1.03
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
      - 34.2 / 34.2
      - 14.0 / 14.0
      - 0.41
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (100 holes)
      - 1411 / 1417
      - 137 / 137
      - 0.10
      - < 1e-14
      - 4e-14
    * - plate, holes one by one (400 holes)
      - 22504 / 22559
      - 746 / 750
      - 0.03
      - < 1e-14
      - 5e-13
    * - plate, holes one by one (1000 holes)
      - 164733 / 164733
      - 2875 / 2899
      - 0.02
      - 5e-14
      - 5e-13
    * - plate, holes together (10 holes)
      - 14.1 / 14.1
      - 9.73 / 9.78
      - 0.69
      - < 1e-14
      - < 1e-14
    * - plate, holes together (100 holes)
      - 140 / 140
      - 94.6 / 95.5
      - 0.68
      - < 1e-14
      - 4e-14
    * - plate, holes together (400 holes)
      - 694 / 701
      - 393 / 404
      - 0.57
      - < 1e-14
      - 4e-13
    * - plate, holes together (1000 holes)
      - 2462 / 2503
      - 1022 / 1042
      - 0.42
      - 5e-14
      - 6e-13
    * - plate, holes together (3000 holes)
      - 15206 / 15902
      - 3201 / 3318
      - 0.21
      - 2e-13
      - 8e-13
    * - panel, stiffeners together (10 stiffeners)
      - 10.9 / 11.1
      - 1.63 / 1.66
      - 0.15
      - < 1e-14
      - < 1e-14
    * - panel, stiffeners together (100 stiffeners)
      - 175 / 181
      - 16.0 / 16.4
      - 0.09
      - 3e-14
      - 2e-14
    * - panel, stiffeners together (400 stiffeners)
      - 1799 / 1804
      - 70.8 / 80.3
      - 0.04
      - 7e-14
      - 8e-14
    * - panel, stiffeners together (1000 stiffeners)
      - 10450 / 10609
      - 207 / 223
      - 0.02
      - 1e-13
      - 1e-13
    * - panel, stiffeners together (3000 stiffeners)
      - 103294 / 103294
      - 754 / 769
      - 0.01
      - 8e-14
      - 9e-13
    * - pipe with branches, together (10 branches)
      - 128 / 128
      - 12.7 / 12.7
      - 0.10
      - 1e-9
      - < 1e-14
    * - pipe with branches, together (100 branches)
      - 1299 / 1300
      - 118 / 119
      - 0.09
      - 2e-9
      - 7e-14
    * - pipe with branches, together (400 branches)
      - 5493 / 5537
      - 484 / 490
      - 0.09
      - 2e-9
      - 8e-14
    * - pipe with branches, together (1000 branches)
      - 15230 / 15262
      - 1244 / 1253
      - 0.08
      - 2e-9
      - 4e-13
    * - row of cubes, general fuse (10 cubes)
      - 8.87 / 8.95
      - 2.09 / 2.11
      - 0.24
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (100 cubes)
      - 98.7 / 106
      - 20.5 / 21.1
      - 0.21
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (400 cubes)
      - 489 / 534
      - 91.4 / 102
      - 0.19
      - 2e-14
      - < 1e-14
    * - row of cubes, general fuse (1000 cubes)
      - 1498 / 1559
      - 251 / 298
      - 0.17
      - 6e-14
      - 3e-14
    * - wing - 3 holes
      - 76.1 / 76.2
      - 23.6 / 23.8
      - 0.31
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
      - 8.10 / 8.12
      - 0.251 / 0.254
      - 0.03
      - 2e-14
      - < 1e-14
    * - crossing cylinders, joint rounded
      - 7.33 / 7.35
      - 5.93 / 6.00
      - 0.81
      - 9e-7
      - < 1e-14
    * - hole rims rounded (10 holes)
      - 5.98 / 6.01
      - 1.04 / 1.05
      - 0.17
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (100 holes)
      - 158 / 159
      - 11.2 / 11.4
      - 0.07
      - < 1e-14
      - 3e-14
    * - hole rims rounded (400 holes)
      - 2181 / 2201
      - 56.1 / 58.1
      - 0.03
      - < 1e-14
      - 1e-13
    * - hole rims rounded (1000 holes)
      - 16336 / 16554
      - 173 / 188
      - 0.01
      - 4e-14
      - 1e-13
    * - block, 4 edges chamfered
      - 2.21 / 2.22
      - 0.112 / 0.114
      - 0.05
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (10 holes)
      - 5.18 / 5.22
      - 0.972 / 0.980
      - 0.19
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (100 holes)
      - 152 / 153
      - 10.3 / 10.5
      - 0.07
      - < 1e-14
      - 3e-14
    * - hole rims chamfered (400 holes)
      - 2163 / 2186
      - 53.2 / 53.8
      - 0.02
      - 3e-14
      - 2e-13
    * - hole rims chamfered (1000 holes)
      - 16257 / 16446
      - 166 / 176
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
      - 0.396 / 0.403
      - 0.155 / 0.157
      - 0.39
      - < 1e-14
      - < 1e-14
    * - cylinder, wall drafted
      - 0.242 / 0.246
      - 0.783 / 0.845
      - 3.23
      - < 1e-14
      - < 1e-14
    * - block with a hole, offset
      - 2.92 / 2.93
      - 0.885 / 0.889
      - 0.30
      - < 1e-14
      - < 1e-14
    * - wing, offset inwards
      - refused
      - 22.4 / 22.6
      -
      -
      - 5e-13
    * - box, open at the top
      - 3.64 / 3.66
      - 0.234 / 0.238
      - 0.06
      - < 1e-14
      - < 1e-14
    * - cylinder, open at the top
      - 1.10 / 1.10
      - 0.921 / 1.05
      - 0.83
      - < 1e-14
      - < 1e-14
    * - wing, hollow, open at the tip
      - 422 / 423 **wrong**
      - 20.9 / 21.0
      -
      - 3e+01
      - 1e-11

Typical blends, shells and offsets
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
    :header-rows: 1
    :widths: 34 19 19 8 10 10

    * - Case
      - OCCT
      - structCAD
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - pocket larger floor
      - 11.2 / 11.2
      - 50.7 / 51.5
      - 4.53
      -
      -
    * - pocket ball corners
      - 6.14 / 6.15
      - 0.500 / 0.505
      - 0.08
      - < 1e-14
      - < 1e-14
    * - pocket two levels flush
      - 23.2 / 23.3
      - 4.95 / 5.05
      - 0.21
      -
      -
    * - corner three radii
      - 3.73 / 3.74
      - 13.6 / 13.9
      - 3.65
      -
      -
    * - corner four
      - 21.7 / 21.7
      - 19.9 / 20.1
      - 0.91
      -
      -
    * - corner four three
      - 18.1 / 18.2
      - 6.28 / 6.29
      - 0.35
      - 8e-6
      - 1e-8
    * - corner five three
      - 31.3 / 31.4
      - 6.57 / 6.62
      - 0.21
      - 3e-6
      - 1e-9
    * - corner six two radii
      - 32.7 / 32.8
      - 34.9 / 36.3
      - 1.07
      -
      -
    * - boss tangent to side
      - refused
      - refused
      -
      -
      -
    * - boss half in wall
      - 8.24 / 8.28
      - 9.62 / 9.73
      - 1.17
      -
      -
    * - boss on skin bored
      - 10.9 / 11.0
      - 6.72 / 6.77
      - 0.61
      -
      -
    * - boss inclined
      - 2.84 / 2.85
      - 2.93 / 2.95
      - 1.03
      -
      -
    * - casting boss
      - 1.40 / 1.41
      - 1.83 / 1.83
      - 1.31
      -
      -
    * - rib sloped end
      - 5.29 / 5.30
      - 8.46 / 8.48
      - 1.60
      -
      -
    * - ribs crossing
      - 19.1 / 19.2
      - 8.10 / 8.16
      - 0.42
      -
      -
    * - bracket gusset
      - 8.11 / 8.13
      - 6.40 / 6.44
      - 0.79
      -
      -
    * - step convex concave
      - 5.61 / 5.62
      - refused
      -
      -
      -
    * - panel curved skin
      - 32.5 / 32.5
      - 11.9 / 12.0
      - 0.37
      -
      -
    * - shell open through blend
      - 12.3 / 12.3 **wrong**
      - 3.60 / 3.61
      -
      - 4e+00
      - < 1e-14
    * - shell boss and step
      - 5.80 / 5.81
      - 1.47 / 1.47
      - 0.25
      - < 1e-14
      - < 1e-14
    * - shell thicker than blend
      - 22.4 / 22.4
      - 3.95 / 3.96
      - 0.18
      - 2e-14
      - < 1e-14
    * - bent sheet one side
      - 18.8 / 18.9 **wrong**
      - 12.4 / 12.4
      -
      - 1e-1
      - 1e-14
    * - offset round joints
      - 10.5 / 10.6
      - 3.45 / 3.46
      - 0.33
      - 2e-12
      - < 1e-14
    * - offset blends vanish
      - 25.8 / 25.9 **wrong**
      - 2.36 / 2.37
      -
      - 4e-2
      - < 1e-14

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
      - 3.29 / 3.30
      - 0.251 / 0.257
      - 0.08
      - 5e-14
      - < 1e-14
    * - wing, loft (20 sections)
      - 7.98 / 8.03
      - 0.675 / 0.686
      - 0.08
      - 5e-14
      - < 1e-14
    * - wing, loft (80 sections)
      - 26.0 / 26.1
      - 2.05 / 2.06
      - 0.08
      - 5e-14
      - < 1e-14
    * - wing, loft (320 sections)
      - 99.7 / 100
      - 8.24 / 8.30
      - 0.08
      - 5e-14
      - 2e-14
    * - frustum, ruled loft
      - 0.582 / 0.589
      - 0.228 / 0.230
      - 0.39
      - < 1e-14
      - < 1e-14
    * - pipe with a bend
      - 0.795 / 0.802
      - 0.242 / 0.245
      - 0.30
      - < 1e-14
      - < 1e-14
    * - tube along a spline
      - 2.49 / 2.49
      - 3.41 / 3.42
      - 1.37
      - 1e-6
      - 8e-14
    * - spring, 5 turns
      - 22.5 / 22.6
      - 8.30 / 8.33
      - 0.37
      - 2e-6
      - 2e-13
    * - star, extruded (10 corners)
      - 0.341 / 0.346
      - 0.109 / 0.112
      - 0.32
      - < 1e-14
      - < 1e-14
    * - star, extruded (100 corners)
      - 2.65 / 2.69
      - 0.686 / 0.694
      - 0.26
      - < 1e-14
      - < 1e-14
    * - star, extruded (400 corners)
      - 10.4 / 10.7
      - 2.91 / 2.93
      - 0.28
      - < 1e-14
      - < 1e-14
    * - star, extruded (1000 corners)
      - 26.3 / 27.8
      - 8.55 / 8.64
      - 0.33
      - 2e-14
      - 2e-14
    * - star, revolved (10 corners)
      - 0.761 / 0.769
      - 0.210 / 0.213
      - 0.28
      - < 1e-14
      - < 1e-14
    * - star, revolved (100 corners)
      - 6.40 / 6.45
      - 1.49 / 1.50
      - 0.23
      - < 1e-14
      - < 1e-14
    * - star, revolved (400 corners)
      - 25.2 / 25.6
      - 6.19 / 6.26
      - 0.25
      - 1e-5
      - < 1e-14
    * - star, revolved (1000 corners)
      - 63.8 / 65.1
      - 18.3 / 18.9
      - 0.29
      - 7e-7
      - < 1e-14
    * - interpolated spline (10 points)
      - 0.067 / 0.069
      - 0.028 / 0.029
      - 0.42
      - < 1e-14
      - < 1e-14
    * - interpolated spline (100 points)
      - 0.482 / 0.486
      - 0.278 / 0.281
      - 0.58
      - < 1e-14
      - < 1e-14
    * - interpolated spline (400 points)
      - 1.87 / 1.88
      - 1.16 / 1.17
      - 0.62
      - < 1e-14
      - < 1e-14
    * - interpolated spline (1000 points)
      - 4.62 / 4.66
      - 2.93 / 2.94
      - 0.63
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
      - 8.32 / 8.34
      - 11.6 / 11.6
      - 1.40
      - 2e-10
      - < 1e-14
    * - mass properties, joint rounded
      - 18.0 / 18.1
      - 13.4 / 13.4
      - 0.74
      - 9e-7
      - < 1e-14
    * - mass properties, block rounded
      - 3.20 / 3.20
      - 3.16 / 3.17
      - 0.99
      - 2e-14
      - < 1e-14
    * - mass properties, wing
      - 9.25 / 9.27
      - 4.50 / 4.60
      - 0.49
      - < 1e-14
      - < 1e-14
    * - mass properties, wing with 3 holes
      - 60.4 / 60.7
      - 40.1 / 40.3
      - 0.66
      - 5e-10
      - < 1e-14
    * - mass properties, plate (10 holes)
      - 9.27 / 9.32
      - 1.56 / 1.58
      - 0.17
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 87.8 / 88.0
      - 14.0 / 14.4
      - 0.16
      - < 1e-14
      - 1e-14
    * - mass properties, plate (400 holes)
      - 351 / 351
      - 56.9 / 61.9
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 882 / 888
      - 150 / 161
      - 0.17
      - < 1e-14
      - 6e-14
    * - mass properties, plate (3000 holes)
      - 2666 / 2671
      - 502 / 514
      - 0.19
      - 3e-14
      - 8e-13

Without a tolerance, OCCT uses a fixed rule. It is usually faster, but nothing tells how far it is off; the largest error here is 2e-01:

.. list-table::
    :header-rows: 1
    :widths: 40 22 22 16

    * - Case
      - OCCT, fixed rule
      - structCAD
      - Error of the fixed rule
    * - mass properties, torus with a skew hole
      - 4.53 / 4.54
      - 11.6 / 11.6
      - 4e-6
    * - mass properties, joint rounded
      - 24.7 / 24.7
      - 13.4 / 13.4
      - 1e-6
    * - mass properties, block rounded
      - 2.71 / 2.71
      - 3.16 / 3.17
      - < 1e-14
    * - mass properties, wing
      - 0.496 / 0.501
      - 4.50 / 4.60
      - 2e-1
    * - mass properties, wing with 3 holes
      - 7.52 / 7.54
      - 40.1 / 40.3
      - 8e-2
    * - mass properties, plate (10 holes)
      - 1.25 / 1.25
      - 1.56 / 1.58
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 11.5 / 11.5
      - 14.0 / 14.4
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 45.8 / 45.9
      - 56.9 / 61.9
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 115 / 115
      - 150 / 161
      - < 1e-14
    * - mass properties, plate (3000 holes)
      - 349 / 349
      - 502 / 514
      - 6e-14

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
      - 0.796 / 0.800
      - 0.086 / 0.091
      - 0.11
      - < 1e-14
      - < 1e-14
    * - torus and sphere, distance
      - 1.21 / 1.21
      - 0.123 / 0.127
      - 0.10
      - 1e-14
      - < 1e-14
    * - wing and sphere, distance
      - 4.35 / 4.37
      - 4.32 / 4.35
      - 0.99
      - < 1e-14
      - < 1e-14
    * - plate with 100 holes and sphere, distance
      - 13.3 / 13.5
      - 1.08 / 1.25
      - 0.08
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (10 points)
      - 1.46 / 1.47
      - 0.126 / 0.129
      - 0.09
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (100 points)
      - 13.8 / 13.9
      - 0.330 / 0.335
      - 0.02
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (400 points)
      - 54.8 / 55.7
      - 0.961 / 0.972
      - 0.02
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (1000 points)
      - 137 / 139
      - 2.22 / 2.24
      - 0.02
      - 2e-14
      - 2e-14
    * - points in a plate with 100 holes (10 points)
      - 7.24 / 7.33
      - 2.51 / 2.81
      - 0.35
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (100 points)
      - 28.2 / 29.0
      - 22.2 / 23.6
      - 0.79
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (400 points)
      - 95.4 / 96.7
      - 86.2 / 87.0
      - 0.90
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (1000 points)
      - 228 / 233
      - 204 / 215
      - 0.89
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
      - 7.99 / 8.02
      - 2.97 / 2.99
      - 0.37
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (100 holes)
      - 62.0 / 62.4
      - 28.5 / 28.8
      - 0.46
      - < 1e-14
      - 7e-14
    * - plate cut by a plane (400 holes)
      - 294 / 299
      - 123 / 124
      - 0.42
      - 1e-14
      - 7e-13
    * - plate cut by a plane (1000 holes)
      - 978 / 997
      - 334 / 341
      - 0.34
      - 1e-14
      - 5e-14
    * - torus cut by a plane
      - 1.55 / 1.56
      - 2.04 / 2.05
      - 1.32
      - < 1e-14
      - < 1e-14
    * - wing cut by a plane
      - 26.8 / 27.3
      - 3.07 / 3.09
      - 0.11
      - 6e-8
      - 2e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - plate cut by a plane (10 holes)
      - 5.83 / 5.85
    * - plate cut by a plane (100 holes)
      - 47.7 / 47.7
    * - plate cut by a plane (400 holes)
      - 201 / 202
    * - plate cut by a plane (1000 holes)
      - 579 / 587
    * - torus cut by a plane
      - 1.21 / 1.22
    * - wing cut by a plane
      - 70.0 / 70.6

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
      - 4.67 / 4.77
      - 1.15 / 1.24
      - 0.25
      - < 1e-14
      - < 1e-14
    * - STEP, write (100 holes)
      - 40.3 / 40.9
      - 6.72 / 6.87
      - 0.17
      - < 1e-14
      - 4e-14
    * - STEP, write (400 holes)
      - 268 / 269
      - 30.6 / 32.3
      - 0.11
      - < 1e-14
      - 5e-13
    * - STEP, write (1000 holes)
      - 1206 / 1214
      - 77.0 / 93.4
      - 0.06
      - 4e-14
      - 5e-13
    * - STEP, write (3000 holes)
      - 9716 / 9716
      - 263 / 303
      - 0.03
      - 2e-13
      - 8e-13
    * - STEP, write, wing with 3 holes
      - 5.53 / 5.56
      - 5.99 / 6.03
      - 1.08
      - 6e-10
      - 1e-12
    * - STEP, read (10 holes)
      - 13.8 / 13.8
      - 4.48 / 4.50
      - 0.33
      - < 1e-14
      - < 1e-14
    * - STEP, read (100 holes)
      - 123 / 124
      - 37.0 / 37.3
      - 0.30
      - < 1e-14
      - 4e-14
    * - STEP, read (400 holes)
      - 800 / 802
      - 150 / 151
      - 0.19
      - < 1e-14
      - 2e-13
    * - STEP, read (1000 holes)
      - 3965 / 4045
      - 381 / 385
      - 0.10
      - 4e-14
      - 5e-13
    * - STEP, read (3000 holes)
      - 31535 / 31535
      - 1168 / 1168
      - 0.04
      - 2e-13
      - 2e-12
    * - STEP, read, wing with 3 holes
      - 16.1 / 16.1
      - 17.9 / 18.1
      - 1.12
      - 6e-10
      - 3e-13
    * - IGES, write (10 holes)
      - 2.49 / 2.54
      - 1.55 / 1.56
      - 0.62
      - < 1e-14
      - < 1e-14
    * - IGES, write (100 holes)
      - 18.0 / 18.1
      - 9.37 / 9.47
      - 0.52
      - < 1e-14
      - 4e-14
    * - IGES, write (400 holes)
      - 76.4 / 76.6
      - 35.6 / 40.8
      - 0.47
      - < 1e-14
      - 5e-13
    * - IGES, write (1000 holes)
      - 209 / 216
      - 92.5 / 107
      - 0.44
      - 4e-14
      - 5e-13
    * - IGES, write, wing with 3 holes
      - 3.93 / 3.96
      - 5.81 / 5.85
      - 1.48
      - 1e-9
      - 2e-11
    * - IGES, read (10 holes)
      - 11.5 / 11.5
      - 4.06 / 4.10
      - 0.35
      - < 1e-14
      - < 1e-14
    * - IGES, read (100 holes)
      - 107 / 107
      - 35.5 / 35.7
      - 0.33
      - < 1e-14
      - 4e-14
    * - IGES, read (400 holes)
      - 730 / 731
      - 145 / 147
      - 0.20
      - < 1e-14
      - 2e-13
    * - IGES, read (1000 holes)
      - 3682 / 3694
      - 369 / 373
      - 0.10
      - 4e-14
      - 5e-13
    * - IGES, read, wing with 3 holes
      - 13.0 / 13.0
      - 17.3 / 17.4
      - 1.34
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
      - 814
    * - STEP, write (1000 holes)
      - 3,985
      - 2,073
    * - STEP, write (3000 holes)
      - 12,293
      - 6,382
    * - STEP, write, wing with 3 holes
      - 108
      - 73
    * - IGES, write (10 holes)
      - 57
      - 62
    * - IGES, write (100 holes)
      - 447
      - 510
    * - IGES, write (400 holes)
      - 1,749
      - 2,007
    * - IGES, write (1000 holes)
      - 4,364
      - 5,010
    * - IGES, write, wing with 3 holes
      - 86
      - 95

Large models
~~~~~~~~~~~~

.. list-table::
    :header-rows: 1
    :widths: 34 19 19 8 10 10

    * - Case
      - OCCT
      - structCAD
      - Ratio
      - Error, OCCT
      - Error, structCAD
    * - plate with n holes, other radius (1000 holes)
      - 2521 / 2563
      - 1064 / 1080
      - 0.42
      - 7e-14
      - 1e-13
    * - plate with n holes, other radius (3000 holes)
      - 15476 / 16092
      - 3391 / 3451
      - 0.22
      - 1e-13
      - 2e-12
    * - panel with n stiffeners, other thickness (1000 stiffeners)
      - 10569 / 10608
      - 278 / 283
      - 0.03
      - 3e-13
      - 2e-13
    * - panel with n stiffeners, other thickness (3000 stiffeners)
      - 103426 / 103426
      - 938 / 946
      - 0.01
      - 5e-13
      - 1e-13
    * - mass properties, panel (1000 stiffeners)
      - 706 / 739
      - 123 / 126
      - 0.17
      - 1e-13
      - 9e-14
    * - mass properties, panel (3000 stiffeners)
      - 2141 / 2141
      - 360 / 389
      - 0.17
      - 8e-14
      - 9e-13
    * - plate with n holes, checked (1000 holes)
      - 1076 / 1080
      - 949 / 972
      - 0.88
      - < 1e-14
      - < 1e-14
    * - plate with n holes, checked (3000 holes)
      - 11073 / 11073
      - 3197 / 3329
      - 0.29
      - < 1e-14
      - < 1e-14
    * - panel with n stiffeners, checked (1000 stiffeners)
      - 1513 / 1556
      - 299 / 318
      - 0.20
      - < 1e-14
      - < 1e-14
    * - panel with n stiffeners, checked (3000 stiffeners)
      - 11097 / 11097
      - 991 / 1038
      - 0.09
      - < 1e-14
      - < 1e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - mass properties, panel (1000 stiffeners)
      - 99.0 / 104
    * - mass properties, panel (3000 stiffeners)
      - 320 / 320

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
      - 27.8 / 27.9
      - 2.62 / 2.62
      - 0.09
      - 9e-3
      - 2e-2
    * - triangles, torus (deflection 0.01)
      - 66.4 / 66.9
      - 4.44 / 4.46
      - 0.07
      - 5e-3
      - 6e-3
    * - triangles, torus (deflection 0.002)
      - 393 / 394
      - 17.4 / 17.5
      - 0.04
      - 1e-3
      - 1e-3
    * - triangles, torus (deflection 0.0005)
      - 4505 / 4512
      - 67.1 / 67.4
      - 0.01
      - 3e-4
      - 3e-4
    * - triangles, plate (10 holes)
      - 13.8 / 13.9
      - 0.795 / 0.799
      - 0.06
      - 2e-3
      - 8e-3
    * - triangles, plate (100 holes)
      - 232 / 232
      - 7.22 / 7.54
      - 0.03
      - 2e-3
      - 8e-3
    * - triangles, plate (400 holes)
      - 1947 / 1953
      - 32.1 / 33.0
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (1000 holes)
      - 9042 / 9064
      - 91.0 / 95.9
      - 0.01
      - 2e-3
      - 8e-3
    * - triangles, wing with 3 holes
      - 179 / 179
      - 2.51 / 2.53
      - 0.01
      - 7e-3
      - 4e-3
    * - triangles, block rounded
      - 6.27 / 6.28
      - 0.719 / 0.738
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
      - 1,292
    * - triangles, torus (deflection 0.01)
      - 9,330
      - 3,450
    * - triangles, torus (deflection 0.002)
      - 36,442
      - 15,732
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
    * - pocket larger floor
      - 4.53
      - the corner patches: interpolating a surface of several pieces between the blends, with expressions that carry the derivatives, and checking that it is smooth and free of folds
    * - corner three radii
      - 3.65
      - the corner patches: interpolating a surface of several pieces between the blends, with expressions that carry the derivatives, and checking that it is smooth and free of folds
    * - cylinder, wall drafted
      - 3.23
      - general walls, made as sheets and cut with their neighbours for any draft, and the triangles for the check that they do not run into each other, which OCCT does not make (a convex solid needs no counting of turns)
    * - rib sloped end
      - 1.60
      - the mitres at the corners of the foot: the curve where two blends meet is solved for point by point on both surfaces, to rounding; the blend surfaces themselves take little
    * - IGES, write, wing with 3 holes
      - 1.48
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - mass properties, torus with a skew hole
      - 1.40
      - more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges
    * - tube along a spline
      - 1.37
      - interpolating the sections with expressions, which carry the derivatives, by spline surfaces that are halved until the error is below 1e-11 of the length of the path; OCCT approximates the tube more coarsely, see the errors
    * - IGES, read, wing with 3 holes
      - 1.34
      - triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - torus cut by a plane
      - 1.32
      - triangulating the torus, with which the intersection curves are searched, and following them; OCCT has a formula for the circles
    * - casting boss
      - 1.31
      - the draft, not the fillets: the check that the drafted walls do not run into each other counts the turns of all facets around sample points on both sides of the walls, which OCCT does not do
    * - boss half in wall
      - 1.17
      - the general method: it evaluates the spline surfaces of the blends and searches closest points on them, for the chains of rolling balls, the corners where the foot meets the wall, and the checks of the new faces
    * - STEP, read, wing with 3 holes
      - 1.12
      - triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces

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
      - 7.73 / 7.74
      - 4.28 / 4.29
      - 0.55
      - 5e-12
      - 3e-13
    * - 4
      - 84.3 / 84.4
      - 12.9 / 13.0
      - 0.15
      - 5e-12
      - 3e-13
    * - 16
      - 1195 / 1196
      - 74.1 / 74.3
      - 0.06
      - 6e-12
      - 3e-13
    * - 64
      - 18733 / 18746
      - 926 / 929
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
      - 29.7
      - 1.36
      - 2.76
      - 2.37
      - 27.9
    * - 4,380
      - 35.0
      - 1.66
      - 3.36
      - 2.78
      - 33.3
    * - 7,424
      - 50.1
      - 2.78
      - 5.65
      - 4.19
      - 49.5
    * - 16,377
      - 96.4
      - 7.23
      - 15.2
      - 9.39
      - 94.3

Repeating the measurements
--------------------------

``verification/speed/bench.sub`` builds one commit and runs everything on a node of a cluster; the head of ``bench.py`` lists the single steps. ``page.py`` then writes this page. All measured values, with those not shown here, are in ``verification/speed/results/asm-small.json``.
