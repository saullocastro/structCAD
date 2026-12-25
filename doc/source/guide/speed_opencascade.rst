.. Written by verification/speed/page.py from verification/speed/results/asm-small.json. Do not edit: change page.py or reasons.py and run it again.

Speed compared with OpenCASCADE
===============================

This page compares the running times of structCAD and OpenCASCADE (OCCT) for the operations that both have, and checks every result against a value that comes from neither. All numbers and figures are written by a program from one series of measurements; :doc:`12_occt` compares the two kernels in other respects.

Of the 157 cases that both kernels solve correctly, structCAD is faster in 131, OCCT in 21, and 5 differ by less than 10 %. The cases were chosen to cover the operations, not to be typical of a model, so these counts say less than the single lines.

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
      - commit ``ca06ba19a``, GCC: (GNU) 11.2.1; GCC: (GNU) 4.8.5, ``-O2 -fno-math-errno -ffp-contract=off -std=gnu++17 -fPIC -fvisibility=hidden -flto=auto -fno-fat-lto-objects``
    * - OCCT
      - 8.0.1 (package novtk_h6e372de_101), GCC: (conda-forge gcc 15.3.0-4) 15.3.0; called through pythonocc 8.0.1.2
    * - Date
      - 2026-12-25 21:21, one node of queue asm-small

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
      - 0.045
      - 1.28
    * - cylinder
      - 0.014
      - 0.028
      - 2.03
    * - block - cylinder
      - 2.54
      - 2.61
      - 1.03
    * - plate, holes one by one (10 holes)
      - 36.6
      - 38.2
      - 1.04
    * - plate, holes together (10 holes)
      - 15.6
      - 15.7
      - 1.01
    * - mass properties, plate (10 holes)
      - 10.1
      - 9.92
      - 0.98
    * - plate, holes one by one (100 holes)
      - 1591
      - 1717
      - 1.08
    * - plate, holes together (100 holes)
      - 164
      - 165
      - 1.01
    * - mass properties, plate (100 holes)
      - 96.3
      - 95.5
      - 0.99
    * - block, 12 edges rounded
      - 8.76
      - 8.96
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
      - 2.2
      - 1000
      - 1000
    * - plate, holes together
      - 1.4
      - 1.1
      - 1000
      - 1000
    * - panel, stiffeners together
      - 2.0
      - 1.8
      - 1000
      - 1000
    * - pipe with branches, together
      - 1.1
      - 1.0
      - 1000
      - 1000
    * - row of cubes, general fuse
      - 1.2
      - 1.2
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
      - 0.9
      - 320
      - 320
    * - star, extruded
      - 1.0
      - 1.2
      - 1000
      - 1000
    * - star, revolved
      - 1.0
      - 1.1
      - 1000
      - 1000
    * - interpolated spline
      - 1.0
      - 1.0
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
      - 1.1
      - 1000
      - 1000
    * - STEP, write
      - 1.6
      - 1.1
      - 1000
      - 1000
    * - STEP, read
      - 1.7
      - 1.1
      - 1000
      - 1000
    * - IGES, write
      - 1.2
      - 1.1
      - 1000
      - 1000
    * - IGES, read
      - 1.8
      - 1.1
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
      - 0.045 / 0.052
      - 0.115 / 0.117
      - 2.57
      - < 1e-14
      - < 1e-14
    * - cylinder
      - 0.028 / 0.029
      - 0.082 / 0.083
      - 2.96
      - < 1e-14
      - < 1e-14
    * - cone
      - 0.028 / 0.029
      - 0.119 / 0.121
      - 4.25
      - < 1e-14
      - < 1e-14
    * - sphere
      - 0.027 / 0.030
      - 0.019 / 0.020
      - 0.70
      - < 1e-14
      - < 1e-14
    * - torus
      - 0.025 / 0.030
      - 0.143 / 0.146
      - 5.62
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
      - 2.61 / 2.72
      - 1.32 / 1.33
      - 0.50
      - < 1e-14
      - < 1e-14
    * - box + box, one corner inside
      - 4.30 / 4.39
      - 0.342 / 0.345
      - 0.08
      - < 1e-14
      - < 1e-14
    * - box & sphere
      - 22.5 / 22.9
      - 4.33 / 4.38
      - 0.19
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
      - 42.8 / 44.5
      - 3.66 / 3.69
      - 0.09
      - 1e-10
      - < 1e-14
    * - torus - skew cylinder
      - 65.7 / 67.8
      - 12.2 / 12.3
      - 0.19
      - 9e-10
      - 2e-13
    * - cone - skew cylinder
      - 37.6 / 38.5
      - 3.37 / 3.41
      - 0.09
      - 7e-11
      - < 1e-14
    * - sphere - cylinder off the centre
      - 48.8 / 51.9
      - 3.92 / 3.96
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
      - 10.5 / 11.4
      - 5.21 / 5.25
      - 0.50
      - 3e-10
      - < 1e-14
    * - block + boss tangent to its sides
      - 5.36 / 5.92
      - 1.68 / 1.69
      - 0.31
      - < 1e-14
      - < 1e-14
    * - cylinder + sphere as its cap
      - 2.91 / 3.46
      - 2.64 / 2.67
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
      - 1.70 / 2.00
      - 0.190 / 0.196
      - 0.11
      - < 1e-14
      - < 1e-14
    * - box + box, three common planes
      - 3.96 / 4.41
      - 0.377 / 0.391
      - 0.09
      - < 1e-14
      - < 1e-14
    * - identical boxes
      - 2.34 / 2.52
      - 0.333 / 0.347
      - 0.14
      - < 1e-14
      - < 1e-14
    * - cylinder + cylinder, stacked
      - 1.49 / 1.79
      - 1.53 / 1.58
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
      - 38.2 / 41.2
      - 16.8 / 17.3
      - 0.44
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (100 holes)
      - 1717 / 1719
      - 559 / 573
      - 0.33
      - < 1e-14
      - 4e-14
    * - plate, holes one by one (400 holes)
      - 29039 / 29039
      - 9338 / 9713
      - 0.32
      - < 1e-14
      - 5e-13
    * - plate, holes one by one (1000 holes)
      - 221622 / 221622
      - 72691 / 72691
      - 0.33
      - 5e-14
      - 5e-13
    * - plate, holes together (10 holes)
      - 15.7 / 16.1
      - 12.0 / 12.1
      - 0.76
      - < 1e-14
      - < 1e-14
    * - plate, holes together (100 holes)
      - 165 / 169
      - 124 / 128
      - 0.75
      - < 1e-14
      - 4e-14
    * - plate, holes together (400 holes)
      - 842 / 848
      - 543 / 568
      - 0.64
      - < 1e-14
      - 4e-13
    * - plate, holes together (1000 holes)
      - 2998 / 3063
      - 1431 / 1479
      - 0.48
      - 5e-14
      - 6e-13
    * - panel, stiffeners together (10 stiffeners)
      - 12.5 / 13.2
      - 1.77 / 1.82
      - 0.14
      - < 1e-14
      - < 1e-14
    * - panel, stiffeners together (100 stiffeners)
      - 207 / 241
      - 26.3 / 28.7
      - 0.13
      - 3e-14
      - 2e-14
    * - panel, stiffeners together (400 stiffeners)
      - 2164 / 2196
      - 224 / 233
      - 0.10
      - 7e-14
      - 8e-14
    * - panel, stiffeners together (1000 stiffeners)
      - 13681 / 13807
      - 1129 / 1142
      - 0.08
      - 1e-13
      - 1e-13
    * - pipe with branches, together (10 branches)
      - 143 / 147
      - 14.9 / 15.3
      - 0.10
      - 1e-9
      - < 1e-14
    * - pipe with branches, together (100 branches)
      - 1521 / 1553
      - 144 / 149
      - 0.09
      - 2e-9
      - 4e-14
    * - pipe with branches, together (400 branches)
      - 6205 / 6347
      - 633 / 659
      - 0.10
      - 2e-9
      - 2e-13
    * - pipe with branches, together (1000 branches)
      - 17071 / 17218
      - 1641 / 1666
      - 0.10
      - 2e-9
      - 5e-13
    * - row of cubes, general fuse (10 cubes)
      - 9.89 / 10.4
      - 2.21 / 2.25
      - 0.22
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (100 cubes)
      - 131 / 157
      - 23.8 / 27.9
      - 0.18
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (400 cubes)
      - 639 / 726
      - 121 / 145
      - 0.19
      - 2e-14
      - < 1e-14
    * - row of cubes, general fuse (1000 cubes)
      - 1887 / 2015
      - 372 / 388
      - 0.20
      - 6e-14
      - 3e-14
    * - wing - 3 holes
      - 85.8 / 87.1
      - 28.1 / 28.3
      - 0.33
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
      - 8.96 / 9.84
      - 0.328 / 0.346
      - 0.04
      - 2e-14
      - < 1e-14
    * - crossing cylinders, joint rounded
      - 9.30 / 9.85
      - 8.60 / 9.14
      - 0.92
      - 9e-7
      - < 1e-14
    * - hole rims rounded (10 holes)
      - 6.75 / 6.88
      - 1.57 / 1.63
      - 0.23
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (100 holes)
      - 180 / 188
      - 16.0 / 18.4
      - 0.09
      - < 1e-14
      - 3e-14
    * - hole rims rounded (400 holes)
      - 2467 / 2499
      - 83.2 / 88.7
      - 0.03
      - < 1e-14
      - 1e-13
    * - hole rims rounded (1000 holes)
      - 18754 / 18876
      - 254 / 259
      - 0.01
      - 4e-14
      - 1e-13
    * - block, 4 edges chamfered
      - 2.42 / 2.51
      - 0.121 / 0.141
      - 0.05
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (10 holes)
      - 5.72 / 5.93
      - 1.47 / 1.53
      - 0.26
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (100 holes)
      - 166 / 168
      - 14.9 / 16.1
      - 0.09
      - < 1e-14
      - 3e-14
    * - hole rims chamfered (400 holes)
      - 2359 / 2385
      - 81.6 / 83.6
      - 0.03
      - 3e-14
      - 2e-13
    * - hole rims chamfered (1000 holes)
      - 18367 / 18672
      - 240 / 248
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
      - 0.422 / 0.440
      - 0.177 / 0.180
      - 0.42
      - < 1e-14
      - < 1e-14
    * - cylinder, wall drafted
      - 0.257 / 0.270
      - 1.52 / 1.54
      - 5.93
      - < 1e-14
      - < 1e-14
    * - block with a hole, offset
      - 3.16 / 3.32
      - 0.958 / 0.966
      - 0.30
      - < 1e-14
      - < 1e-14
    * - wing, offset inwards
      - refused
      - 26.9 / 27.1
      -
      -
      - 5e-13
    * - box, open at the top
      - 3.88 / 4.09
      - 0.224 / 0.262
      - 0.06
      - < 1e-14
      - < 1e-14
    * - cylinder, open at the top
      - 1.18 / 1.36
      - 0.971 / 1.13
      - 0.82
      - < 1e-14
      - < 1e-14
    * - wing, hollow, open at the tip
      - 458 / 461 **wrong**
      - 24.6 / 25.4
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
      - 14.4 / 15.0
      - 66.8 / 69.0
      - 4.65
      -
      -
    * - pocket ball corners
      - 7.00 / 7.10
      - 0.669 / 0.771
      - 0.10
      - < 1e-14
      - < 1e-14
    * - pocket two levels flush
      - 25.7 / 26.0
      - 6.09 / 6.96
      - 0.24
      -
      -
    * - corner three radii
      - 4.64 / 4.92
      - 18.4 / 19.5
      - 3.96
      -
      -
    * - corner four
      - 24.2 / 24.2
      - 26.1 / 27.1
      - 1.08
      -
      -
    * - corner four three
      - 20.3 / 20.4
      - 7.78 / 7.91
      - 0.38
      - 8e-6
      - 1e-8
    * - corner five three
      - 34.2 / 34.5
      - 8.28 / 8.73
      - 0.24
      - 3e-6
      - 1e-9
    * - corner six two radii
      - 35.6 / 36.0
      - 44.7 / 45.3
      - 1.25
      -
      -
    * - boss tangent to side
      - refused
      - 19.4 / 19.6
      -
      -
      -
    * - boss half in wall
      - 9.06 / 9.22
      - 12.1 / 12.4
      - 1.33
      -
      -
    * - boss on skin bored
      - 12.5 / 12.9
      - 8.74 / 9.00
      - 0.70
      -
      -
    * - boss inclined
      - 3.75 / 3.93
      - 4.41 / 4.53
      - 1.18
      -
      -
    * - casting boss
      - 1.63 / 1.75
      - 2.15 / 2.19
      - 1.32
      -
      -
    * - rib sloped end
      - 5.86 / 6.09
      - 9.68 / 10.0
      - 1.65
      -
      -
    * - ribs crossing
      - 20.7 / 21.0
      - 9.87 / 10.3
      - 0.48
      -
      -
    * - bracket gusset
      - 8.89 / 9.19
      - 7.60 / 7.75
      - 0.85
      -
      -
    * - step convex concave
      - 6.29 / 6.53
      - 4.04 / 4.12
      - 0.64
      -
      -
    * - panel curved skin
      - 35.3 / 35.7
      - 14.5 / 14.9
      - 0.41
      -
      -
    * - shell open through blend
      - 13.4 / 13.9 **wrong**
      - 4.46 / 4.54
      -
      - 4e+00
      - < 1e-14
    * - shell boss and step
      - 6.31 / 6.54
      - 1.56 / 1.59
      - 0.25
      - < 1e-14
      - < 1e-14
    * - shell thicker than blend
      - 24.4 / 25.1
      - 4.86 / 5.04
      - 0.20
      - 2e-14
      - < 1e-14
    * - bent sheet one side
      - 20.7 / 21.0 **wrong**
      - 16.6 / 16.8
      -
      - 1e-1
      - 1e-14
    * - offset round joints
      - 11.5 / 11.9
      - 3.72 / 3.77
      - 0.32
      - 2e-12
      - < 1e-14
    * - offset blends vanish
      - 28.1 / 28.8 **wrong**
      - 3.14 / 3.25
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
      - 3.66 / 3.81
      - 0.293 / 0.325
      - 0.08
      - 5e-14
      - < 1e-14
    * - wing, loft (20 sections)
      - 8.73 / 9.03
      - 0.846 / 0.881
      - 0.10
      - 5e-14
      - < 1e-14
    * - wing, loft (80 sections)
      - 28.2 / 28.8
      - 2.63 / 2.75
      - 0.09
      - 5e-14
      - < 1e-14
    * - wing, loft (320 sections)
      - 109 / 110
      - 9.76 / 11.2
      - 0.09
      - 5e-14
      - 1e-14
    * - frustum, ruled loft
      - 0.610 / 0.648
      - 0.259 / 0.268
      - 0.42
      - < 1e-14
      - < 1e-14
    * - pipe with a bend
      - 0.841 / 0.936
      - 0.349 / 0.485
      - 0.41
      - < 1e-14
      - < 1e-14
    * - tube along a spline
      - 2.84 / 2.98
      - 3.88 / 3.92
      - 1.37
      - 1e-6
      - 8e-14
    * - spring, 5 turns
      - 24.3 / 24.7
      - 9.57 / 9.84
      - 0.39
      - 2e-6
      - 2e-13
    * - star, extruded (10 corners)
      - 0.362 / 0.388
      - 0.132 / 0.135
      - 0.36
      - < 1e-14
      - < 1e-14
    * - star, extruded (100 corners)
      - 2.92 / 3.05
      - 0.864 / 0.893
      - 0.30
      - < 1e-14
      - < 1e-14
    * - star, extruded (400 corners)
      - 11.3 / 12.1
      - 3.83 / 3.93
      - 0.34
      - < 1e-14
      - < 1e-14
    * - star, extruded (1000 corners)
      - 28.9 / 32.6
      - 11.0 / 11.4
      - 0.38
      - 2e-14
      - 2e-14
    * - star, revolved (10 corners)
      - 0.809 / 0.851
      - 0.311 / 0.349
      - 0.38
      - < 1e-14
      - < 1e-14
    * - star, revolved (100 corners)
      - 6.91 / 7.17
      - 2.51 / 2.84
      - 0.36
      - < 1e-14
      - < 1e-14
    * - star, revolved (400 corners)
      - 27.4 / 28.7
      - 10.3 / 11.4
      - 0.38
      - 1e-5
      - < 1e-14
    * - star, revolved (1000 corners)
      - 71.6 / 76.5
      - 29.5 / 30.9
      - 0.41
      - 7e-7
      - < 1e-14
    * - interpolated spline (10 points)
      - 0.073 / 0.075
      - 0.036 / 0.043
      - 0.50
      - < 1e-14
      - < 1e-14
    * - interpolated spline (100 points)
      - 0.510 / 0.526
      - 0.365 / 0.372
      - 0.72
      - < 1e-14
      - < 1e-14
    * - interpolated spline (400 points)
      - 2.01 / 2.05
      - 1.58 / 1.79
      - 0.79
      - < 1e-14
      - < 1e-14
    * - interpolated spline (1000 points)
      - 4.96 / 5.08
      - 3.92 / 4.16
      - 0.79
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
      - 8.90 / 9.15
      - 11.1 / 11.1
      - 1.24
      - 2e-10
      - < 1e-14
    * - mass properties, joint rounded
      - 18.5 / 19.0
      - 13.9 / 14.0
      - 0.75
      - 9e-7
      - < 1e-14
    * - mass properties, block rounded
      - 3.43 / 3.54
      - 4.12 / 4.15
      - 1.20
      - 2e-14
      - < 1e-14
    * - mass properties, wing
      - 9.81 / 9.89
      - 5.23 / 5.29
      - 0.53
      - < 1e-14
      - < 1e-14
    * - mass properties, wing with 3 holes
      - 58.4 / 59.6
      - 45.7 / 46.3
      - 0.78
      - 5e-10
      - < 1e-14
    * - mass properties, plate (10 holes)
      - 9.92 / 10.2
      - 1.61 / 1.71
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 95.5 / 97.9
      - 15.5 / 16.4
      - 0.16
      - < 1e-14
      - 1e-14
    * - mass properties, plate (400 holes)
      - 382 / 384
      - 66.6 / 73.1
      - 0.17
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 957 / 961
      - 169 / 186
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
      - 4.82 / 4.96
      - 11.1 / 11.1
      - 4e-6
    * - mass properties, joint rounded
      - 26.2 / 26.5
      - 13.9 / 14.0
      - 1e-6
    * - mass properties, block rounded
      - 2.87 / 2.96
      - 4.12 / 4.15
      - < 1e-14
    * - mass properties, wing
      - 0.543 / 0.555
      - 5.23 / 5.29
      - 2e-1
    * - mass properties, wing with 3 holes
      - 7.63 / 7.86
      - 45.7 / 46.3
      - 8e-2
    * - mass properties, plate (10 holes)
      - 1.33 / 1.37
      - 1.61 / 1.71
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 12.6 / 12.8
      - 15.5 / 16.4
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 51.0 / 51.5
      - 66.6 / 73.1
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 129 / 129
      - 169 / 186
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
      - 0.860 / 0.870
      - 0.089 / 0.092
      - 0.10
      - < 1e-14
      - < 1e-14
    * - torus and sphere, distance
      - 1.31 / 1.32
      - 0.123 / 0.126
      - 0.09
      - 1e-14
      - < 1e-14
    * - wing and sphere, distance
      - 4.74 / 4.95
      - 6.48 / 6.69
      - 1.37
      - < 1e-14
      - < 1e-14
    * - plate with 100 holes and sphere, distance
      - 14.4 / 15.1
      - 1.50 / 1.82
      - 0.10
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (10 points)
      - 1.56 / 1.62
      - 0.129 / 0.132
      - 0.08
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (100 points)
      - 14.9 / 15.2
      - 0.347 / 0.355
      - 0.02
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (400 points)
      - 59.7 / 60.6
      - 1.03 / 1.03
      - 0.02
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (1000 points)
      - 150 / 152
      - 2.40 / 2.42
      - 0.02
      - 2e-14
      - 2e-14
    * - points in a plate with 100 holes (10 points)
      - 8.06 / 8.64
      - 3.01 / 3.62
      - 0.37
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (100 points)
      - 31.8 / 32.8
      - 25.4 / 26.3
      - 0.80
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (400 points)
      - 103 / 106
      - 99.9 / 108
      - 0.97
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (1000 points)
      - 246 / 252
      - 250 / 256
      - 1.02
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
      - 8.66 / 8.97
      - 4.43 / 4.56
      - 0.51
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (100 holes)
      - 70.6 / 73.2
      - 46.7 / 48.9
      - 0.66
      - < 1e-14
      - 6e-14
    * - plate cut by a plane (400 holes)
      - 365 / 369
      - 198 / 209
      - 0.54
      - 1e-14
      - 7e-13
    * - plate cut by a plane (1000 holes)
      - 1211 / 1237
      - 556 / 577
      - 0.46
      - 1e-14
      - 4e-14
    * - torus cut by a plane
      - 1.64 / 1.70
      - 4.00 / 4.40
      - 2.44
      - < 1e-14
      - < 1e-14
    * - wing cut by a plane
      - 30.0 / 30.8
      - 5.89 / 6.10
      - 0.20
      - 6e-8
      - 2e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - plate cut by a plane (10 holes)
      - 6.41 / 6.62
    * - plate cut by a plane (100 holes)
      - 55.6 / 56.2
    * - plate cut by a plane (400 holes)
      - 242 / 244
    * - plate cut by a plane (1000 holes)
      - 696 / 707
    * - torus cut by a plane
      - 1.30 / 1.35
    * - wing cut by a plane
      - 76.1 / 77.1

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
      - 5.44 / 5.66
      - 1.47 / 1.71
      - 0.27
      - < 1e-14
      - < 1e-14
    * - STEP, write (100 holes)
      - 46.3 / 48.4
      - 8.68 / 10.4
      - 0.19
      - < 1e-14
      - 4e-14
    * - STEP, write (400 holes)
      - 325 / 330
      - 38.1 / 46.5
      - 0.12
      - < 1e-14
      - 5e-13
    * - STEP, write (1000 holes)
      - 1421 / 1432
      - 109 / 132
      - 0.08
      - 4e-14
      - 5e-13
    * - STEP, write, wing with 3 holes
      - 6.36 / 6.58
      - 8.04 / 8.49
      - 1.26
      - 6e-10
      - 3e-13
    * - STEP, read (10 holes)
      - 15.3 / 15.7
      - 5.51 / 6.18
      - 0.36
      - < 1e-14
      - < 1e-14
    * - STEP, read (100 holes)
      - 139 / 140
      - 46.8 / 49.2
      - 0.34
      - < 1e-14
      - 4e-14
    * - STEP, read (400 holes)
      - 856 / 862
      - 189 / 195
      - 0.22
      - < 1e-14
      - 2e-13
    * - STEP, read (1000 holes)
      - 4154 / 4221
      - 501 / 510
      - 0.12
      - 4e-14
      - 5e-13
    * - STEP, read, wing with 3 holes
      - 17.0 / 17.2
      - 23.5 / 24.2
      - 1.38
      - 6e-10
      - 3e-13
    * - IGES, write (10 holes)
      - 2.63 / 2.66
      - 2.26 / 2.35
      - 0.86
      - < 1e-14
      - < 1e-14
    * - IGES, write (100 holes)
      - 19.2 / 19.6
      - 12.9 / 14.6
      - 0.67
      - < 1e-14
      - 4e-14
    * - IGES, write (400 holes)
      - 80.3 / 82.7
      - 45.3 / 54.5
      - 0.56
      - < 1e-14
      - 5e-13
    * - IGES, write (1000 holes)
      - 231 / 234
      - 121 / 150
      - 0.52
      - 4e-14
      - 5e-13
    * - IGES, write, wing with 3 holes
      - 4.24 / 4.39
      - 8.10 / 8.74
      - 1.91
      - 1e-9
      - 2e-11
    * - IGES, read (10 holes)
      - 12.2 / 12.3
      - 5.04 / 5.47
      - 0.41
      - < 1e-14
      - < 1e-14
    * - IGES, read (100 holes)
      - 113 / 114
      - 46.5 / 47.6
      - 0.41
      - < 1e-14
      - 4e-14
    * - IGES, read (400 holes)
      - 775 / 782
      - 184 / 192
      - 0.24
      - < 1e-14
      - 2e-13
    * - IGES, read (1000 holes)
      - 3905 / 3910
      - 482 / 494
      - 0.12
      - 4e-14
      - 5e-13
    * - IGES, read, wing with 3 holes
      - 13.7 / 13.8
      - 22.4 / 22.8
      - 1.63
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
      - 29.5 / 29.9
      - 2.94 / 2.98
      - 0.10
      - 9e-3
      - 2e-2
    * - triangles, torus (deflection 0.01)
      - 71.4 / 72.5
      - 4.95 / 5.00
      - 0.07
      - 5e-3
      - 6e-3
    * - triangles, torus (deflection 0.002)
      - 414 / 421
      - 19.4 / 19.9
      - 0.05
      - 1e-3
      - 1e-3
    * - triangles, torus (deflection 0.0005)
      - 4833 / 4853
      - 76.6 / 79.6
      - 0.02
      - 3e-4
      - 3e-4
    * - triangles, plate (10 holes)
      - 14.7 / 14.8
      - 0.922 / 1.04
      - 0.06
      - 2e-3
      - 8e-3
    * - triangles, plate (100 holes)
      - 257 / 278
      - 9.40 / 10.9
      - 0.04
      - 2e-3
      - 8e-3
    * - triangles, plate (400 holes)
      - 2418 / 2432
      - 42.7 / 46.8
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (1000 holes)
      - 11382 / 11500
      - 131 / 132
      - 0.01
      - 2e-3
      - 8e-3
    * - triangles, wing with 3 holes
      - 212 / 217
      - 2.90 / 3.02
      - 0.01
      - 7e-3
      - 4e-3
    * - triangles, block rounded
      - 6.78 / 7.04
      - 0.734 / 0.820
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
      - 5.93
      - the check that the drafted walls do not run into each other, which OCCT does not make: it counts the turns of all facets around sample points on both sides of the walls
    * - torus
      - 5.62
      - the recipe, the expressions of the dimensions and laying the outlines out in the charts of the new faces; OCCT stores numbers
    * - pocket larger floor
      - 4.65
      - the corner patches: interpolating a surface of several pieces between the blends, with expressions that carry the derivatives, and checking that it is smooth and free of folds
    * - cone
      - 4.25
      - the recipe, the expressions of the dimensions and laying the outlines out in the charts of the new faces; OCCT stores numbers
    * - corner three radii
      - 3.96
      - the corner patches: interpolating a surface of several pieces between the blends, with expressions that carry the derivatives, and checking that it is smooth and free of folds
    * - cylinder
      - 2.96
      - the recipe, the expressions of the dimensions and laying the outlines out in the charts of the new faces; OCCT stores numbers
    * - box
      - 2.57
      - the recipe, the expressions of the coordinates and the Python interface; OCCT stores numbers
    * - torus cut by a plane
      - 2.44
      - triangulating the torus, with which the intersection curves are searched; OCCT has a formula for the circles
    * - IGES, write, wing with 3 holes
      - 1.91
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - rib sloped end
      - 1.65
      - the mitres at the corners of the foot: the curve where two blends meet is solved for point by point on both surfaces, to rounding; the blend surfaces themselves take little
    * - IGES, read, wing with 3 holes
      - 1.63
      - triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - STEP, read, wing with 3 holes
      - 1.38
      - triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - tube along a spline
      - 1.37
      - interpolating the sections with expressions, which carry the derivatives, by spline surfaces that are halved until the error is below 1e-11 of the length of the path; OCCT approximates the tube more coarsely, see the errors
    * - wing and sphere, distance
      - 1.37
      - triangulating the wing and bounding how far its triangles lie from the surface, to prove that no nearer points exist; OCCT gives no bound
    * - boss half in wall
      - 1.33
      - the general method: it evaluates the spline surfaces of the blends and searches closest points on them, for the chains of rolling balls, the corners where the foot meets the wall, and the checks of the new faces
    * - casting boss
      - 1.32
      - the draft, not the fillets: the check that the drafted walls do not run into each other counts the turns of all facets around sample points on both sides of the walls, which OCCT does not do
    * - STEP, write, wing with 3 holes
      - 1.26
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - corner six two radii
      - 1.25
      - the corner patches: interpolating a surface of several pieces between the blends, with expressions that carry the derivatives, and checking that it is smooth and free of folds
    * - mass properties, torus with a skew hole
      - 1.24
      - more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges
    * - mass properties, block rounded
      - 1.20
      - the integral itself, refined until it changes by less than the tolerance, and the triangles of all faces, to check the volume in a second way
    * - boss inclined
      - 1.18
      - the blend along the curved foot, which is computed on spline surfaces, and the check that the outlines of the new faces are sound, which evaluates these surfaces again and takes about a third of the time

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
      - 8.43 / 8.56
      - 4.71 / 4.80
      - 0.56
      - 5e-12
      - 3e-13
    * - 4
      - 93.7 / 94.6
      - 14.8 / 15.0
      - 0.16
      - 5e-12
      - 3e-13
    * - 16
      - 1339 / 1343
      - 84.4 / 85.1
      - 0.06
      - 6e-12
      - 3e-13
    * - 64
      - 21210 / 21790
      - 1030 / 1047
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
      - 133
      - 1.34
      - 5.72
      - 3.11
      - 114
    * - 4,407
      - 168
      - 1.67
      - 7.29
      - 3.68
      - 151
    * - 7,410
      - 283
      - 3.08
      - 13.2
      - 5.72
      - 272
    * - 16,204
      - 659
      - 7.83
      - 40.7
      - 12.3
      - 658

Repeating the measurements
--------------------------

``verification/speed/bench.sub`` builds one commit and runs everything on a node of a cluster; the head of ``bench.py`` lists the single steps. ``page.py`` then writes this page. All measured values, with those not shown here, are in ``verification/speed/results/asm-small.json``.
