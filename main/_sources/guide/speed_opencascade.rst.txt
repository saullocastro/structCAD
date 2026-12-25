.. Written by verification/speed/page.py from verification/speed/results/asm-small.json. Do not edit: change page.py or reasons.py and run it again.

Speed compared with OpenCASCADE
===============================

This page compares the running times of structCAD and OpenCASCADE (OCCT) for the operations that both have, and checks every result against a value that comes from neither. All numbers and figures are written by a program from one series of measurements; :doc:`12_occt` compares the two kernels in other respects.

Of the 157 cases that both kernels solve correctly, structCAD is faster in 129, OCCT in 22, and 6 differ by less than 10 %. The cases were chosen to cover the operations, not to be typical of a model, so these counts say less than the single lines.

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
      - commit ``becc1abff``, GCC: (GNU) 11.2.1; GCC: (GNU) 4.8.5, ``-O2 -fno-math-errno -ffp-contract=off -std=gnu++17 -fPIC -fvisibility=hidden -flto=auto -fno-fat-lto-objects``
    * - OCCT
      - 8.0.1 (package novtk_h6e372de_101), GCC: (conda-forge gcc 15.3.0-4) 15.3.0; called through pythonocc 8.0.1.2
    * - Date
      - 2026-12-25 16:52, one node of queue asm-small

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
      - 0.043
      - 1.27
    * - cylinder
      - 0.013
      - 0.027
      - 2.07
    * - block - cylinder
      - 2.47
      - 2.52
      - 1.02
    * - plate, holes one by one (10 holes)
      - 33.8
      - 53.8
      - 1.59
    * - plate, holes together (10 holes)
      - 14.9
      - 14.9
      - 0.99
    * - mass properties, plate (10 holes)
      - 9.77
      - 9.28
      - 0.95
    * - plate, holes one by one (100 holes)
      - 1502
      - 1437
      - 0.96
    * - plate, holes together (100 holes)
      - 150
      - 141
      - 0.94
    * - mass properties, plate (100 holes)
      - 93.3
      - 88.0
      - 0.94
    * - block, 12 edges rounded
      - 8.50
      - 8.08
      - 0.95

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
      - 1.4
      - 1.6
      - 1000
      - 1000
    * - panel, stiffeners together
      - 1.9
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
      - 1.8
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
      - 1000
      - 1000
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
      - 0.043 / 0.043
      - 0.107 / 0.108
      - 2.50
      - < 1e-14
      - < 1e-14
    * - cylinder
      - 0.027 / 0.028
      - 0.071 / 0.072
      - 2.61
      - < 1e-14
      - < 1e-14
    * - cone
      - 0.027 / 0.028
      - 0.104 / 0.105
      - 3.78
      - < 1e-14
      - < 1e-14
    * - sphere
      - 0.027 / 0.027
      - 0.019 / 0.019
      - 0.71
      - < 1e-14
      - < 1e-14
    * - torus
      - 0.025 / 0.025
      - 0.124 / 0.125
      - 5.06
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
      - 2.52 / 2.53
      - 1.21 / 1.21
      - 0.48
      - < 1e-14
      - < 1e-14
    * - box + box, one corner inside
      - 4.13 / 4.16
      - 0.298 / 0.304
      - 0.07
      - < 1e-14
      - < 1e-14
    * - box & sphere
      - 21.4 / 21.5
      - 3.74 / 3.77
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
      - 40.9 / 41.0
      - 4.03 / 4.04
      - 0.10
      - 1e-10
      - < 1e-14
    * - torus - skew cylinder
      - 60.2 / 62.5
      - 11.0 / 11.0
      - 0.18
      - 9e-10
      - 2e-13
    * - cone - skew cylinder
      - 35.3 / 36.1
      - 3.80 / 3.82
      - 0.11
      - 7e-11
      - < 1e-14
    * - sphere - cylinder off the centre
      - 43.7 / 45.7
      - 4.08 / 4.09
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
      - 9.38 / 9.45
      - 5.26 / 5.27
      - 0.56
      - 3e-10
      - < 1e-14
    * - block + boss tangent to its sides
      - 5.11 / 5.13
      - 3.45 / 3.46
      - 0.67
      - < 1e-14
      - < 1e-14
    * - cylinder + sphere as its cap
      - 2.82 / 2.83
      - 2.47 / 2.47
      - 0.88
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
      - 2.42 / 2.82
      - 0.199 / 0.201
      - 0.08
      - < 1e-14
      - < 1e-14
    * - box + box, three common planes
      - 5.63 / 6.11
      - 0.363 / 0.366
      - 0.06
      - < 1e-14
      - < 1e-14
    * - identical boxes
      - 3.40 / 3.57
      - 0.361 / 0.363
      - 0.11
      - < 1e-14
      - < 1e-14
    * - cylinder + cylinder, stacked
      - 1.96 / 2.08
      - 1.43 / 1.44
      - 0.73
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
      - 53.8 / 58.5
      - 15.4 / 15.5
      - 0.29
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (100 holes)
      - 1437 / 1469
      - 478 / 487
      - 0.33
      - < 1e-14
      - 4e-14
    * - plate, holes one by one (400 holes)
      - 23638 / 23695
      - 6976 / 6990
      - 0.30
      - < 1e-14
      - 5e-13
    * - plate, holes one by one (1000 holes)
      - 173584 / 173584
      - 49322 / 49322
      - 0.28
      - 5e-14
      - 5e-13
    * - plate, holes together (10 holes)
      - 14.9 / 14.9
      - 10.9 / 10.9
      - 0.73
      - < 1e-14
      - < 1e-14
    * - plate, holes together (100 holes)
      - 141 / 150
      - 124 / 124
      - 0.88
      - < 1e-14
      - 4e-14
    * - plate, holes together (400 holes)
      - 735 / 743
      - 753 / 778
      - 1.02
      - < 1e-14
      - 4e-13
    * - plate, holes together (1000 holes)
      - 2596 / 2625
      - 3333 / 3418
      - 1.28
      - 5e-14
      - 6e-13
    * - panel, stiffeners together (10 stiffeners)
      - 11.6 / 11.7
      - 1.93 / 1.95
      - 0.17
      - < 1e-14
      - < 1e-14
    * - panel, stiffeners together (100 stiffeners)
      - 183 / 191
      - 36.4 / 36.8
      - 0.20
      - 3e-14
      - 2e-14
    * - panel, stiffeners together (400 stiffeners)
      - 1880 / 1895
      - 453 / 457
      - 0.24
      - 7e-14
      - 8e-14
    * - panel, stiffeners together (1000 stiffeners)
      - 10514 / 10727
      - 2803 / 2893
      - 0.27
      - 1e-13
      - 1e-13
    * - pipe with branches, together (10 branches)
      - 128 / 128
      - 16.1 / 16.2
      - 0.13
      - 1e-9
      - < 1e-14
    * - pipe with branches, together (100 branches)
      - 1300 / 1303
      - 164 / 164
      - 0.13
      - 2e-9
      - 4e-14
    * - pipe with branches, together (400 branches)
      - 5504 / 5617
      - 809 / 815
      - 0.15
      - 2e-9
      - 2e-13
    * - pipe with branches, together (1000 branches)
      - 15290 / 15356
      - 3038 / 3096
      - 0.20
      - 2e-9
      - 5e-13
    * - row of cubes, general fuse (10 cubes)
      - 8.89 / 8.96
      - 2.52 / 2.55
      - 0.28
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (100 cubes)
      - 97.9 / 105
      - 35.3 / 36.2
      - 0.36
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (400 cubes)
      - 495 / 531
      - 284 / 291
      - 0.57
      - 2e-14
      - < 1e-14
    * - row of cubes, general fuse (1000 cubes)
      - 1501 / 1570
      - 1537 / 1537
      - 1.02
      - 6e-14
      - 3e-14
    * - wing - 3 holes
      - 76.1 / 76.2
      - 26.4 / 26.7
      - 0.35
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
      - 8.08 / 8.10
      - 0.297 / 0.300
      - 0.04
      - 2e-14
      - < 1e-14
    * - crossing cylinders, joint rounded
      - 7.29 / 7.31
      - 5.96 / 6.07
      - 0.82
      - 9e-7
      - < 1e-14
    * - hole rims rounded (10 holes)
      - 5.98 / 6.03
      - 1.26 / 1.26
      - 0.21
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (100 holes)
      - 157 / 158
      - 13.8 / 14.0
      - 0.09
      - < 1e-14
      - 3e-14
    * - hole rims rounded (400 holes)
      - 2164 / 2189
      - 66.4 / 67.5
      - 0.03
      - < 1e-14
      - 1e-13
    * - hole rims rounded (1000 holes)
      - 16105 / 16363
      - 198 / 199
      - 0.01
      - 4e-14
      - 1e-13
    * - block, 4 edges chamfered
      - 2.21 / 2.23
      - 0.109 / 0.111
      - 0.05
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (10 holes)
      - 5.15 / 5.20
      - 1.18 / 1.19
      - 0.23
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (100 holes)
      - 151 / 151
      - 12.7 / 13.0
      - 0.08
      - < 1e-14
      - 3e-14
    * - hole rims chamfered (400 holes)
      - 2139 / 2166
      - 62.2 / 62.7
      - 0.03
      - 3e-14
      - 2e-13
    * - hole rims chamfered (1000 holes)
      - 16009 / 16229
      - 185 / 187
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
      - 0.398 / 0.403
      - 0.165 / 0.167
      - 0.41
      - < 1e-14
      - < 1e-14
    * - cylinder, wall drafted
      - 0.242 / 0.247
      - 1.42 / 1.43
      - 5.86
      - < 1e-14
      - < 1e-14
    * - block with a hole, offset
      - 2.92 / 2.93
      - 0.878 / 0.883
      - 0.30
      - < 1e-14
      - < 1e-14
    * - wing, offset inwards
      - refused
      - 23.4 / 23.5
      -
      -
      - 5e-13
    * - box, open at the top
      - 3.65 / 3.66
      - 0.207 / 0.209
      - 0.06
      - < 1e-14
      - < 1e-14
    * - cylinder, open at the top
      - 1.10 / 1.10
      - 0.891 / 0.895
      - 0.81
      - < 1e-14
      - < 1e-14
    * - wing, hollow, open at the tip
      - 420 / 421 **wrong**
      - 21.6 / 21.7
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
      - 11.2 / 11.3
      - 57.5 / 59.7
      - 5.12
      -
      -
    * - pocket ball corners
      - 6.15 / 6.17
      - 0.521 / 0.529
      - 0.08
      - < 1e-14
      - < 1e-14
    * - pocket two levels flush
      - 23.3 / 23.3
      - 6.81 / 6.83
      - 0.29
      -
      -
    * - corner three radii
      - 3.75 / 3.76
      - 15.4 / 15.6
      - 4.11
      -
      -
    * - corner four
      - 21.7 / 21.7
      - 21.7 / 22.0
      - 1.00
      -
      -
    * - corner four three
      - 18.0 / 18.1
      - 6.77 / 6.80
      - 0.38
      - 8e-6
      - 1e-8
    * - corner five three
      - 31.3 / 31.3
      - 6.27 / 6.29
      - 0.20
      - 3e-6
      - 1e-9
    * - corner six two radii
      - 32.6 / 32.7
      - 39.1 / 39.7
      - 1.20
      -
      -
    * - boss tangent to side
      - refused
      - 17.2 / 17.2
      -
      -
      -
    * - boss half in wall
      - 8.23 / 8.27
      - 10.8 / 10.9
      - 1.31
      -
      -
    * - boss on skin bored
      - 10.9 / 10.9
      - 6.90 / 6.94
      - 0.64
      -
      -
    * - boss inclined
      - 2.84 / 2.85
      - 2.98 / 3.00
      - 1.05
      -
      -
    * - casting boss
      - 1.40 / 1.41
      - 1.92 / 1.92
      - 1.37
      -
      -
    * - rib sloped end
      - 5.30 / 5.31
      - 8.37 / 8.39
      - 1.58
      -
      -
    * - ribs crossing
      - 19.0 / 19.1
      - 8.75 / 8.91
      - 0.46
      -
      -
    * - bracket gusset
      - 8.09 / 8.14
      - 8.07 / 8.11
      - 1.00
      -
      -
    * - step convex concave
      - 5.62 / 5.63
      - 6.20 / 6.22
      - 1.10
      -
      -
    * - panel curved skin
      - 32.4 / 32.5
      - 12.0 / 12.2
      - 0.37
      -
      -
    * - shell open through blend
      - 12.3 / 12.3 **wrong**
      - 15.7 / 15.8
      -
      - 4e+00
      - < 1e-14
    * - shell boss and step
      - 5.80 / 5.81
      - 1.44 / 1.44
      - 0.25
      - < 1e-14
      - < 1e-14
    * - shell thicker than blend
      - 22.4 / 22.5
      - 4.11 / 4.13
      - 0.18
      - 2e-14
      - < 1e-14
    * - bent sheet one side
      - 18.9 / 19.0 **wrong**
      - 14.3 / 14.4
      -
      - 1e-1
      - 1e-14
    * - offset round joints
      - 10.5 / 10.6
      - 3.35 / 3.37
      - 0.32
      - 2e-12
      - < 1e-14
    * - offset blends vanish
      - 25.8 / 25.9 **wrong**
      - 2.55 / 2.56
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
      - 3.29 / 3.31
      - 0.256 / 0.260
      - 0.08
      - 5e-14
      - < 1e-14
    * - wing, loft (20 sections)
      - 7.99 / 8.04
      - 0.693 / 0.701
      - 0.09
      - 5e-14
      - < 1e-14
    * - wing, loft (80 sections)
      - 26.0 / 26.1
      - 2.12 / 2.13
      - 0.08
      - 5e-14
      - < 1e-14
    * - wing, loft (320 sections)
      - 100 / 100
      - 8.49 / 8.65
      - 0.08
      - 5e-14
      - 1e-14
    * - frustum, ruled loft
      - 0.575 / 0.583
      - 0.226 / 0.229
      - 0.39
      - < 1e-14
      - < 1e-14
    * - pipe with a bend
      - 0.788 / 0.795
      - 0.312 / 0.315
      - 0.40
      - < 1e-14
      - < 1e-14
    * - tube along a spline
      - 2.48 / 2.49
      - 3.39 / 3.40
      - 1.37
      - 1e-6
      - 8e-14
    * - spring, 5 turns
      - 22.4 / 22.5
      - 8.61 / 8.63
      - 0.38
      - 2e-6
      - 2e-13
    * - star, extruded (10 corners)
      - 0.339 / 0.345
      - 0.115 / 0.117
      - 0.34
      - < 1e-14
      - < 1e-14
    * - star, extruded (100 corners)
      - 2.63 / 2.70
      - 0.768 / 0.775
      - 0.29
      - < 1e-14
      - < 1e-14
    * - star, extruded (400 corners)
      - 10.3 / 10.7
      - 3.28 / 3.30
      - 0.32
      - < 1e-14
      - < 1e-14
    * - star, extruded (1000 corners)
      - 26.1 / 27.7
      - 9.57 / 9.64
      - 0.37
      - 2e-14
      - 2e-14
    * - star, revolved (10 corners)
      - 0.758 / 0.762
      - 0.277 / 0.283
      - 0.37
      - < 1e-14
      - < 1e-14
    * - star, revolved (100 corners)
      - 6.35 / 6.42
      - 2.12 / 2.15
      - 0.33
      - < 1e-14
      - < 1e-14
    * - star, revolved (400 corners)
      - 25.0 / 25.6
      - 8.74 / 8.83
      - 0.35
      - 1e-5
      - < 1e-14
    * - star, revolved (1000 corners)
      - 63.2 / 65.0
      - 25.1 / 25.7
      - 0.40
      - 7e-7
      - < 1e-14
    * - interpolated spline (10 points)
      - 0.067 / 0.069
      - 0.038 / 0.038
      - 0.56
      - < 1e-14
      - < 1e-14
    * - interpolated spline (100 points)
      - 0.478 / 0.484
      - 0.360 / 0.366
      - 0.75
      - < 1e-14
      - < 1e-14
    * - interpolated spline (400 points)
      - 1.85 / 1.87
      - 1.48 / 1.49
      - 0.80
      - < 1e-14
      - < 1e-14
    * - interpolated spline (1000 points)
      - 4.61 / 4.65
      - 3.73 / 3.74
      - 0.81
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
      - 8.48 / 8.51
      - 9.70 / 9.74
      - 1.14
      - 2e-10
      - < 1e-14
    * - mass properties, joint rounded
      - 17.5 / 17.5
      - 13.4 / 13.4
      - 0.77
      - 9e-7
      - < 1e-14
    * - mass properties, block rounded
      - 3.22 / 3.23
      - 3.81 / 3.81
      - 1.18
      - 2e-14
      - < 1e-14
    * - mass properties, wing
      - 9.07 / 9.09
      - 4.72 / 4.73
      - 0.52
      - < 1e-14
      - < 1e-14
    * - mass properties, wing with 3 holes
      - 54.5 / 54.6
      - 40.8 / 41.1
      - 0.75
      - 5e-10
      - < 1e-14
    * - mass properties, plate (10 holes)
      - 9.28 / 9.33
      - 1.37 / 1.40
      - 0.15
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 88.0 / 88.2
      - 13.0 / 13.5
      - 0.15
      - < 1e-14
      - 1e-14
    * - mass properties, plate (400 holes)
      - 352 / 352
      - 53.7 / 58.3
      - 0.15
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 888 / 891
      - 150 / 151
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
      - 4.59 / 4.61
      - 9.70 / 9.74
      - 4e-6
    * - mass properties, joint rounded
      - 24.7 / 24.7
      - 13.4 / 13.4
      - 1e-6
    * - mass properties, block rounded
      - 2.71 / 2.71
      - 3.81 / 3.81
      - < 1e-14
    * - mass properties, wing
      - 0.504 / 0.507
      - 4.72 / 4.73
      - 2e-1
    * - mass properties, wing with 3 holes
      - 7.23 / 7.24
      - 40.8 / 41.1
      - 8e-2
    * - mass properties, plate (10 holes)
      - 1.25 / 1.25
      - 1.37 / 1.40
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 11.5 / 11.6
      - 13.0 / 13.5
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 45.9 / 46.1
      - 53.7 / 58.3
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 116 / 116
      - 150 / 151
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
      - 0.795 / 0.800
      - 0.079 / 0.083
      - 0.10
      - < 1e-14
      - < 1e-14
    * - torus and sphere, distance
      - 1.21 / 1.21
      - 0.112 / 0.116
      - 0.09
      - 1e-14
      - < 1e-14
    * - wing and sphere, distance
      - 4.35 / 4.37
      - 5.50 / 5.53
      - 1.26
      - < 1e-14
      - < 1e-14
    * - plate with 100 holes and sphere, distance
      - 13.3 / 13.5
      - 1.12 / 1.35
      - 0.08
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (10 points)
      - 1.46 / 1.48
      - 0.121 / 0.127
      - 0.08
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (100 points)
      - 13.8 / 14.0
      - 0.320 / 0.324
      - 0.02
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (400 points)
      - 54.9 / 55.6
      - 0.929 / 0.934
      - 0.02
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (1000 points)
      - 138 / 139
      - 2.17 / 2.18
      - 0.02
      - 2e-14
      - 2e-14
    * - points in a plate with 100 holes (10 points)
      - 7.22 / 7.43
      - 2.91 / 3.30
      - 0.40
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (100 points)
      - 28.2 / 28.7
      - 23.1 / 24.3
      - 0.82
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (400 points)
      - 93.1 / 95.2
      - 85.6 / 89.1
      - 0.92
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (1000 points)
      - 227 / 231
      - 200 / 217
      - 0.88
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
      - 7.96 / 8.00
      - 3.76 / 3.77
      - 0.47
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (100 holes)
      - 61.8 / 62.2
      - 40.1 / 40.5
      - 0.65
      - < 1e-14
      - 6e-14
    * - plate cut by a plane (400 holes)
      - 294 / 297
      - 213 / 213
      - 0.72
      - 1e-14
      - 7e-13
    * - plate cut by a plane (1000 holes)
      - 971 / 995
      - 768 / 770
      - 0.79
      - 1e-14
      - 4e-14
    * - torus cut by a plane
      - 1.55 / 1.56
      - 3.57 / 3.58
      - 2.31
      - < 1e-14
      - < 1e-14
    * - wing cut by a plane
      - 26.9 / 27.3
      - 3.27 / 3.28
      - 0.12
      - 6e-8
      - 2e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - plate cut by a plane (10 holes)
      - 5.81 / 5.83
    * - plate cut by a plane (100 holes)
      - 47.6 / 47.8
    * - plate cut by a plane (400 holes)
      - 200 / 201
    * - plate cut by a plane (1000 holes)
      - 575 / 585
    * - torus cut by a plane
      - 1.21 / 1.21
    * - wing cut by a plane
      - 70.2 / 70.7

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
      - 4.66 / 4.74
      - 0.980 / 1.05
      - 0.21
      - < 1e-14
      - < 1e-14
    * - STEP, write (100 holes)
      - 40.0 / 40.3
      - 6.91 / 7.18
      - 0.17
      - < 1e-14
      - 4e-14
    * - STEP, write (400 holes)
      - 265 / 267
      - 28.8 / 32.7
      - 0.11
      - < 1e-14
      - 5e-13
    * - STEP, write (1000 holes)
      - 1199 / 1208
      - 81.5 / 90.1
      - 0.07
      - 4e-14
      - 5e-13
    * - STEP, write, wing with 3 holes
      - 5.48 / 5.55
      - 6.49 / 6.53
      - 1.18
      - 6e-10
      - 3e-13
    * - STEP, read (10 holes)
      - 13.8 / 13.9
      - 4.57 / 4.73
      - 0.33
      - < 1e-14
      - < 1e-14
    * - STEP, read (100 holes)
      - 124 / 124
      - 38.2 / 38.5
      - 0.31
      - < 1e-14
      - 4e-14
    * - STEP, read (400 holes)
      - 801 / 803
      - 157 / 158
      - 0.20
      - < 1e-14
      - 2e-13
    * - STEP, read (1000 holes)
      - 3920 / 4034
      - 402 / 404
      - 0.10
      - 4e-14
      - 5e-13
    * - STEP, read, wing with 3 holes
      - 16.0 / 16.1
      - 19.3 / 19.6
      - 1.21
      - 6e-10
      - 3e-13
    * - IGES, write (10 holes)
      - 2.49 / 2.53
      - 1.51 / 1.53
      - 0.61
      - < 1e-14
      - < 1e-14
    * - IGES, write (100 holes)
      - 17.9 / 18.2
      - 9.37 / 9.56
      - 0.52
      - < 1e-14
      - 4e-14
    * - IGES, write (400 holes)
      - 75.8 / 76.4
      - 33.7 / 39.6
      - 0.44
      - < 1e-14
      - 5e-13
    * - IGES, write (1000 holes)
      - 209 / 215
      - 89.8 / 103
      - 0.43
      - 4e-14
      - 5e-13
    * - IGES, write, wing with 3 holes
      - 3.96 / 3.98
      - 6.48 / 6.51
      - 1.63
      - 1e-9
      - 2e-11
    * - IGES, read (10 holes)
      - 11.6 / 11.6
      - 4.21 / 4.26
      - 0.36
      - < 1e-14
      - < 1e-14
    * - IGES, read (100 holes)
      - 107 / 107
      - 37.5 / 37.9
      - 0.35
      - < 1e-14
      - 4e-14
    * - IGES, read (400 holes)
      - 728 / 731
      - 153 / 154
      - 0.21
      - < 1e-14
      - 2e-13
    * - IGES, read (1000 holes)
      - 3678 / 3679
      - 389 / 391
      - 0.11
      - 4e-14
      - 5e-13
    * - IGES, read, wing with 3 holes
      - 13.0 / 13.1
      - 18.6 / 18.9
      - 1.43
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
      - 27.8 / 27.9
      - 2.64 / 2.64
      - 0.09
      - 9e-3
      - 2e-2
    * - triangles, torus (deflection 0.01)
      - 66.6 / 66.9
      - 4.44 / 4.45
      - 0.07
      - 5e-3
      - 6e-3
    * - triangles, torus (deflection 0.002)
      - 393 / 395
      - 17.3 / 17.5
      - 0.04
      - 1e-3
      - 1e-3
    * - triangles, torus (deflection 0.0005)
      - 4482 / 4510
      - 67.4 / 67.6
      - 0.02
      - 3e-4
      - 3e-4
    * - triangles, plate (10 holes)
      - 13.8 / 13.9
      - 0.790 / 0.800
      - 0.06
      - 2e-3
      - 8e-3
    * - triangles, plate (100 holes)
      - 231 / 232
      - 7.15 / 7.65
      - 0.03
      - 2e-3
      - 8e-3
    * - triangles, plate (400 holes)
      - 1943 / 1944
      - 31.8 / 33.8
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (1000 holes)
      - 8962 / 8976
      - 93.9 / 99.6
      - 0.01
      - 2e-3
      - 8e-3
    * - triangles, wing with 3 holes
      - 179 / 179
      - 2.49 / 2.50
      - 0.01
      - 7e-3
      - 4e-3
    * - triangles, block rounded
      - 6.25 / 6.27
      - 0.687 / 0.699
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
      - 5.86
      - the check that the drafted walls do not run into each other, which OCCT does not make: it counts the turns of all facets around sample points on both sides of the walls
    * - pocket larger floor
      - 5.12
      - the corner patches: interpolating a surface of several pieces between the blends, with expressions that carry the derivatives, and checking that it is smooth and free of folds
    * - torus
      - 5.06
      - the recipe, the expressions of the dimensions and laying the outlines out in the charts of the new faces; OCCT stores numbers
    * - corner three radii
      - 4.11
      - the corner patches: interpolating a surface of several pieces between the blends, with expressions that carry the derivatives, and checking that it is smooth and free of folds
    * - cone
      - 3.78
      - the recipe, the expressions of the dimensions and laying the outlines out in the charts of the new faces; OCCT stores numbers
    * - cylinder
      - 2.61
      - the recipe, the expressions of the dimensions and laying the outlines out in the charts of the new faces; OCCT stores numbers
    * - box
      - 2.50
      - the recipe, the expressions of the coordinates and the Python interface; OCCT stores numbers
    * - torus cut by a plane
      - 2.31
      - triangulating the torus, with which the intersection curves are searched; OCCT has a formula for the circles
    * - IGES, write, wing with 3 holes
      - 1.63
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - rib sloped end
      - 1.58
      -
    * - IGES, read, wing with 3 holes
      - 1.43
      - triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - casting boss
      - 1.37
      -
    * - tube along a spline
      - 1.37
      - interpolating the sections with expressions, which carry the derivatives, by spline surfaces that are halved until the error is below 1e-11 of the length of the path; OCCT approximates the tube more coarsely, see the errors
    * - boss half in wall
      - 1.31
      -
    * - plate, holes together (1000 holes)
      - 1.28
      - intersections of plane and cylinder are searched and followed in general, with the distances of facet corners from the other surface; OCCT has closed formulas for pairs of simple surfaces
    * - wing and sphere, distance
      - 1.26
      - triangulating the wing and bounding how far its triangles lie from the surface, to prove that no nearer points exist; OCCT gives no bound
    * - STEP, read, wing with 3 holes
      - 1.21
      - triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - corner six two radii
      - 1.20
      - the corner patches: interpolating a surface of several pieces between the blends, with expressions that carry the derivatives, and checking that it is smooth and free of folds
    * - STEP, write, wing with 3 holes
      - 1.18
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - mass properties, block rounded
      - 1.18
      - the integral itself, refined until it changes by less than the tolerance, and the triangles of all faces, to check the volume in a second way
    * - mass properties, torus with a skew hole
      - 1.14
      - more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges
    * - step convex concave
      - 1.10
      -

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
      - 7.71 / 7.73
      - 4.32 / 4.32
      - 0.56
      - 5e-12
      - 3e-13
    * - 4
      - 84.4 / 84.5
      - 13.5 / 13.5
      - 0.16
      - 5e-12
      - 3e-13
    * - 16
      - 1189 / 1192
      - 76.7 / 76.9
      - 0.06
      - 6e-12
      - 3e-13
    * - 64
      - 18760 / 18773
      - 935 / 937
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
      - 121
      - 1.15
      - 4.80
      - 2.73
      - 103
    * - 4,407
      - 154
      - 1.47
      - 6.19
      - 3.30
      - 137
    * - 7,410
      - 259
      - 2.68
      - 11.1
      - 5.20
      - 250
    * - 16,204
      - 591
      - 7.56
      - 34.6
      - 11.4
      - 590

Repeating the measurements
--------------------------

``verification/speed/bench.sub`` builds one commit and runs everything on a node of a cluster; the head of ``bench.py`` lists the single steps. ``page.py`` then writes this page. All measured values, with those not shown here, are in ``verification/speed/results/asm-small.json``.
