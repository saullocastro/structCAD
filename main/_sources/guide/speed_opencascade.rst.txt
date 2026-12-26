.. Written by verification/speed/page.py from verification/speed/results/asm-small.json. Do not edit: change page.py or reasons.py and run it again.

Speed compared with OpenCASCADE
===============================

This page compares the running times of structCAD and OpenCASCADE (OCCT) for the operations that both have, and checks every result against a value that comes from neither. All numbers and figures are written by a program from one series of measurements; :doc:`12_occt` compares the two kernels in other respects.

Of the 172 cases that both kernels solve correctly, structCAD is faster in 148, OCCT in 16, and 8 differ by less than 10 %. The cases were chosen to cover the operations, not to be typical of a model, so these counts say less than the single lines.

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
      - commit ``18f8671d9``, GCC: (GNU) 11.2.1; GCC: (GNU) 4.8.5, ``-O2 -fno-math-errno -ffp-contract=off -std=gnu++17 -fPIC -fvisibility=hidden -flto=auto -fno-fat-lto-objects``
    * - OCCT
      - 8.0.1 (package novtk_h6e372de_101), GCC: (conda-forge gcc 15.3.0-4) 15.3.0; called through pythonocc 8.0.1.2
    * - Date
      - 2026-12-26 02:09, one node of queue asm-small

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
      - 0.052
      - 1.47
    * - cylinder
      - 0.014
      - 0.028
      - 2.05
    * - block - cylinder
      - 2.55
      - 2.72
      - 1.07
    * - plate, holes one by one (10 holes)
      - 40.5
      - 42.6
      - 1.05
    * - plate, holes together (10 holes)
      - 16.0
      - 17.7
      - 1.10
    * - mass properties, plate (10 holes)
      - 10.1
      - 10.2
      - 1.00
    * - plate, holes one by one (100 holes)
      - 1888
      - 1833
      - 0.97
    * - plate, holes together (100 holes)
      - 182
      - 194
      - 1.06
    * - mass properties, plate (100 holes)
      - 107
      - 104
      - 0.97
    * - block, 12 edges rounded
      - 8.94
      - 8.52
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
      - 2.3
      - 2.2
      - 1000
      - 1000
    * - plate, holes together
      - 1.7
      - 1.0
      - 3000
      - 3000
    * - panel, stiffeners together
      - 2.2
      - 1.1
      - 3000
      - 3000
    * - pipe with branches, together
      - 1.0
      - 1.1
      - 1000
      - 1000
    * - row of cubes, general fuse
      - 1.1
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
      - 1.1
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
      - 1.0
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
      - 2.2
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
      - 1.4
      - 1.1
      - 3000
      - 3000
    * - panel with n stiffeners, other thickness
      - 2.6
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
      - 1.6
      - 2.1
      - 3000
      - 3000
    * - triangles, plate
      - 1.7
      - 1.2
      - 1000
      - 1000
    * - derivatives of a volume
      - 2.0
      - 1.9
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
      - 0.052 / 0.053
      - 0.035 / 0.036
      - 0.68
      - < 1e-14
      - < 1e-14
    * - cylinder
      - 0.028 / 0.033
      - 0.017 / 0.019
      - 0.59
      - < 1e-14
      - < 1e-14
    * - cone
      - 0.028 / 0.033
      - 0.013 / 0.014
      - 0.46
      - < 1e-14
      - < 1e-14
    * - sphere
      - 0.027 / 0.032
      - 0.013 / 0.015
      - 0.47
      - < 1e-14
      - < 1e-14
    * - torus
      - 0.025 / 0.029
      - 0.016 / 0.019
      - 0.64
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
      - 2.72 / 3.29
      - 1.25 / 1.46
      - 0.46
      - < 1e-14
      - < 1e-14
    * - box + box, one corner inside
      - 4.45 / 5.25
      - 0.354 / 0.414
      - 0.08
      - < 1e-14
      - < 1e-14
    * - box & sphere
      - 23.8 / 25.8
      - 3.76 / 4.34
      - 0.16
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
      - 48.8 / 52.4
      - 3.56 / 4.09
      - 0.07
      - 1e-10
      - < 1e-14
    * - torus - skew cylinder
      - 70.8 / 75.0
      - 11.6 / 13.1
      - 0.16
      - 9e-10
      - 2e-13
    * - cone - skew cylinder
      - 42.0 / 45.6
      - 3.21 / 3.57
      - 0.08
      - 7e-11
      - < 1e-14
    * - sphere - cylinder off the centre
      - 52.0 / 56.3
      - 3.68 / 4.29
      - 0.07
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
      - 10.9 / 12.3
      - 5.02 / 5.95
      - 0.46
      - 3e-10
      - < 1e-14
    * - block + boss tangent to its sides
      - 5.54 / 6.59
      - 1.56 / 1.83
      - 0.28
      - < 1e-14
      - < 1e-14
    * - cylinder + sphere as its cap
      - 3.39 / 3.68
      - 2.37 / 2.72
      - 0.70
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
      - 1.78 / 2.14
      - 0.212 / 0.247
      - 0.12
      - < 1e-14
      - < 1e-14
    * - box + box, three common planes
      - 4.23 / 4.99
      - 0.399 / 0.467
      - 0.09
      - < 1e-14
      - < 1e-14
    * - identical boxes
      - 2.42 / 2.87
      - 0.367 / 0.429
      - 0.15
      - < 1e-14
      - < 1e-14
    * - cylinder + cylinder, stacked
      - 1.80 / 1.94
      - 1.48 / 1.54
      - 0.83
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
      - 42.6 / 43.5
      - 17.0 / 18.8
      - 0.40
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (100 holes)
      - 1833 / 1886
      - 648 / 659
      - 0.35
      - < 1e-14
      - 4e-14
    * - plate, holes one by one (400 holes)
      - 31754 / 31754
      - 10938 / 11553
      - 0.34
      - < 1e-14
      - 5e-13
    * - plate, holes one by one (1000 holes)
      - 254720 / 254720
      - 81263 / 81263
      - 0.32
      - 5e-14
      - 5e-13
    * - plate, holes together (10 holes)
      - 17.7 / 19.3
      - 11.1 / 13.2
      - 0.63
      - < 1e-14
      - < 1e-14
    * - plate, holes together (100 holes)
      - 194 / 203
      - 127 / 136
      - 0.66
      - < 1e-14
      - 4e-14
    * - plate, holes together (400 holes)
      - 985 / 995
      - 542 / 551
      - 0.55
      - < 1e-14
      - 4e-13
    * - plate, holes together (1000 holes)
      - 3403 / 3552
      - 1383 / 1393
      - 0.41
      - 5e-14
      - 6e-13
    * - plate, holes together (3000 holes)
      - 22422 / 22422
      - 4177 / 4493
      - 0.19
      - 2e-13
      - 8e-13
    * - panel, stiffeners together (10 stiffeners)
      - 14.2 / 15.6
      - 1.86 / 2.17
      - 0.13
      - < 1e-14
      - < 1e-14
    * - panel, stiffeners together (100 stiffeners)
      - 254 / 276
      - 21.5 / 25.2
      - 0.08
      - 3e-14
      - 2e-14
    * - panel, stiffeners together (400 stiffeners)
      - 2600 / 2603
      - 112 / 131
      - 0.04
      - 7e-14
      - 8e-14
    * - panel, stiffeners together (1000 stiffeners)
      - 19294 / 19587
      - 325 / 340
      - 0.02
      - 1e-13
      - 1e-13
    * - panel, stiffeners together (3000 stiffeners)
      - 224523 / 224523
      - 1052 / 1057
      - 0.00
      - 8e-14
      - 9e-13
    * - pipe with branches, together (10 branches)
      - 164 / 170
      - 14.9 / 17.6
      - 0.09
      - 1e-9
      - < 1e-14
    * - pipe with branches, together (100 branches)
      - 1725 / 1737
      - 159 / 170
      - 0.09
      - 2e-9
      - 7e-14
    * - pipe with branches, together (400 branches)
      - 7166 / 7287
      - 661 / 682
      - 0.09
      - 2e-9
      - 8e-14
    * - pipe with branches, together (1000 branches)
      - 18656 / 19138
      - 1853 / 1857
      - 0.10
      - 2e-9
      - 4e-13
    * - row of cubes, general fuse (10 cubes)
      - 9.85 / 10.3
      - 2.31 / 2.62
      - 0.23
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (100 cubes)
      - 129 / 153
      - 26.3 / 33.6
      - 0.20
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (400 cubes)
      - 652 / 715
      - 139 / 164
      - 0.21
      - 2e-14
      - < 1e-14
    * - row of cubes, general fuse (1000 cubes)
      - 1806 / 1905
      - 375 / 431
      - 0.21
      - 6e-14
      - 3e-14
    * - wing - 3 holes
      - 82.1 / 83.3
      - 28.0 / 29.3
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
      - 8.52 / 8.57
      - 0.293 / 0.353
      - 0.03
      - 2e-14
      - < 1e-14
    * - crossing cylinders, joint rounded
      - 8.00 / 8.17
      - 7.41 / 8.46
      - 0.93
      - 9e-7
      - < 1e-14
    * - hole rims rounded (10 holes)
      - 6.34 / 6.42
      - 1.47 / 1.73
      - 0.23
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (100 holes)
      - 170 / 171
      - 15.7 / 18.1
      - 0.09
      - < 1e-14
      - 3e-14
    * - hole rims rounded (400 holes)
      - 2333 / 2364
      - 86.6 / 89.6
      - 0.04
      - < 1e-14
      - 1e-13
    * - hole rims rounded (1000 holes)
      - 17375 / 17696
      - 259 / 272
      - 0.01
      - 4e-14
      - 1e-13
    * - block, 4 edges chamfered
      - 2.37 / 2.39
      - 0.116 / 0.150
      - 0.05
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (10 holes)
      - 5.62 / 5.66
      - 1.41 / 1.75
      - 0.25
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (100 holes)
      - 164 / 165
      - 16.1 / 17.9
      - 0.10
      - < 1e-14
      - 3e-14
    * - hole rims chamfered (400 holes)
      - 2591 / 2627
      - 84.8 / 87.2
      - 0.03
      - 3e-14
      - 2e-13
    * - hole rims chamfered (1000 holes)
      - 20112 / 20447
      - 245 / 250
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
      - 0.431 / 0.502
      - 0.167 / 0.215
      - 0.39
      - < 1e-14
      - < 1e-14
    * - cylinder, wall drafted
      - 0.262 / 0.307
      - 0.899 / 1.13
      - 3.43
      - < 1e-14
      - < 1e-14
    * - block with a hole, offset
      - 3.27 / 3.79
      - 0.910 / 1.08
      - 0.28
      - < 1e-14
      - < 1e-14
    * - wing, offset inwards
      - refused
      - 26.0 / 27.2
      -
      -
      - 5e-13
    * - box, open at the top
      - 4.04 / 4.70
      - 0.223 / 0.282
      - 0.06
      - < 1e-14
      - < 1e-14
    * - cylinder, open at the top
      - 1.25 / 1.53
      - 0.913 / 1.11
      - 0.73
      - < 1e-14
      - < 1e-14
    * - wing, hollow, open at the tip
      - 504 / 507 **wrong**
      - 23.9 / 24.4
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
      - 14.7 / 16.2
      - 61.3 / 68.3
      - 4.16
      -
      -
    * - pocket ball corners
      - 7.17 / 7.61
      - 0.699 / 0.808
      - 0.10
      - < 1e-14
      - < 1e-14
    * - pocket two levels flush
      - 27.0 / 28.1
      - 6.13 / 7.16
      - 0.23
      -
      -
    * - corner three radii
      - 4.79 / 5.40
      - 16.9 / 18.1
      - 3.54
      -
      -
    * - corner four
      - 25.3 / 26.6
      - 25.0 / 25.5
      - 0.99
      -
      -
    * - corner four three
      - 21.1 / 22.2
      - 7.10 / 8.43
      - 0.34
      - 8e-6
      - 1e-8
    * - corner five three
      - 36.5 / 38.0
      - 7.38 / 9.10
      - 0.20
      - 3e-6
      - 1e-9
    * - corner six two radii
      - 39.2 / 39.6
      - 41.4 / 43.9
      - 1.06
      -
      -
    * - boss tangent to side
      - refused
      - 20.4 / 22.9
      -
      -
      -
    * - boss half in wall
      - 9.19 / 10.3
      - 11.8 / 12.7
      - 1.28
      -
      -
    * - boss on skin bored
      - 13.0 / 14.4
      - 9.05 / 9.78
      - 0.69
      -
      -
    * - boss inclined
      - 3.84 / 4.28
      - 3.81 / 4.42
      - 0.99
      -
      -
    * - casting boss
      - 1.69 / 1.96
      - 2.22 / 2.55
      - 1.31
      -
      -
    * - rib sloped end
      - 6.07 / 6.55
      - 9.76 / 10.3
      - 1.61
      -
      -
    * - ribs crossing
      - 21.7 / 23.6
      - 10.2 / 11.4
      - 0.47
      -
      -
    * - bracket gusset
      - 9.10 / 10.2
      - 7.83 / 8.47
      - 0.86
      -
      -
    * - step convex concave
      - 6.50 / 7.40
      - 3.87 / 4.49
      - 0.59
      -
      -
    * - panel curved skin
      - 38.4 / 39.0
      - 14.4 / 15.6
      - 0.37
      -
      -
    * - shell open through blend
      - 13.8 / 15.4 **wrong**
      - 4.27 / 4.89
      -
      - 4e+00
      - < 1e-14
    * - shell boss and step
      - 6.49 / 7.47
      - 1.54 / 1.76
      - 0.24
      - < 1e-14
      - < 1e-14
    * - shell thicker than blend
      - 27.3 / 28.0
      - 4.56 / 5.46
      - 0.17
      - 2e-14
      - < 1e-14
    * - bent sheet one side
      - 22.0 / 23.3 **wrong**
      - 15.2 / 15.7
      -
      - 1e-1
      - 1e-14
    * - offset round joints
      - 11.9 / 12.1
      - 3.68 / 4.62
      - 0.31
      - 2e-12
      - < 1e-14
    * - offset blends vanish
      - 30.7 / 31.4 **wrong**
      - 2.81 / 3.52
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
      - 3.79 / 4.34
      - 0.303 / 0.358
      - 0.08
      - 5e-14
      - < 1e-14
    * - wing, loft (20 sections)
      - 8.97 / 10.2
      - 0.822 / 0.951
      - 0.09
      - 5e-14
      - < 1e-14
    * - wing, loft (80 sections)
      - 30.5 / 31.5
      - 2.64 / 3.05
      - 0.09
      - 5e-14
      - < 1e-14
    * - wing, loft (320 sections)
      - 120 / 121
      - 11.3 / 12.3
      - 0.09
      - 5e-14
      - 2e-14
    * - frustum, ruled loft
      - 0.631 / 0.741
      - 0.256 / 0.278
      - 0.41
      - < 1e-14
      - < 1e-14
    * - pipe with a bend
      - 0.876 / 1.05
      - 0.262 / 0.324
      - 0.30
      - < 1e-14
      - < 1e-14
    * - tube along a spline
      - 2.95 / 3.39
      - 3.93 / 4.48
      - 1.33
      - 1e-6
      - 8e-14
    * - spring, 5 turns
      - 26.4 / 27.2
      - 9.83 / 11.3
      - 0.37
      - 2e-6
      - 2e-13
    * - star, extruded (10 corners)
      - 0.373 / 0.443
      - 0.118 / 0.140
      - 0.32
      - < 1e-14
      - < 1e-14
    * - star, extruded (100 corners)
      - 2.94 / 3.40
      - 0.814 / 0.969
      - 0.28
      - < 1e-14
      - < 1e-14
    * - star, extruded (400 corners)
      - 12.0 / 13.3
      - 3.51 / 4.04
      - 0.29
      - < 1e-14
      - < 1e-14
    * - star, extruded (1000 corners)
      - 30.8 / 35.7
      - 10.4 / 12.4
      - 0.34
      - 2e-14
      - 2e-14
    * - star, revolved (10 corners)
      - 0.841 / 0.981
      - 0.224 / 0.284
      - 0.27
      - < 1e-14
      - < 1e-14
    * - star, revolved (100 corners)
      - 7.08 / 7.93
      - 1.79 / 2.07
      - 0.25
      - < 1e-14
      - < 1e-14
    * - star, revolved (400 corners)
      - 28.6 / 31.6
      - 7.71 / 9.15
      - 0.27
      - 1e-5
      - < 1e-14
    * - star, revolved (1000 corners)
      - 78.6 / 83.0
      - 23.9 / 26.8
      - 0.30
      - 7e-7
      - < 1e-14
    * - interpolated spline (10 points)
      - 0.074 / 0.089
      - 0.031 / 0.040
      - 0.41
      - < 1e-14
      - < 1e-14
    * - interpolated spline (100 points)
      - 0.523 / 0.605
      - 0.369 / 0.396
      - 0.71
      - < 1e-14
      - < 1e-14
    * - interpolated spline (400 points)
      - 2.02 / 2.18
      - 1.56 / 1.71
      - 0.77
      - < 1e-14
      - < 1e-14
    * - interpolated spline (1000 points)
      - 5.07 / 5.82
      - 3.61 / 4.50
      - 0.71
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
      - 9.18 / 9.90
      - 10.3 / 11.9
      - 1.13
      - 2e-10
      - < 1e-14
    * - mass properties, joint rounded
      - 19.4 / 21.5
      - 15.3 / 16.3
      - 0.79
      - 9e-7
      - < 1e-14
    * - mass properties, block rounded
      - 3.52 / 4.10
      - 4.10 / 4.79
      - 1.16
      - 2e-14
      - < 1e-14
    * - mass properties, wing
      - 9.87 / 11.0
      - 5.24 / 5.61
      - 0.53
      - < 1e-14
      - < 1e-14
    * - mass properties, wing with 3 holes
      - 63.4 / 64.9
      - 48.4 / 50.2
      - 0.76
      - 5e-10
      - < 1e-14
    * - mass properties, plate (10 holes)
      - 10.2 / 11.0
      - 1.55 / 1.92
      - 0.15
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 104 / 105
      - 16.5 / 18.6
      - 0.16
      - < 1e-14
      - 1e-14
    * - mass properties, plate (400 holes)
      - 422 / 423
      - 73.1 / 80.9
      - 0.17
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 1060 / 1074
      - 193 / 212
      - 0.18
      - < 1e-14
      - 7e-14
    * - mass properties, plate (3000 holes)
      - 3224 / 3238
      - 599 / 649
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
      - 5.00 / 5.58
      - 10.3 / 11.9
      - 4e-6
    * - mass properties, joint rounded
      - 28.9 / 29.5
      - 15.3 / 16.3
      - 1e-6
    * - mass properties, block rounded
      - 2.99 / 3.47
      - 4.10 / 4.79
      - < 1e-14
    * - mass properties, wing
      - 0.567 / 0.652
      - 5.24 / 5.61
      - 2e-1
    * - mass properties, wing with 3 holes
      - 7.88 / 8.82
      - 48.4 / 50.2
      - 8e-2
    * - mass properties, plate (10 holes)
      - 1.38 / 1.52
      - 1.55 / 1.92
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 12.9 / 14.3
      - 16.5 / 18.6
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 56.2 / 56.8
      - 73.1 / 80.9
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 144 / 144
      - 193 / 212
      - < 1e-14
    * - mass properties, plate (3000 holes)
      - 437 / 440
      - 599 / 649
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
      - 0.862 / 1.02
      - 0.082 / 0.102
      - 0.10
      - < 1e-14
      - < 1e-14
    * - torus and sphere, distance
      - 1.51 / 1.67
      - 0.123 / 0.151
      - 0.08
      - 1e-14
      - < 1e-14
    * - wing and sphere, distance
      - 5.06 / 5.98
      - 6.57 / 7.24
      - 1.30
      - < 1e-14
      - < 1e-14
    * - plate with 100 holes and sphere, distance
      - 15.6 / 17.3
      - 1.45 / 2.07
      - 0.09
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (10 points)
      - 1.60 / 1.90
      - 0.146 / 0.165
      - 0.09
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (100 points)
      - 15.6 / 17.5
      - 0.403 / 0.433
      - 0.03
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (400 points)
      - 65.1 / 71.1
      - 1.04 / 1.22
      - 0.02
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (1000 points)
      - 165 / 169
      - 2.46 / 3.02
      - 0.01
      - 2e-14
      - 2e-14
    * - points in a plate with 100 holes (10 points)
      - 8.57 / 10.0
      - 3.99 / 4.68
      - 0.47
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (100 points)
      - 35.2 / 36.6
      - 28.8 / 34.5
      - 0.82
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (400 points)
      - 115 / 118
      - 115 / 123
      - 1.00
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (1000 points)
      - 279 / 288
      - 272 / 285
      - 0.97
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
      - 9.09 / 10.2
      - 3.46 / 4.05
      - 0.38
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (100 holes)
      - 79.8 / 82.4
      - 38.8 / 42.5
      - 0.49
      - < 1e-14
      - 7e-14
    * - plate cut by a plane (400 holes)
      - 412 / 425
      - 173 / 178
      - 0.42
      - 1e-14
      - 7e-13
    * - plate cut by a plane (1000 holes)
      - 1407 / 1412
      - 456 / 466
      - 0.32
      - 1e-14
      - 5e-14
    * - torus cut by a plane
      - 1.69 / 2.01
      - 2.28 / 2.48
      - 1.35
      - < 1e-14
      - < 1e-14
    * - wing cut by a plane
      - 32.8 / 35.7
      - 3.45 / 3.65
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
      - 6.57 / 7.63
    * - plate cut by a plane (100 holes)
      - 59.7 / 61.0
    * - plate cut by a plane (400 holes)
      - 269 / 275
    * - plate cut by a plane (1000 holes)
      - 761 / 771
    * - torus cut by a plane
      - 1.31 / 1.54
    * - wing cut by a plane
      - 84.8 / 90.1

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
      - 5.74 / 6.63
      - 1.54 / 1.74
      - 0.27
      - < 1e-14
      - < 1e-14
    * - STEP, write (100 holes)
      - 53.7 / 55.5
      - 9.04 / 11.0
      - 0.17
      - < 1e-14
      - 4e-14
    * - STEP, write (400 holes)
      - 371 / 376
      - 42.5 / 50.2
      - 0.11
      - < 1e-14
      - 5e-13
    * - STEP, write (1000 holes)
      - 1613 / 1706
      - 115 / 146
      - 0.07
      - 4e-14
      - 5e-13
    * - STEP, write (3000 holes)
      - 12665 / 12665
      - 388 / 438
      - 0.03
      - 2e-13
      - 8e-13
    * - STEP, write, wing with 3 holes
      - 6.70 / 7.74
      - 8.56 / 9.71
      - 1.28
      - 6e-10
      - 3e-13
    * - STEP, read (10 holes)
      - 17.3 / 19.1
      - 6.06 / 7.24
      - 0.35
      - < 1e-14
      - < 1e-14
    * - STEP, read (100 holes)
      - 158 / 164
      - 41.5 / 54.4
      - 0.26
      - < 1e-14
      - 4e-14
    * - STEP, read (400 holes)
      - 1006 / 1078
      - 162 / 164
      - 0.16
      - < 1e-14
      - 2e-13
    * - STEP, read (1000 holes)
      - 5317 / 5450
      - 417 / 423
      - 0.08
      - 4e-14
      - 5e-13
    * - STEP, read (3000 holes)
      - 60714 / 60714
      - 1291 / 1306
      - 0.02
      - 2e-13
      - 2e-12
    * - STEP, read, wing with 3 holes
      - 19.6 / 21.7
      - 21.2 / 21.5
      - 1.08
      - 6e-10
      - 3e-13
    * - IGES, write (10 holes)
      - 3.09 / 3.59
      - 1.61 / 1.66
      - 0.52
      - < 1e-14
      - < 1e-14
    * - IGES, write (100 holes)
      - 23.8 / 26.6
      - 10.2 / 10.6
      - 0.43
      - < 1e-14
      - 4e-14
    * - IGES, write (400 holes)
      - 137 / 138
      - 38.4 / 42.8
      - 0.28
      - < 1e-14
      - 5e-13
    * - IGES, write (1000 holes)
      - 388 / 402
      - 100 / 112
      - 0.26
      - 4e-14
      - 5e-13
    * - IGES, write, wing with 3 holes
      - 4.72 / 5.75
      - 6.84 / 6.88
      - 1.45
      - 1e-9
      - 2e-11
    * - IGES, read (10 holes)
      - 14.3 / 15.9
      - 4.33 / 4.36
      - 0.30
      - < 1e-14
      - < 1e-14
    * - IGES, read (100 holes)
      - 136 / 140
      - 38.4 / 38.6
      - 0.28
      - < 1e-14
      - 4e-14
    * - IGES, read (400 holes)
      - 929 / 958
      - 155 / 157
      - 0.17
      - < 1e-14
      - 2e-13
    * - IGES, read (1000 holes)
      - 4839 / 4944
      - 400 / 404
      - 0.08
      - 4e-14
      - 5e-13
    * - IGES, read, wing with 3 holes
      - 15.5 / 18.1
      - 20.4 / 21.1
      - 1.32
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
      - 78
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
      - 99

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
      - 3496 / 3559
      - 1154 / 1181
      - 0.33
      - 7e-14
      - 1e-13
    * - plate with n holes, other radius (3000 holes)
      - 16177 / 16838
      - 3748 / 3785
      - 0.23
      - 1e-13
      - 2e-12
    * - panel with n stiffeners, other thickness (1000 stiffeners)
      - 11023 / 11219
      - 292 / 307
      - 0.03
      - 3e-13
      - 2e-13
    * - panel with n stiffeners, other thickness (3000 stiffeners)
      - 184431 / 184431
      - 998 / 1005
      - 0.01
      - 5e-13
      - 1e-13
    * - mass properties, panel (1000 stiffeners)
      - 907 / 915
      - 133 / 138
      - 0.15
      - 1e-13
      - 9e-14
    * - mass properties, panel (3000 stiffeners)
      - 2824 / 2824
      - 386 / 416
      - 0.14
      - 8e-14
      - 9e-13
    * - plate with n holes, checked (1000 holes)
      - 1447 / 1472
      - 4049 / 4078
      - 2.80
      - < 1e-14
      - < 1e-14
    * - plate with n holes, checked (3000 holes)
      - 14220 / 14220
      - 14033 / 15795
      - 0.99
      - < 1e-14
      - < 1e-14
    * - panel with n stiffeners, checked (1000 stiffeners)
      - 2058 / 2121
      - 1504 / 1536
      - 0.73
      - < 1e-14
      - < 1e-14
    * - panel with n stiffeners, checked (3000 stiffeners)
      - 12210 / 12210
      - 14400 / 14496
      - 1.18
      - < 1e-14
      - < 1e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - mass properties, panel (1000 stiffeners)
      - 141 / 143
    * - mass properties, panel (3000 stiffeners)
      - 436 / 436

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
      - 30.3 / 30.9
      - 2.91 / 3.39
      - 0.10
      - 9e-3
      - 2e-2
    * - triangles, torus (deflection 0.01)
      - 74.0 / 74.7
      - 4.95 / 5.74
      - 0.07
      - 5e-3
      - 6e-3
    * - triangles, torus (deflection 0.002)
      - 423 / 430
      - 20.0 / 21.6
      - 0.05
      - 1e-3
      - 1e-3
    * - triangles, torus (deflection 0.0005)
      - 4898 / 4927
      - 81.9 / 84.0
      - 0.02
      - 3e-4
      - 3e-4
    * - triangles, plate (10 holes)
      - 15.8 / 17.1
      - 0.940 / 1.10
      - 0.06
      - 2e-3
      - 8e-3
    * - triangles, plate (100 holes)
      - 362 / 365
      - 9.42 / 11.5
      - 0.03
      - 2e-3
      - 8e-3
    * - triangles, plate (400 holes)
      - 2772 / 2806
      - 46.0 / 50.8
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (1000 holes)
      - 13638 / 13931
      - 140 / 151
      - 0.01
      - 2e-3
      - 8e-3
    * - triangles, wing with 3 holes
      - 241 / 245
      - 2.92 / 3.06
      - 0.01
      - 7e-3
      - 4e-3
    * - triangles, block rounded
      - 7.03 / 8.13
      - 0.774 / 0.880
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
      - 4.16
      - the corner patches: interpolating a surface of several pieces between the blends, with expressions that carry the derivatives, and checking that it is smooth and free of folds
    * - corner three radii
      - 3.54
      - the corner patches: interpolating a surface of several pieces between the blends, with expressions that carry the derivatives, and checking that it is smooth and free of folds
    * - cylinder, wall drafted
      - 3.43
      - general walls, made as sheets and cut with their neighbours for any draft, and the triangles for the check that they do not run into each other, which OCCT does not make (a convex solid needs no counting of turns)
    * - plate with n holes, checked (1000 holes)
      - 2.80
      - the search for faces that run through each other, which takes most of the time and which BRepCheck_Analyzer of OCCT does not make; the faces are triangulated for it
    * - rib sloped end
      - 1.61
      - the mitres at the corners of the foot: the curve where two blends meet is solved for point by point on both surfaces, to rounding; the blend surfaces themselves take little
    * - IGES, write, wing with 3 holes
      - 1.45
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - torus cut by a plane
      - 1.35
      - triangulating the torus, with which the intersection curves are searched, and following them; OCCT has a formula for the circles
    * - tube along a spline
      - 1.33
      - interpolating the sections with expressions, which carry the derivatives, by spline surfaces that are halved until the error is below 1e-11 of the length of the path; OCCT approximates the tube more coarsely, see the errors
    * - IGES, read, wing with 3 holes
      - 1.32
      - triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - casting boss
      - 1.31
      - the draft, not the fillets: the check that the drafted walls do not run into each other counts the turns of all facets around sample points on both sides of the walls, which OCCT does not do
    * - wing and sphere, distance
      - 1.30
      - triangulating the wing and bounding how far its triangles lie from the surface, to prove that no nearer points exist; OCCT gives no bound
    * - boss half in wall
      - 1.28
      - the general method: it evaluates the spline surfaces of the blends and searches closest points on them, for the chains of rolling balls, the corners where the foot meets the wall, and the checks of the new faces
    * - STEP, write, wing with 3 holes
      - 1.28
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - panel with n stiffeners, checked (3000 stiffeners)
      - 1.18
      - the search for faces that run through each other, which takes most of the time and which BRepCheck_Analyzer of OCCT does not make; the faces are triangulated for it
    * - mass properties, block rounded
      - 1.16
      - the integral itself, refined until it changes by less than the tolerance, and the triangles of all faces, to check the volume in a second way
    * - mass properties, torus with a skew hole
      - 1.13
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
      - 8.63 / 9.98
      - 4.51 / 5.30
      - 0.52
      - 5e-12
      - 3e-13
    * - 4
      - 102 / 104
      - 14.4 / 16.5
      - 0.14
      - 5e-12
      - 3e-13
    * - 16
      - 1465 / 1470
      - 88.8 / 94.3
      - 0.06
      - 6e-12
      - 3e-13
    * - 64
      - 23405 / 23507
      - 1160 / 1168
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
      - 70.3
      - 1.48
      - 6.34
      - 3.03
      - 61.6
    * - 4,407
      - 86.9
      - 1.79
      - 7.35
      - 3.81
      - 78.6
    * - 7,410
      - 137
      - 3.07
      - 13.4
      - 5.94
      - 136
    * - 16,204
      - 285
      - 8.66
      - 44.3
      - 13.7
      - 282

Repeating the measurements
--------------------------

``verification/speed/bench.sub`` builds one commit and runs everything on a node of a cluster; the head of ``bench.py`` lists the single steps. ``page.py`` then writes this page. All measured values, with those not shown here, are in ``verification/speed/results/asm-small.json``.
