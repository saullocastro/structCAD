.. Written by verification/speed/page.py from verification/speed/results/asm-small.json. Do not edit: change page.py or reasons.py and run it again.

Speed compared with OpenCASCADE
===============================

This page compares the running times of structCAD and OpenCASCADE (OCCT) for the operations that both have, and checks every result against a value that comes from neither. All numbers and figures are written by a program from one series of measurements; :doc:`12_occt` compares the two kernels in other respects.

Of the 171 cases that both kernels solve correctly, structCAD is faster in 157, OCCT in 8, and 6 differ by less than 10 %. The cases were chosen to cover the operations, not to be typical of a model, so these counts say less than the single lines.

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
      - commit ``c779dffbd``, GCC: (GNU) 11.2.1; GCC: (GNU) 4.8.5, ``-O2 -fno-math-errno -ffp-contract=off -std=gnu++17 -fPIC -fvisibility=hidden -flto=auto -fno-fat-lto-objects``
    * - OCCT
      - 8.0.1 (package novtk_h6e372de_101), GCC: (conda-forge gcc 15.3.0-4) 15.3.0; called through pythonocc 8.0.1.2
    * - Date
      - 2026-12-26 10:16, one node of queue asm-small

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
      - 0.041
      - 1.20
    * - cylinder
      - 0.012
      - 0.025
      - 2.01
    * - block - cylinder
      - 2.35
      - 2.41
      - 1.02
    * - plate, holes one by one (10 holes)
      - 34.6
      - 35.2
      - 1.02
    * - plate, holes together (10 holes)
      - 14.3
      - 14.7
      - 1.03
    * - mass properties, plate (10 holes)
      - 9.34
      - 9.71
      - 1.04
    * - plate, holes one by one (100 holes)
      - 1495
      - 1495
      - 1.00
    * - plate, holes together (100 holes)
      - 154
      - 157
      - 1.02
    * - mass properties, plate (100 holes)
      - 91.8
      - 94.0
      - 1.02
    * - block, 12 edges rounded
      - 8.06
      - 8.23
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
      - 2.3
      - 1.8
      - 1000
      - 1000
    * - plate, holes together
      - 1.6
      - 1.1
      - 3000
      - 3000
    * - panel, stiffeners together
      - 2.4
      - 1.1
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
      - 0.9
      - 0.9
      - 1000
      - 1000
    * - mass properties, plate
      - 1.0
      - 1.1
      - 3000
      - 3000
    * - points to a torus, distances
      - 1.0
      - 0.8
      - 1000
      - 1000
    * - points in a plate with 100 holes
      - 0.9
      - 1.0
      - 1000
      - 1000
    * - plate cut by a plane
      - 1.3
      - 1.1
      - 1000
      - 1000
    * - STEP, write
      - 1.9
      - 1.2
      - 3000
      - 3000
    * - STEP, read
      - 2.1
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
      - 1.6
      - 1.1
      - 3000
      - 3000
    * - panel with n stiffeners, other thickness
      - 2.3
      - 1.0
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
      - 1.7
      - 1.1
      - 3000
      - 3000
    * - triangles, plate
      - 1.6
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
      - 0.041 / 0.043
      - 0.032 / 0.035
      - 0.79
      - < 1e-14
      - < 1e-14
    * - cylinder
      - 0.025 / 0.027
      - 0.021 / 0.022
      - 0.85
      - < 1e-14
      - < 1e-14
    * - cone
      - 0.025 / 0.027
      - 0.015 / 0.018
      - 0.60
      - < 1e-14
      - < 1e-14
    * - sphere
      - 0.025 / 0.026
      - 0.012 / 0.013
      - 0.48
      - < 1e-14
      - < 1e-14
    * - torus
      - 0.023 / 0.024
      - 0.016 / 0.016
      - 0.68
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
      - 2.41 / 2.54
      - 0.851 / 0.917
      - 0.35
      - < 1e-14
      - < 1e-14
    * - box + box, one corner inside
      - 3.94 / 4.17
      - 0.317 / 0.335
      - 0.08
      - < 1e-14
      - < 1e-14
    * - box & sphere
      - 21.1 / 21.7
      - 3.45 / 3.74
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
      - 40.4 / 40.8
      - 3.25 / 3.54
      - 0.08
      - 1e-10
      - < 1e-14
    * - torus - skew cylinder
      - 61.7 / 62.1
      - 11.0 / 11.3
      - 0.18
      - 9e-10
      - 2e-13
    * - cone - skew cylinder
      - 35.3 / 35.8
      - 3.17 / 3.24
      - 0.09
      - 7e-11
      - < 1e-14
    * - sphere - cylinder off the centre
      - 45.1 / 45.5
      - 3.48 / 3.72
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
      - 9.61 / 10.2
      - 4.29 / 4.65
      - 0.45
      - 3e-10
      - < 1e-14
    * - block + boss tangent to its sides
      - 4.91 / 5.28
      - 1.29 / 1.33
      - 0.26
      - < 1e-14
      - < 1e-14
    * - cylinder + sphere as its cap
      - 2.68 / 2.80
      - 2.20 / 2.37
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
      - 1.57 / 1.68
      - 0.201 / 0.207
      - 0.13
      - < 1e-14
      - < 1e-14
    * - box + box, three common planes
      - 3.64 / 3.89
      - 0.381 / 0.393
      - 0.10
      - < 1e-14
      - < 1e-14
    * - identical boxes
      - 2.15 / 2.29
      - 0.351 / 0.365
      - 0.16
      - < 1e-14
      - < 1e-14
    * - cylinder + cylinder, stacked
      - 1.37 / 1.47
      - 1.31 / 1.34
      - 0.95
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
      - 35.2 / 35.7
      - 9.60 / 10.4
      - 0.27
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (100 holes)
      - 1495 / 1503
      - 101 / 103
      - 0.07
      - < 1e-14
      - 4e-14
    * - plate, holes one by one (400 holes)
      - 25583 / 25583
      - 618 / 625
      - 0.02
      - < 1e-14
      - 5e-13
    * - plate, holes one by one (1000 holes)
      - 202381 / 202381
      - 3154 / 3161
      - 0.02
      - 5e-14
      - 5e-13
    * - plate, holes together (10 holes)
      - 14.7 / 15.4
      - 5.76 / 6.17
      - 0.39
      - < 1e-14
      - < 1e-14
    * - plate, holes together (100 holes)
      - 157 / 159
      - 59.3 / 63.4
      - 0.38
      - < 1e-14
      - 4e-14
    * - plate, holes together (400 holes)
      - 794 / 800
      - 253 / 272
      - 0.32
      - < 1e-14
      - 4e-13
    * - plate, holes together (1000 holes)
      - 2743 / 2811
      - 662 / 709
      - 0.24
      - 5e-14
      - 6e-13
    * - plate, holes together (3000 holes)
      - 16398 / 17149
      - 2162 / 2312
      - 0.13
      - 2e-13
      - 8e-13
    * - panel, stiffeners together (10 stiffeners)
      - 11.5 / 12.1
      - 1.61 / 1.76
      - 0.14
      - < 1e-14
      - < 1e-14
    * - panel, stiffeners together (100 stiffeners)
      - 199 / 219
      - 16.7 / 20.0
      - 0.08
      - 3e-14
      - 2e-14
    * - panel, stiffeners together (400 stiffeners)
      - 2014 / 2018
      - 95.2 / 104
      - 0.05
      - 7e-14
      - 8e-14
    * - panel, stiffeners together (1000 stiffeners)
      - 12692 / 12808
      - 264 / 269
      - 0.02
      - 1e-13
      - 1e-13
    * - panel, stiffeners together (3000 stiffeners)
      - 175264 / 175264
      - 887 / 890
      - 0.01
      - 8e-14
      - 9e-13
    * - pipe with branches, together (10 branches)
      - 134 / 135
      - 12.1 / 12.7
      - 0.09
      - 1e-9
      - < 1e-14
    * - pipe with branches, together (100 branches)
      - 1373 / 1379
      - 116 / 120
      - 0.08
      - 2e-9
      - 7e-14
    * - pipe with branches, together (400 branches)
      - 5830 / 5856
      - 493 / 504
      - 0.08
      - 2e-9
      - 8e-14
    * - pipe with branches, together (1000 branches)
      - 16214 / 16328
      - 1288 / 1313
      - 0.08
      - 2e-9
      - 4e-13
    * - row of cubes, general fuse (10 cubes)
      - 9.17 / 9.72
      - 2.18 / 2.27
      - 0.24
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (100 cubes)
      - 120 / 139
      - 23.1 / 26.9
      - 0.19
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (400 cubes)
      - 593 / 668
      - 114 / 142
      - 0.19
      - 2e-14
      - < 1e-14
    * - row of cubes, general fuse (1000 cubes)
      - 1751 / 1839
      - 308 / 366
      - 0.18
      - 6e-14
      - 3e-14
    * - wing - 3 holes
      - 80.8 / 81.6
      - 23.8 / 25.5
      - 0.29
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
      - 8.23 / 8.73
      - 0.249 / 0.275
      - 0.03
      - 2e-14
      - < 1e-14
    * - crossing cylinders, joint rounded
      - 8.66 / 9.08
      - 4.03 / 4.28
      - 0.47
      - 9e-7
      - < 1e-14
    * - hole rims rounded (10 holes)
      - 6.27 / 6.59
      - 1.12 / 1.22
      - 0.18
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (100 holes)
      - 169 / 169
      - 11.6 / 12.8
      - 0.07
      - < 1e-14
      - 3e-14
    * - hole rims rounded (400 holes)
      - 2342 / 2391
      - 65.3 / 69.6
      - 0.03
      - < 1e-14
      - 1e-13
    * - hole rims rounded (1000 holes)
      - 17688 / 18373
      - 194 / 201
      - 0.01
      - 4e-14
      - 1e-13
    * - block, 4 edges chamfered
      - 2.34 / 2.51
      - 0.112 / 0.120
      - 0.05
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (10 holes)
      - 5.47 / 5.93
      - 1.04 / 1.16
      - 0.19
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (100 holes)
      - 166 / 168
      - 11.5 / 12.9
      - 0.07
      - < 1e-14
      - 3e-14
    * - hole rims chamfered (400 holes)
      - 2330 / 2362
      - 63.6 / 66.1
      - 0.03
      - 3e-14
      - 2e-13
    * - hole rims chamfered (1000 holes)
      - 17857 / 18423
      - 194 / 196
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
      - 0.409 / 0.444
      - 0.134 / 0.144
      - 0.33
      - < 1e-14
      - < 1e-14
    * - cylinder, wall drafted
      - 0.246 / 0.268
      - 0.273 / 0.288
      - 1.11
      - < 1e-14
      - < 1e-14
    * - block with a hole, offset
      - 3.01 / 3.31
      - 0.852 / 0.887
      - 0.28
      - < 1e-14
      - < 1e-14
    * - wing, offset inwards
      - refused
      - 22.7 / 24.2
      -
      -
      - 5e-13
    * - box, open at the top
      - 3.74 / 4.10
      - 0.227 / 0.247
      - 0.06
      - < 1e-14
      - < 1e-14
    * - cylinder, open at the top
      - 1.19 / 1.36
      - 0.922 / 1.04
      - 0.78
      - < 1e-14
      - < 1e-14
    * - wing, hollow, open at the tip
      - 453 / 454 **wrong**
      - 20.8 / 22.2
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
      - 13.5 / 14.6
      - 18.6 / 20.8
      - 1.38
      -
      -
    * - pocket ball corners
      - 6.72 / 6.97
      - 0.589 / 0.680
      - 0.09
      - < 1e-14
      - < 1e-14
    * - pocket two levels flush
      - 24.1 / 25.5
      - 2.35 / 2.52
      - 0.10
      -
      -
    * - corner three radii
      - 4.40 / 4.88
      - 5.28 / 5.85
      - 1.20
      -
      -
    * - corner four
      - 23.2 / 23.8
      - 7.37 / 8.08
      - 0.32
      -
      -
    * - corner four three
      - 19.0 / 20.1
      - 6.46 / 6.98
      - 0.34
      - 8e-6
      - 1e-8
    * - corner five three
      - 33.3 / 34.3
      - 6.77 / 7.20
      - 0.20
      - 3e-6
      - 1e-9
    * - corner six two radii
      - 34.6 / 35.8
      - 12.0 / 13.3
      - 0.35
      -
      -
    * - boss tangent to side
      - refused
      - refused
      -
      -
      -
    * - boss half in wall
      - 8.83 / 9.19
      - 5.60 / 6.06
      - 0.63
      -
      -
    * - boss on skin bored
      - 11.8 / 12.8
      - 5.92 / 6.24
      - 0.50
      -
      -
    * - boss inclined
      - 3.57 / 3.86
      - 2.19 / 2.38
      - 0.61
      -
      -
    * - casting boss
      - 1.51 / 1.67
      - 0.748 / 0.832
      - 0.50
      -
      -
    * - rib sloped end
      - 5.63 / 5.88
      - 3.65 / 4.04
      - 0.65
      -
      -
    * - ribs crossing
      - 19.9 / 20.5
      - 3.95 / 4.29
      - 0.20
      -
      -
    * - bracket gusset
      - 8.41 / 8.94
      - 3.31 / 3.62
      - 0.39
      -
      -
    * - step convex concave
      - 6.02 / 6.51
      - refused
      -
      -
      -
    * - panel curved skin
      - 34.2 / 35.4
      - 5.76 / 6.28
      - 0.17
      -
      -
    * - shell open through blend
      - 12.9 / 13.7 **wrong**
      - 3.28 / 3.57
      -
      - 4e+00
      - < 1e-14
    * - shell boss and step
      - 6.07 / 6.54
      - 1.39 / 1.53
      - 0.23
      - < 1e-14
      - < 1e-14
    * - shell thicker than blend
      - 23.7 / 24.9
      - 4.22 / 4.65
      - 0.18
      - 2e-14
      - < 1e-14
    * - bent sheet one side
      - 20.0 / 21.0 **wrong**
      - 6.45 / 6.63
      -
      - 1e-1
      - < 1e-14
    * - offset round joints
      - 11.3 / 12.0
      - 3.52 / 3.79
      - 0.31
      - 2e-12
      - < 1e-14
    * - offset blends vanish
      - 27.5 / 28.6 **wrong**
      - 2.60 / 2.83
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
      - 3.50 / 3.83
      - 0.289 / 0.317
      - 0.08
      - 5e-14
      - < 1e-14
    * - wing, loft (20 sections)
      - 8.34 / 8.97
      - 0.776 / 0.862
      - 0.09
      - 5e-14
      - < 1e-14
    * - wing, loft (80 sections)
      - 27.4 / 28.4
      - 2.47 / 2.70
      - 0.09
      - 5e-14
      - < 1e-14
    * - wing, loft (320 sections)
      - 108 / 110
      - 9.51 / 10.2
      - 0.09
      - 5e-14
      - 2e-14
    * - frustum, ruled loft
      - 0.608 / 0.641
      - 0.229 / 0.257
      - 0.38
      - < 1e-14
      - < 1e-14
    * - pipe with a bend
      - 0.793 / 0.864
      - 0.243 / 0.257
      - 0.31
      - < 1e-14
      - < 1e-14
    * - tube along a spline
      - 2.70 / 2.98
      - 2.03 / 2.22
      - 0.75
      - 1e-6
      - 8e-14
    * - spring, 5 turns
      - 23.5 / 24.5
      - 5.37 / 5.53
      - 0.23
      - 2e-6
      - 2e-13
    * - star, extruded (10 corners)
      - 0.345 / 0.386
      - 0.110 / 0.119
      - 0.32
      - < 1e-14
      - < 1e-14
    * - star, extruded (100 corners)
      - 2.82 / 3.04
      - 0.695 / 0.779
      - 0.25
      - < 1e-14
      - < 1e-14
    * - star, extruded (400 corners)
      - 11.3 / 12.1
      - 3.14 / 3.38
      - 0.28
      - < 1e-14
      - < 1e-14
    * - star, extruded (1000 corners)
      - 29.2 / 32.5
      - 9.20 / 10.2
      - 0.31
      - 2e-14
      - 2e-14
    * - star, revolved (10 corners)
      - 0.772 / 0.847
      - 0.205 / 0.231
      - 0.27
      - < 1e-14
      - < 1e-14
    * - star, revolved (100 corners)
      - 6.75 / 7.10
      - 1.58 / 1.68
      - 0.23
      - < 1e-14
      - < 1e-14
    * - star, revolved (400 corners)
      - 27.8 / 28.4
      - 6.73 / 7.17
      - 0.24
      - 1e-5
      - < 1e-14
    * - star, revolved (1000 corners)
      - 69.5 / 75.6
      - 19.9 / 21.9
      - 0.29
      - 7e-7
      - < 1e-14
    * - interpolated spline (10 points)
      - 0.068 / 0.074
      - 0.025 / 0.027
      - 0.37
      - < 1e-14
      - < 1e-14
    * - interpolated spline (100 points)
      - 0.495 / 0.529
      - 0.234 / 0.251
      - 0.47
      - < 1e-14
      - < 1e-14
    * - interpolated spline (400 points)
      - 1.99 / 2.06
      - 0.958 / 1.03
      - 0.48
      - < 1e-14
      - < 1e-14
    * - interpolated spline (1000 points)
      - 4.72 / 5.09
      - 2.28 / 2.41
      - 0.48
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
      - 8.61 / 9.16
      - 11.7 / 12.8
      - 1.36
      - 2e-10
      - < 1e-14
    * - mass properties, joint rounded
      - 17.9 / 18.9
      - 13.4 / 14.5
      - 0.75
      - 9e-7
      - < 1e-14
    * - mass properties, block rounded
      - 3.28 / 3.55
      - 3.20 / 3.51
      - 0.97
      - 2e-14
      - < 1e-14
    * - mass properties, wing
      - 9.17 / 9.86
      - 4.89 / 5.46
      - 0.53
      - < 1e-14
      - < 1e-14
    * - mass properties, wing with 3 holes
      - 57.4 / 58.5
      - 46.6 / 49.8
      - 0.81
      - 5e-10
      - < 1e-14
    * - mass properties, plate (10 holes)
      - 9.71 / 10.1
      - 1.72 / 1.81
      - 0.18
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 94.0 / 95.3
      - 15.6 / 17.5
      - 0.17
      - < 1e-14
      - 1e-14
    * - mass properties, plate (400 holes)
      - 378 / 380
      - 66.9 / 74.5
      - 0.18
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 956 / 960
      - 174 / 202
      - 0.18
      - < 1e-14
      - 6e-14
    * - mass properties, plate (3000 holes)
      - 2726 / 2761
      - 555 / 623
      - 0.20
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
      - 4.59 / 4.97
      - 11.7 / 12.8
      - 4e-6
    * - mass properties, joint rounded
      - 25.6 / 26.6
      - 13.4 / 14.5
      - 1e-6
    * - mass properties, block rounded
      - 2.74 / 2.96
      - 3.20 / 3.51
      - < 1e-14
    * - mass properties, wing
      - 0.509 / 0.553
      - 4.89 / 5.46
      - 2e-1
    * - mass properties, wing with 3 holes
      - 7.26 / 7.85
      - 46.6 / 49.8
      - 8e-2
    * - mass properties, plate (10 holes)
      - 1.27 / 1.38
      - 1.72 / 1.81
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 11.8 / 12.6
      - 15.6 / 17.5
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 50.4 / 50.9
      - 66.9 / 74.5
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 128 / 130
      - 174 / 202
      - < 1e-14
    * - mass properties, plate (3000 holes)
      - 366 / 372
      - 555 / 623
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
      - 0.799 / 0.814
      - 0.083 / 0.089
      - 0.10
      - < 1e-14
      - < 1e-14
    * - torus and sphere, distance
      - 1.21 / 1.28
      - 0.113 / 0.117
      - 0.09
      - 1e-14
      - < 1e-14
    * - wing and sphere, distance
      - 4.37 / 4.68
      - 4.69 / 4.77
      - 1.07
      - < 1e-14
      - < 1e-14
    * - plate with 100 holes and sphere, distance
      - 13.6 / 14.4
      - 1.53 / 1.77
      - 0.11
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (10 points)
      - 1.50 / 1.57
      - 0.142 / 0.147
      - 0.09
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (100 points)
      - 14.2 / 14.9
      - 0.537 / 0.578
      - 0.04
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (400 points)
      - 57.9 / 58.6
      - 1.54 / 1.59
      - 0.03
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (1000 points)
      - 143 / 145
      - 3.33 / 3.48
      - 0.02
      - 2e-14
      - 2e-14
    * - points in a plate with 100 holes (10 points)
      - 7.46 / 8.02
      - 3.00 / 3.26
      - 0.40
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (100 points)
      - 29.4 / 30.4
      - 23.1 / 24.9
      - 0.78
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (400 points)
      - 98.8 / 99.8
      - 91.2 / 97.2
      - 0.92
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (1000 points)
      - 235 / 241
      - 227 / 241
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
      - 8.02 / 8.49
      - 1.87 / 2.07
      - 0.23
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (100 holes)
      - 67.2 / 67.7
      - 19.4 / 21.8
      - 0.29
      - < 1e-14
      - 6e-14
    * - plate cut by a plane (400 holes)
      - 335 / 343
      - 94.2 / 96.4
      - 0.28
      - 1e-14
      - 7e-13
    * - plate cut by a plane (1000 holes)
      - 1117 / 1146
      - 254 / 260
      - 0.23
      - 1e-14
      - 4e-14
    * - torus cut by a plane
      - 1.55 / 1.64
      - 0.535 / 0.545
      - 0.35
      - < 1e-14
      - < 1e-14
    * - wing cut by a plane
      - 28.1 / 29.2
      - 3.07 / 3.31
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
      - 5.86 / 6.21
    * - plate cut by a plane (100 holes)
      - 50.8 / 51.4
    * - plate cut by a plane (400 holes)
      - 223 / 226
    * - plate cut by a plane (1000 holes)
      - 644 / 653
    * - torus cut by a plane
      - 1.21 / 1.28
    * - wing cut by a plane
      - 73.0 / 73.9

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
      - 4.78 / 5.32
      - 1.13 / 1.49
      - 0.24
      - < 1e-14
      - < 1e-14
    * - STEP, write (100 holes)
      - 43.3 / 44.3
      - 8.34 / 8.92
      - 0.19
      - < 1e-14
      - 4e-14
    * - STEP, write (400 holes)
      - 301 / 309
      - 35.9 / 41.8
      - 0.12
      - < 1e-14
      - 5e-13
    * - STEP, write (1000 holes)
      - 1337 / 1364
      - 99.1 / 117
      - 0.07
      - 4e-14
      - 5e-13
    * - STEP, write (3000 holes)
      - 10688 / 10688
      - 381 / 385
      - 0.04
      - 2e-13
      - 8e-13
    * - STEP, write, wing with 3 holes
      - 6.34 / 6.67
      - 7.20 / 7.69
      - 1.14
      - 6e-10
      - 1e-12
    * - STEP, read (10 holes)
      - 15.3 / 15.9
      - 4.78 / 5.39
      - 0.31
      - < 1e-14
      - < 1e-14
    * - STEP, read (100 holes)
      - 135 / 138
      - 38.0 / 38.9
      - 0.28
      - < 1e-14
      - 4e-14
    * - STEP, read (400 holes)
      - 898 / 908
      - 148 / 149
      - 0.16
      - < 1e-14
      - 2e-13
    * - STEP, read (1000 holes)
      - 4406 / 4540
      - 375 / 380
      - 0.09
      - 4e-14
      - 5e-13
    * - STEP, read (3000 holes)
      - 46490 / 46490
      - 1136 / 1141
      - 0.02
      - 2e-13
      - 2e-12
    * - STEP, read, wing with 3 holes
      - 17.6 / 18.3
      - 20.1 / 21.1
      - 1.14
      - 6e-10
      - 3e-13
    * - IGES, write (10 holes)
      - 2.82 / 3.09
      - 2.06 / 2.34
      - 0.73
      - < 1e-14
      - < 1e-14
    * - IGES, write (100 holes)
      - 19.8 / 21.5
      - 12.1 / 13.6
      - 0.61
      - < 1e-14
      - 4e-14
    * - IGES, write (400 holes)
      - 100 / 102
      - 46.2 / 53.7
      - 0.46
      - < 1e-14
      - 5e-13
    * - IGES, write (1000 holes)
      - 286 / 291
      - 118 / 139
      - 0.41
      - 4e-14
      - 5e-13
    * - IGES, write, wing with 3 holes
      - 4.35 / 4.62
      - 6.94 / 7.55
      - 1.59
      - 1e-9
      - 2e-11
    * - IGES, read (10 holes)
      - 12.6 / 13.3
      - 3.88 / 4.25
      - 0.31
      - < 1e-14
      - < 1e-14
    * - IGES, read (100 holes)
      - 115 / 117
      - 34.6 / 36.0
      - 0.30
      - < 1e-14
      - 4e-14
    * - IGES, read (400 holes)
      - 794 / 800
      - 142 / 144
      - 0.18
      - < 1e-14
      - 2e-13
    * - IGES, read (1000 holes)
      - 4009 / 4041
      - 367 / 371
      - 0.09
      - 4e-14
      - 5e-13
    * - IGES, read, wing with 3 holes
      - 14.3 / 15.1
      - 18.8 / 20.1
      - 1.31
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
      - 25
    * - STEP, write (100 holes)
      - 394
      - 216
    * - STEP, write (400 holes)
      - 1,588
      - 886
    * - STEP, write (1000 holes)
      - 3,985
      - 2,254
    * - STEP, write (3000 holes)
      - 12,293
      - 6,952
    * - STEP, write, wing with 3 holes
      - 108
      - 73
    * - IGES, write (10 holes)
      - 57
      - 67
    * - IGES, write (100 holes)
      - 447
      - 565
    * - IGES, write (400 holes)
      - 1,749
      - 2,231
    * - IGES, write (1000 holes)
      - 4,364
      - 5,576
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
      - 2903 / 3008
      - 742 / 771
      - 0.26
      - 7e-14
      - 1e-13
    * - plate with n holes, other radius (3000 holes)
      - 17325 / 18300
      - 2501 / 2502
      - 0.14
      - 1e-13
      - 2e-12
    * - panel with n stiffeners, other thickness (1000 stiffeners)
      - 14079 / 14472
      - 358 / 369
      - 0.03
      - 3e-13
      - 2e-13
    * - panel with n stiffeners, other thickness (3000 stiffeners)
      - 179156 / 179156
      - 1091 / 1101
      - 0.01
      - 5e-13
      - 1e-13
    * - mass properties, panel (1000 stiffeners)
      - 754 / 776
      - 155 / 158
      - 0.21
      - 1e-13
      - 9e-14
    * - mass properties, panel (3000 stiffeners)
      - 2314 / 2314
      - 445 / 491
      - 0.19
      - 8e-14
      - 9e-13
    * - plate with n holes, checked (1000 holes)
      - 1204 / 1219
      - 1097 / 1167
      - 0.91
      - < 1e-14
      - < 1e-14
    * - plate with n holes, checked (3000 holes)
      - 11733 / 11733
      - 3552 / 3747
      - 0.30
      - < 1e-14
      - < 1e-14
    * - panel with n stiffeners, checked (1000 stiffeners)
      - 1736 / 1786
      - 391 / 432
      - 0.23
      - < 1e-14
      - < 1e-14
    * - panel with n stiffeners, checked (3000 stiffeners)
      - 11461 / 11461
      - 1258 / 1358
      - 0.11
      - < 1e-14
      - < 1e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - mass properties, panel (1000 stiffeners)
      - 116 / 120
    * - mass properties, panel (3000 stiffeners)
      - 352 / 352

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
      - 28.9 / 30.2
      - 2.64 / 2.79
      - 0.09
      - 9e-3
      - 2e-2
    * - triangles, torus (deflection 0.01)
      - 70.6 / 72.9
      - 4.44 / 4.70
      - 0.06
      - 5e-3
      - 6e-3
    * - triangles, torus (deflection 0.002)
      - 420 / 427
      - 18.1 / 18.8
      - 0.04
      - 1e-3
      - 1e-3
    * - triangles, torus (deflection 0.0005)
      - 4659 / 4676
      - 73.1 / 74.1
      - 0.02
      - 3e-4
      - 3e-4
    * - triangles, plate (10 holes)
      - 14.1 / 14.3
      - 0.819 / 0.895
      - 0.06
      - 2e-3
      - 8e-3
    * - triangles, plate (100 holes)
      - 267 / 269
      - 8.38 / 9.32
      - 0.03
      - 2e-3
      - 8e-3
    * - triangles, plate (400 holes)
      - 2246 / 2253
      - 39.1 / 42.0
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (1000 holes)
      - 9582 / 9591
      - 114 / 122
      - 0.01
      - 2e-3
      - 8e-3
    * - triangles, wing with 3 holes
      - 199 / 201
      - 2.60 / 2.80
      - 0.01
      - 7e-3
      - 4e-3
    * - triangles, block rounded
      - 6.36 / 6.73
      - 0.751 / 0.784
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
    * - IGES, write, wing with 3 holes
      - 1.59
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - pocket larger floor
      - 1.38
      - the corner patches: about a third of the time makes their control points as expressions, which carry the derivatives, a fifth checks that they are smooth and free of folds, and a tenth that no other face is in their way; OCCT makes neither derivatives nor these checks
    * - mass properties, torus with a skew hole
      - 1.36
      - more accurate rule: panels are refined until the integral over every face changes by less than the tolerance; most of the time goes to evaluating surfaces and closest points on edges
    * - IGES, read, wing with 3 holes
      - 1.31
      - triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - corner three radii
      - 1.20
      - the corner patches: about a third of the time makes their control points as expressions, which carry the derivatives, a fifth checks that they are smooth and free of folds, and a tenth that no other face is in their way; OCCT makes neither derivatives nor these checks
    * - STEP, read, wing with 3 holes
      - 1.14
      - triangulating the faces, with which they are checked, and projecting the edges on the spline surfaces, to measure how far they lie beside their faces
    * - STEP, write, wing with 3 holes
      - 1.14
      - fitting splines to the intersection curves until the error is below a billionth of their length; OCCT stored splines when it made the Boolean
    * - cylinder, wall drafted
      - 1.11
      - the general way for any wall: vertices and edges are solved again on the new surfaces, outlines are tested for crossings, and pairs of faces are proved to stay apart, which OCCT does not do; no single step stands out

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
      - 7.73 / 8.15
      - 3.82 / 4.09
      - 0.49
      - 5e-12
      - 3e-13
    * - 4
      - 87.8 / 88.9
      - 11.2 / 12.0
      - 0.13
      - 5e-12
      - 3e-13
    * - 16
      - 1266 / 1274
      - 69.3 / 69.9
      - 0.05
      - 6e-12
      - 3e-13
    * - 64
      - 20149 / 20271
      - 951 / 957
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
      - 31.1
      - 1.36
      - 2.63
      - 2.33
      - 29.5
    * - 4,380
      - 37.0
      - 1.64
      - 3.25
      - 2.73
      - 35.6
    * - 7,424
      - 53.9
      - 2.80
      - 5.61
      - 4.31
      - 53.8
    * - 16,377
      - 104
      - 7.29
      - 15.4
      - 9.45
      - 104

Repeating the measurements
--------------------------

``verification/speed/bench.sub`` builds one commit and runs everything on a node of a cluster; the head of ``bench.py`` lists the single steps. ``page.py`` then writes this page. All measured values, with those not shown here, are in ``verification/speed/results/asm-small.json``.
