.. Written by verification/speed/page.py from verification/speed/results/asm-small.json. Do not edit: change page.py or reasons.py and run it again.

Times of all cases
==================

The single measurements behind :doc:`speed_opencascade`, which says how they were made. Times in milliseconds, best / median.

Primitives
----------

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
      - 0.032 / 0.033
      - 0.75
      - < 1e-14
      - < 1e-14
    * - cylinder
      - 0.026 / 0.027
      - 0.017 / 0.020
      - 0.64
      - < 1e-14
      - < 1e-14
    * - cone
      - 0.027 / 0.027
      - 0.017 / 0.017
      - 0.61
      - < 1e-14
      - < 1e-14
    * - sphere
      - 0.026 / 0.027
      - 0.013 / 0.013
      - 0.48
      - < 1e-14
      - < 1e-14
    * - torus
      - 0.024 / 0.024
      - 0.014 / 0.015
      - 0.60
      - < 1e-14
      - < 1e-14

Booleans of two bodies: simple
------------------------------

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
      - 2.44 / 2.49
      - 0.707 / 0.719
      - 0.29
      - < 1e-14
      - < 1e-14
    * - box + box, one corner inside
      - 3.90 / 3.94
      - 0.337 / 0.341
      - 0.09
      - < 1e-14
      - < 1e-14
    * - box & sphere
      - 20.3 / 20.4
      - 3.39 / 3.42
      - 0.17
      - 1e-10
      - < 1e-14

Booleans of two bodies: skew
----------------------------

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
      - 38.8 / 39.0
      - 3.22 / 3.23
      - 0.08
      - 1e-10
      - < 1e-14
    * - torus - skew cylinder
      - 59.2 / 60.0
      - 9.80 / 9.86
      - 0.17
      - 9e-10
      - 2e-13
    * - cone - skew cylinder
      - 34.0 / 34.1
      - 2.82 / 2.93
      - 0.08
      - 7e-11
      - < 1e-14
    * - sphere - cylinder off the centre
      - 43.2 / 43.9
      - 3.28 / 3.39
      - 0.08
      - 2e-11
      - < 1e-14

Booleans of two bodies: tangent
-------------------------------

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
      - 9.78 / 9.82
      - 4.24 / 4.25
      - 0.43
      - 3e-10
      - < 1e-14
    * - block + boss tangent to its sides
      - 5.09 / 5.11
      - 1.18 / 1.25
      - 0.23
      - < 1e-14
      - < 1e-14
    * - cylinder + sphere as its cap
      - 2.79 / 2.82
      - 2.11 / 2.20
      - 0.76
      - < 1e-14
      - < 1e-14

Booleans of two bodies: coplanar faces
--------------------------------------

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
      - 1.65 / 1.66
      - 0.206 / 0.208
      - 0.13
      - < 1e-14
      - < 1e-14
    * - box + box, three common planes
      - 3.82 / 3.84
      - 0.415 / 0.418
      - 0.11
      - < 1e-14
      - < 1e-14
    * - identical boxes
      - 2.26 / 2.28
      - 0.347 / 0.350
      - 0.15
      - < 1e-14
      - < 1e-14
    * - cylinder + cylinder, stacked
      - 1.43 / 1.45
      - 1.27 / 1.32
      - 0.89
      - < 1e-14
      - < 1e-14

Booleans of many bodies
-----------------------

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
      - 34.2 / 36.0
      - 7.92 / 7.94
      - 0.23
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (100 holes)
      - 1451 / 1490
      - 67.5 / 67.6
      - 0.05
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (400 holes)
      - 23095 / 23145
      - 324 / 325
      - 0.01
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (1000 holes)
      - 176434 / 176434
      - 1102 / 1122
      - 0.01
      - 5e-14
      - < 1e-14
    * - plate, holes together (10 holes)
      - 14.6 / 14.8
      - 4.30 / 4.32
      - 0.30
      - < 1e-14
      - < 1e-14
    * - plate, holes together (100 holes)
      - 149 / 151
      - 40.4 / 40.6
      - 0.27
      - < 1e-14
      - < 1e-14
    * - plate, holes together (400 holes)
      - 739 / 749
      - 166 / 181
      - 0.23
      - < 1e-14
      - 5e-14
    * - plate, holes together (1000 holes)
      - 2604 / 2702
      - 456 / 489
      - 0.18
      - 5e-14
      - 6e-14
    * - plate, holes together (3000 holes)
      - 15838 / 16690
      - 1570 / 1622
      - 0.10
      - 2e-13
      - < 1e-14
    * - panel, stiffeners together (10 stiffeners)
      - 11.0 / 11.1
      - 1.77 / 1.78
      - 0.16
      - < 1e-14
      - < 1e-14
    * - panel, stiffeners together (100 stiffeners)
      - 175 / 180
      - 16.9 / 17.4
      - 0.10
      - 3e-14
      - 2e-14
    * - panel, stiffeners together (400 stiffeners)
      - 1813 / 1819
      - 75.2 / 84.1
      - 0.04
      - 7e-14
      - 8e-14
    * - panel, stiffeners together (1000 stiffeners)
      - 10708 / 11045
      - 228 / 236
      - 0.02
      - 1e-13
      - 1e-13
    * - panel, stiffeners together (3000 stiffeners)
      - 109046 / 109046
      - 824 / 832
      - 0.01
      - 8e-14
      - 1e-12
    * - pipe with branches, together (10 branches)
      - 128 / 128
      - 11.5 / 11.5
      - 0.09
      - 1e-9
      - < 1e-14
    * - pipe with branches, together (100 branches)
      - 1297 / 1364
      - 107 / 108
      - 0.08
      - 2e-9
      - 7e-14
    * - pipe with branches, together (400 branches)
      - 5480 / 5503
      - 436 / 444
      - 0.08
      - 2e-9
      - 8e-14
    * - pipe with branches, together (1000 branches)
      - 15256 / 15329
      - 1127 / 1167
      - 0.07
      - 2e-9
      - 3e-13
    * - row of cubes, general fuse (10 cubes)
      - 8.84 / 8.95
      - 1.95 / 1.97
      - 0.22
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (100 cubes)
      - 98.6 / 105
      - 19.2 / 19.8
      - 0.20
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (400 cubes)
      - 488 / 531
      - 82.1 / 92.2
      - 0.17
      - 2e-14
      - < 1e-14
    * - row of cubes, general fuse (1000 cubes)
      - 1507 / 1551
      - 230 / 265
      - 0.15
      - 6e-14
      - 3e-14
    * - wing - 3 holes
      - 75.9 / 76.1
      - 20.0 / 20.1
      - 0.26
      - 6e-10
      - 4e-13

Fillets and chamfers
--------------------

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
      - 8.05 / 8.09
      - 0.251 / 0.254
      - 0.03
      - 2e-14
      - < 1e-14
    * - crossing cylinders, joint rounded
      - 7.33 / 7.35
      - 3.56 / 3.58
      - 0.49
      - 9e-7
      - < 1e-14
    * - hole rims rounded (10 holes)
      - 6.02 / 6.05
      - 0.857 / 0.866
      - 0.14
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (100 holes)
      - 159 / 160
      - 9.56 / 9.75
      - 0.06
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (400 holes)
      - 2199 / 2216
      - 49.6 / 53.1
      - 0.02
      - < 1e-14
      - 3e-14
    * - hole rims rounded (1000 holes)
      - 16309 / 16512
      - 152 / 156
      - 0.01
      - 4e-14
      - 8e-14
    * - block, 4 edges chamfered
      - 2.21 / 2.23
      - 0.111 / 0.113
      - 0.05
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (10 holes)
      - 5.17 / 5.21
      - 0.830 / 0.836
      - 0.16
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (100 holes)
      - 152 / 153
      - 9.31 / 9.45
      - 0.06
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (400 holes)
      - 2149 / 2191
      - 48.1 / 49.3
      - 0.02
      - 3e-14
      - 6e-14
    * - hole rims chamfered (1000 holes)
      - 16239 / 16248
      - 148 / 151
      - 0.01
      - 7e-14
      - 4e-14

Drafts, offsets and shells
--------------------------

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
      - 0.399 / 0.406
      - 0.136 / 0.138
      - 0.34
      - < 1e-14
      - < 1e-14
    * - cylinder, wall drafted
      - 0.244 / 0.246
      - 0.240 / 0.259
      - 0.99
      - < 1e-14
      - < 1e-14
    * - block with a hole, offset
      - 2.91 / 2.92
      - 0.821 / 0.826
      - 0.28
      - < 1e-14
      - < 1e-14
    * - wing, offset inwards
      - refused
      - 18.1 / 18.2
      -
      -
      - 5e-13
    * - box, open at the top
      - 3.65 / 3.68
      - 0.234 / 0.237
      - 0.06
      - < 1e-14
      - < 1e-14
    * - cylinder, open at the top
      - 1.10 / 1.10
      - 0.835 / 0.966
      - 0.76
      - < 1e-14
      - < 1e-14
    * - wing, hollow, open at the tip
      - 421 / 423 **wrong**
      - 17.4 / 17.4
      -
      - 3e+01
      - 1e-11

Typical blends, shells and offsets
----------------------------------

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
      - 11.3 / 11.3
      - 15.0 / 15.4
      - 1.33
      -
      -
    * - pocket ball corners
      - 6.13 / 6.15
      - 0.489 / 0.494
      - 0.08
      - < 1e-14
      - < 1e-14
    * - pocket two levels flush
      - 23.3 / 23.4
      - 0.403 / 0.409
      - 0.02
      -
      -
    * - corner three radii
      - 3.75 / 3.78
      - 4.09 / 4.16
      - 1.09
      -
      -
    * - corner four
      - 21.7 / 21.9
      - 5.50 / 5.62
      - 0.25
      -
      -
    * - corner four three
      - 18.0 / 18.1
      - 5.90 / 5.91
      - 0.33
      - 8e-6
      - 1e-8
    * - corner five three
      - 31.2 / 31.3
      - 6.22 / 6.26
      - 0.20
      - 3e-6
      - 1e-9
    * - corner six two radii
      - 32.6 / 32.7
      - 9.09 / 9.42
      - 0.28
      -
      -
    * - boss tangent to side
      - refused
      - 26.5 / 26.5
      -
      -
      -
    * - boss half in wall
      - 8.28 / 8.30
      - 2.41 / 2.42
      - 0.29
      -
      -
    * - boss on skin bored
      - 11.0 / 11.1
      - 4.74 / 4.76
      - 0.43
      -
      -
    * - boss inclined
      - 2.86 / 2.87
      - 1.87 / 1.89
      - 0.65
      -
      -
    * - casting boss
      - 1.40 / 1.40
      - 0.583 / 0.589
      - 0.42
      -
      -
    * - rib sloped end
      - 5.29 / 5.31
      - 2.85 / 2.86
      - 0.54
      -
      -
    * - ribs crossing
      - 19.1 / 19.1
      - 0.463 / 0.467
      - 0.02
      -
      -
    * - bracket gusset
      - 8.10 / 8.13
      - 0.267 / 0.272
      - 0.03
      -
      -
    * - step convex concave
      - 5.62 / 5.63
      - refused
      -
      -
      -
    * - panel curved skin
      - 32.6 / 32.7
      - 2.03 / 2.03
      - 0.06
      -
      -
    * - shell open through blend
      - 12.3 / 12.3 **wrong**
      - 3.21 / 3.22
      -
      - 4e+00
      - < 1e-14
    * - shell boss and step
      - 5.80 / 5.81
      - 1.21 / 1.22
      - 0.21
      - < 1e-14
      - < 1e-14
    * - shell thicker than blend
      - 22.4 / 22.4
      - 3.95 / 3.96
      - 0.18
      - 2e-14
      - < 1e-14
    * - bent sheet one side
      - 19.0 / 19.0 **wrong**
      - 5.16 / 5.21
      -
      - 1e-1
      - < 1e-14
    * - offset round joints
      - 10.5 / 10.5
      - 2.93 / 2.95
      - 0.28
      - 2e-12
      - < 1e-14
    * - offset blends vanish
      - 25.8 / 25.9 **wrong**
      - 2.58 / 2.59
      -
      - 4e-2
      - < 1e-14

Lofts, sweeps and curves
------------------------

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
      - 0.250 / 0.253
      - 0.08
      - 5e-14
      - < 1e-14
    * - wing, loft (20 sections)
      - 7.96 / 8.00
      - 0.629 / 0.668
      - 0.08
      - 5e-14
      - < 1e-14
    * - wing, loft (80 sections)
      - 26.0 / 26.0
      - 1.99 / 2.02
      - 0.08
      - 5e-14
      - < 1e-14
    * - wing, loft (320 sections)
      - 100.0 / 100
      - 8.02 / 8.09
      - 0.08
      - 5e-14
      - 3e-14
    * - frustum, ruled loft
      - 0.578 / 0.583
      - 0.228 / 0.231
      - 0.40
      - < 1e-14
      - < 1e-14
    * - pipe with a bend
      - 0.792 / 0.799
      - 0.234 / 0.238
      - 0.30
      - < 1e-14
      - < 1e-14
    * - tube along a spline
      - 2.48 / 2.49
      - 1.74 / 1.75
      - 0.70
      - 1e-6
      - 9e-14
    * - spring, 5 turns
      - 22.4 / 22.5
      - 4.12 / 4.15
      - 0.18
      - 2e-6
      - 2e-13
    * - star, extruded (10 corners)
      - 0.340 / 0.344
      - 0.106 / 0.108
      - 0.31
      - < 1e-14
      - < 1e-14
    * - star, extruded (100 corners)
      - 2.64 / 2.70
      - 0.661 / 0.669
      - 0.25
      - < 1e-14
      - < 1e-14
    * - star, extruded (400 corners)
      - 10.4 / 10.7
      - 2.83 / 2.85
      - 0.27
      - < 1e-14
      - < 1e-14
    * - star, extruded (1000 corners)
      - 26.2 / 27.6
      - 8.36 / 8.43
      - 0.32
      - 2e-14
      - 2e-14
    * - star, revolved (10 corners)
      - 0.762 / 0.767
      - 0.199 / 0.202
      - 0.26
      - < 1e-14
      - < 1e-14
    * - star, revolved (100 corners)
      - 6.38 / 6.43
      - 1.37 / 1.39
      - 0.21
      - < 1e-14
      - < 1e-14
    * - star, revolved (400 corners)
      - 25.2 / 25.6
      - 5.70 / 5.85
      - 0.23
      - 1e-5
      - < 1e-14
    * - star, revolved (1000 corners)
      - 63.1 / 65.0
      - 16.9 / 17.9
      - 0.27
      - 7e-7
      - < 1e-14
    * - interpolated spline (10 points)
      - 0.067 / 0.068
      - 0.024 / 0.024
      - 0.35
      - < 1e-14
      - < 1e-14
    * - interpolated spline (100 points)
      - 0.476 / 0.483
      - 0.206 / 0.209
      - 0.43
      - < 1e-14
      - < 1e-14
    * - interpolated spline (400 points)
      - 1.86 / 1.87
      - 0.808 / 0.815
      - 0.44
      - < 1e-14
      - < 1e-14
    * - interpolated spline (1000 points)
      - 4.60 / 4.65
      - 2.05 / 2.06
      - 0.45
      - < 1e-14
      - < 1e-14

Mass properties
---------------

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
      - 8.32 / 8.36
      - 9.43 / 9.47
      - 1.13
      - 2e-10
      - < 1e-14
    * - mass properties, joint rounded
      - 17.4 / 17.4
      - 11.8 / 11.9
      - 0.68
      - 9e-7
      - < 1e-14
    * - mass properties, block rounded
      - 3.18 / 3.20
      - 3.14 / 3.15
      - 0.99
      - 2e-14
      - < 1e-14
    * - mass properties, wing
      - 9.03 / 9.06
      - 4.01 / 4.04
      - 0.44
      - < 1e-14
      - < 1e-14
    * - mass properties, wing with 3 holes
      - 54.1 / 54.2
      - 30.8 / 31.3
      - 0.57
      - 5e-10
      - < 1e-14
    * - mass properties, plate (10 holes)
      - 9.32 / 9.35
      - 1.48 / 1.51
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 87.8 / 88.2
      - 13.3 / 13.9
      - 0.15
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 352 / 352
      - 55.1 / 59.5
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 883 / 889
      - 142 / 157
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (3000 holes)
      - 2668 / 2670
      - 452 / 480
      - 0.17
      - 3e-14
      - < 1e-14

Without a tolerance, OCCT uses a fixed rule. It is usually faster, but nothing tells how far it is off; the largest error here is 2e-01:

.. list-table::
    :header-rows: 1
    :widths: 40 22 22 16

    * - Case
      - OCCT, fixed rule
      - structCAD
      - Error of the fixed rule
    * - mass properties, torus with a skew hole
      - 4.55 / 4.55
      - 9.43 / 9.47
      - 4e-6
    * - mass properties, joint rounded
      - 24.7 / 24.7
      - 11.8 / 11.9
      - 1e-6
    * - mass properties, block rounded
      - 2.71 / 2.72
      - 3.14 / 3.15
      - < 1e-14
    * - mass properties, wing
      - 0.496 / 0.499
      - 4.01 / 4.04
      - 2e-1
    * - mass properties, wing with 3 holes
      - 7.25 / 7.26
      - 30.8 / 31.3
      - 8e-2
    * - mass properties, plate (10 holes)
      - 1.25 / 1.25
      - 1.48 / 1.51
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 11.5 / 11.5
      - 13.3 / 13.9
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 45.9 / 45.9
      - 55.1 / 59.5
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 115 / 115
      - 142 / 157
      - < 1e-14
    * - mass properties, plate (3000 holes)
      - 349 / 349
      - 452 / 480
      - 6e-14

Distances and points
--------------------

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
      - 0.798 / 0.802
      - 0.078 / 0.081
      - 0.10
      - < 1e-14
      - < 1e-14
    * - torus and sphere, distance
      - 1.20 / 1.21
      - 0.106 / 0.109
      - 0.09
      - 1e-14
      - < 1e-14
    * - wing and sphere, distance
      - 4.36 / 4.37
      - 3.74 / 3.75
      - 0.86
      - < 1e-14
      - < 1e-14
    * - plate with 100 holes and sphere, distance
      - 13.5 / 13.6
      - 0.738 / 0.989
      - 0.05
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (10 points)
      - 1.47 / 1.49
      - 0.134 / 0.175
      - 0.09
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (100 points)
      - 13.9 / 14.0
      - 0.537 / 0.552
      - 0.04
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (400 points)
      - 54.9 / 55.5
      - 1.46 / 1.47
      - 0.03
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (1000 points)
      - 138 / 140
      - 3.18 / 3.20
      - 0.02
      - 2e-14
      - 2e-14
    * - points in a plate with 100 holes (10 points)
      - 7.25 / 7.34
      - 0.497 / 0.845
      - 0.07
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (100 points)
      - 28.6 / 29.1
      - 2.70 / 3.21
      - 0.09
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (400 points)
      - 95.7 / 97.1
      - 10.0 / 10.8
      - 0.10
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (1000 points)
      - 232 / 235
      - 24.0 / 25.1
      - 0.10
      - < 1e-14
      - < 1e-14

Sections by a plane
-------------------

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
      - 7.94 / 7.99
      - 1.74 / 1.76
      - 0.22
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (100 holes)
      - 61.6 / 62.2
      - 16.0 / 16.1
      - 0.26
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (400 holes)
      - 296 / 297
      - 73.5 / 75.4
      - 0.25
      - 1e-14
      - < 1e-14
    * - plate cut by a plane (1000 holes)
      - 972 / 994
      - 211 / 214
      - 0.22
      - 1e-14
      - < 1e-14
    * - torus cut by a plane
      - 1.55 / 1.56
      - 0.513 / 0.519
      - 0.33
      - < 1e-14
      - < 1e-14
    * - wing cut by a plane
      - 26.8 / 27.7
      - 2.25 / 2.26
      - 0.08
      - 6e-8
      - 1e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - plate cut by a plane (10 holes)
      - 5.82 / 5.85
    * - plate cut by a plane (100 holes)
      - 47.7 / 47.8
    * - plate cut by a plane (400 holes)
      - 200 / 202
    * - plate cut by a plane (1000 holes)
      - 577 / 585
    * - torus cut by a plane
      - 1.21 / 1.21
    * - wing cut by a plane
      - 70.0 / 70.6

Files
-----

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
      - 4.64 / 4.73
      - 0.944 / 0.997
      - 0.20
      - < 1e-14
      - < 1e-14
    * - STEP, write (100 holes)
      - 40.0 / 40.3
      - 6.05 / 6.64
      - 0.15
      - < 1e-14
      - < 1e-14
    * - STEP, write (400 holes)
      - 265 / 266
      - 26.1 / 31.3
      - 0.10
      - < 1e-14
      - < 1e-14
    * - STEP, write (1000 holes)
      - 1195 / 1205
      - 76.5 / 90.8
      - 0.06
      - 4e-14
      - 2e-14
    * - STEP, write (3000 holes)
      - 9457 / 9586
      - 254 / 286
      - 0.03
      - 2e-13
      - < 1e-14
    * - STEP, write, wing with 3 holes
      - 5.49 / 5.52
      - 4.73 / 4.77
      - 0.86
      - 6e-10
      - 1e-12
    * - STEP, read (10 holes)
      - 13.8 / 14.0
      - 4.08 / 4.14
      - 0.30
      - < 1e-14
      - < 1e-14
    * - STEP, read (100 holes)
      - 123 / 124
      - 31.7 / 32.1
      - 0.26
      - < 1e-14
      - < 1e-14
    * - STEP, read (400 holes)
      - 793 / 801
      - 128 / 129
      - 0.16
      - < 1e-14
      - 5e-14
    * - STEP, read (1000 holes)
      - 3917 / 4013
      - 325 / 329
      - 0.08
      - 4e-14
      - 5e-14
    * - STEP, read (3000 holes)
      - 31235 / 31235
      - 990 / 998
      - 0.03
      - 2e-13
      - < 1e-14
    * - STEP, read, wing with 3 holes
      - 16.1 / 16.2
      - 13.2 / 13.3
      - 0.82
      - 6e-10
      - 3e-13
    * - IGES, write (10 holes)
      - 2.48 / 2.51
      - 1.33 / 1.33
      - 0.53
      - < 1e-14
      - < 1e-14
    * - IGES, write (100 holes)
      - 17.9 / 18.1
      - 8.04 / 8.56
      - 0.45
      - < 1e-14
      - < 1e-14
    * - IGES, write (400 holes)
      - 75.6 / 76.4
      - 33.7 / 38.3
      - 0.45
      - < 1e-14
      - < 1e-14
    * - IGES, write (1000 holes)
      - 212 / 215
      - 88.8 / 102
      - 0.42
      - 4e-14
      - 2e-14
    * - IGES, write, wing with 3 holes
      - 3.96 / 3.98
      - 4.39 / 4.43
      - 1.11
      - 1e-9
      - 2e-11
    * - IGES, read (10 holes)
      - 11.6 / 11.7
      - 3.48 / 3.53
      - 0.30
      - < 1e-14
      - < 1e-14
    * - IGES, read (100 holes)
      - 107 / 108
      - 30.0 / 30.1
      - 0.28
      - < 1e-14
      - < 1e-14
    * - IGES, read (400 holes)
      - 731 / 731
      - 122 / 124
      - 0.17
      - < 1e-14
      - 5e-14
    * - IGES, read (1000 holes)
      - 3688 / 3688
      - 311 / 314
      - 0.08
      - 4e-14
      - 5e-14
    * - IGES, read, wing with 3 holes
      - 13.0 / 13.1
      - 12.4 / 12.5
      - 0.96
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
------------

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
      - 2502 / 2549
      - 529 / 536
      - 0.21
      - 7e-14
      - 5e-14
    * - plate with n holes, other radius (3000 holes)
      - 15392 / 15984
      - 1819 / 1838
      - 0.12
      - 1e-13
      - 3e-14
    * - panel with n stiffeners, other thickness (1000 stiffeners)
      - 10476 / 10481
      - 304 / 314
      - 0.03
      - 3e-13
      - 3e-13
    * - panel with n stiffeners, other thickness (3000 stiffeners)
      - 101077 / 101077
      - 1011 / 1031
      - 0.01
      - 5e-13
      - 3e-13
    * - mass properties, panel (1000 stiffeners)
      - 707 / 724
      - 99.3 / 101
      - 0.14
      - 1e-13
      - 1e-13
    * - mass properties, panel (3000 stiffeners)
      - 2146 / 2146
      - 303 / 316
      - 0.14
      - 8e-14
      - 1e-12
    * - plate with n holes, checked (1000 holes)
      - 1074 / 1080
      - 147 / 156
      - 0.14
      - < 1e-14
      - < 1e-14
    * - plate with n holes, checked (3000 holes)
      - 11322 / 11322
      - 512 / 552
      - 0.05
      - < 1e-14
      - < 1e-14
    * - panel with n stiffeners, checked (1000 stiffeners)
      - 1485 / 1546
      - 98.9 / 116
      - 0.07
      - < 1e-14
      - < 1e-14
    * - panel with n stiffeners, checked (3000 stiffeners)
      - 10749 / 10749
      - 346 / 390
      - 0.03
      - < 1e-14
      - < 1e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - mass properties, panel (1000 stiffeners)
      - 98.2 / 104
    * - mass properties, panel (3000 stiffeners)
      - 321 / 321

Triangles for display
---------------------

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
      - 2.51 / 2.52
      - 0.09
      - 9e-3
      - 2e-2
    * - triangles, torus (deflection 0.01)
      - 66.9 / 67.3
      - 4.29 / 4.30
      - 0.06
      - 5e-3
      - 6e-3
    * - triangles, torus (deflection 0.002)
      - 393 / 395
      - 17.1 / 17.2
      - 0.04
      - 1e-3
      - 1e-3
    * - triangles, torus (deflection 0.0005)
      - 4453 / 4477
      - 66.8 / 67.0
      - 0.02
      - 3e-4
      - 3e-4
    * - triangles, plate (10 holes)
      - 13.9 / 13.9
      - 0.711 / 0.719
      - 0.05
      - 2e-3
      - 8e-3
    * - triangles, plate (100 holes)
      - 236 / 237
      - 6.46 / 6.51
      - 0.03
      - 2e-3
      - 8e-3
    * - triangles, plate (400 holes)
      - 1961 / 1966
      - 29.9 / 31.0
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (1000 holes)
      - 8990 / 9010
      - 86.4 / 89.5
      - 0.01
      - 2e-3
      - 8e-3
    * - triangles, wing with 3 holes
      - 179 / 180
      - 2.15 / 2.17
      - 0.01
      - 7e-3
      - 4e-3
    * - triangles, block rounded
      - 6.26 / 6.28
      - 0.703 / 0.730
      - 0.11
      - 6e-4
      - 2e-3

The number of triangles differs, because each program divides the faces in its own way:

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
      - 61,498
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
