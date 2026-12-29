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
      - 0.041 / 0.043
      - 0.035 / 0.041
      - 0.85
      - < 1e-14
      - < 1e-14
    * - cylinder
      - 0.028 / 0.033
      - 0.020 / 0.023
      - 0.71
      - < 1e-14
      - < 1e-14
    * - cone
      - 0.028 / 0.033
      - 0.019 / 0.021
      - 0.68
      - < 1e-14
      - < 1e-14
    * - sphere
      - 0.027 / 0.028
      - 0.013 / 0.016
      - 0.47
      - < 1e-14
      - < 1e-14
    * - torus
      - 0.025 / 0.030
      - 0.016 / 0.020
      - 0.64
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
      - 2.62 / 2.75
      - 0.771 / 0.784
      - 0.29
      - < 1e-14
      - < 1e-14
    * - box + box, one corner inside
      - 4.34 / 5.11
      - 0.370 / 0.479
      - 0.09
      - < 1e-14
      - < 1e-14
    * - box & sphere
      - 22.2 / 24.8
      - 3.71 / 4.37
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
      - 42.9 / 46.5
      - 3.56 / 4.16
      - 0.08
      - 1e-10
      - < 1e-14
    * - torus - skew cylinder
      - 68.0 / 70.5
      - 10.6 / 12.7
      - 0.16
      - 9e-10
      - 2e-13
    * - cone - skew cylinder
      - 37.5 / 43.0
      - 3.14 / 3.69
      - 0.08
      - 7e-11
      - < 1e-14
    * - sphere - cylinder off the centre
      - 48.8 / 51.8
      - 3.77 / 4.37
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
      - 10.4 / 12.1
      - 4.69 / 5.46
      - 0.45
      - 3e-10
      - < 1e-14
    * - block + boss tangent to its sides
      - 5.33 / 5.86
      - 1.36 / 1.53
      - 0.25
      - < 1e-14
      - < 1e-14
    * - cylinder + sphere as its cap
      - 2.87 / 3.56
      - 2.73 / 2.98
      - 0.95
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
      - 1.75 / 2.09
      - 0.224 / 0.231
      - 0.13
      - < 1e-14
      - < 1e-14
    * - box + box, three common planes
      - 3.96 / 4.75
      - 0.579 / 0.587
      - 0.15
      - < 1e-14
      - < 1e-14
    * - identical boxes
      - 2.38 / 2.61
      - 0.367 / 0.378
      - 0.15
      - < 1e-14
      - < 1e-14
    * - cylinder + cylinder, stacked
      - 1.46 / 1.65
      - 1.60 / 1.80
      - 1.10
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
      - 37.5 / 42.0
      - 8.96 / 10.4
      - 0.24
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (100 holes)
      - 1758 / 1764
      - 82.7 / 89.7
      - 0.05
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (400 holes)
      - 30596 / 30596
      - 414 / 419
      - 0.01
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (1000 holes)
      - 252265 / 252265
      - 1552 / 1577
      - 0.01
      - 5e-14
      - < 1e-14
    * - plate, holes together (10 holes)
      - 15.6 / 16.8
      - 4.72 / 5.78
      - 0.30
      - < 1e-14
      - < 1e-14
    * - plate, holes together (100 holes)
      - 183 / 187
      - 55.6 / 60.7
      - 0.30
      - < 1e-14
      - < 1e-14
    * - plate, holes together (400 holes)
      - 925 / 931
      - 242 / 268
      - 0.26
      - < 1e-14
      - 5e-14
    * - plate, holes together (1000 holes)
      - 3152 / 3216
      - 648 / 698
      - 0.21
      - 5e-14
      - 6e-14
    * - plate, holes together (3000 holes)
      - 19272 / 20304
      - 2178 / 2247
      - 0.11
      - 2e-13
      - < 1e-14
    * - panel, stiffeners together (10 stiffeners)
      - 12.3 / 13.8
      - 1.98 / 2.47
      - 0.16
      - < 1e-14
      - < 1e-14
    * - panel, stiffeners together (100 stiffeners)
      - 234 / 257
      - 23.1 / 28.4
      - 0.10
      - 3e-14
      - 2e-14
    * - panel, stiffeners together (400 stiffeners)
      - 2280 / 2326
      - 130 / 150
      - 0.06
      - 7e-14
      - 8e-14
    * - panel, stiffeners together (1000 stiffeners)
      - 17823 / 17874
      - 385 / 399
      - 0.02
      - 1e-13
      - 1e-13
    * - panel, stiffeners together (3000 stiffeners)
      - 219169 / 219169
      - 1273 / 1290
      - 0.01
      - 8e-14
      - 1e-12
    * - pipe with branches, together (10 branches)
      - 152 / 153
      - 12.9 / 20.6
      - 0.08
      - 1e-9
      - < 1e-14
    * - pipe with branches, together (100 branches)
      - 1572 / 1577
      - 122 / 130
      - 0.08
      - 2e-9
      - 7e-14
    * - pipe with branches, together (400 branches)
      - 6672 / 6738
      - 514 / 536
      - 0.08
      - 2e-9
      - 8e-14
    * - pipe with branches, together (1000 branches)
      - 18786 / 19085
      - 1360 / 1364
      - 0.07
      - 2e-9
      - 3e-13
    * - row of cubes, general fuse (10 cubes)
      - 9.60 / 11.8
      - 2.23 / 2.58
      - 0.23
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (100 cubes)
      - 149 / 184
      - 23.0 / 27.4
      - 0.15
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (400 cubes)
      - 726 / 838
      - 119 / 142
      - 0.16
      - 2e-14
      - < 1e-14
    * - row of cubes, general fuse (1000 cubes)
      - 2110 / 2233
      - 322 / 369
      - 0.15
      - 6e-14
      - 3e-14
    * - wing - 3 holes
      - 92.2 / 95.9
      - 20.5 / 23.1
      - 0.22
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
      - 8.79 / 10.2
      - 0.273 / 0.299
      - 0.03
      - 2e-14
      - < 1e-14
    * - crossing cylinders, joint rounded
      - 9.32 / 10.9
      - 4.12 / 4.42
      - 0.44
      - 9e-7
      - < 1e-14
    * - hole rims rounded (10 holes)
      - 6.64 / 7.91
      - 1.10 / 1.21
      - 0.17
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (100 holes)
      - 198 / 201
      - 11.2 / 13.5
      - 0.06
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (400 holes)
      - 2656 / 2737
      - 65.4 / 69.9
      - 0.02
      - < 1e-14
      - 3e-14
    * - hole rims rounded (1000 holes)
      - 21065 / 21065
      - 200 / 205
      - 0.01
      - 4e-14
      - 8e-14
    * - block, 4 edges chamfered
      - 2.38 / 2.89
      - 0.111 / 0.124
      - 0.05
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (10 holes)
      - 5.79 / 6.62
      - 1.05 / 1.15
      - 0.18
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (100 holes)
      - 185 / 187
      - 11.8 / 13.1
      - 0.06
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (400 holes)
      - 2620 / 2707
      - 64.3 / 68.2
      - 0.02
      - 3e-14
      - 6e-14
    * - hole rims chamfered (1000 holes)
      - 20834 / 20834
      - 193 / 206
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
      - 0.421 / 0.506
      - 0.145 / 0.173
      - 0.34
      - < 1e-14
      - < 1e-14
    * - cylinder, wall drafted
      - 0.258 / 0.319
      - 0.257 / 0.265
      - 1.00
      - < 1e-14
      - < 1e-14
    * - block with a hole, offset
      - 3.16 / 3.58
      - 0.907 / 0.920
      - 0.29
      - < 1e-14
      - < 1e-14
    * - wing, offset inwards
      - refused
      - 20.6 / 21.3
      -
      -
      - 5e-13
    * - box, open at the top
      - 3.94 / 4.34
      - 0.248 / 0.251
      - 0.06
      - < 1e-14
      - < 1e-14
    * - cylinder, open at the top
      - 1.28 / 1.62
      - 0.950 / 1.14
      - 0.74
      - < 1e-14
      - < 1e-14
    * - wing, hollow, open at the tip
      - 503 / 509 **wrong**
      - 19.9 / 20.5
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
      - 14.5 / 17.0
      - 9.03 / 9.51
      - 0.62
      -
      -
    * - pocket ball corners
      - 6.88 / 7.79
      - 0.644 / 0.751
      - 0.09
      - < 1e-14
      - < 1e-14
    * - pocket two levels flush
      - 25.3 / 28.6
      - 0.613 / 0.664
      - 0.02
      -
      -
    * - corner three radii
      - 4.73 / 5.45
      - 4.91 / 5.33
      - 1.04
      -
      -
    * - corner four
      - 24.1 / 26.9
      - 6.54 / 7.19
      - 0.27
      -
      -
    * - corner four three
      - 19.6 / 22.4
      - 6.56 / 6.88
      - 0.33
      - 8e-6
      - 1e-8
    * - corner five three
      - 34.5 / 37.4
      - 6.94 / 7.26
      - 0.20
      - 3e-6
      - 1e-9
    * - corner six two radii
      - 35.7 / 39.2
      - 10.9 / 11.7
      - 0.31
      -
      -
    * - boss tangent to side
      - refused
      - 30.3 / 32.8
      -
      -
      -
    * - boss half in wall
      - 8.96 / 10.7
      - 2.90 / 3.07
      - 0.32
      -
      -
    * - boss on skin bored
      - 12.9 / 14.4
      - 5.59 / 6.03
      - 0.43
      -
      -
    * - boss inclined
      - 3.60 / 4.41
      - 2.32 / 2.64
      - 0.64
      -
      -
    * - casting boss
      - 1.64 / 1.80
      - 0.755 / 0.870
      - 0.46
      -
      -
    * - rib sloped end
      - 5.88 / 7.02
      - 3.32 / 3.44
      - 0.56
      -
      -
    * - ribs crossing
      - 20.7 / 22.6
      - 0.690 / 0.756
      - 0.03
      -
      -
    * - bracket gusset
      - 8.86 / 10.1
      - 0.406 / 0.459
      - 0.05
      -
      -
    * - step convex concave
      - 6.19 / 7.43
      - refused
      -
      -
      -
    * - panel curved skin
      - 35.3 / 38.4
      - 2.56 / 2.66
      - 0.07
      -
      -
    * - shell open through blend
      - 13.0 / 15.6 **wrong**
      - 3.73 / 4.03
      -
      - 4e+00
      - < 1e-14
    * - shell boss and step
      - 6.32 / 7.64
      - 1.34 / 1.51
      - 0.21
      - < 1e-14
      - < 1e-14
    * - shell thicker than blend
      - 24.6 / 27.7
      - 4.58 / 5.11
      - 0.19
      - 2e-14
      - < 1e-14
    * - bent sheet one side
      - 20.5 / 23.3 **wrong**
      - 6.32 / 6.44
      -
      - 1e-1
      - < 1e-14
    * - offset round joints
      - 11.6 / 13.7
      - 3.27 / 3.32
      - 0.28
      - 2e-12
      - < 1e-14
    * - offset blends vanish
      - 28.6 / 31.3 **wrong**
      - 3.11 / 3.26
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
      - 3.69 / 4.41
      - 0.286 / 0.329
      - 0.08
      - 5e-14
      - < 1e-14
    * - wing, loft (20 sections)
      - 8.73 / 9.85
      - 0.800 / 0.869
      - 0.09
      - 5e-14
      - < 1e-14
    * - wing, loft (80 sections)
      - 28.9 / 32.1
      - 2.56 / 2.72
      - 0.09
      - 5e-14
      - < 1e-14
    * - wing, loft (320 sections)
      - 119 / 122
      - 9.54 / 10.5
      - 0.08
      - 5e-14
      - 3e-14
    * - frustum, ruled loft
      - 0.655 / 0.794
      - 0.248 / 0.275
      - 0.38
      - < 1e-14
      - < 1e-14
    * - pipe with a bend
      - 0.847 / 1.03
      - 0.448 / 0.490
      - 0.53
      - < 1e-14
      - < 1e-14
    * - tube along a spline
      - 2.81 / 3.39
      - 2.97 / 3.14
      - 1.05
      - 1e-6
      - 9e-14
    * - spring, 5 turns
      - 23.9 / 27.6
      - 8.59 / 9.03
      - 0.36
      - 2e-6
      - 2e-13
    * - star, extruded (10 corners)
      - 0.368 / 0.446
      - 0.117 / 0.121
      - 0.32
      - < 1e-14
      - < 1e-14
    * - star, extruded (100 corners)
      - 2.93 / 3.44
      - 0.723 / 0.780
      - 0.25
      - < 1e-14
      - < 1e-14
    * - star, extruded (400 corners)
      - 11.7 / 13.6
      - 3.31 / 3.57
      - 0.28
      - < 1e-14
      - < 1e-14
    * - star, extruded (1000 corners)
      - 30.4 / 35.4
      - 9.59 / 10.5
      - 0.32
      - 2e-14
      - 2e-14
    * - star, revolved (10 corners)
      - 0.846 / 1.00
      - 0.218 / 0.238
      - 0.26
      - < 1e-14
      - < 1e-14
    * - star, revolved (100 corners)
      - 6.76 / 7.99
      - 1.57 / 1.72
      - 0.23
      - < 1e-14
      - < 1e-14
    * - star, revolved (400 corners)
      - 28.2 / 32.0
      - 6.98 / 7.62
      - 0.25
      - 1e-5
      - < 1e-14
    * - star, revolved (1000 corners)
      - 79.7 / 85.7
      - 21.8 / 25.3
      - 0.27
      - 7e-7
      - < 1e-14
    * - interpolated spline (10 points)
      - 0.072 / 0.074
      - 0.028 / 0.034
      - 0.39
      - < 1e-14
      - < 1e-14
    * - interpolated spline (100 points)
      - 0.525 / 0.610
      - 0.228 / 0.237
      - 0.43
      - < 1e-14
      - < 1e-14
    * - interpolated spline (400 points)
      - 1.89 / 2.00
      - 1.06 / 1.08
      - 0.56
      - < 1e-14
      - < 1e-14
    * - interpolated spline (1000 points)
      - 5.00 / 5.82
      - 2.83 / 2.92
      - 0.57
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
      - 9.06 / 10.7
      - 10.2 / 10.6
      - 1.12
      - 2e-10
      - < 1e-14
    * - mass properties, joint rounded
      - 18.7 / 21.3
      - 13.0 / 13.5
      - 0.69
      - 9e-7
      - < 1e-14
    * - mass properties, block rounded
      - 3.45 / 3.91
      - 3.37 / 3.68
      - 0.98
      - 2e-14
      - < 1e-14
    * - mass properties, wing
      - 9.80 / 10.8
      - 4.34 / 4.49
      - 0.44
      - < 1e-14
      - < 1e-14
    * - mass properties, wing with 3 holes
      - 62.4 / 63.7
      - 33.4 / 35.3
      - 0.53
      - 5e-10
      - < 1e-14
    * - mass properties, plate (10 holes)
      - 9.98 / 11.0
      - 1.72 / 1.85
      - 0.17
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 103 / 106
      - 16.0 / 17.7
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 422 / 423
      - 70.1 / 77.2
      - 0.17
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 1062 / 1063
      - 177 / 203
      - 0.17
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (3000 holes)
      - 3189 / 3231
      - 544 / 594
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
      - 4.86 / 5.80
      - 10.2 / 10.6
      - 4e-6
    * - mass properties, joint rounded
      - 26.5 / 29.2
      - 13.0 / 13.5
      - 1e-6
    * - mass properties, block rounded
      - 2.87 / 3.21
      - 3.37 / 3.68
      - < 1e-14
    * - mass properties, wing
      - 0.544 / 0.602
      - 4.34 / 4.49
      - 2e-1
    * - mass properties, wing with 3 holes
      - 7.36 / 9.12
      - 33.4 / 35.3
      - 8e-2
    * - mass properties, plate (10 holes)
      - 1.35 / 1.60
      - 1.72 / 1.85
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 12.5 / 14.5
      - 16.0 / 17.7
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 54.0 / 54.7
      - 70.1 / 77.2
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 143 / 143
      - 177 / 203
      - < 1e-14
    * - mass properties, plate (3000 holes)
      - 431 / 432
      - 544 / 594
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
      - 0.837 / 0.848
      - 0.084 / 0.098
      - 0.10
      - < 1e-14
      - < 1e-14
    * - torus and sphere, distance
      - 1.21 / 1.31
      - 0.111 / 0.117
      - 0.09
      - 1e-14
      - < 1e-14
    * - wing and sphere, distance
      - 4.87 / 5.96
      - 4.43 / 4.57
      - 0.91
      - < 1e-14
      - < 1e-14
    * - plate with 100 holes and sphere, distance
      - 14.7 / 16.2
      - 1.11 / 1.55
      - 0.08
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (10 points)
      - 1.61 / 1.86
      - 0.141 / 0.198
      - 0.09
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (100 points)
      - 14.8 / 16.7
      - 0.569 / 0.578
      - 0.04
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (400 points)
      - 63.5 / 67.7
      - 1.54 / 1.59
      - 0.02
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (1000 points)
      - 160 / 169
      - 3.47 / 3.56
      - 0.02
      - 2e-14
      - 2e-14
    * - points in a plate with 100 holes (10 points)
      - 8.38 / 10.0
      - 0.740 / 1.25
      - 0.09
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (100 points)
      - 32.1 / 36.3
      - 3.42 / 4.29
      - 0.11
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (400 points)
      - 114 / 117
      - 12.1 / 14.4
      - 0.11
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (1000 points)
      - 278 / 282
      - 27.6 / 32.0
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
      - 8.71 / 10.3
      - 1.95 / 2.37
      - 0.22
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (100 holes)
      - 80.2 / 84.2
      - 20.9 / 24.1
      - 0.26
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (400 holes)
      - 433 / 448
      - 107 / 113
      - 0.25
      - 1e-14
      - < 1e-14
    * - plate cut by a plane (1000 holes)
      - 1386 / 1425
      - 302 / 312
      - 0.22
      - 1e-14
      - < 1e-14
    * - torus cut by a plane
      - 1.66 / 2.01
      - 0.725 / 0.738
      - 0.44
      - < 1e-14
      - < 1e-14
    * - wing cut by a plane
      - 30.6 / 33.8
      - 2.60 / 2.71
      - 0.09
      - 6e-8
      - 1e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - plate cut by a plane (10 holes)
      - 6.02 / 7.24
    * - plate cut by a plane (100 holes)
      - 59.4 / 60.9
    * - plate cut by a plane (400 holes)
      - 271 / 273
    * - plate cut by a plane (1000 holes)
      - 773 / 785
    * - torus cut by a plane
      - 1.28 / 1.47
    * - wing cut by a plane
      - 82.9 / 84.8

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
      - 5.51 / 6.58
      - 1.37 / 1.73
      - 0.25
      - < 1e-14
      - < 1e-14
    * - STEP, write (100 holes)
      - 52.6 / 56.8
      - 9.10 / 11.4
      - 0.17
      - < 1e-14
      - < 1e-14
    * - STEP, write (400 holes)
      - 380 / 382
      - 44.3 / 51.9
      - 0.12
      - < 1e-14
      - < 1e-14
    * - STEP, write (1000 holes)
      - 1625 / 1653
      - 119 / 141
      - 0.07
      - 4e-14
      - 2e-14
    * - STEP, write (3000 holes)
      - 13234 / 13234
      - 387 / 441
      - 0.03
      - 2e-13
      - < 1e-14
    * - STEP, write, wing with 3 holes
      - 6.45 / 7.84
      - 6.32 / 7.09
      - 0.98
      - 6e-10
      - 1e-12
    * - STEP, read (10 holes)
      - 15.4 / 16.9
      - 5.40 / 6.49
      - 0.35
      - < 1e-14
      - < 1e-14
    * - STEP, read (100 holes)
      - 152 / 156
      - 40.5 / 47.7
      - 0.27
      - < 1e-14
      - < 1e-14
    * - STEP, read (400 holes)
      - 992 / 1030
      - 174 / 182
      - 0.18
      - < 1e-14
      - 5e-14
    * - STEP, read (1000 holes)
      - 5120 / 5249
      - 455 / 460
      - 0.09
      - 4e-14
      - 5e-14
    * - STEP, read (3000 holes)
      - 60342 / 60342
      - 1366 / 1376
      - 0.02
      - 2e-13
      - < 1e-14
    * - STEP, read, wing with 3 holes
      - 18.2 / 21.0
      - 17.0 / 18.7
      - 0.93
      - 6e-10
      - 3e-13
    * - IGES, write (10 holes)
      - 2.93 / 3.53
      - 2.22 / 2.58
      - 0.76
      - < 1e-14
      - < 1e-14
    * - IGES, write (100 holes)
      - 21.9 / 25.7
      - 12.3 / 15.0
      - 0.56
      - < 1e-14
      - < 1e-14
    * - IGES, write (400 holes)
      - 116 / 117
      - 57.3 / 63.7
      - 0.49
      - < 1e-14
      - < 1e-14
    * - IGES, write (1000 holes)
      - 331 / 342
      - 139 / 157
      - 0.42
      - 4e-14
      - 2e-14
    * - IGES, write, wing with 3 holes
      - 4.60 / 5.47
      - 6.57 / 7.14
      - 1.43
      - 1e-9
      - 2e-11
    * - IGES, read (10 holes)
      - 13.0 / 15.4
      - 4.54 / 5.32
      - 0.35
      - < 1e-14
      - < 1e-14
    * - IGES, read (100 holes)
      - 128 / 131
      - 39.2 / 44.3
      - 0.31
      - < 1e-14
      - < 1e-14
    * - IGES, read (400 holes)
      - 894 / 901
      - 161 / 175
      - 0.18
      - < 1e-14
      - 5e-14
    * - IGES, read (1000 holes)
      - 4461 / 4507
      - 438 / 448
      - 0.10
      - 4e-14
      - 5e-14
    * - IGES, read, wing with 3 holes
      - 14.6 / 17.5
      - 15.3 / 16.7
      - 1.05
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
      - 3285 / 3344
      - 755 / 763
      - 0.23
      - 7e-14
      - 5e-14
    * - plate with n holes, other radius (3000 holes)
      - 19936 / 21502
      - 2426 / 2429
      - 0.12
      - 1e-13
      - 3e-14
    * - panel with n stiffeners, other thickness (1000 stiffeners)
      - 19596 / 19726
      - 507 / 535
      - 0.03
      - 3e-13
      - 3e-13
    * - panel with n stiffeners, other thickness (3000 stiffeners)
      - 218529 / 218529
      - 1479 / 1493
      - 0.01
      - 5e-13
      - 3e-13
    * - mass properties, panel (1000 stiffeners)
      - 865 / 880
      - 141 / 148
      - 0.16
      - 1e-13
      - 1e-13
    * - mass properties, panel (3000 stiffeners)
      - 2590 / 2590
      - 408 / 420
      - 0.16
      - 8e-14
      - 1e-12
    * - plate with n holes, checked (1000 holes)
      - 1377 / 1384
      - 202 / 226
      - 0.15
      - < 1e-14
      - < 1e-14
    * - plate with n holes, checked (3000 holes)
      - 13418 / 13418
      - 708 / 743
      - 0.05
      - < 1e-14
      - < 1e-14
    * - panel with n stiffeners, checked (1000 stiffeners)
      - 2138 / 2173
      - 176 / 199
      - 0.08
      - < 1e-14
      - < 1e-14
    * - panel with n stiffeners, checked (3000 stiffeners)
      - 15103 / 15103
      - 526 / 609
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
      - 134 / 139
    * - mass properties, panel (3000 stiffeners)
      - 399 / 399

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
      - 33.1 / 38.1
      - 2.81 / 3.27
      - 0.08
      - 9e-3
      - 2e-2
    * - triangles, torus (deflection 0.01)
      - 86.8 / 91.6
      - 4.73 / 5.56
      - 0.05
      - 5e-3
      - 6e-3
    * - triangles, torus (deflection 0.002)
      - 542 / 547
      - 19.1 / 21.1
      - 0.04
      - 1e-3
      - 1e-3
    * - triangles, torus (deflection 0.0005)
      - 6182 / 6246
      - 79.9 / 87.9
      - 0.01
      - 3e-4
      - 3e-4
    * - triangles, plate (10 holes)
      - 15.6 / 18.1
      - 0.867 / 0.949
      - 0.06
      - 2e-3
      - 8e-3
    * - triangles, plate (100 holes)
      - 393 / 397
      - 8.17 / 9.87
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (400 holes)
      - 2843 / 2852
      - 43.9 / 48.3
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (1000 holes)
      - 12310 / 12351
      - 137 / 140
      - 0.01
      - 2e-3
      - 8e-3
    * - triangles, wing with 3 holes
      - 261 / 269
      - 2.47 / 2.68
      - 0.01
      - 7e-3
      - 4e-3
    * - triangles, block rounded
      - 7.04 / 8.60
      - 0.862 / 0.883
      - 0.12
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
