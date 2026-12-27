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
      - 0.045 / 0.046
      - 0.035 / 0.036
      - 0.79
      - < 1e-14
      - < 1e-14
    * - cylinder
      - 0.028 / 0.029
      - 0.021 / 0.022
      - 0.74
      - < 1e-14
      - < 1e-14
    * - cone
      - 0.028 / 0.029
      - 0.017 / 0.019
      - 0.60
      - < 1e-14
      - < 1e-14
    * - sphere
      - 0.028 / 0.032
      - 0.013 / 0.013
      - 0.46
      - < 1e-14
      - < 1e-14
    * - torus
      - 0.025 / 0.026
      - 0.016 / 0.017
      - 0.62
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
      - 2.59 / 2.60
      - 0.751 / 0.759
      - 0.29
      - < 1e-14
      - < 1e-14
    * - box + box, one corner inside
      - 4.23 / 4.25
      - 0.361 / 0.373
      - 0.09
      - < 1e-14
      - < 1e-14
    * - box & sphere
      - 22.1 / 22.4
      - 3.52 / 3.77
      - 0.16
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
      - 42.2 / 42.3
      - 3.29 / 3.55
      - 0.08
      - 1e-10
      - < 1e-14
    * - torus - skew cylinder
      - 64.1 / 64.5
      - 10.2 / 10.9
      - 0.16
      - 9e-10
      - 2e-13
    * - cone - skew cylinder
      - 36.8 / 37.0
      - 2.96 / 3.21
      - 0.08
      - 7e-11
      - < 1e-14
    * - sphere - cylinder off the centre
      - 46.8 / 47.3
      - 3.48 / 3.75
      - 0.07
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
      - 10.2 / 10.2
      - 4.39 / 4.67
      - 0.43
      - 3e-10
      - < 1e-14
    * - block + boss tangent to its sides
      - 5.25 / 5.42
      - 1.31 / 1.36
      - 0.25
      - < 1e-14
      - < 1e-14
    * - cylinder + sphere as its cap
      - 2.91 / 2.92
      - 2.22 / 2.41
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
      - 1.96 / 1.97
      - 0.207 / 0.224
      - 0.11
      - < 1e-14
      - < 1e-14
    * - box + box, three common planes
      - 3.93 / 3.94
      - 0.439 / 0.455
      - 0.11
      - < 1e-14
      - < 1e-14
    * - identical boxes
      - 2.33 / 2.34
      - 0.346 / 0.368
      - 0.15
      - < 1e-14
      - < 1e-14
    * - cylinder + cylinder, stacked
      - 1.48 / 1.49
      - 1.42 / 1.43
      - 0.96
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
      - 37.0 / 37.4
      - 8.17 / 8.90
      - 0.22
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (100 holes)
      - 1760 / 1764
      - 74.7 / 75.7
      - 0.04
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (400 holes)
      - 27996 / 27996
      - 355 / 357
      - 0.01
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (1000 holes)
      - 188897 / 188897
      - 1212 / 1233
      - 0.01
      - 5e-14
      - < 1e-14
    * - plate, holes together (10 holes)
      - 15.4 / 15.6
      - 4.44 / 4.81
      - 0.29
      - < 1e-14
      - < 1e-14
    * - plate, holes together (100 holes)
      - 155 / 162
      - 47.6 / 51.3
      - 0.31
      - < 1e-14
      - < 1e-14
    * - plate, holes together (400 holes)
      - 780 / 799
      - 200 / 223
      - 0.26
      - < 1e-14
      - 5e-14
    * - plate, holes together (1000 holes)
      - 2790 / 2842
      - 541 / 587
      - 0.19
      - 5e-14
      - 6e-14
    * - plate, holes together (3000 holes)
      - 17313 / 17913
      - 1895 / 1925
      - 0.11
      - 2e-13
      - < 1e-14
    * - panel, stiffeners together (10 stiffeners)
      - 12.1 / 13.1
      - 1.89 / 1.99
      - 0.16
      - < 1e-14
      - < 1e-14
    * - panel, stiffeners together (100 stiffeners)
      - 196 / 209
      - 19.4 / 22.9
      - 0.10
      - 3e-14
      - 2e-14
    * - panel, stiffeners together (400 stiffeners)
      - 2123 / 2183
      - 109 / 125
      - 0.05
      - 7e-14
      - 8e-14
    * - panel, stiffeners together (1000 stiffeners)
      - 11461 / 11737
      - 316 / 327
      - 0.03
      - 1e-13
      - 1e-13
    * - panel, stiffeners together (3000 stiffeners)
      - 116550 / 116550
      - 1065 / 1074
      - 0.01
      - 8e-14
      - 1e-12
    * - pipe with branches, together (10 branches)
      - 132 / 135
      - 12.4 / 12.9
      - 0.09
      - 1e-9
      - < 1e-14
    * - pipe with branches, together (100 branches)
      - 1369 / 1370
      - 119 / 123
      - 0.09
      - 2e-9
      - 7e-14
    * - pipe with branches, together (400 branches)
      - 5794 / 5820
      - 499 / 506
      - 0.09
      - 2e-9
      - 8e-14
    * - pipe with branches, together (1000 branches)
      - 16110 / 16184
      - 1289 / 1303
      - 0.08
      - 2e-9
      - 3e-13
    * - row of cubes, general fuse (10 cubes)
      - 9.33 / 9.45
      - 2.01 / 2.19
      - 0.22
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (100 cubes)
      - 105 / 113
      - 22.4 / 26.4
      - 0.21
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (400 cubes)
      - 520 / 576
      - 111 / 134
      - 0.21
      - 2e-14
      - < 1e-14
    * - row of cubes, general fuse (1000 cubes)
      - 1586 / 1659
      - 304 / 358
      - 0.19
      - 6e-14
      - 3e-14
    * - wing - 3 holes
      - 80.4 / 80.8
      - 21.6 / 22.7
      - 0.27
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
      - 8.76 / 8.79
      - 0.257 / 0.294
      - 0.03
      - 2e-14
      - < 1e-14
    * - crossing cylinders, joint rounded
      - 7.96 / 8.16
      - 4.11 / 4.30
      - 0.52
      - 9e-7
      - < 1e-14
    * - hole rims rounded (10 holes)
      - 6.52 / 6.56
      - 1.08 / 1.19
      - 0.17
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (100 holes)
      - 171 / 174
      - 11.5 / 13.1
      - 0.07
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (400 holes)
      - 2375 / 2406
      - 63.9 / 68.8
      - 0.03
      - < 1e-14
      - 3e-14
    * - hole rims rounded (1000 holes)
      - 17690 / 18222
      - 194 / 195
      - 0.01
      - 4e-14
      - 8e-14
    * - block, 4 edges chamfered
      - 2.38 / 2.39
      - 0.119 / 0.124
      - 0.05
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (10 holes)
      - 5.55 / 5.66
      - 1.03 / 1.14
      - 0.19
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (100 holes)
      - 166 / 167
      - 11.6 / 12.8
      - 0.07
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (400 holes)
      - 2379 / 2447
      - 63.4 / 65.5
      - 0.03
      - 3e-14
      - 6e-14
    * - hole rims chamfered (1000 holes)
      - 17529 / 17751
      - 190 / 196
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
      - 0.432 / 0.440
      - 0.137 / 0.149
      - 0.32
      - < 1e-14
      - < 1e-14
    * - cylinder, wall drafted
      - 0.261 / 0.267
      - 0.255 / 0.266
      - 0.98
      - < 1e-14
      - < 1e-14
    * - block with a hole, offset
      - 3.15 / 3.16
      - 0.866 / 0.901
      - 0.27
      - < 1e-14
      - < 1e-14
    * - wing, offset inwards
      - refused
      - 19.4 / 20.3
      -
      -
      - 5e-13
    * - box, open at the top
      - 3.97 / 4.02
      - 0.235 / 0.256
      - 0.06
      - < 1e-14
      - < 1e-14
    * - cylinder, open at the top
      - 1.18 / 1.19
      - 0.936 / 1.04
      - 0.79
      - < 1e-14
      - < 1e-14
    * - wing, hollow, open at the tip
      - 462 / 464 **wrong**
      - 18.5 / 19.2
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
      - 12.3 / 12.6
      - 8.79 / 9.26
      - 0.71
      -
      -
    * - pocket ball corners
      - 6.66 / 6.69
      - 0.635 / 0.730
      - 0.10
      - < 1e-14
      - < 1e-14
    * - pocket two levels flush
      - 25.3 / 25.5
      - 0.590 / 0.630
      - 0.02
      -
      -
    * - corner three radii
      - 4.09 / 4.11
      - 4.52 / 4.94
      - 1.10
      -
      -
    * - corner four
      - 23.5 / 23.8
      - 6.41 / 6.81
      - 0.27
      -
      -
    * - corner four three
      - 19.6 / 19.8
      - 6.23 / 6.75
      - 0.32
      - 8e-6
      - 1e-8
    * - corner five three
      - 33.9 / 34.1
      - 6.74 / 7.09
      - 0.20
      - 3e-6
      - 1e-9
    * - corner six two radii
      - 33.0 / 34.8
      - 10.5 / 11.2
      - 0.32
      -
      -
    * - boss tangent to side
      - refused
      - 29.1 / 30.3
      -
      -
      -
    * - boss half in wall
      - 8.73 / 8.76
      - 2.82 / 3.03
      - 0.32
      -
      -
    * - boss on skin bored
      - 11.6 / 11.7
      - 5.46 / 5.88
      - 0.47
      -
      -
    * - boss inclined
      - 3.08 / 3.10
      - 2.25 / 2.36
      - 0.73
      -
      -
    * - casting boss
      - 1.48 / 1.48
      - 0.697 / 0.787
      - 0.47
      -
      -
    * - rib sloped end
      - 5.59 / 5.61
      - 3.22 / 3.37
      - 0.58
      -
      -
    * - ribs crossing
      - 20.2 / 20.2
      - 0.672 / 0.718
      - 0.03
      -
      -
    * - bracket gusset
      - 8.58 / 8.60
      - 0.383 / 0.433
      - 0.04
      -
      -
    * - step convex concave
      - 5.92 / 5.94
      - refused
      -
      -
      -
    * - panel curved skin
      - 34.3 / 34.4
      - 2.39 / 2.63
      - 0.07
      -
      -
    * - shell open through blend
      - 13.0 / 13.1 **wrong**
      - 3.41 / 3.72
      -
      - 4e+00
      - < 1e-14
    * - shell boss and step
      - 6.34 / 6.37
      - 1.23 / 1.34
      - 0.19
      - < 1e-14
      - < 1e-14
    * - shell thicker than blend
      - 23.7 / 23.8
      - 4.46 / 4.64
      - 0.19
      - 2e-14
      - < 1e-14
    * - bent sheet one side
      - 20.0 / 20.0 **wrong**
      - 5.68 / 6.17
      -
      - 1e-1
      - < 1e-14
    * - offset round joints
      - 11.1 / 11.1
      - 3.01 / 3.22
      - 0.27
      - 2e-12
      - < 1e-14
    * - offset blends vanish
      - 27.2 / 27.3 **wrong**
      - 3.03 / 3.16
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
      - 3.53 / 3.55
      - 0.275 / 0.318
      - 0.08
      - 5e-14
      - < 1e-14
    * - wing, loft (20 sections)
      - 8.71 / 8.75
      - 0.755 / 0.854
      - 0.09
      - 5e-14
      - < 1e-14
    * - wing, loft (80 sections)
      - 28.6 / 28.7
      - 2.39 / 2.66
      - 0.08
      - 5e-14
      - < 1e-14
    * - wing, loft (320 sections)
      - 110 / 111
      - 8.85 / 10.0
      - 0.08
      - 5e-14
      - 3e-14
    * - frustum, ruled loft
      - 0.606 / 0.614
      - 0.233 / 0.266
      - 0.38
      - < 1e-14
      - < 1e-14
    * - pipe with a bend
      - 0.838 / 0.842
      - 0.413 / 0.454
      - 0.49
      - < 1e-14
      - < 1e-14
    * - tube along a spline
      - 2.62 / 2.62
      - 2.86 / 3.11
      - 1.09
      - 1e-6
      - 9e-14
    * - spring, 5 turns
      - 23.7 / 23.8
      - 8.40 / 8.93
      - 0.35
      - 2e-6
      - 2e-13
    * - star, extruded (10 corners)
      - 0.357 / 0.363
      - 0.112 / 0.117
      - 0.31
      - < 1e-14
      - < 1e-14
    * - star, extruded (100 corners)
      - 2.77 / 2.83
      - 0.687 / 0.756
      - 0.25
      - < 1e-14
      - < 1e-14
    * - star, extruded (400 corners)
      - 10.9 / 11.2
      - 3.16 / 3.42
      - 0.29
      - < 1e-14
      - < 1e-14
    * - star, extruded (1000 corners)
      - 27.5 / 28.8
      - 9.35 / 10.2
      - 0.34
      - 2e-14
      - 2e-14
    * - star, revolved (10 corners)
      - 0.802 / 0.810
      - 0.203 / 0.228
      - 0.25
      - < 1e-14
      - < 1e-14
    * - star, revolved (100 corners)
      - 6.73 / 6.81
      - 1.56 / 1.71
      - 0.23
      - < 1e-14
      - < 1e-14
    * - star, revolved (400 corners)
      - 26.7 / 27.0
      - 7.03 / 7.54
      - 0.26
      - 1e-5
      - < 1e-14
    * - star, revolved (1000 corners)
      - 67.5 / 68.8
      - 21.1 / 22.5
      - 0.31
      - 7e-7
      - < 1e-14
    * - interpolated spline (10 points)
      - 0.070 / 0.073
      - 0.026 / 0.028
      - 0.37
      - < 1e-14
      - < 1e-14
    * - interpolated spline (100 points)
      - 0.502 / 0.509
      - 0.228 / 0.233
      - 0.45
      - < 1e-14
      - < 1e-14
    * - interpolated spline (400 points)
      - 1.96 / 1.97
      - 1.04 / 1.11
      - 0.53
      - < 1e-14
      - < 1e-14
    * - interpolated spline (1000 points)
      - 4.88 / 4.91
      - 2.24 / 2.32
      - 0.46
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
      - 8.79 / 8.81
      - 9.90 / 10.5
      - 1.13
      - 2e-10
      - < 1e-14
    * - mass properties, joint rounded
      - 18.4 / 18.4
      - 12.8 / 13.4
      - 0.69
      - 9e-7
      - < 1e-14
    * - mass properties, block rounded
      - 3.38 / 3.39
      - 3.11 / 3.40
      - 0.92
      - 2e-14
      - < 1e-14
    * - mass properties, wing
      - 9.55 / 9.57
      - 4.10 / 4.46
      - 0.43
      - < 1e-14
      - < 1e-14
    * - mass properties, wing with 3 holes
      - 57.3 / 57.5
      - 32.9 / 33.7
      - 0.57
      - 5e-10
      - < 1e-14
    * - mass properties, plate (10 holes)
      - 9.80 / 9.84
      - 1.53 / 1.71
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 92.8 / 92.9
      - 15.7 / 17.0
      - 0.17
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 371 / 372
      - 66.3 / 74.0
      - 0.18
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 932 / 936
      - 169 / 190
      - 0.18
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (3000 holes)
      - 2836 / 2863
      - 525 / 567
      - 0.19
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
      - 4.79 / 4.82
      - 9.90 / 10.5
      - 4e-6
    * - mass properties, joint rounded
      - 26.0 / 26.0
      - 12.8 / 13.4
      - 1e-6
    * - mass properties, block rounded
      - 2.87 / 2.88
      - 3.11 / 3.40
      - < 1e-14
    * - mass properties, wing
      - 0.523 / 0.526
      - 4.10 / 4.46
      - 2e-1
    * - mass properties, wing with 3 holes
      - 7.54 / 7.56
      - 32.9 / 33.7
      - 8e-2
    * - mass properties, plate (10 holes)
      - 1.32 / 1.33
      - 1.53 / 1.71
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 12.2 / 12.2
      - 15.7 / 17.0
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 48.7 / 48.7
      - 66.3 / 74.0
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 122 / 123
      - 169 / 190
      - < 1e-14
    * - mass properties, plate (3000 holes)
      - 375 / 379
      - 525 / 567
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
      - 0.837 / 0.846
      - 0.084 / 0.089
      - 0.10
      - < 1e-14
      - < 1e-14
    * - torus and sphere, distance
      - 1.27 / 1.27
      - 0.109 / 0.117
      - 0.09
      - 1e-14
      - < 1e-14
    * - wing and sphere, distance
      - 4.57 / 4.60
      - 3.88 / 4.42
      - 0.85
      - < 1e-14
      - < 1e-14
    * - plate with 100 holes and sphere, distance
      - 13.8 / 14.4
      - 0.970 / 1.31
      - 0.07
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (10 points)
      - 1.56 / 1.58
      - 0.143 / 0.147
      - 0.09
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (100 points)
      - 14.7 / 14.9
      - 0.558 / 0.581
      - 0.04
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (400 points)
      - 57.2 / 60.3
      - 1.48 / 1.59
      - 0.03
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (1000 points)
      - 145 / 147
      - 3.19 / 3.49
      - 0.02
      - 2e-14
      - 2e-14
    * - points in a plate with 100 holes (10 points)
      - 7.38 / 7.76
      - 0.640 / 1.07
      - 0.09
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (100 points)
      - 29.1 / 30.2
      - 3.22 / 3.57
      - 0.11
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (400 points)
      - 97.8 / 100
      - 11.6 / 12.3
      - 0.12
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (1000 points)
      - 235 / 244
      - 26.3 / 28.1
      - 0.11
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
      - 8.60 / 8.66
      - 1.83 / 2.04
      - 0.21
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (100 holes)
      - 62.7 / 65.8
      - 19.6 / 21.3
      - 0.31
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (400 holes)
      - 340 / 344
      - 95.2 / 99.0
      - 0.28
      - 1e-14
      - < 1e-14
    * - plate cut by a plane (1000 holes)
      - 1116 / 1127
      - 254 / 268
      - 0.23
      - 1e-14
      - < 1e-14
    * - torus cut by a plane
      - 1.56 / 1.64
      - 0.540 / 0.559
      - 0.35
      - < 1e-14
      - < 1e-14
    * - wing cut by a plane
      - 27.4 / 29.2
      - 2.30 / 2.57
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
      - 6.31 / 6.33
    * - plate cut by a plane (100 holes)
      - 48.1 / 50.9
    * - plate cut by a plane (400 holes)
      - 226 / 229
    * - plate cut by a plane (1000 holes)
      - 643 / 652
    * - torus cut by a plane
      - 1.22 / 1.28
    * - wing cut by a plane
      - 71.0 / 74.2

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
      - 5.03 / 5.09
      - 1.39 / 1.56
      - 0.28
      - < 1e-14
      - < 1e-14
    * - STEP, write (100 holes)
      - 43.2 / 44.0
      - 8.20 / 9.65
      - 0.19
      - < 1e-14
      - < 1e-14
    * - STEP, write (400 holes)
      - 281 / 289
      - 37.7 / 44.9
      - 0.13
      - < 1e-14
      - < 1e-14
    * - STEP, write (1000 holes)
      - 1293 / 1297
      - 107 / 128
      - 0.08
      - 4e-14
      - 2e-14
    * - STEP, write (3000 holes)
      - 10573 / 10573
      - 339 / 403
      - 0.03
      - 2e-13
      - < 1e-14
    * - STEP, write, wing with 3 holes
      - 6.04 / 6.11
      - 5.98 / 6.72
      - 0.99
      - 6e-10
      - 1e-12
    * - STEP, read (10 holes)
      - 15.1 / 15.2
      - 4.86 / 5.48
      - 0.32
      - < 1e-14
      - < 1e-14
    * - STEP, read (100 holes)
      - 134 / 135
      - 38.3 / 40.7
      - 0.29
      - < 1e-14
      - < 1e-14
    * - STEP, read (400 holes)
      - 859 / 871
      - 153 / 156
      - 0.18
      - < 1e-14
      - 5e-14
    * - STEP, read (1000 holes)
      - 4326 / 4392
      - 392 / 394
      - 0.09
      - 4e-14
      - 5e-14
    * - STEP, read (3000 holes)
      - 33655 / 33655
      - 1189 / 1196
      - 0.04
      - 2e-13
      - < 1e-14
    * - STEP, read, wing with 3 holes
      - 17.3 / 17.4
      - 15.7 / 16.5
      - 0.91
      - 6e-10
      - 3e-13
    * - IGES, write (10 holes)
      - 2.69 / 2.72
      - 2.00 / 2.26
      - 0.74
      - < 1e-14
      - < 1e-14
    * - IGES, write (100 holes)
      - 19.5 / 19.7
      - 10.6 / 13.1
      - 0.54
      - < 1e-14
      - < 1e-14
    * - IGES, write (400 holes)
      - 82.0 / 82.9
      - 46.1 / 53.5
      - 0.56
      - < 1e-14
      - < 1e-14
    * - IGES, write (1000 holes)
      - 230 / 235
      - 122 / 136
      - 0.53
      - 4e-14
      - 2e-14
    * - IGES, write, wing with 3 holes
      - 4.23 / 4.37
      - 5.74 / 6.49
      - 1.36
      - 1e-9
      - 2e-11
    * - IGES, read (10 holes)
      - 11.9 / 12.2
      - 4.19 / 4.53
      - 0.35
      - < 1e-14
      - < 1e-14
    * - IGES, read (100 holes)
      - 116 / 117
      - 36.4 / 38.1
      - 0.31
      - < 1e-14
      - < 1e-14
    * - IGES, read (400 holes)
      - 788 / 792
      - 148 / 151
      - 0.19
      - < 1e-14
      - 5e-14
    * - IGES, read (1000 holes)
      - 3919 / 3943
      - 379 / 383
      - 0.10
      - 4e-14
      - 5e-14
    * - IGES, read, wing with 3 holes
      - 13.1 / 13.7
      - 14.6 / 15.5
      - 1.11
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
      - 2661 / 2752
      - 656 / 672
      - 0.25
      - 7e-14
      - 5e-14
    * - plate with n holes, other radius (3000 holes)
      - 16236 / 16933
      - 2159 / 2266
      - 0.13
      - 1e-13
      - 3e-14
    * - panel with n stiffeners, other thickness (1000 stiffeners)
      - 11338 / 11578
      - 447 / 484
      - 0.04
      - 3e-13
      - 3e-13
    * - panel with n stiffeners, other thickness (3000 stiffeners)
      - 118585 / 118585
      - 1380 / 1393
      - 0.01
      - 5e-13
      - 3e-13
    * - mass properties, panel (1000 stiffeners)
      - 711 / 750
      - 136 / 139
      - 0.19
      - 1e-13
      - 1e-13
    * - mass properties, panel (3000 stiffeners)
      - 2352 / 2352
      - 375 / 399
      - 0.16
      - 8e-14
      - 1e-12
    * - plate with n holes, checked (1000 holes)
      - 1223 / 1233
      - 188 / 206
      - 0.15
      - < 1e-14
      - < 1e-14
    * - plate with n holes, checked (3000 holes)
      - 11764 / 11764
      - 669 / 706
      - 0.06
      - < 1e-14
      - < 1e-14
    * - panel with n stiffeners, checked (1000 stiffeners)
      - 1759 / 1791
      - 158 / 180
      - 0.09
      - < 1e-14
      - < 1e-14
    * - panel with n stiffeners, checked (3000 stiffeners)
      - 12221 / 12221
      - 479 / 561
      - 0.04
      - < 1e-14
      - < 1e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - mass properties, panel (1000 stiffeners)
      - 99.6 / 116
    * - mass properties, panel (3000 stiffeners)
      - 364 / 364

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
      - 30.8 / 32.1
      - 2.72 / 2.83
      - 0.09
      - 9e-3
      - 2e-2
    * - triangles, torus (deflection 0.01)
      - 75.4 / 76.9
      - 4.63 / 4.93
      - 0.06
      - 5e-3
      - 6e-3
    * - triangles, torus (deflection 0.002)
      - 455 / 459
      - 18.6 / 20.6
      - 0.04
      - 1e-3
      - 1e-3
    * - triangles, torus (deflection 0.0005)
      - 5096 / 5134
      - 75.1 / 77.3
      - 0.01
      - 3e-4
      - 3e-4
    * - triangles, plate (10 holes)
      - 14.9 / 15.6
      - 0.801 / 0.880
      - 0.05
      - 2e-3
      - 8e-3
    * - triangles, plate (100 holes)
      - 335 / 337
      - 7.88 / 8.79
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (400 holes)
      - 2514 / 2517
      - 41.2 / 44.3
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (1000 holes)
      - 10551 / 10555
      - 120 / 128
      - 0.01
      - 2e-3
      - 8e-3
    * - triangles, wing with 3 holes
      - 223 / 224
      - 2.46 / 2.57
      - 0.01
      - 7e-3
      - 4e-3
    * - triangles, block rounded
      - 6.56 / 7.07
      - 0.736 / 0.784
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
