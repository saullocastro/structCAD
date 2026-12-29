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
      - 0.045 / 0.045
      - 0.032 / 0.033
      - 0.72
      - < 1e-14
      - < 1e-14
    * - cylinder
      - 0.027 / 0.028
      - 0.017 / 0.020
      - 0.63
      - < 1e-14
      - < 1e-14
    * - cone
      - 0.027 / 0.028
      - 0.017 / 0.017
      - 0.61
      - < 1e-14
      - < 1e-14
    * - sphere
      - 0.027 / 0.028
      - 0.013 / 0.013
      - 0.46
      - < 1e-14
      - < 1e-14
    * - torus
      - 0.024 / 0.025
      - 0.014 / 0.015
      - 0.59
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
      - 2.56 / 2.59
      - 0.718 / 0.724
      - 0.28
      - < 1e-14
      - < 1e-14
    * - box + box, one corner inside
      - 4.23 / 4.25
      - 0.340 / 0.343
      - 0.08
      - < 1e-14
      - < 1e-14
    * - box & sphere
      - 21.6 / 22.3
      - 3.38 / 3.44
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
      - 41.3 / 41.7
      - 3.23 / 3.24
      - 0.08
      - 1e-10
      - < 1e-14
    * - torus - skew cylinder
      - 62.5 / 63.1
      - 9.87 / 9.90
      - 0.16
      - 9e-10
      - 2e-13
    * - cone - skew cylinder
      - 36.0 / 36.1
      - 2.85 / 2.94
      - 0.08
      - 7e-11
      - < 1e-14
    * - sphere - cylinder off the centre
      - 45.0 / 46.5
      - 3.28 / 3.40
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
      - 9.60 / 10.1
      - 4.27 / 4.29
      - 0.44
      - 3e-10
      - < 1e-14
    * - block + boss tangent to its sides
      - 4.88 / 5.26
      - 1.21 / 1.26
      - 0.25
      - < 1e-14
      - < 1e-14
    * - cylinder + sphere as its cap
      - 2.84 / 2.89
      - 2.17 / 2.22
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
      - 1.65 / 1.67
      - 0.206 / 0.209
      - 0.13
      - < 1e-14
      - < 1e-14
    * - box + box, three common planes
      - 3.81 / 3.83
      - 0.416 / 0.421
      - 0.11
      - < 1e-14
      - < 1e-14
    * - identical boxes
      - 2.27 / 2.29
      - 0.350 / 0.353
      - 0.15
      - < 1e-14
      - < 1e-14
    * - cylinder + cylinder, stacked
      - 1.43 / 1.47
      - 1.29 / 1.33
      - 0.90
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
      - 34.1 / 34.4
      - 8.03 / 8.06
      - 0.24
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (100 holes)
      - 1425 / 1438
      - 68.2 / 68.4
      - 0.05
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (400 holes)
      - 23195 / 23369
      - 327 / 328
      - 0.01
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (1000 holes)
      - 166743 / 166743
      - 1111 / 1130
      - 0.01
      - 5e-14
      - < 1e-14
    * - plate, holes together (10 holes)
      - 14.1 / 14.1
      - 4.34 / 4.36
      - 0.31
      - < 1e-14
      - < 1e-14
    * - plate, holes together (100 holes)
      - 140 / 140
      - 40.9 / 41.2
      - 0.29
      - < 1e-14
      - < 1e-14
    * - plate, holes together (400 holes)
      - 698 / 703
      - 173 / 183
      - 0.25
      - < 1e-14
      - 5e-14
    * - plate, holes together (1000 holes)
      - 2476 / 2524
      - 465 / 492
      - 0.19
      - 5e-14
      - 6e-14
    * - plate, holes together (3000 holes)
      - 15213 / 15620
      - 1567 / 1636
      - 0.10
      - 2e-13
      - < 1e-14
    * - panel, stiffeners together (10 stiffeners)
      - 11.0 / 11.1
      - 1.81 / 1.83
      - 0.17
      - < 1e-14
      - < 1e-14
    * - panel, stiffeners together (100 stiffeners)
      - 175 / 181
      - 17.3 / 18.0
      - 0.10
      - 3e-14
      - 2e-14
    * - panel, stiffeners together (400 stiffeners)
      - 1801 / 1806
      - 77.4 / 85.9
      - 0.04
      - 7e-14
      - 8e-14
    * - panel, stiffeners together (1000 stiffeners)
      - 10413 / 10729
      - 232 / 243
      - 0.02
      - 1e-13
      - 1e-13
    * - panel, stiffeners together (3000 stiffeners)
      - 102756 / 102756
      - 844 / 857
      - 0.01
      - 8e-14
      - 1e-12
    * - pipe with branches, together (10 branches)
      - 128 / 131
      - 11.6 / 11.6
      - 0.09
      - 1e-9
      - < 1e-14
    * - pipe with branches, together (100 branches)
      - 1296 / 1299
      - 108 / 108
      - 0.08
      - 2e-9
      - 7e-14
    * - pipe with branches, together (400 branches)
      - 5491 / 5514
      - 440 / 449
      - 0.08
      - 2e-9
      - 8e-14
    * - pipe with branches, together (1000 branches)
      - 15262 / 15333
      - 1138 / 1147
      - 0.07
      - 2e-9
      - 3e-13
    * - row of cubes, general fuse (10 cubes)
      - 8.80 / 8.97
      - 2.03 / 2.08
      - 0.23
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (100 cubes)
      - 98.4 / 105
      - 20.3 / 21.1
      - 0.21
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (400 cubes)
      - 488 / 530
      - 87.2 / 100
      - 0.18
      - 2e-14
      - < 1e-14
    * - row of cubes, general fuse (1000 cubes)
      - 1510 / 1558
      - 244 / 287
      - 0.16
      - 6e-14
      - 3e-14
    * - wing - 3 holes
      - 76.3 / 76.5
      - 20.2 / 20.3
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
      - 8.08 / 8.11
      - 0.253 / 0.255
      - 0.03
      - 2e-14
      - < 1e-14
    * - crossing cylinders, joint rounded
      - 7.33 / 7.35
      - 3.61 / 3.63
      - 0.49
      - 9e-7
      - < 1e-14
    * - hole rims rounded (10 holes)
      - 6.02 / 6.07
      - 0.864 / 0.877
      - 0.14
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (100 holes)
      - 160 / 161
      - 9.69 / 9.92
      - 0.06
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (400 holes)
      - 2204 / 2233
      - 49.6 / 54.1
      - 0.02
      - < 1e-14
      - 3e-14
    * - hole rims rounded (1000 holes)
      - 16341 / 16601
      - 154 / 157
      - 0.01
      - 4e-14
      - 8e-14
    * - block, 4 edges chamfered
      - 2.20 / 2.21
      - 0.114 / 0.116
      - 0.05
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (10 holes)
      - 5.22 / 5.26
      - 0.835 / 0.844
      - 0.16
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (100 holes)
      - 153 / 154
      - 9.38 / 9.54
      - 0.06
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (400 holes)
      - 2188 / 2207
      - 48.8 / 49.9
      - 0.02
      - 3e-14
      - 6e-14
    * - hole rims chamfered (1000 holes)
      - 16233 / 16463
      - 149 / 152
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
      - 0.398 / 0.406
      - 0.137 / 0.139
      - 0.34
      - < 1e-14
      - < 1e-14
    * - cylinder, wall drafted
      - 0.240 / 0.244
      - 0.249 / 0.260
      - 1.04
      - < 1e-14
      - < 1e-14
    * - block with a hole, offset
      - 2.91 / 2.92
      - 0.844 / 0.848
      - 0.29
      - < 1e-14
      - < 1e-14
    * - wing, offset inwards
      - refused
      - 18.4 / 18.4
      -
      -
      - 5e-13
    * - box, open at the top
      - 3.65 / 3.66
      - 0.235 / 0.237
      - 0.06
      - < 1e-14
      - < 1e-14
    * - cylinder, open at the top
      - 1.10 / 1.10
      - 0.870 / 0.992
      - 0.79
      - < 1e-14
      - < 1e-14
    * - wing, hollow, open at the tip
      - 422 / 423 **wrong**
      - 17.6 / 17.7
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
      - 11.2 / 11.3
      - 7.77 / 7.82
      - 0.69
      -
      -
    * - pocket ball corners
      - 6.14 / 6.17
      - 0.489 / 0.495
      - 0.08
      - < 1e-14
      - < 1e-14
    * - pocket two levels flush
      - 23.3 / 23.3
      - 0.404 / 0.414
      - 0.02
      -
      -
    * - corner three radii
      - 3.75 / 3.76
      - 4.02 / 4.14
      - 1.07
      -
      -
    * - corner four
      - 21.7 / 21.8
      - 5.49 / 5.66
      - 0.25
      -
      -
    * - corner four three
      - 18.1 / 18.1
      - 5.94 / 5.95
      - 0.33
      - 8e-6
      - 1e-8
    * - corner five three
      - 31.3 / 31.4
      - 6.27 / 6.30
      - 0.20
      - 3e-6
      - 1e-9
    * - corner six two radii
      - 32.7 / 32.8
      - 8.98 / 9.28
      - 0.27
      -
      -
    * - boss tangent to side
      - refused
      - 26.8 / 26.9
      -
      -
      -
    * - boss half in wall
      - 8.27 / 8.31
      - 2.45 / 2.46
      - 0.30
      -
      -
    * - boss on skin bored
      - 10.9 / 10.9
      - 4.83 / 4.85
      - 0.44
      -
      -
    * - boss inclined
      - 2.84 / 2.85
      - 1.91 / 1.92
      - 0.67
      -
      -
    * - casting boss
      - 1.40 / 1.42
      - 0.497 / 0.589
      - 0.35
      -
      -
    * - rib sloped end
      - 5.28 / 5.30
      - 2.84 / 2.85
      - 0.54
      -
      -
    * - ribs crossing
      - 19.1 / 19.2
      - 0.465 / 0.473
      - 0.02
      -
      -
    * - bracket gusset
      - 8.10 / 8.13
      - 0.267 / 0.274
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
      - 2.05 / 2.06
      - 0.06
      -
      -
    * - shell open through blend
      - 12.3 / 12.3 **wrong**
      - 3.12 / 3.27
      -
      - 4e+00
      - < 1e-14
    * - shell boss and step
      - 5.79 / 5.80
      - 1.09 / 1.24
      - 0.19
      - < 1e-14
      - < 1e-14
    * - shell thicker than blend
      - 22.4 / 22.4
      - 3.88 / 4.02
      - 0.17
      - 2e-14
      - < 1e-14
    * - bent sheet one side
      - 18.9 / 18.9 **wrong**
      - 5.36 / 5.44
      -
      - 1e-1
      - < 1e-14
    * - offset round joints
      - 10.5 / 10.5
      - 2.94 / 2.96
      - 0.28
      - 2e-12
      - < 1e-14
    * - offset blends vanish
      - 25.8 / 25.9 **wrong**
      - 3.53 / 3.55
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
      - 0.386 / 0.392
      - 0.12
      - 5e-14
      - < 1e-14
    * - wing, loft (20 sections)
      - 7.97 / 8.01
      - 0.913 / 0.917
      - 0.11
      - 5e-14
      - < 1e-14
    * - wing, loft (80 sections)
      - 26.0 / 26.1
      - 2.66 / 2.68
      - 0.10
      - 5e-14
      - < 1e-14
    * - wing, loft (320 sections)
      - 100 / 100
      - 9.99 / 10.2
      - 0.10
      - 5e-14
      - 2e-14
    * - frustum, ruled loft
      - 0.575 / 0.582
      - 0.252 / 0.255
      - 0.44
      - < 1e-14
      - < 1e-14
    * - pipe with a bend
      - 0.788 / 0.796
      - 0.413 / 0.419
      - 0.52
      - < 1e-14
      - < 1e-14
    * - tube along a spline
      - 2.49 / 2.49
      - 2.64 / 2.65
      - 1.06
      - 1e-6
      - 8e-14
    * - spring, 5 turns
      - 22.4 / 22.5
      - 7.53 / 7.57
      - 0.34
      - 2e-6
      - 2e-13
    * - star, extruded (10 corners)
      - 0.341 / 0.345
      - 0.107 / 0.109
      - 0.31
      - < 1e-14
      - < 1e-14
    * - star, extruded (100 corners)
      - 2.66 / 2.71
      - 0.668 / 0.674
      - 0.25
      - < 1e-14
      - < 1e-14
    * - star, extruded (400 corners)
      - 10.4 / 10.7
      - 2.84 / 2.85
      - 0.27
      - < 1e-14
      - < 1e-14
    * - star, extruded (1000 corners)
      - 26.3 / 27.6
      - 8.43 / 8.50
      - 0.32
      - 2e-14
      - 2e-14
    * - star, revolved (10 corners)
      - 0.758 / 0.766
      - 0.199 / 0.202
      - 0.26
      - < 1e-14
      - < 1e-14
    * - star, revolved (100 corners)
      - 6.38 / 6.44
      - 1.39 / 1.40
      - 0.22
      - < 1e-14
      - < 1e-14
    * - star, revolved (400 corners)
      - 25.3 / 25.5
      - 5.79 / 5.83
      - 0.23
      - 1e-5
      - < 1e-14
    * - star, revolved (1000 corners)
      - 63.7 / 64.9
      - 16.8 / 18.0
      - 0.26
      - 7e-7
      - < 1e-14
    * - interpolated spline (10 points)
      - 0.067 / 0.069
      - 0.024 / 0.025
      - 0.36
      - < 1e-14
      - < 1e-14
    * - interpolated spline (100 points)
      - 0.486 / 0.497
      - 0.206 / 0.209
      - 0.42
      - < 1e-14
      - < 1e-14
    * - interpolated spline (400 points)
      - 1.89 / 1.92
      - 0.826 / 0.835
      - 0.44
      - < 1e-14
      - < 1e-14
    * - interpolated spline (1000 points)
      - 4.70 / 4.74
      - 2.09 / 2.11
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
      - 8.35 / 8.39
      - 7.65 / 7.77
      - 0.92
      - 2e-10
      - < 1e-14
    * - mass properties, joint rounded
      - 17.4 / 17.5
      - 10.1 / 10.3
      - 0.58
      - 9e-7
      - < 1e-14
    * - mass properties, block rounded
      - 3.19 / 3.20
      - 3.00 / 3.01
      - 0.94
      - 2e-14
      - < 1e-14
    * - mass properties, wing
      - 9.06 / 9.08
      - 3.49 / 3.51
      - 0.39
      - < 1e-14
      - < 1e-14
    * - mass properties, wing with 3 holes
      - 54.5 / 54.7
      - 27.6 / 28.0
      - 0.51
      - 5e-10
      - < 1e-14
    * - mass properties, plate (10 holes)
      - 9.30 / 9.34
      - 1.48 / 1.50
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 88.1 / 88.4
      - 13.2 / 13.9
      - 0.15
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 352 / 353
      - 54.5 / 59.3
      - 0.15
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 884 / 889
      - 142 / 156
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (3000 holes)
      - 2680 / 2691
      - 449 / 487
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
      - 4.53 / 4.54
      - 7.65 / 7.77
      - 4e-6
    * - mass properties, joint rounded
      - 24.7 / 24.7
      - 10.1 / 10.3
      - 1e-6
    * - mass properties, block rounded
      - 2.70 / 2.71
      - 3.00 / 3.01
      - < 1e-14
    * - mass properties, wing
      - 0.497 / 0.501
      - 3.49 / 3.51
      - 2e-1
    * - mass properties, wing with 3 holes
      - 7.18 / 7.25
      - 27.6 / 28.0
      - 8e-2
    * - mass properties, plate (10 holes)
      - 1.25 / 1.25
      - 1.48 / 1.50
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 11.5 / 11.5
      - 13.2 / 13.9
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 46.0 / 46.1
      - 54.5 / 59.3
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 115 / 116
      - 142 / 156
      - < 1e-14
    * - mass properties, plate (3000 holes)
      - 351 / 355
      - 449 / 487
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
      - 0.797 / 0.802
      - 0.079 / 0.082
      - 0.10
      - < 1e-14
      - < 1e-14
    * - torus and sphere, distance
      - 1.20 / 1.21
      - 0.107 / 0.110
      - 0.09
      - 1e-14
      - < 1e-14
    * - wing and sphere, distance
      - 4.35 / 4.36
      - 2.98 / 3.00
      - 0.68
      - < 1e-14
      - < 1e-14
    * - plate with 100 holes and sphere, distance
      - 13.4 / 13.5
      - 0.741 / 0.985
      - 0.06
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (10 points)
      - 1.45 / 1.47
      - 0.132 / 0.135
      - 0.09
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (100 points)
      - 13.8 / 13.9
      - 0.545 / 0.554
      - 0.04
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (400 points)
      - 55.1 / 55.7
      - 1.46 / 1.47
      - 0.03
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (1000 points)
      - 137 / 138
      - 3.18 / 3.20
      - 0.02
      - 2e-14
      - 2e-14
    * - points in a plate with 100 holes (10 points)
      - 7.22 / 7.44
      - 0.501 / 0.708
      - 0.07
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (100 points)
      - 28.2 / 28.9
      - 2.58 / 3.01
      - 0.09
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (400 points)
      - 93.5 / 95.4
      - 10.1 / 10.8
      - 0.11
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (1000 points)
      - 226 / 231
      - 24.3 / 25.4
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
      - 7.95 / 8.01
      - 1.76 / 1.78
      - 0.22
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (100 holes)
      - 61.8 / 62.3
      - 16.2 / 16.3
      - 0.26
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (400 holes)
      - 294 / 297
      - 74.7 / 76.5
      - 0.25
      - 1e-14
      - < 1e-14
    * - plate cut by a plane (1000 holes)
      - 975 / 997
      - 213 / 216
      - 0.22
      - 1e-14
      - < 1e-14
    * - torus cut by a plane
      - 1.55 / 1.56
      - 0.517 / 0.524
      - 0.33
      - < 1e-14
      - < 1e-14
    * - wing cut by a plane
      - 27.0 / 27.4
      - 2.17 / 2.29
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
      - 5.81 / 5.85
    * - plate cut by a plane (100 holes)
      - 47.6 / 47.7
    * - plate cut by a plane (400 holes)
      - 200 / 202
    * - plate cut by a plane (1000 holes)
      - 578 / 585
    * - torus cut by a plane
      - 1.22 / 1.23
    * - wing cut by a plane
      - 70.2 / 70.8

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
      - 4.59 / 4.66
      - 0.948 / 0.957
      - 0.21
      - < 1e-14
      - < 1e-14
    * - STEP, write (100 holes)
      - 40.0 / 40.4
      - 6.27 / 6.71
      - 0.16
      - < 1e-14
      - < 1e-14
    * - STEP, write (400 holes)
      - 268 / 268
      - 27.7 / 32.0
      - 0.10
      - < 1e-14
      - < 1e-14
    * - STEP, write (1000 holes)
      - 1212 / 1216
      - 79.2 / 93.4
      - 0.07
      - 4e-14
      - 2e-14
    * - STEP, write (3000 holes)
      - 9594 / 9657
      - 262 / 296
      - 0.03
      - 2e-13
      - < 1e-14
    * - STEP, write, wing with 3 holes
      - 5.38 / 5.42
      - 4.61 / 4.64
      - 0.86
      - 6e-10
      - 1e-12
    * - STEP, read (10 holes)
      - 13.7 / 13.8
      - 3.93 / 4.07
      - 0.29
      - < 1e-14
      - < 1e-14
    * - STEP, read (100 holes)
      - 123 / 124
      - 31.7 / 32.1
      - 0.26
      - < 1e-14
      - < 1e-14
    * - STEP, read (400 holes)
      - 794 / 800
      - 128 / 130
      - 0.16
      - < 1e-14
      - 5e-14
    * - STEP, read (1000 holes)
      - 3913 / 3990
      - 325 / 329
      - 0.08
      - 4e-14
      - 5e-14
    * - STEP, read (3000 holes)
      - 31201 / 31201
      - 999 / 1002
      - 0.03
      - 2e-13
      - < 1e-14
    * - STEP, read, wing with 3 holes
      - 16.0 / 16.1
      - 13.2 / 13.3
      - 0.83
      - 6e-10
      - 3e-13
    * - IGES, write (10 holes)
      - 2.43 / 2.45
      - 1.24 / 1.25
      - 0.51
      - < 1e-14
      - < 1e-14
    * - IGES, write (100 holes)
      - 17.8 / 18.0
      - 7.83 / 8.23
      - 0.44
      - < 1e-14
      - < 1e-14
    * - IGES, write (400 holes)
      - 75.6 / 76.0
      - 33.1 / 37.1
      - 0.44
      - < 1e-14
      - < 1e-14
    * - IGES, write (1000 holes)
      - 209 / 216
      - 87.4 / 99.8
      - 0.42
      - 4e-14
      - 2e-14
    * - IGES, write, wing with 3 holes
      - 4.13 / 4.20
      - 4.04 / 4.07
      - 0.98
      - 1e-9
      - 2e-11
    * - IGES, read (10 holes)
      - 11.8 / 11.8
      - 3.48 / 3.52
      - 0.30
      - < 1e-14
      - < 1e-14
    * - IGES, read (100 holes)
      - 108 / 109
      - 30.0 / 30.2
      - 0.28
      - < 1e-14
      - < 1e-14
    * - IGES, read (400 holes)
      - 728 / 730
      - 124 / 125
      - 0.17
      - < 1e-14
      - 5e-14
    * - IGES, read (1000 holes)
      - 3676 / 3689
      - 311 / 315
      - 0.08
      - 4e-14
      - 5e-14
    * - IGES, read, wing with 3 holes
      - 13.0 / 13.0
      - 12.5 / 12.6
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
      - 2506 / 2550
      - 527 / 534
      - 0.21
      - 7e-14
      - 5e-14
    * - plate with n holes, other radius (3000 holes)
      - 15286 / 15957
      - 1803 / 1826
      - 0.12
      - 1e-13
      - 3e-14
    * - panel with n stiffeners, other thickness (1000 stiffeners)
      - 10506 / 10600
      - 309 / 318
      - 0.03
      - 3e-13
      - 3e-13
    * - panel with n stiffeners, other thickness (3000 stiffeners)
      - 103023 / 103023
      - 1029 / 1035
      - 0.01
      - 5e-13
      - 3e-13
    * - mass properties, panel (1000 stiffeners)
      - 708 / 738
      - 100 / 102
      - 0.14
      - 1e-13
      - 1e-13
    * - mass properties, panel (3000 stiffeners)
      - 2161 / 2161
      - 303 / 319
      - 0.14
      - 8e-14
      - 1e-12
    * - plate with n holes, checked (1000 holes)
      - 1095 / 1109
      - 141 / 155
      - 0.13
      - < 1e-14
      - < 1e-14
    * - plate with n holes, checked (3000 holes)
      - 11339 / 11339
      - 514 / 557
      - 0.05
      - < 1e-14
      - < 1e-14
    * - panel with n stiffeners, checked (1000 stiffeners)
      - 1550 / 1587
      - 98.1 / 117
      - 0.06
      - < 1e-14
      - < 1e-14
    * - panel with n stiffeners, checked (3000 stiffeners)
      - 11504 / 11504
      - 346 / 401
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
      - 99.2 / 104
    * - mass properties, panel (3000 stiffeners)
      - 326 / 326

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
      - 66.5 / 67.3
      - 4.27 / 4.29
      - 0.06
      - 5e-3
      - 6e-3
    * - triangles, torus (deflection 0.002)
      - 395 / 396
      - 17.2 / 17.2
      - 0.04
      - 1e-3
      - 1e-3
    * - triangles, torus (deflection 0.0005)
      - 4450 / 4479
      - 66.6 / 67.1
      - 0.01
      - 3e-4
      - 3e-4
    * - triangles, plate (10 holes)
      - 13.9 / 14.2
      - 0.709 / 0.720
      - 0.05
      - 2e-3
      - 8e-3
    * - triangles, plate (100 holes)
      - 231 / 233
      - 6.45 / 6.51
      - 0.03
      - 2e-3
      - 8e-3
    * - triangles, plate (400 holes)
      - 1948 / 1953
      - 30.3 / 30.9
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (1000 holes)
      - 8918 / 8962
      - 85.5 / 90.5
      - 0.01
      - 2e-3
      - 8e-3
    * - triangles, wing with 3 holes
      - 179 / 179
      - 2.19 / 2.20
      - 0.01
      - 7e-3
      - 4e-3
    * - triangles, block rounded
      - 6.26 / 6.29
      - 0.709 / 0.731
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
