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
      - 0.032 / 0.034
      - 0.78
      - < 1e-14
      - < 1e-14
    * - cylinder
      - 0.026 / 0.027
      - 0.018 / 0.021
      - 0.68
      - < 1e-14
      - < 1e-14
    * - cone
      - 0.026 / 0.028
      - 0.015 / 0.017
      - 0.57
      - < 1e-14
      - < 1e-14
    * - sphere
      - 0.025 / 0.027
      - 0.012 / 0.013
      - 0.46
      - < 1e-14
      - < 1e-14
    * - torus
      - 0.023 / 0.024
      - 0.014 / 0.015
      - 0.61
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
      - 2.39 / 2.54
      - 0.857 / 0.868
      - 0.36
      - < 1e-14
      - < 1e-14
    * - box + box, one corner inside
      - 3.92 / 4.14
      - 0.313 / 0.331
      - 0.08
      - < 1e-14
      - < 1e-14
    * - box & sphere
      - 20.7 / 21.5
      - 3.42 / 3.62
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
      - 38.9 / 40.9
      - 3.23 / 3.41
      - 0.08
      - 1e-10
      - < 1e-14
    * - torus - skew cylinder
      - 61.5 / 62.0
      - 9.95 / 10.5
      - 0.16
      - 9e-10
      - 2e-13
    * - cone - skew cylinder
      - 34.5 / 35.6
      - 2.96 / 3.11
      - 0.09
      - 7e-11
      - < 1e-14
    * - sphere - cylinder off the centre
      - 45.0 / 45.4
      - 3.43 / 3.62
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
      - 9.44 / 10.1
      - 4.28 / 4.52
      - 0.45
      - 3e-10
      - < 1e-14
    * - block + boss tangent to its sides
      - 4.87 / 5.18
      - 1.23 / 1.26
      - 0.25
      - < 1e-14
      - < 1e-14
    * - cylinder + sphere as its cap
      - 2.69 / 2.84
      - 2.21 / 2.33
      - 0.82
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
      - 1.57 / 1.66
      - 0.188 / 0.199
      - 0.12
      - < 1e-14
      - < 1e-14
    * - box + box, three common planes
      - 3.62 / 3.84
      - 0.394 / 0.403
      - 0.11
      - < 1e-14
      - < 1e-14
    * - identical boxes
      - 2.16 / 2.29
      - 0.334 / 0.354
      - 0.15
      - < 1e-14
      - < 1e-14
    * - cylinder + cylinder, stacked
      - 1.37 / 1.44
      - 1.31 / 1.37
      - 0.95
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
      - 35.2 / 35.7
      - 9.49 / 9.98
      - 0.27
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (100 holes)
      - 1487 / 1500
      - 86.5 / 87.5
      - 0.06
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (400 holes)
      - 24755 / 24755
      - 401 / 403
      - 0.02
      - < 1e-14
      - < 1e-14
    * - plate, holes one by one (1000 holes)
      - 192570 / 192570
      - 1298 / 1308
      - 0.01
      - 5e-14
      - < 1e-14
    * - plate, holes together (10 holes)
      - 14.5 / 15.1
      - 5.64 / 5.98
      - 0.39
      - < 1e-14
      - < 1e-14
    * - plate, holes together (100 holes)
      - 154 / 156
      - 56.6 / 60.1
      - 0.37
      - < 1e-14
      - < 1e-14
    * - plate, holes together (400 holes)
      - 777 / 781
      - 242 / 262
      - 0.31
      - < 1e-14
      - 5e-14
    * - plate, holes together (1000 holes)
      - 2696 / 2775
      - 641 / 675
      - 0.24
      - 5e-14
      - 6e-14
    * - plate, holes together (3000 holes)
      - 16069 / 16763
      - 2154 / 2174
      - 0.13
      - 2e-13
      - < 1e-14
    * - panel, stiffeners together (10 stiffeners)
      - 11.2 / 11.9
      - 1.70 / 1.80
      - 0.15
      - < 1e-14
      - < 1e-14
    * - panel, stiffeners together (100 stiffeners)
      - 194 / 211
      - 17.2 / 18.4
      - 0.09
      - 3e-14
      - 2e-14
    * - panel, stiffeners together (400 stiffeners)
      - 1956 / 1970
      - 84.0 / 94.2
      - 0.04
      - 7e-14
      - 8e-14
    * - panel, stiffeners together (1000 stiffeners)
      - 11546 / 11648
      - 260 / 265
      - 0.02
      - 1e-13
      - 1e-13
    * - panel, stiffeners together (3000 stiffeners)
      - 103157 / 103157
      - 891 / 898
      - 0.01
      - 8e-14
      - 1e-12
    * - pipe with branches, together (10 branches)
      - 129 / 131
      - 11.8 / 12.2
      - 0.09
      - 1e-9
      - < 1e-14
    * - pipe with branches, together (100 branches)
      - 1317 / 1319
      - 113 / 118
      - 0.09
      - 2e-9
      - 7e-14
    * - pipe with branches, together (400 branches)
      - 5617 / 5646
      - 467 / 471
      - 0.08
      - 2e-9
      - 8e-14
    * - pipe with branches, together (1000 branches)
      - 15703 / 15814
      - 1193 / 1242
      - 0.08
      - 2e-9
      - 3e-13
    * - row of cubes, general fuse (10 cubes)
      - 8.89 / 9.05
      - 1.97 / 2.06
      - 0.22
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (100 cubes)
      - 108 / 119
      - 20.5 / 21.9
      - 0.19
      - < 1e-14
      - < 1e-14
    * - row of cubes, general fuse (400 cubes)
      - 553 / 619
      - 94.6 / 110
      - 0.17
      - 2e-14
      - < 1e-14
    * - row of cubes, general fuse (1000 cubes)
      - 1688 / 1746
      - 258 / 302
      - 0.15
      - 6e-14
      - 3e-14
    * - wing - 3 holes
      - 80.5 / 81.3
      - 20.3 / 21.1
      - 0.25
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
      - 8.08 / 8.57
      - 0.247 / 0.254
      - 0.03
      - 2e-14
      - < 1e-14
    * - crossing cylinders, joint rounded
      - 8.57 / 9.00
      - 3.79 / 3.94
      - 0.44
      - 9e-7
      - < 1e-14
    * - hole rims rounded (10 holes)
      - 6.21 / 6.54
      - 0.908 / 0.963
      - 0.15
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (100 holes)
      - 167 / 169
      - 10.5 / 11.0
      - 0.06
      - < 1e-14
      - < 1e-14
    * - hole rims rounded (400 holes)
      - 2270 / 2304
      - 55.3 / 58.4
      - 0.02
      - < 1e-14
      - 3e-14
    * - hole rims rounded (1000 holes)
      - 16996 / 17160
      - 174 / 177
      - 0.01
      - 4e-14
      - 8e-14
    * - block, 4 edges chamfered
      - 2.20 / 2.32
      - 0.111 / 0.113
      - 0.05
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (10 holes)
      - 5.34 / 5.62
      - 0.860 / 0.925
      - 0.16
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (100 holes)
      - 158 / 160
      - 10.1 / 10.5
      - 0.06
      - < 1e-14
      - < 1e-14
    * - hole rims chamfered (400 holes)
      - 2247 / 2282
      - 53.4 / 54.3
      - 0.02
      - 3e-14
      - 6e-14
    * - hole rims chamfered (1000 holes)
      - 16682 / 16902
      - 169 / 173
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
      - 0.400 / 0.411
      - 0.131 / 0.134
      - 0.33
      - < 1e-14
      - < 1e-14
    * - cylinder, wall drafted
      - 0.242 / 0.256
      - 0.243 / 0.253
      - 1.00
      - < 1e-14
      - < 1e-14
    * - block with a hole, offset
      - 2.93 / 3.11
      - 0.805 / 0.813
      - 0.27
      - < 1e-14
      - < 1e-14
    * - wing, offset inwards
      - refused
      - 18.1 / 18.3
      -
      -
      - 5e-13
    * - box, open at the top
      - 3.69 / 3.89
      - 0.223 / 0.235
      - 0.06
      - < 1e-14
      - < 1e-14
    * - cylinder, open at the top
      - 1.10 / 1.16
      - 0.870 / 1.01
      - 0.79
      - < 1e-14
      - < 1e-14
    * - wing, hollow, open at the tip
      - 439 / 441 **wrong**
      - 17.3 / 18.5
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
      - 11.9 / 13.1
      - 15.2 / 16.8
      - 1.27
      -
      -
    * - pocket ball corners
      - 6.19 / 6.50
      - 0.505 / 0.565
      - 0.08
      - < 1e-14
      - < 1e-14
    * - pocket two levels flush
      - 23.7 / 24.5
      - 0.551 / 0.587
      - 0.02
      -
      -
    * - corner three radii
      - 3.88 / 4.42
      - 4.21 / 4.57
      - 1.08
      -
      -
    * - corner four
      - 22.1 / 22.9
      - 5.89 / 6.38
      - 0.27
      -
      -
    * - corner four three
      - 18.7 / 19.6
      - 5.90 / 6.22
      - 0.32
      - 8e-6
      - 1e-8
    * - corner five three
      - 31.9 / 33.0
      - 6.28 / 6.63
      - 0.20
      - 3e-6
      - 1e-9
    * - corner six two radii
      - 33.4 / 34.2
      - 9.74 / 10.6
      - 0.29
      -
      -
    * - boss tangent to side
      - refused
      - 29.5 / 30.3
      -
      -
      -
    * - boss half in wall
      - 8.32 / 8.80
      - 2.47 / 2.64
      - 0.30
      -
      -
    * - boss on skin bored
      - 11.7 / 12.3
      - 5.07 / 5.24
      - 0.43
      -
      -
    * - boss inclined
      - 3.38 / 3.63
      - 1.92 / 2.12
      - 0.57
      -
      -
    * - casting boss
      - 1.41 / 1.55
      - 0.590 / 0.672
      - 0.42
      -
      -
    * - rib sloped end
      - 5.34 / 5.70
      - 2.89 / 3.10
      - 0.54
      -
      -
    * - ribs crossing
      - 19.4 / 20.1
      - 0.623 / 0.664
      - 0.03
      -
      -
    * - bracket gusset
      - 8.28 / 8.81
      - 0.302 / 0.372
      - 0.04
      -
      -
    * - step convex concave
      - 5.68 / 6.19
      - refused
      -
      -
      -
    * - panel curved skin
      - 33.3 / 34.6
      - 2.19 / 2.35
      - 0.07
      -
      -
    * - shell open through blend
      - 12.4 / 13.0 **wrong**
      - 3.21 / 3.42
      -
      - 4e+00
      - < 1e-14
    * - shell boss and step
      - 5.83 / 6.21
      - 1.18 / 1.25
      - 0.20
      - < 1e-14
      - < 1e-14
    * - shell thicker than blend
      - 23.1 / 23.7
      - 4.04 / 4.35
      - 0.18
      - 2e-14
      - < 1e-14
    * - bent sheet one side
      - 19.3 / 20.1 **wrong**
      - 5.39 / 5.70
      -
      - 1e-1
      - < 1e-14
    * - offset round joints
      - 10.8 / 11.4
      - 2.91 / 3.09
      - 0.27
      - 2e-12
      - < 1e-14
    * - offset blends vanish
      - 26.3 / 27.2 **wrong**
      - 2.36 / 2.56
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
      - 3.31 / 3.56
      - 0.251 / 0.270
      - 0.08
      - 5e-14
      - < 1e-14
    * - wing, loft (20 sections)
      - 8.19 / 8.63
      - 0.692 / 0.770
      - 0.08
      - 5e-14
      - < 1e-14
    * - wing, loft (80 sections)
      - 26.6 / 26.9
      - 2.29 / 2.47
      - 0.09
      - 5e-14
      - < 1e-14
    * - wing, loft (320 sections)
      - 105 / 106
      - 8.51 / 9.05
      - 0.08
      - 5e-14
      - 3e-14
    * - frustum, ruled loft
      - 0.580 / 0.616
      - 0.222 / 0.240
      - 0.38
      - < 1e-14
      - < 1e-14
    * - pipe with a bend
      - 0.798 / 0.839
      - 0.231 / 0.245
      - 0.29
      - < 1e-14
      - < 1e-14
    * - tube along a spline
      - 2.50 / 2.69
      - 1.79 / 1.92
      - 0.72
      - 1e-6
      - 9e-14
    * - spring, 5 turns
      - 23.2 / 23.8
      - 4.50 / 4.78
      - 0.19
      - 2e-6
      - 2e-13
    * - star, extruded (10 corners)
      - 0.341 / 0.364
      - 0.106 / 0.113
      - 0.31
      - < 1e-14
      - < 1e-14
    * - star, extruded (100 corners)
      - 2.70 / 2.94
      - 0.667 / 0.706
      - 0.25
      - < 1e-14
      - < 1e-14
    * - star, extruded (400 corners)
      - 11.0 / 11.5
      - 2.87 / 3.10
      - 0.26
      - < 1e-14
      - < 1e-14
    * - star, extruded (1000 corners)
      - 27.4 / 30.4
      - 8.75 / 9.33
      - 0.32
      - 2e-14
      - 2e-14
    * - star, revolved (10 corners)
      - 0.763 / 0.807
      - 0.200 / 0.212
      - 0.26
      - < 1e-14
      - < 1e-14
    * - star, revolved (100 corners)
      - 6.40 / 6.83
      - 1.46 / 1.58
      - 0.23
      - < 1e-14
      - < 1e-14
    * - star, revolved (400 corners)
      - 25.9 / 27.1
      - 6.20 / 6.84
      - 0.24
      - 1e-5
      - < 1e-14
    * - star, revolved (1000 corners)
      - 67.3 / 70.9
      - 18.3 / 19.7
      - 0.27
      - 7e-7
      - < 1e-14
    * - interpolated spline (10 points)
      - 0.068 / 0.072
      - 0.026 / 0.028
      - 0.38
      - < 1e-14
      - < 1e-14
    * - interpolated spline (100 points)
      - 0.483 / 0.515
      - 0.218 / 0.235
      - 0.45
      - < 1e-14
      - < 1e-14
    * - interpolated spline (400 points)
      - 1.88 / 1.94
      - 0.836 / 0.847
      - 0.44
      - < 1e-14
      - < 1e-14
    * - interpolated spline (1000 points)
      - 4.63 / 4.92
      - 2.08 / 2.21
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
      - 8.46 / 8.93
      - 9.52 / 10.1
      - 1.13
      - 2e-10
      - < 1e-14
    * - mass properties, joint rounded
      - 17.6 / 18.3
      - 12.1 / 12.9
      - 0.69
      - 9e-7
      - < 1e-14
    * - mass properties, block rounded
      - 3.21 / 3.40
      - 3.15 / 3.37
      - 0.98
      - 2e-14
      - < 1e-14
    * - mass properties, wing
      - 9.07 / 9.57
      - 4.02 / 4.30
      - 0.44
      - < 1e-14
      - < 1e-14
    * - mass properties, wing with 3 holes
      - 56.2 / 56.8
      - 31.6 / 33.0
      - 0.56
      - 5e-10
      - < 1e-14
    * - mass properties, plate (10 holes)
      - 9.34 / 9.92
      - 1.51 / 1.63
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 91.2 / 92.1
      - 14.3 / 15.6
      - 0.16
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 368 / 368
      - 61.2 / 67.9
      - 0.17
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 924 / 928
      - 161 / 178
      - 0.17
      - < 1e-14
      - < 1e-14
    * - mass properties, plate (3000 holes)
      - 2786 / 2795
      - 498 / 535
      - 0.18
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
      - 4.82 / 5.09
      - 9.52 / 10.1
      - 4e-6
    * - mass properties, joint rounded
      - 25.1 / 25.6
      - 12.1 / 12.9
      - 1e-6
    * - mass properties, block rounded
      - 2.86 / 3.03
      - 3.15 / 3.37
      - < 1e-14
    * - mass properties, wing
      - 0.541 / 0.577
      - 4.02 / 4.30
      - 2e-1
    * - mass properties, wing with 3 holes
      - 7.52 / 7.94
      - 31.6 / 33.0
      - 8e-2
    * - mass properties, plate (10 holes)
      - 1.37 / 1.45
      - 1.51 / 1.63
      - < 1e-14
    * - mass properties, plate (100 holes)
      - 12.8 / 13.4
      - 14.3 / 15.6
      - < 1e-14
    * - mass properties, plate (400 holes)
      - 53.2 / 53.6
      - 61.2 / 67.9
      - < 1e-14
    * - mass properties, plate (1000 holes)
      - 135 / 135
      - 161 / 178
      - < 1e-14
    * - mass properties, plate (3000 holes)
      - 411 / 411
      - 498 / 535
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
      - 0.805 / 0.841
      - 0.080 / 0.086
      - 0.10
      - < 1e-14
      - < 1e-14
    * - torus and sphere, distance
      - 1.21 / 1.27
      - 0.107 / 0.115
      - 0.09
      - 1e-14
      - < 1e-14
    * - wing and sphere, distance
      - 4.38 / 4.71
      - 3.77 / 4.06
      - 0.86
      - < 1e-14
      - < 1e-14
    * - plate with 100 holes and sphere, distance
      - 13.7 / 14.5
      - 0.898 / 1.17
      - 0.07
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (10 points)
      - 1.48 / 1.58
      - 0.135 / 0.186
      - 0.09
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (100 points)
      - 14.1 / 14.7
      - 0.542 / 0.556
      - 0.04
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (400 points)
      - 57.7 / 58.4
      - 1.48 / 1.55
      - 0.03
      - < 1e-14
      - < 1e-14
    * - points to a torus, distances (1000 points)
      - 145 / 145
      - 3.19 / 3.36
      - 0.02
      - 2e-14
      - 2e-14
    * - points in a plate with 100 holes (10 points)
      - 7.49 / 8.09
      - 0.601 / 1.02
      - 0.08
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (100 points)
      - 29.4 / 30.2
      - 3.08 / 3.44
      - 0.10
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (400 points)
      - 96.4 / 100
      - 10.7 / 11.9
      - 0.11
      - < 1e-14
      - < 1e-14
    * - points in a plate with 100 holes (1000 points)
      - 238 / 243
      - 25.0 / 27.8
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
      - 8.10 / 8.60
      - 1.76 / 1.88
      - 0.22
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (100 holes)
      - 67.1 / 68.5
      - 17.1 / 18.3
      - 0.25
      - < 1e-14
      - < 1e-14
    * - plate cut by a plane (400 holes)
      - 331 / 341
      - 84.0 / 86.8
      - 0.25
      - 1e-14
      - < 1e-14
    * - plate cut by a plane (1000 holes)
      - 1112 / 1149
      - 234 / 239
      - 0.21
      - 1e-14
      - < 1e-14
    * - torus cut by a plane
      - 1.55 / 1.63
      - 0.513 / 0.542
      - 0.33
      - < 1e-14
      - < 1e-14
    * - wing cut by a plane
      - 28.2 / 28.5
      - 2.23 / 2.41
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
      - 5.85 / 6.18
    * - plate cut by a plane (100 holes)
      - 51.0 / 51.7
    * - plate cut by a plane (400 holes)
      - 224 / 227
    * - plate cut by a plane (1000 holes)
      - 647 / 657
    * - torus cut by a plane
      - 1.21 / 1.28
    * - wing cut by a plane
      - 71.8 / 72.2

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
      - 4.94 / 5.31
      - 1.16 / 1.32
      - 0.23
      - < 1e-14
      - < 1e-14
    * - STEP, write (100 holes)
      - 43.7 / 44.5
      - 7.57 / 8.40
      - 0.17
      - < 1e-14
      - < 1e-14
    * - STEP, write (400 holes)
      - 302 / 306
      - 33.1 / 38.8
      - 0.11
      - < 1e-14
      - < 1e-14
    * - STEP, write (1000 holes)
      - 1332 / 1342
      - 94.0 / 108
      - 0.07
      - 4e-14
      - 2e-14
    * - STEP, write (3000 holes)
      - 10479 / 10479
      - 300 / 354
      - 0.03
      - 2e-13
      - < 1e-14
    * - STEP, write, wing with 3 holes
      - 6.04 / 6.39
      - 5.32 / 5.95
      - 0.88
      - 6e-10
      - 1e-12
    * - STEP, read (10 holes)
      - 14.4 / 15.0
      - 4.43 / 4.90
      - 0.31
      - < 1e-14
      - < 1e-14
    * - STEP, read (100 holes)
      - 130 / 133
      - 36.1 / 37.4
      - 0.28
      - < 1e-14
      - < 1e-14
    * - STEP, read (400 holes)
      - 847 / 863
      - 141 / 143
      - 0.17
      - < 1e-14
      - 5e-14
    * - STEP, read (1000 holes)
      - 4183 / 4304
      - 357 / 362
      - 0.09
      - 4e-14
      - 5e-14
    * - STEP, read (3000 holes)
      - 36523 / 36523
      - 1096 / 1099
      - 0.03
      - 2e-13
      - < 1e-14
    * - STEP, read, wing with 3 holes
      - 16.9 / 17.9
      - 14.5 / 15.7
      - 0.85
      - 6e-10
      - 3e-13
    * - IGES, write (10 holes)
      - 2.63 / 2.90
      - 1.45 / 1.90
      - 0.55
      - < 1e-14
      - < 1e-14
    * - IGES, write (100 holes)
      - 18.8 / 19.9
      - 10.1 / 11.6
      - 0.54
      - < 1e-14
      - < 1e-14
    * - IGES, write (400 holes)
      - 88.3 / 90.4
      - 41.2 / 46.7
      - 0.47
      - < 1e-14
      - < 1e-14
    * - IGES, write (1000 holes)
      - 256 / 258
      - 105 / 122
      - 0.41
      - 4e-14
      - 2e-14
    * - IGES, write, wing with 3 holes
      - 4.28 / 4.51
      - 5.40 / 5.75
      - 1.26
      - 1e-9
      - 2e-11
    * - IGES, read (10 holes)
      - 12.1 / 12.7
      - 3.69 / 4.07
      - 0.30
      - < 1e-14
      - < 1e-14
    * - IGES, read (100 holes)
      - 110 / 114
      - 33.7 / 34.6
      - 0.31
      - < 1e-14
      - < 1e-14
    * - IGES, read (400 holes)
      - 759 / 773
      - 132 / 137
      - 0.17
      - < 1e-14
      - 5e-14
    * - IGES, read (1000 holes)
      - 3846 / 3855
      - 347 / 351
      - 0.09
      - 4e-14
      - 5e-14
    * - IGES, read, wing with 3 holes
      - 14.0 / 14.4
      - 13.5 / 14.4
      - 0.97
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
      - 2715 / 2807
      - 721 / 743
      - 0.27
      - 7e-14
      - 5e-14
    * - plate with n holes, other radius (3000 holes)
      - 16306 / 17031
      - 2401 / 2403
      - 0.15
      - 1e-13
      - 3e-14
    * - panel with n stiffeners, other thickness (1000 stiffeners)
      - 11682 / 11702
      - 351 / 369
      - 0.03
      - 3e-13
      - 3e-13
    * - panel with n stiffeners, other thickness (3000 stiffeners)
      - 151557 / 151557
      - 1100 / 1105
      - 0.01
      - 5e-13
      - 3e-13
    * - mass properties, panel (1000 stiffeners)
      - 754 / 770
      - 118 / 121
      - 0.16
      - 1e-13
      - 1e-13
    * - mass properties, panel (3000 stiffeners)
      - 2264 / 2264
      - 339 / 357
      - 0.15
      - 8e-14
      - 1e-12
    * - plate with n holes, checked (1000 holes)
      - 1154 / 1164
      - 1004 / 1057
      - 0.87
      - < 1e-14
      - < 1e-14
    * - plate with n holes, checked (3000 holes)
      - 11628 / 11628
      - 3197 / 3515
      - 0.27
      - < 1e-14
      - < 1e-14
    * - panel with n stiffeners, checked (1000 stiffeners)
      - 1657 / 1697
      - 340 / 366
      - 0.21
      - < 1e-14
      - < 1e-14
    * - panel with n stiffeners, checked (3000 stiffeners)
      - 11116 / 11116
      - 1909 / 2010
      - 0.17
      - < 1e-14
      - < 1e-14

If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Case
      - OCCT, outline only
    * - mass properties, panel (1000 stiffeners)
      - 114 / 118
    * - mass properties, panel (3000 stiffeners)
      - 343 / 343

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
      - 2.52 / 2.69
      - 0.09
      - 9e-3
      - 2e-2
    * - triangles, torus (deflection 0.01)
      - 67.0 / 67.3
      - 4.31 / 4.57
      - 0.06
      - 5e-3
      - 6e-3
    * - triangles, torus (deflection 0.002)
      - 396 / 414
      - 17.8 / 18.3
      - 0.05
      - 1e-3
      - 1e-3
    * - triangles, torus (deflection 0.0005)
      - 4654 / 4741
      - 70.5 / 71.5
      - 0.02
      - 3e-4
      - 3e-4
    * - triangles, plate (10 holes)
      - 14.0 / 14.1
      - 0.716 / 0.782
      - 0.05
      - 2e-3
      - 8e-3
    * - triangles, plate (100 holes)
      - 264 / 266
      - 6.98 / 7.57
      - 0.03
      - 2e-3
      - 8e-3
    * - triangles, plate (400 holes)
      - 2242 / 2244
      - 35.9 / 38.0
      - 0.02
      - 2e-3
      - 8e-3
    * - triangles, plate (1000 holes)
      - 9456 / 9501
      - 103 / 109
      - 0.01
      - 2e-3
      - 8e-3
    * - triangles, wing with 3 holes
      - 188 / 196
      - 2.23 / 2.40
      - 0.01
      - 7e-3
      - 4e-3
    * - triangles, block rounded
      - 6.34 / 6.68
      - 0.720 / 0.750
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
