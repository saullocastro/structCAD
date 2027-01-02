Booleans of parts that nearly touch
===================================

Parts from measured data, from other programs, or halfway through an optimisation seldom fit exactly. A pin of the radius 10 sits in a hole of
the radius 10.000001; two planes that should coincide are turned by a millionth of a degree. The exact intersection of such surfaces exists,
but it is a sliver, or a curve whose place rounding decides. This page says what :meth:`.Shape.fuse`, :meth:`.Shape.cut`, :meth:`.Shape.common` and
:meth:`.Shape.fragment` answer there. How they find it is in the ``Notes`` of :meth:`.Shape.fuse`.

Three answers
-------------

.. list-table::
    :header-rows: 1
    :widths: 32 68

    * - Distance of the surfaces
      - Answer
    * - below the tolerance, :math:`\tau = 10^{-7}` of the size
      - that for touching surfaces
    * - up to about :math:`20\,\tau`
      - the exact one, or that for touching surfaces where a sliver would be left
    * - larger
      - the exact one

The size is the diagonal of the box around both operands. The error of an answer for touching surfaces is at most the gap times the area where
they touch, so its volume is off by some :math:`10^{-7}` of the whole, at the very most :math:`10^{-6}`. An exact answer is right to rounding.
Which of the two is given there can depend on the order of the operands: ``a & b`` and ``b & a`` then differ, by no more than this error.

.. code-block:: python

    >>> import math
    >>> import structcad as sc
    >>> def ring(gap):
    ...     m = sc.Model()
    ...     s = m.cylinder(1 + gap, 2) - m.cylinder(1, 2)
    ...     return s.volume / (2 * math.pi * (2 * gap + gap**2)) if s.solids else 0.
    >>> for gap in (1e-3, 1e-5, 1e-7):
    ...     print(gap, '%.6f' % ring(gap))
    0.001 1.000000
    1e-05 1.000000
    1e-07 0.000000

The ring of the thickness :math:`10^{-5}` has its exact volume, and the one below the tolerance is no solid any more.

When a warning comes
--------------------

At some distances neither answer is possible at once: the surfaces cross at so small an angle that the curve cannot be followed, but they are too
far apart to be the same. The operation is then repeated with ten and a hundred times the tolerance, and a
``UserWarning`` gives the distance up to which parts were taken as touching:

.. code-block:: python

    >>> import warnings
    >>> m = sc.Model()
    >>> a, b = m.box(1, 1, 1), m.box(1, 1, 1).rotate(1e-6, (0, 0, 1))
    >>> with warnings.catch_warnings(record=True) as w:
    ...     warnings.simplefilter('always')
    ...     s = a + b
    >>> print(str(w[0].message)[83:])      # doctest: +ELLIPSIS
    nearly the same: parts closer than 1.7e-06 were taken as touching, and the result can be off by this distance there
    >>> abs(s.volume - 1) < 2e-6
    True

The two boxes were taken as one. If this is what you mean, nothing has to be done. To make a warning an error, use
``warnings.simplefilter('error')``.

Every answer of this kind is checked before it is given: the volumes of :math:`A \cap B`, :math:`A \setminus B` and
:math:`A \cup B` have to add up to those of the operands, and points of the space have to be on the right side. If no tolerance passes
the check, the operation raises an error that names the faces. It does not return a wrong solid.

Parts that touch along a line
-----------------------------

A round bar on a plate has one line in common with it. ``fragment``, ``fuse`` and ``cells`` make this line an edge of both, so a mesh has common nodes there. A gap or an overlap below the tolerance
is joined too, and ``fragment`` says so with a warning. The line stays when a later cut, chamfer, fillet or :meth:`.Shape.unify` changes the parts elsewhere:

.. code-block:: python

    >>> m = sc.Model()
    >>> bar = m.cylinder(2, 10, center=(0, 5, 2), axis=(0, 1, 0))
    >>> both = m.box(20, 20, 3, origin=(-10, 0, -3)).fragment(bar)
    >>> line = lambda s: [round(e.length, 6) for e in s.edges if len(e.faces) > 2]
    >>> line(both), line(both.chamfer(0.5, lambda e: e.midpoint == (10, 10, 0)))
    ([10.0], [10.0])

A STEP or IGES file does not hold it: each solid has its own edges there. ``m.fragment(part.solids)`` joins them again after reading.

Advice
------

* **Use the same expression for what should coincide.** ``m['r']`` in both the pin and the hole gives surfaces that are equal for all parameters.
* **Give what overlaps a real overlap.** A tool that ends 1 % beyond the face that it cuts is exact, and it has derivatives; one that ends on the
  face has none with respect to the parameter that separates them, see :meth:`.Shape.degenerate_parameters`.
* **Heal imported parts first.** :meth:`.Shape.heal` closes gaps up to a tolerance that you choose. The tolerance of the Booleans is fixed.
* **Move parts to the origin.** At a distance of 1000 sizes three digits are lost before the operation begins.

How it was tested
-----------------

``verification/robust`` holds the searches: random pairs of planes, cylinders, cones, spheres, tori and spline faces, one third of them touching in a point or along a curve with
gaps down to :math:`10^{-9}` of the size; the same surfaces in thirty positions at twenty distances from :math:`10^{-10}` to :math:`3 \cdot 10^{-3}`; parts against
themselves, turned a little; ``fragment`` of up to seven shapes; and chains of 20 operations. The checks need no other program: the
volumes by inclusion and exclusion, and the side of random points from closed forms. The notebook :doc:`notebooks/nearly_touching` shows them on a few parts.

Meshes of parts that touch themselves
-------------------------------------

The result of a Boolean can touch itself: a hollow ball is tangent to a wall, two bores meet along a line, two edges of a face have a common tangent. The gap beside the
contact grows with the square of the distance, as slowly as the height of an arc over a straight element side. So the elements on both sides would cut through each other at
any size. :meth:`.Shape.mesh` puts nodes at the contact and opposite to each other next to it, on the exact surfaces. Two things remain, because they belong to the shape:

- the angle between the surfaces is zero, so elements in the gap are flat;
- a quadratic element there is inverted, since its curved sides are higher than the gap. Its sides are made straight, which moves a few mid-side nodes off the surface. A
  warning gives the place and the distance, and ``straight=False`` leaves them on the surface.

Two curved faces that leave a common edge at the angle zero to the same side, such as a cylinder and a torus of the same radius, get
equal or opposite nodes beside that edge. A few such meshes are still refused, with a message that names the faces.
