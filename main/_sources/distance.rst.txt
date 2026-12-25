Distances, clearance and healing
================================

Two parts must not touch, a wall must not be too thin, and a file from another program must be a closed solid before it can
be meshed. This page says which function answers which question, and how far the answer can be trusted.

.. list-table::
    :header-rows: 1
    :widths: 62 38

    * - Question
      - Method
    * - How far are two shapes apart, and where?
      - :meth:`.Shape.distance`
    * - How far are these thousand points from the part, inside or outside?
      - :meth:`.Shape.distances`
    * - Do two parts have material in common?
      - :meth:`.Shape.interferes`
    * - Which parts of an assembly are too close?
      - :meth:`.Model.clearance`
    * - How thick is the wall here, and where is it thinnest?
      - :meth:`.Shape.thickness`, :meth:`.Shape.min_thickness`
    * - What is wrong with this shape, and can it be repaired?
      - :meth:`.Shape.check`, :meth:`.Shape.heal`
    * - Where do faces run through each other?
      - :meth:`.Shape.crossings`

.. figure:: fig_distances.png
    :width: 100%

    Left: the nearest points of two curved bodies. Right: the thickness of a tapered wall at the black point, measured by a
    ray and by a ball.

A minimum that is global
------------------------

Newton's method finds a minimum of the distance to machine accuracy, but only the one next to its start. Two
curved parts can have many local minima, so a good start is not enough. The search therefore divides the faces into
pieces and keeps two numbers: the best distance found, which is an upper bound, and the smallest distance that the
pieces not yet examined could still have, a lower bound. It ends when they meet. The result has both, as ``value`` and ``bound``.

The two differ most when the nearest points form a line or an area, as between coaxial cylinders. All pieces along the line are then
equally good and none can be excluded. The value is still accurate; only the proof stays coarser.

Distance as a constraint
------------------------

In an optimisation the clearance is a constraint, and its derivative is needed. When the parameters change a little, the
nearest points move along the surfaces, but this has no effect of first order, because they are at a minimum already. Only the motion of
the material at the two points counts, along the line between them:

.. code-block:: python

    >>> import structcad as sc
    >>> m = sc.Model(R=1., r=.8, e=.05)
    >>> housing = m.box(3, 3, 2, origin=(-1.5, -1.5, 0)) - m.cylinder(m['R'], 2)
    >>> shaft = m.cylinder(m['r'], 4, origin=(m['e'], 0, -1))
    >>> d = housing.distance(shaft)              # R - r - e
    >>> print('%.6f' % d.value, d.gradient.round(9))
    0.150000 [ 1. -1. -1.]

The derivative does not exist at three kinds of places, and an optimiser meets all of them:

*Two nearest places.* The distance is the smaller of two smooth functions and has a kink. The derivative is NaN, and
``not_differentiable`` gives its range. Use one constraint for each entry of ``solutions`` instead: each of them is smooth.

*Contact.* The distance cannot become negative, so it has a kink at 0. Keep a small clearance as the constraint.

*Overlap.* The distance is 0 and so is its derivative: it does not show the way out. Start from a design without
interference, or use the signed distances of points of one part from the other, which do have a slope inside.

Two measures of thickness
-------------------------

The *ray* follows the inward normal to the other side. It is easy to understand, but it can miss the thin place next to an edge
or on a wedge. The *ball* is the largest one that fits inside and touches the point. It is never larger than the
ray, and it goes to zero at every sharp convex edge, where nothing is thin. The number ``facing`` separates the cases: it is
:math:`-1` where the opposite wall is parallel, and 0 beside a square corner. ``min_thickness`` takes the smallest value over the
triangles of a mesh and counts only walls that face the point. It is a sample, so the true minimum can be a little smaller.

Sewing
------

A solid is a set of faces and the statement which edges they share. Separate faces, from a file or built one by one,
lack this statement. Healing finds it again from the positions. This needs a tolerance: larger than the gaps, smaller than the
smallest edge that matters. If none is given, the smallest one is taken that leaves the fewest open edges.

Many programs keep the gap and store a tolerance with the edge. Here the gap is closed: where two faces cross at an angle,
their intersection becomes the edge. The healed solid has an exact volume, and derivatives that agree with it. Two
faces that continue each other smoothly have no such intersection. The gap then stays, and ``check`` reports it if it is larger than its tolerance.

Look at the list of defects before and after healing, and at ``info["changes"]``, which names every step. What ``heal`` does only when it is asked to:

*Holes.* ``holes=True`` closes flat holes with a plane and others with a surface that continues their neighbours smoothly; a number is the largest size.
The outer border of a plate is a hole as well for a computer. It is left open, and listed.

*Sides.* ``orient=True`` turns the faces of open sheets until neighbours have the same side out.

*Small features.* ``small=5`` removes holes, bosses and blends smaller than 5, as :meth:`.Shape.defeature` does.

*Faces that run through each other.* :meth:`.Shape.crossings` gives the exact curves. ``trim=True`` cuts off what sticks out, if the faces enclose exactly one
region. With two regions, or none, the right repair depends on what was meant, and nothing is cut.

The notebook :doc:`notebooks/distance_and_healing` checks all of this with closed formulas.
