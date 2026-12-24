Distances, clearance and healing
================================

Two parts must not touch, a wall must not be too thin, and a file from another program must be a closed solid before it can be meshed. This page
says which function answers which question and how far the answer can be trusted. The formulas are in the Notes of the functions.

Which function
--------------

.. list-table::
    :header-rows: 1

    * - Question
      - Function
    * - How far are two shapes apart, and where?
      - :meth:`structcad.api.Shape.distance`
    * - How far are these thousand points from the part, inside or outside?
      - :meth:`structcad.api.Shape.distances`
    * - Do two parts have material in common?
      - :meth:`structcad.api.Shape.interferes`
    * - Which parts of an assembly are too close?
      - :meth:`structcad.api.Model.clearance`
    * - How thick is the wall here, and where is it thinnest?
      - :meth:`structcad.api.Shape.thickness`, :meth:`structcad.api.Shape.min_thickness`
    * - What is wrong with this shape, and can it be repaired?
      - :meth:`structcad.api.Shape.check`, :meth:`structcad.api.Shape.heal`

A minimum that is global
------------------------

Newton's method finds a minimum of the distance to machine accuracy, but only the one next to its start. Two curved parts can have many local minima, so
a good start is not enough. The search therefore keeps two numbers: the best distance found, which is an upper bound, and the smallest
distance that the pieces not yet divided could still have, a lower bound. It ends when they meet. The result has both, as ``value`` and ``bound``.

The two differ most when the nearest points form a line or an area, as between coaxial cylinders. All pieces along the line are then equally good and
none can be excluded. The value is still accurate; only the proof stays coarser.

Distance as a constraint
------------------------

In an optimisation the clearance is a constraint, and its derivative is needed. While the parameters change a little, the nearest points move, but this has
no effect of first order: they are at a minimum already. Only the motion of the material at the two points counts, along the line between them.

The derivative fails at three kinds of places, and an optimiser meets all of them:

* *Two nearest places.* The distance is the smaller of two smooth functions and has a kink. The derivative is NaN, and
  ``not_differentiable`` gives the range. Use one constraint for each entry of ``solutions`` instead: each of them is smooth.
* *Contact.* The distance cannot become negative, so it has a kink at 0. Keep a small clearance as the constraint.
* *Overlap.* The distance is 0 and so is its derivative: it does not show the way out. Start from a design without interference, or use the signed
  distances of points of one part from the other, which do have a slope inside.

Two measures of thickness
-------------------------

The *ray* follows the inward normal to the other side. It is easy to understand, but next to an edge or on a wedge it can miss the thin place. The *ball* is the
largest one that fits inside and touches the point. It is never larger than the ray, and it goes to zero at every sharp convex edge, where nothing is thin.
The number ``facing`` separates the cases: it is -1 where the opposite wall is parallel and 0 beside a square corner. The minimum over a mesh counts only walls that face the point.

Sewing
------

A solid is a set of faces and the statement which edges they share. Separate faces, from a file or built one by one, lack this statement. Healing finds it again from
the positions, and that needs a tolerance: larger than the gaps, smaller than the smallest edge that matters. Without a given tolerance the smallest one is taken
that leaves the fewest open edges.

Many programs keep the gap and store a tolerance with the edge. Here the gap is closed: where two faces cross at an angle, their intersection becomes the edge.
The healed solid has an exact volume, and derivatives that are consistent with it. Two faces that continue each other smoothly have no such
intersection. The gap then stays, and ``check`` reports it.

Look at the list of defects before and after healing. Faces that run through each other are reported but not repaired, because the right repair depends on what was meant.

Worked example: ``notebooks/distance_and_healing.ipynb``.
