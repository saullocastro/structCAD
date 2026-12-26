Placing parts of an assembly
============================

:class:`structcad.io.Assembly` holds parts with placements. You can type the placements, or say how the parts touch and let them be computed.

.. code-block:: python

    import structcad as sc
    from structcad.features import holes

    m = sc.Model(t=10.0, d=8.0)
    plate = m.box(60, 40, m["t"]).hole(m["d"] / 2, (20, 20, m["t"]))
    pin = m.cylinder(m["d"] / 2, 30)

    a = sc.Assembly("pinned").add(plate, "plate").add(pin, "pin", at=(100, 0, 0))
    a.coaxial(("plate", holes(plate)[0]), ("pin", lambda f: f.type != "plane"))
    a.align(("plate", "zmax"), ("pin", "end"), 5.0)
    s = a.solve()
    s.free                                                  # {'plate': 0, 'pin': 1}: the pin can turn
    a.motion("pin")                                         # derivatives of its position

Constraints
-----------

.. list-table::
    :widths: 25 75

    * - ``mate``
      - two plane faces against each other, with a gap if wanted
    * - ``align``
      - two plane faces that look in the same direction, with an offset
    * - ``coaxial``
      - axes of round faces, circles or lines
    * - ``distance``
      - between points, axes and planes
    * - ``angle``
      - between two directions

The first part stays where it is, or those given to ``fix``. A part with fewer constraints than it needs is moved as little as possible, and ``free`` tells how many motions it still has. Constraints that say the
same thing twice do no harm. Those that contradict each other are refused, and the message names them.

Derivatives
-----------

The positions :math:`q` fulfil :math:`r(q, p) = 0`, where the parameters :math:`p` move the faces. So

.. math::
    :label: parts_motion

    \frac{dq}{dp} = -J^+ \frac{\partial r}{\partial p}, \qquad J = \frac{\partial r}{\partial q}

with the pseudoinverse :math:`J^+`. ``motion`` gives this for one part. The mass, the centre of mass, the inertia, the distances and the common volumes contain it as well: if a plate gets thicker, everything on top of it moves.

Some assemblies fit only for the present values: two pins at a fixed distance in two holes whose distance is a parameter. Then no derivative exists. ``Solution.not_differentiable`` names the parameter, and the
derivatives are NaN.

Checks and lists
----------------

* ``interference()`` lists the pairs of parts that overlap, with the common volume and its derivatives; an empty list means that all is well. ``contacts()`` lists the pairs that touch, and ``clearance(0.5)`` all pairs that are closer than 0.5.
* ``mass(materials)`` gives the properties of every part and of the whole.
* ``bill(materials)`` counts equal parts. The numbers are those of the balloons and the parts list of a drawing (:doc:`making_drawings`).
* ``exploded()`` moves the parts out along the directions in which their constraints let them go, and gives a new assembly that can be shown or drawn.

A bolt that stands on a plate touches it, and one that is too thick overlaps the hole:

.. code-block:: python

    >>> import structcad as sc
    >>> m = sc.Model(d=8.)
    >>> plate = m.box(40, 30, 5) - m.cylinder(4, 5, origin=(20, 15, 0))
    >>> bolt = m.cylinder(m['d']/2, 5) + m.cylinder(7, 4, origin=(0, 0, 5))
    >>> joint = sc.Assembly('joint').add(plate, 'plate').add(bolt, 'bolt', at=(20, 15, 0))
    >>> len(joint.interference()), [(c.a, c.b) for c in joint.contacts()]
    (0, [('plate', 'bolt')])
    >>> tight = joint.rebuild(d=9.).interference()[0]
    >>> print('%.6f %.6f' % (tight.volume, 3.141592653589793/4*(81 - 64)*5))
    66.758844 66.758844

The notebook :doc:`notebooks/ex_clamp_assembly` does all of this for a clamp with two bolts.

Limits
------

* Parts are rigid. There are no joints with limits, no motion over time and no contact forces.
* A subassembly moves as one part.
* The unknowns of all moving parts are solved together, with a time that grows with the cube of their number: 100 pins take about half a second.
* Free-form surfaces cannot be used in a constraint; use an edge or a point.
* If several positions fulfil the constraints, the one nearest to the start is taken. Start near the wanted one.
