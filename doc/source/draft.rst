Draft
=====

Parts that are cast, moulded or printed over a tool need walls with a small slope, so that they can be
released. :meth:`.Shape.draft` tilts chosen walls of a finished solid by an angle.

.. figure:: fig_draft.png
    :width: 100%

    A block with a boss, drafted by 12 degrees with two neutral planes (orange). The section in the neutral plane
    stays as it is.

The neutral plane
-----------------

The section of the solid with the neutral plane is the same before and after. Put this plane where the drawing gives
the dimensions, usually at the parting plane of the mould. With a positive angle the solid loses material on the side to
which the pull direction points, and gains material on the other side. For a part released on both sides, draft the two
halves with opposite directions.

The angle replaces the slope that a wall had before. Drafting twice with the same neutral plane is therefore the same as
drafting once with the second angle.

The angle as a design parameter
-------------------------------

The angle may be zero. A box drafted by zero is the box, but its derivative with respect to the angle is that of
the drafted part, so an optimisation can start from upright walls. For a section of the area :math:`A` and the perimeter
:math:`P`, with walls all around it, the volume of a part of the height :math:`H` above the neutral plane is

.. math::
    :label: dra_volume

    V = A H - \frac{1}{2} P H^2 \tan\alpha + \frac{1}{3} C H^3 \tan^2\alpha

where :math:`C` depends on the corners of the section: :math:`C = 4` for a rectangle and :math:`\pi` for a circle.

.. code-block:: python

    >>> import structcad as sc
    >>> m = sc.Model(a=0.)
    >>> walls = lambda f: f.type != 'plane'
    >>> s = m.cylinder(1, 2).draft(m['a'], walls, ((0, 0, 0), (0, 0, 1)))
    >>> print('%.6f' % s.measure()['d_measure'][0])      # -P H^2 / 2 = -4 pi
    -12.566371

Order of operations
-------------------

Draft first, then round or chamfer. A fillet between a wall and a floor is not a wall, and once it is there the wall no
longer meets the floor in an edge that can be moved. Rounded *upright* edges are no problem: a cylinder with its axis along
the pull direction becomes a cone, and all walls that join smoothly are drafted together.

Limits
------

The faces keep their neighbours. If the angle is so large that an edge vanishes, a wall crosses another one, or a
rounded corner would turn inside out, the call is refused with a message. Spheres, tori and general spline surfaces are not drafted.

See also :doc:`blends`, and the notebook :doc:`notebooks/draft_fillet_chamfer`.
