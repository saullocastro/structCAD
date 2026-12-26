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
which the pull direction points, and gains material on the other side. For a part released on both sides, give a second angle with
``other`` (see `Parting line`_).

Often the plane is a face of the part. Its tag is then enough: ``part.draft(sc.rad(2), walls, 'zmin')`` keeps the outline at the bottom, and the
part gets thinner towards the inside of the solid, away from this face.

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

    >>> import numpy as np
    >>> import structcad as sc
    >>> m = sc.Model(a=0.)
    >>> walls = lambda f: f.type != 'plane'
    >>> s = m.cylinder(1, 2).draft(m['a'], walls, ((0, 0, 0), (0, 0, 1)))
    >>> print('%.6f' % s.measure()['d_measure'][0])      # -P H^2 / 2 = -4 pi
    -12.566371

Order of operations
-------------------

Draft first, then round or chamfer. A wall that already has a fillet of constant radius at its foot or its top can be drafted too: the fillet is taken away and made
again, so the result is that of the other order. It is refused if the radius does not fit on the drafted wall. Rounded *upright* edges are no problem: a cylinder with its axis along
the pull direction becomes a cone, and all walls that join smoothly are drafted together.

Curved walls and leaning planes
-------------------------------

Any face can be a wall if it crosses the neutral plane and is nowhere normal to the pull direction. The new wall is the surface of
constant slope through the curve in which the old face meets the neutral plane. A zone of a sphere becomes a cone, and so does a
zone of a torus. The wall of a loft becomes a ruled spline surface. Everything else about the old face is lost: only its
section with the neutral plane stays.

The neutral plane may lean against the pull direction, for example when the part line of a mould is not level. The neutral
curve then rises and falls. Where it rises steeply, a wall with a large angle to the pull direction cannot follow it: a curve with
the slope s allows angles up to the one with s tan(angle) = 1.

Parting line
------------

On a curved body, the parting line is where the normal of the surface is at a right angle to the pull direction. For a sphere it is the
equator. If this line is plane, use its plane as the neutral plane. The part keeps its largest section.

A mould has two halves, and both have to be released. With ``other`` the walls are divided at the neutral plane. The upper
part of each wall gets the first angle and the lower part the second one, so with two positive angles the part becomes thinner on both sides:

.. code-block:: python

    >>> m = sc.Model(a=.1, b=.05)
    >>> plane = ((0, 0, 1.5), (0, 0, 1))
    >>> s = m.cylinder(1, 2).draft(m['a'], walls, plane, other=m['b'])
    >>> part = lambda H, a: np.pi*(H - H**2*np.tan(a) + H**3*np.tan(a)**2/3)
    >>> print('%.6f %.6f' % (s.volume, part(.5, .1) + part(1.5, .05)))
    5.860827 5.860827

The two halves of a mould often meet in a surface that is not plane. Give this surface as a sheet instead of the plane, together with
the pull direction. Its intersection with the walls is then the neutral curve. The sheet must cross each wall from side to side:

.. code-block:: python

    >>> a = np.pi/6
    >>> arch = m.arc(3, np.pi/2 - a, np.pi/2 + a, (0, -3, -2), normal=(0, -1, 0), xdir=(1, 0, 0)).extrude((0, 6, 0))
    >>> box = m.box(2, 3, 2, origin=(-1, -1.5, 0))
    >>> s = box.draft(m['a'], lambda f: abs(f.normal[2]) < .5, arch, direction=(0, 0, 1), other=m['b'])
    >>> len(box.faces), len(s.faces)
    (6, 10)

Without ``other`` each wall stays one surface through the curved line. The sheet may have edges, for a parting line with a step. The wall
is divided at every corner of the line, and each part gets its own surface of constant slope. They meet in a ridge or valley that starts at the corner:

.. code-block:: python

    >>> step = m.polyline([(-3, -3, .8), (0, -3, .8), (.3, -3, 1.2), (3, -3, 1.2)]).extrude((0, 6, 0))
    >>> s = box.draft(m['a'], lambda f: abs(f.normal[2]) < .5, step, direction=(0, 0, 1), other=m['b'])
    >>> len(s.faces), s.check()                 # both long walls: three parts above the line and three below
    (18, [])

The step needs a slope, as in a real mould. An upright one is refused, because no wall leans away from a line along the pull direction.

Crossing ribs
-------------

Ribs that cross are drafted in one call, all with the same neutral plane at their foot. The seams between their tops follow the corners.
At the height :math:`z` two ribs of the length :math:`l` and the width :math:`w` cover :math:`2 l w - w^2`, where the width is :math:`w = w_0 - 2 z \tan a`:

.. code-block:: python

    >>> g = sc.Model(a=.05)
    >>> plate = g.box(4, 4, .5)
    >>> cross = plate + g.box(4, .4, 1, origin=(0, 1.8, .5)) + g.box(.4, 4, 1, origin=(1.8, 0, .5))
    >>> sides = lambda f: abs(f.normal[2]) < .1 and f.point[2] > .5 and (abs(f.point[0] - 2) < .3 or abs(f.point[1] - 2) < .3) and 1 < f.area < 2
    >>> d = cross.draft(g['a'], sides, ((0, 0, .5), (0, 0, 1)))
    >>> w = lambda z: .4 - 2*z*np.tan(.05)
    >>> z = np.array([0, .5, 1])                  # Simpson's rule is exact here
    >>> print('%.9f %.9f' % (d.volume - 8, np.dot([1, 4, 1], 8*w(z) - w(z)**2)/6))
    2.676360803 2.676360803

Limits
------

The faces keep their neighbours. If the angle is so large that an edge vanishes, a wall crosses another one, or a rounded
corner would turn inside out, the call is refused and the message names the face. A face that closes around the pull direction in one
piece, like the zone of a sphere, is divided into two.

See also :doc:`blends`, :doc:`offset`, and the notebook :doc:`notebooks/draft_fillet_chamfer`.
