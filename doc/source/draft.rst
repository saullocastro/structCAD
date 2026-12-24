Draft
=====

Parts that are cast, moulded or printed over a tool need walls with a small slope, so that they can be released.
:meth:`structcad.api.Shape.draft` tilts chosen walls of a finished solid by an angle. The equation of the new walls is in the
``Notes`` of the method.

The neutral plane is the place where nothing changes: the section of the solid with this plane is the same before and after.
Put it where the drawing gives the dimensions, usually at the parting plane of the mould. With a positive angle the solid loses
material on the side to which the pull direction points. For a part released on both sides, draft the two halves
with opposite directions.

The angle replaces the slope that a wall had before. Drafting twice with the same neutral plane is therefore the same as
drafting once with the second angle.

Order of operations
-------------------

Draft first, then round or chamfer. A fillet between a wall and a floor is not a wall, and once it is there the
wall no longer meets the floor in an edge that can be moved. Rounded vertical edges are no problem: a cylinder with its axis along
the pull direction becomes a cone, and all walls that join smoothly are drafted together.

Angle as a design parameter
---------------------------

The angle may be zero. A box drafted by zero is the box, but its derivative with respect to the angle is that of the drafted
part, so an optimisation can start from upright walls. For walls all around a section with area A and perimeter P, the
volume of a part of height H above the neutral plane is

.. math::

    V = A H - \frac{1}{2} P H^2 \tan\alpha + \frac{1}{3} C H^3 \tan^2\alpha

where C depends on the corners of the section: C = 4 for a rectangle and pi for a circle.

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
equator. If this line is plane, use its plane as the neutral plane. The part keeps its largest section. For walls that
open to both sides, divide the part at this plane, draft the halves with opposite directions, and fuse them. Parting lines that are not plane are not supported.

Limits
------

The faces keep their neighbours. If the angle is so large that an edge vanishes, a wall crosses another one, or a rounded
corner would turn inside out, the call is refused and the message names the face. A face that closes around the pull direction in one
piece must be divided first, unless it belongs to a sphere.

See also :doc:`blends` and :doc:`offset`.
