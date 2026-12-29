Curves from points, planar wires and filling
============================================

This page is about geometry that is not drawn from lines and arcs: curves and surfaces that follow points,
surfaces between given curves, parallel wires, and patches that close a hole.

Which function
--------------

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Given
      - Method
    * - Points that the curve or surface must pass through
      - :meth:`.Model.spline`, :meth:`.Model.surface_through`
    * - Many points, perhaps with noise, and a tolerance
      - :meth:`.Model.approximate`, :meth:`.Model.approximate_surface`
    * - Three or four curves around a patch, no condition on its slope
      - :meth:`.Model.coons`
    * - A net of curves in two directions
      - :meth:`.Model.gordon`
    * - A closed wire with any number of sides, or a hole in a sheet
      - :meth:`.Model.fill`, :meth:`.Shape.fill_hole`
    * - A planar wire, and a distance
      - :meth:`.Shape.offset_wire`

Arc length as the common parameter
----------------------------------

A shape built on an edge should depend on the edge, not on the way its curve is written down. The functions for wires and
for filling therefore run through edges by the fraction :math:`s` of their arc length. For a spline :math:`C(t)` of the length :math:`L` the
place follows from

.. math::
    :label: cur_arc

    s L = \int_{t_0}^{t} |C'(\tau)| \, \mathrm{d}\tau

which is solved with plain numbers. One Newton step written with expressions then adds the derivatives with respect
to the design parameters.

Curves and surfaces near points
-------------------------------

``approximate`` keeps the end points and minimises the sum of the squares :math:`\sum_k |C(\bar u_k) - Q_k|^2`, with the
points :math:`Q_k` and parameters :math:`\bar u_k` in proportion to the lengths of the chords between them. The control
points solve a linear system whose matrix depends on :math:`\bar u_k`. The points can be expressions, and then the matrix is one
too, so the system is solved with expressions. For a grid of points, rows and columns are fitted in turn.

A tolerance decides the number of control points. This number is a step function of the design, and the derivatives belong to the
number that was found. Give ``n_control`` for a shape that is optimised.

Splines with given tangents
---------------------------
:meth:`~structcad.api.Model.spline` passes through its points :math:`Q_k` at the parameters :math:`\bar u_k`. Each end can have a tangent; an end without one is
free. If one tangent :math:`T` is given, the conditions are

.. math:: C(\bar u_k) = Q_k , \qquad C'(0) = T , \qquad C''(1) = 0 ,

so the free end bends no more, as an elastic strip that ends there. A closed curve is the periodic spline, with a continuous curvature all round. Its tangents, if they are given, belong to its first point, on both sides of it. They
are expressions like the points, and the shape has derivatives with respect to them.

:attr:`.Edge.curvature` and :meth:`.Edge.curvature_at` tell how sharply any edge bends, also one where two surfaces cross. For lines, circles and whole splines :meth:`.Edge.curvature_expr_at` gives

.. math:: \kappa = \frac{|C' \times C''|}{|C'|^3}

as an expression, so the smallest radius of a cable or a pipe can be a constraint of an optimisation.

Surfaces between curves
-----------------------

Let :math:`P_1` be the operator that joins two opposite sides by straight lines, and :math:`P_2` the same for the other two.
The Coons patch is

.. math::
    :label: cur_coons

    S = P_1 C + P_2 C - P_1 P_2 C

The last term takes away what the first two both contain: the surface through the four corners.
Replacing the straight lines by splines through several curves gives the Gordon surface. The sum contains all curves
only if the crossings with one curve of the other family have the same parameter on every curve. Each curve therefore gets a
map from an even spacing of its crossings to their places, polynomial between them and four times differentiable.

Filling
-------

.. figure:: fig_fill.png
    :width: 100%

    A hole of radius 0.8 in a cylinder of radius 1. With ``continuity=0`` the patch only shares the edge, and a crease is
    visible around it. With 1 it is tangent to the cylinder, with 2 it has the same curvature at the edge.

``fill`` closes a wire with one face per edge, which meet at a point in the middle. A polynomial :math:`F` over a regular polygon, with one side
for each part of the boundary between corners, or over a disk, minimises the bending energy with a penalty of the weight
:math:`w` on the distance from the boundary curve :math:`C`,

.. math::
    :label: cur_energy

    \int |\nabla^2 F|^2 \, \mathrm{d}A + w \int_{\partial} |F - C|^2 \, \mathrm{d}s

with further terms for the slope and the curvature when the patch continues neighbouring faces. This gives a fair shape that nearly meets
the boundary. What is missing is added along the rays from the centre to the boundary; the formula is in the ``Notes`` of
:meth:`.Model.fill`.

The corners decide how well the conditions can be met. If two neighbours have different normals at a
corner, no patch can be tangent to both. ``info`` holds the errors, measured on the finished faces:

.. code-block:: python

    >>> import structcad as sc
    >>> m = sc.Model(r=.5)
    >>> tube = m.circle(1).extrude(4) \
    ...      - m.cylinder(m['r'], 2, origin=(0, 0, 2), axis=(1, 0, 0))
    >>> closed = tube.fill_hole(lambda e: .5 < e.midpoint[2] < 3.5)
    >>> closed.info['position'] < 1e-9, closed.info['angle'] < 1e-9
    (True, True)

A smooth patch is not the lost surface. The one above comes within :math:`3 \cdot 10^{-3}` of the cylinder, and with
``continuity=2`` within :math:`3 \cdot 10^{-4}`. The notebook :doc:`notebooks/curves_fill` shows where it is off.

Offsets of planar wires
-----------------------

.. figure:: fig_offsets.png
    :width: 100%

    Offsets of the black wires. Left: inwards the U falls apart into two loops. Middle: joints at the
    corners. Right: an open wire has a side to the right and one to the left; tight bends lose the parts that
    come too close.

A parallel wire runs in the direction of its original, on whichever side it lies, so stations on both count from the same end. Its first edge need not be the parallel of the first edge of a closed original.

Moving every edge by :math:`d` along its normal and closing the gaps at corners by arcs gives a closed chain. It contains the parallel wire, but also
parts that are too close to other edges. The *winding number* of a point is the number of turns that the chain makes around it. The result is the border between the
places where it is one and those where it is zero. As it changes by one where the chain crosses itself, counting along the chain is
enough, and no distances are compared.

For a convex wire of the length :math:`P` around the area :math:`A`, an offset outwards has the length :math:`P + 2 \pi d` and the area
:math:`A + P d + \pi d^2` (Steiner).

Where the radius of curvature of an edge is smaller than :math:`d`, the moved curve runs backwards between two sharp tips. Edges are cut
at these tips, whose place :math:`1 + d \kappa = 0` for the curvature :math:`\kappa` depends on the design. The crossing that replaces them is
a vertex on two curves and has exact derivatives.

A moved edge that turns by more than 1.6 rad comes as several edges, so that no piece can cross itself. ``whole=True`` keeps it as one edge from tip to tip or from crossing to
crossing, with the same limit for the interpolation. ``info['error']`` is the largest distance that was found between the curve and the exact parallel. A frame 1.4 inside of an elliptic skin:

.. code-block:: python

    >>> m = sc.Model()
    >>> skin = m.ellipse_arc(1120, 1000, -.75, .75)
    >>> frame = skin.offset_wire(-1.4, whole=True)
    >>> len(skin.offset_wire(-1.4).edges), len(frame.edges)
    (2, 1)
    >>> frame.info['error'] < 1e-8
    True

Limits
------

- A distance at which the result just falls apart, or a gap just closes, is refused: there is no derivative.
- ``offset_wire`` takes one wire at a time. Offset the outline and the holes of a face separately.
- Corners of a filled wire must not turn inwards, and there may be at most 128 of them, or 8 with ``continuity=2``. With more than 11 corners
  (10 with ``continuity=1``) the faces of the patch still join tangentially, but the curvature jumps between them, and inner points are not possible.
- Points for a surface must form rows and columns.
