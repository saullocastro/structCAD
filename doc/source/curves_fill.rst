Curves from points, planar wires and filling
============================================

Arc length as the common parameter
----------------------------------
A shape built on an edge should depend on the edge, not on the way its curve is written down. All functions of this page therefore run
through edges by the fraction :math:`s` of their arc length. For a spline :math:`C(t)` the place follows from

.. math:: s L = \int_{t_0}^{t} |C'(\tau)| \, d\tau ,

which is solved by numbers. One Newton step written with expressions then adds the derivatives with respect to the design parameters.

Splines with given tangents
---------------------------
:meth:`~structcad.api.Model.spline` passes through its points :math:`Q_k` at the parameters :math:`\bar u_k`. Each end can have a tangent; an end without one is
free. If one tangent :math:`T` is given, the conditions are

.. math:: C(\bar u_k) = Q_k , \qquad C'(0) = T , \qquad C''(1) = 0 ,

so the free end bends no more, as an elastic strip that ends there. The tangents of a closed curve belong to its first point, on both sides of it. They
are expressions like the points, and the shape has derivatives with respect to them.

Least-squares curves and surfaces
---------------------------------
:meth:`~structcad.api.Model.approximate` keeps the end points and minimises :math:`\sum_k |C(\bar u_k) - Q_k|^2` with the chord length parameters
:math:`\bar u_k` of the points. The control points solve a linear system whose matrix depends on :math:`\bar u_k`. As the points can be
expressions, the matrix can be too, and the system is solved with expressions. For a grid of points
(:meth:`~structcad.api.Model.approximate_surface`) rows and columns are fitted in turn.

A tolerance decides the number of control points. This number is a step function of the design; the derivatives belong to the number that was
found. Give ``n_ctrl`` for a shape that is optimised.

Blended surfaces
----------------
A Coons patch (:meth:`~structcad.api.Model.coons`) is a Boolean sum. With :math:`P_1` the ruled surface between two opposite sides and
:math:`P_2` that between the others,

.. math:: S = (P_1 + P_2 - P_1 P_2) \, C .

Replacing the ruled surfaces by splines through several curves gives the Gordon surface (:meth:`~structcad.api.Model.gordon`). The
sum contains all curves only if the crossings with one curve of the other family have the same parameter on every curve. Each curve gets a map
from an even spacing of its crossings to their places, polynomial between them and four times differentiable.

N-sided filling
---------------
:meth:`~structcad.api.Model.fill` works on a fixed domain, a regular polygon with a side for each part of the boundary between corners, or a disk.
A polynomial :math:`F` minimises the bending energy

.. math:: \int |\nabla^2 F|^2 \, dA + w \int_{\partial} |F - C|^2 \, ds ,

with terms for the normal derivatives when the patch continues neighbouring faces. As it cannot meet general boundary
data exactly, the remaining differences are added along the rays from the centre :math:`r = 0` to the boundary :math:`r = 1`,

.. math:: S = F + H_0(r) (C - F) + H_1(r) (D - F_r) + H_2(r) (E - F_{rr}) ,

where :math:`H_i` has the i-th derivative one and the others zero at the boundary, and vanishes with :math:`r^3` at the centre. :math:`D` is
:math:`F_r` turned into the tangent plane of the neighbour, and :math:`E` has the neighbour's normal curvature. The patch is made of one face per edge.

A corner decides itself how well the conditions can be met: two neighbours with different normals there exclude a tangent plane for the patch.
``Shape.info`` holds the achieved errors, measured on the finished faces.

Fairness is not accuracy. The filled part of a sphere is not a sphere; tangent filling of a hole of half the radius in a cylinder of radius 1
comes within 3e-3 of the cylinder, filling with curvature within 3e-4.

Offsets of planar wires
-----------------------
The points at distance :math:`d` outside a closed wire form its parallel curve. Moving every edge by :math:`d` along its normal and closing the gaps at
convex corners by arcs gives a closed chain that contains it, but also parts that are too close to other edges. With the winding
number :math:`w` of the chain, the region of all points farther than :math:`d` inwards is where :math:`w = 1`, and for offsets outwards the grown region is
:math:`w \ge 1`. In both cases the border between :math:`w = 1` and :math:`w = 0` is the result. :math:`w` changes by one where the chain crosses itself,
so counting along the chain is enough.

For a convex wire of length :math:`P` around the area :math:`A` the result has the length :math:`P + 2 \pi d` and the area :math:`A + P d + \pi d^2`
(Steiner). The tests use this, and the distance of points of the result to the wire.

Where the radius of curvature of an edge is smaller than :math:`d` the moved curve runs backwards between two tips. Edges are cut at the tips, whose place
:math:`1 + d \kappa = 0` depends on the design; the crossing that replaces them is a vertex on two curves and has exact derivatives.
