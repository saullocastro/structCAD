Geometry and charts
===================

Curves
------

.. list-table::
    :header-rows: 1
    :widths: 20 80

    * - Curve
      - Equation
    * - Line
      - :math:`C(t) = o + t \, e_x`
    * - Circle, ellipse
      - :math:`C(t) = o + a \cos t \, e_x + b \sin t \, e_y`
    * - B-spline, NURBS
      - :math:`C(t) = \sum_i N_{i,p}(t) \, w_i P_i \, / \, \sum_i N_{i,p}(t) \, w_i`

A piece of an ellipse is made by ``ellipse_arc`` with the parameters :math:`t` of its ends, or with their polar angles.
``trim`` cuts a closed ellipse, circle or spline open.

A B-spline is a chain of polynomials that join smoothly at the *knots*. A NURBS (non-uniform
rational B-spline) also has weights, and so contains the arcs of parabolas and hyperbolas
exactly. :math:`N_{i,p}` are the B-spline functions of degree :math:`p`, evaluated by the
recursion of Cox and de Boor [Piegl1997]_. The points :math:`o` and :math:`P_i`,
the vectors, the radii and the weights are expressions. The knots are plain
numbers. A helix has no such form; it is interpolated to :math:`10^{-12}` of its radius.

Splines through given points have knots that depend on the distances between the
points, and so on the design. structCAD solves such splines with the knots as
expressions and stores them in Bézier form, one polynomial between two knots at a time. The control points then carry the
whole dependence, and the stored knots are again plain numbers.

Surfaces
--------

A surface is a map :math:`S(u, v)` from a plane domain, its *chart*, to space:

.. list-table::
    :header-rows: 1
    :widths: 20 80

    * - Surface
      - Equation
    * - Plane
      - :math:`S = o + u \, e_x + v \, e_y`
    * - Cylinder, cone
      - :math:`S = o + (a + b v)(\cos u \, e_x + \sin u \, e_y) + v \, e_z`,
        with :math:`b` the tangent of the half angle
    * - Cone with its tip
      - :math:`S = o + s \, [\sin a \, (\cos\theta \, e_x + \sin\theta \, e_y)
        + \cos a \, e_z]`, with :math:`a` the half angle,
        :math:`s = \sqrt{u^2 + v^2}` and
        :math:`\theta = \operatorname{atan2}(v, u) / \sin a`
    * - Sphere
      - :math:`S = o + \dfrac{a}{1 + q} \,
        [2u \, e_x + 2v \, e_y + (1 - q) \, e_z]`, with :math:`q = u^2 + v^2`
    * - Torus
      - :math:`S = o + (a + b \cos v)(\cos u \, e_x + \sin u \, e_y)
        + b \sin v \, e_z`
    * - NURBS
      - rational tensor product of B-splines, or this surface moved by a distance
        :math:`d` along its unit normal :math:`n`: :math:`S + d \, n`

The distance :math:`d` is an expression too, so the offset of a free-form surface
needs no approximation. An offset is refused where :math:`1 + d \, \kappa` vanishes for a
principal curvature :math:`\kappa`.

Why there are no seams
----------------------

The usual chart of a full cylinder is periodic: two of its borders are the same
line in space, a seam. The usual chart of a sphere also has two borders that are
single points. Every algorithm that works in the chart then has special cases, and
at the poles the map is not regular.

structCAD avoids both. A closed face of revolution is made of two halves. A
sphere is two hemispheres, each in the stereographic projection from the opposite
pole, which is conformal:

.. math::
    :label: geo_sphere

    S_u \cdot S_v = 0, \qquad |S_u| = |S_v| = \frac{2a}{1 + q}

A cone that contains its tip is developed into the plane. The development is
isometric, :math:`|S_u| = |S_v| = 1`, so the tip is an ordinary point of the chart
although the surface has no normal there.

.. figure:: fig_charts.png
    :width: 100%

    Lines of constant :math:`u` and :math:`v` on a hemisphere, on a developed
    cone and on a half torus.

.. code-block:: python

    >>> import structcad as sc
    >>> m = sc.Model(r=1.)
    >>> len(m.sphere(m['r']).faces), len(m.cylinder(m['r'], 2.).faces)
    (2, 4)

This is why a round hole has two faces, and why a line of nodes lies along the
division.

Surfaces through points, between curves and over holes are NURBS too; :doc:`../curves_fill`
describes how they are found.

Only a side of a NURBS patch may shrink to a point, as at the end of a dome. This
point then has a whole side of the chart as its place, and an edge that arrives
there gets the place that belongs to its direction.

The normal of a face
--------------------

The property ``Face.normal`` is the unit normal at ``f.point``. For a face taken from
a solid it points out of the solid, whatever the direction of :math:`S_u \times S_v`
in the chart; a face between two solids of a shape has the normal that points out of
the first one. A sheet has no outside, so its faces have the normal of the chart.

.. code-block:: python

    >>> b = m.box(1, 1, 1)
    >>> sum(f.normal[2] > .9 for f in b.faces)
    1
    >>> sum(f.normal[2] < -.9 for f in b.faces)
    1

Derivatives in the chart
------------------------

:math:`S_u` and :math:`S_v` come from the formulas of the table, by dual numbers or
written out where speed counts. The derivative with respect to a parameter at a
fixed place of the chart, :math:`\partial S(u, v; p)/\partial p`, follows from the
dual numbers of :math:`o`, :math:`a`, :math:`P_i` and so on.

The chart coordinates of a point :math:`X` that lies on the moving surface are also
needed. They are found by projection with plain numbers. One step with dual
numbers then gives their derivatives:

.. math::
    :label: geo_proj

    \begin{Bmatrix} \delta u \\ \delta v \end{Bmatrix} =
    \begin{bmatrix} S_u \cdot S_u & S_u \cdot S_v \\
                    S_u \cdot S_v & S_v \cdot S_v \end{bmatrix}^{-1}
    \begin{Bmatrix} S_u \cdot (X - S(u, v; p)) \\
                    S_v \cdot (X - S(u, v; p)) \end{Bmatrix}

The value of :math:`X - S` is zero, but its derivatives are not. The next chapter
uses the same idea for vertices and edges.

References
----------

.. [Piegl1997] Piegl, L., Tiller, W. (1997). The NURBS Book. 2nd edition.
   Springer. `doi:10.1007/978-3-642-59223-2
   <https://doi.org/10.1007/978-3-642-59223-2>`_
