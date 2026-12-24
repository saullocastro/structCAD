Spline patches for isogeometric analysis
========================================

An isogeometric analysis uses the splines of the geometry as shape functions. It needs control points, elements between knot lines, quadrature points on the
elements that an outline cuts, and matching points along the edges where patches meet. For a design optimisation it needs the derivatives of all of these.

.. list-table::
    :header-rows: 1
    :widths: 55 45

    * - Question
      - Method
    * - What are the control points of this face?
      - :meth:`.Face.spline`, :func:`structcad.splines.splines` for all faces
    * - Is the face the whole patch, and which edge is which side?
      - ``whole``, ``sides`` of :class:`structcad.splines.SplineFace`
    * - Which elements are inside, outside or cut?
      - :meth:`structcad.splines.SplineFace.elements`
    * - Where are the quadrature points?
      - :meth:`structcad.splines.SplineFace.trimmed_quadrature`
    * - Which points do two or more patches share along an edge?
      - :func:`structcad.splines.edge_quadrature`

.. code-block:: python

    import structcad as sc
    from structcad.splines import edge_quadrature, splines

    m = sc.Model(r=0.3)
    f = (m.rect(2, 2) - m.disk((1, 1, 0), m["r"])).faces[0]
    s = f.spline()
    s.points, s.weights, s.knots, s.degrees      # the patch
    s.d_points[..., 0]                           # derivative with respect to r
    u, v = s.grid(16)                            # 16 elements in each knot interval
    q = s.trimmed_quadrature(4, u, v)
    X = s.evaluate(q.points)                     # position and tangents

The patch
---------

Planes, cylinders, cones, spheres, tori and spline surfaces are exact. An offset of a spline surface has no rational form; it is approximated, and ``error`` is
the largest distance that was measured. All weights are positive.

The patch covers the box of the outline. If the edges lie on its four sides, ``whole`` is true and no trimming is needed. A plane face between four edges
becomes a ruled patch for this reason. Faces with holes or with other outlines are trimmed.

A face can be the whole patch for the present design only. If a parameter moves an edge away from its side, its name is in ``leaving``. The derivatives of
integrals then need the terms of the outline, which ``trimmed_quadrature`` gives.

The normal of the patch is the normal of the face. A side that is a single point, as at the tip of a cone, is in ``poles``. The rows of an analysis model that belong to
it must be tied together.

Elements that are cut
---------------------

A rule for a cut element must be exact for polynomials. If the weights are positive as well, a mass matrix stays positive definite. Each cut element
is described by the parts of the outline and of the knot lines around it. Three descriptions are tried:

* the region between two graphs over u or over v;
* the region seen from one inner point;
* if neither works, the element is divided into two.

Every rule is checked. The integrals of all products of Legendre polynomials up to the wanted degree are computed a second time as integrals along the outline, with the
theorem of Green. The largest difference is returned in ``error``, relative to the area of the element. The number of points is not the smallest possible: about 50 to 130 for a cut
element at degree 6, instead of 16 for a whole one.

The polynomials are those of the chart. The area factor of a curved or rational patch is not a polynomial, so its integral converges with the degree and with
the number of elements, as in any isogeometric analysis.

Elements of which only a tiny part is inside give badly conditioned matrices. This is a property of trimmed splines, not of the quadrature. The analysis has to deal with it.

Derivatives
-----------

The knots do not depend on the parameters. At a fixed place (u, v) the surface then changes only through its control points and weights. The outline moves in the chart,
and an integral changes by both effects:

.. math::
    :label: splines_transport

    \frac{d}{dp} \int_{\Omega} F \, du \, dv = \int_{\Omega} \frac{\partial F}{\partial p} \, du \, dv
    + \oint_{\partial \Omega} F \, (\dot u \, dv - \dot v \, du).

This is the transport theorem [Flanders1973]_. The second term needs ``outline_points`` and ``outline_rates``; :meth:`structcad.splines.Quadrature.derivative` adds the two. Do not differentiate the sum
over quadrature points instead: the points stay where they are while the elements are cut elsewhere.

The derivative belongs to the integral. The sum of a rule with a visible quadrature error changes slightly differently.

Along edges it is the other way round. The points of :func:`structcad.splines.edge_quadrature` move with the edge and with the knot lines that cross it, and all derivatives follow the points.

Edges where patches meet
------------------------

All faces at an edge get the same points in space. The edge is divided at the knot lines of every face, so no interval lies in two elements. For each side there are the places
in its chart, the normal, the direction out of the face in its tangent plane (the conormal) and the angle from the first face.

A stiffener that stands on a skin makes a joint of three sides after :meth:`.Shape.fragment`. If its foot ends inside the skin, the skin is not divided there. It is then one
face with two sides, and the edge is called a slit. The splines of such a patch are smooth across the joint.

What is refused
---------------

* An outline that goes all the way around a cylinder without a seam: it has no box in the chart.
* An offset surface that cannot be approximated to ``tol``.
* Knot lines that leave out a knot of the patch.

References
----------

.. [Flanders1973] H. Flanders, *Differentiation under the integral sign*, The American Mathematical Monthly 80(6), 615-627, 1973. doi:10.2307/2319163
