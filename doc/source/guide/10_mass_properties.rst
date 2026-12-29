Integration of mass properties
==============================

``measure()`` returns the length, area or volume, the centroid, the second moments
about the origin, and the derivatives of all of them. They are integrated on
the exact geometry; no mesh is involved.

From volume to surface
----------------------

With the divergence theorem the ten integrals over a solid become integrals over its
faces. With the normal :math:`N = S_u \times S_v`, turned outwards,

.. math::
    :label: mas_div

    V = \frac{1}{3} \int X \cdot N \, \mathrm{d}u \, \mathrm{d}v, \qquad
    \int x \, \mathrm{d}V = \int \frac{x^2}{2} N_x \, \mathrm{d}u \, \mathrm{d}v

.. math::
    :label: mas_second

    \int x^2 \, \mathrm{d}V = \int \frac{x^3}{3} N_x \, \mathrm{d}u \, \mathrm{d}v,
    \qquad
    \int x y \, \mathrm{d}V = \int \frac{x^2}{2} \, y \, N_x \,
    \mathrm{d}u \, \mathrm{d}v

and so on for the other axes. This is a well-known way to integrate over polyhedra
[Mirtich1996]_; here it is used on curved faces. For sheets the integrands are
:math:`|N|`, :math:`x|N|`, :math:`x^2|N|` and so on.

From surface to outline
-----------------------

A face is a region of the chart with any outline. Green's theorem turns its integral
into one along the outline:

.. math::
    :label: mas_green

    \int_F q \, \mathrm{d}u \, \mathrm{d}v = \oint_{\partial F}
    \left( \int_{u_r}^{u} q(\bar u, v) \, \mathrm{d}\bar u \right) \mathrm{d}v

where :math:`u_r` is any fixed value. The parts between :math:`u_r` and the outline
that do not belong to the face cancel. So a face needs no triangles and no division,
whatever the number of its holes.

.. figure:: fig_green.png
    :width: 55%

    Integration of a face with a hole in its chart. Each point of the outline
    stands for a line from :math:`u_r`. Lines that end on parts of the outline
    going up count as positive, those that end on parts going down as negative.

Both integrals use Gauss quadrature with 10 points per panel. :math:`\mathrm{d}v`
along the outline comes from the derivative of the polynomial through the chart
coordinates at the 10 points. No derivative of the edge itself is needed, which
matters for intersection edges.

Accuracy
--------

Panels end where a spline is not smooth. Faces on planes, cylinders, cones and tori with
outlines along lines and circles of the chart have integrands made of polynomials and
sines, which the first rule integrates to rounding. For all other faces the
panels are divided in two in each direction until the integrals change by less than
:math:`10^{-11}` of the size, and :math:`10^{-12}` for the length of edges. The number
of divisions is limited, so faces with kinks can end with a larger error.

The volume is also compared with the one enclosed by the triangulated faces. If the
difference is larger than their distance from the surfaces allows, an error is raised.

.. code-block:: python

    >>> import numpy as np
    >>> import structcad as sc
    >>> m = sc.Model(R=2., r=.5)
    >>> q = m.torus(m['R'], m['r']).measure()
    >>> R, r = 2., .5
    >>> bool(abs(q['measure']/(2*np.pi**2*R*r**2) - 1) < 1e-13)
    True
    >>> bool(np.allclose(q['d_measure'],
    ...                  [2*np.pi**2*r**2, 4*np.pi**2*R*r], rtol=1e-13))
    True

Derivatives
-----------

The same sums are evaluated with dual numbers, on the panels found with plain numbers.
The points of the outline carry their derivatives from :doc:`04_topology`. The result is
the derivative of the integral, including the motion of the outline.

Two identities make good checks. For a solid that is scaled by a parameter
:math:`s`, :math:`s \, \partial V/\partial s = 3 V`. And if a face moves by
:math:`\mathrm{d}h` along its normal, :math:`\partial V/\partial h` is its area.

Single faces and edges
----------------------

A face and an edge have ``centroid`` and ``measure()`` as well, with the same integrals over that part alone. The centroid of a curved edge
lies beside the edge, like that of a curved face; ``midpoint`` and ``point`` are places on them. For an arc with the
radius :math:`r` and the angle :math:`w` the centroid is at :math:`2 r \sin(w/2)/w` from the centre:

.. code-block:: python

    >>> m = sc.Model(r=2.)
    >>> arc = m.arc(m['r'], -np.pi/2, np.pi/2).edges[0]
    >>> print('%.6f %.6f' % (arc.centroid[0], arc.midpoint[0]))      # 2 r/pi, and r
    1.273240 2.000000
    >>> print('%.6f' % arc.measure()['d_centroid'][0, 0])             # by r: 2/pi
    0.636620

Inertia
-------

``inertia`` moves the second moments to the centroid and forms the tensor for unit
density. For an axis in space

.. math::
    :label: mas_inertia

    I_{zz} = \int (x^2 + y^2) \, \mathrm{d}V - V (\bar x^2 + \bar y^2), \qquad
    I_{xy} = -\int x y \, \mathrm{d}V + V \, \bar x \, \bar y

.. code-block:: python

    >>> b = sc.Model().box(3, 2, 1)
    >>> bool(np.allclose(b.inertia, np.diag([6*(4 + 1)/12, 6*(9 + 1)/12,
    ...                                      6*(9 + 4)/12])))
    True

References
----------

.. [Mirtich1996] Mirtich, B. (1996). Fast and accurate computation of polyhedral
   mass properties. Journal of Graphics Tools, 1(2), 31-50.
   `doi:10.1080/10867651.1996.10487458
   <https://doi.org/10.1080/10867651.1996.10487458>`_
