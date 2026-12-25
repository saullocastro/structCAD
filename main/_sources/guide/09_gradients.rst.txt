Gradients
=========

Frozen topology
---------------

The mesh is made once, at the parameters :math:`p_0`. From then on the
connectivity is fixed, and the position of every node is a function of :math:`p`
that is defined for each kind of node.

**Vertex.** The solution of its constraints, :eq:`top_step`.

**Edge.** A fixed fraction :math:`f` between the moving ends, :eq:`top_edge` or
:eq:`top_guide`.

**Face.** The nodes on the outline move in the chart by
:math:`\delta_b = (u, v)_b(p) - (u, v)_b(p_0)`, found by projection. The inner nodes
follow by a harmonic extension:

.. math::
    :label: gra_face

    K_{ii} \, \delta_i = -K_{ib} \, \delta_b, \qquad
    X = S\left( (u, v)_0 + \delta; \; p \right)

**Solid.** The same extension of the displacement in space:

.. math::
    :label: gra_solid

    K_{ii} \, d_i = -K_{ib} \, d_b, \qquad
    X = X_0 + d, \qquad d_b = X_b(p) - X_b(p_0)

:math:`K` is the stiffness matrix of the Laplace equation with linear triangles or
tetrahedra on the mesh at :math:`p_0`. Quadrilaterals, wedges and hexahedra are
divided for this purpose. :math:`K` never changes, so :eq:`gra_face` and
:eq:`gra_solid` are linear in the displacements of the boundary.

Mid-side nodes stay halfway between their neighbours: in the chart on faces, in space
inside solids.

``morph`` evaluates this map, and ``jacobian`` is its exact derivative. This is
what makes the gradient useful for optimisation: it belongs to the
positions that ``morph`` returns, including the inner nodes, and not to a mesh that is
made again.

.. figure:: fig_gradients.png
    :width: 100%

    Left: velocity of the nodes of a plate when the hole moves to the right.
    Right: area of the plate against the position of the hole. The lines are the
    derivatives from structCAD at the marked positions.

Forward
-------

``jacobian()`` evaluates the map with dual numbers and returns
:math:`\partial X/\partial p`, of shape ``(n_nodes, 3, n_params)``.
``sensitivity(name)`` is the part for one parameter. The cost grows with the
number of parameters, in steps of eight.

Adjoint
-------

If only the derivative of a scalar :math:`J` is needed, the array is not. ``vjp``
takes :math:`g = \partial J/\partial X` and returns
:math:`\mathrm{d}J/\mathrm{d}p`. For the nodes of a solid, :eq:`gra_solid` gives

.. math::
    :label: gra_adj

    \delta J = g_b^T \, \delta d_b + g_i^T \, \delta d_i
    = \left( g_b - K_{bi} \, \lambda \right)^T \delta d_b,
    \qquad K_{ii} \, \lambda = g_i

One solution with :math:`K_{ii}`, which is symmetric, moves the sensitivities of the
inner nodes to the surface. The faces are treated in the same way in their charts.
What is left are sensitivities at the nodes on vertices and edges and the
direct dependence of the surfaces on :math:`p`, and these are multiplied with dual
numbers. The number of linear systems does not depend on the number of
parameters.

.. code-block:: python

    >>> import numpy as np
    >>> import structcad as sc
    >>> m = sc.Model(L=4., r=.5)
    >>> s = m.box(m['L'], 2, 1) - m.cylinder(m['r'], 1, origin=(m['L']/2, 1, 0))
    >>> mesh = s.mesh(.3)
    >>> g = np.random.default_rng(0).normal(size=mesh.nodes.shape)
    >>> forward = np.einsum('ij,ijk->k', g, mesh.jacobian())
    >>> bool(np.allclose(mesh.vjp(g), forward, rtol=1e-10))
    True
    >>> h = 1e-5
    >>> dX = (mesh.morph(r=.5 + h) - mesh.morph(r=.5 - h))/(2*h)
    >>> bool(np.abs(dX - mesh.sensitivity('r')).max() < 1e-8)
    True

The notebook :doc:`../notebooks/ex_gradients` shows how the error of the finite
differences depends on :math:`h`, and :doc:`../notebooks/ex_optimal_hole` uses the
adjoint in an optimisation.

How far a mesh can be moved
---------------------------

The derivative is exact at any :math:`p` where the topology is the same.
The elements get worse with the distance from :math:`p_0`. Check
``mesh.quality(X)`` after ``X = mesh.morph(...)``, with the warning in
:doc:`08_meshing` for sheets, and make a new mesh from ``rebuild`` when needed. The new
mesh has other nodes, so quantities of single nodes jump, while integrals change by
the error of the discretisation only.

.. _degenerate-topology:

Where the topology changes
--------------------------

In the figure above, the hole reaches the edge of the plate at
:math:`x = r = 0.5`. For smaller :math:`x` the area is

.. math::
    :label: gra_area

    A(x) = 4 - r^2 \left( \pi - \arccos \frac{x}{r} \right) - x \sqrt{r^2 - x^2},
    \qquad
    \frac{\mathrm{d}A}{\mathrm{d}x} = -2 \sqrt{r^2 - x^2}

and the derivatives on both sides are those of two different shapes. ``rebuild``
finds the right one; ``morph`` cannot pass from one to the other.

.. code-block:: python

    >>> def plate(x):
    ...     m = sc.Model(x=x)
    ...     return m.rect(2, 2) - m.disk((m['x'], 1, 0), .5)
    >>> for x in (.3, .6):
    ...     print('%.6f' % abs(plate(x).measure()['d_measure'][0]))
    0.800000
    0.000000

More dangerous is a shape that is *exactly* at a change. Consider two boxes whose
tops have the same height by accident:

.. code-block:: python

    >>> m = sc.Model(h=1.)
    >>> s = m.box(1, 1, 1) + m.box(1, 1, m['h'], origin=(1, 0, 0))
    >>> s.degenerate_parameters()
    {'h': (1.0, (1.0, 0.0, 1.0))}

With any other :math:`h` there is a step between them, a face that does not exist at
:math:`h = 1`. No mesh of this shape can follow. In the equations, the vertex at
the common edge lies on both tops, one with the velocity 0 and one with the velocity 1,
and :eq:`top_implicit` gives a compromise that satisfies neither. This is how it is
found. For vertices and edges, and all surfaces :math:`j` that meet there,

.. math::
    :label: gra_deg

    \left| n_j \cdot \left( \frac{\partial X}{\partial p_k}
    - \frac{\partial S_j}{\partial p_k} \right) \right|
    \le 10^{-6} \, v_k

must hold, where :math:`v_k` is the largest velocity for that parameter. The value and
the place of the largest violation are returned. ``measure``, ``jacobian`` and
``vjp`` issue a ``DegenerateTopologyWarning`` in this case.

There are three remedies: use the same expression for both heights, start from
slightly different values, or leave the parameter out.

If two boxes only touch, the faces in contact disappear in the fuse, and nothing in
the result contradicts the motion. The operands are therefore compared as well: a
common piece of two faces, with different velocities normal to it, is a contact.

.. code-block:: python

    >>> m = sc.Model(x=1.)
    >>> s = m.box(1, 1, 1) + m.box(1, 1, 1, origin=(m['x'], 0, 0))
    >>> {k: v[0] for k, v in s.degenerate_parameters().items()}
    {'x': 1.0}

The derivative of the volume with respect to :math:`x`, 1, is right for :math:`x < 1`
only, where the boxes overlap. For :math:`x > 1` they are apart and it is 0. Let parts
that should be joined overlap, or tie their positions together.
