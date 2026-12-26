Topology, implicit vertices and edges
=====================================

Vertices, edges, faces, solids
------------------------------

A **vertex** is a point, an **edge** a piece of a curve between two vertices, a
**face** a piece of a surface inside closed loops of edges, with the face on the
left of its loops. A **solid** is bounded by one outer shell of faces, and by one
more shell for each cavity. Faces and edges can also exist without a solid
(sheets, wires), and more than two faces can meet at an edge, as in a stiffened
panel.

A circle is two arcs, so its two ends are never the same vertex.
Together with the regular charts of :doc:`03_geometry` this removes the special
cases of edges that start and end at one place.

The faces of a solid can be taken out as a sheet with ``sheet``, for instance to mesh only the skin. The angle between the normals of the two faces of an edge
is ``Edge.angle``, and ``Edge.smooth`` is true where they join without a corner:

.. code-block:: python

    >>> import structcad as sc
    >>> part = sc.Model().box(3, 2, 1).fillet(.2, lambda e: abs(e.tangent[2]) > .9)
    >>> sum(e.smooth for e in part.edges)
    8
    >>> len(part.sheet(lambda f: f.type == 'cylinder').faces)
    4

Explicit and implicit entities
------------------------------

The corners of a box are *explicit*: their coordinates are expressions. After a
Boolean most new vertices are only known by the conditions they satisfy. An
*implicit* vertex stores the surfaces and curves on which it lies. An implicit
edge stores the two surfaces that intersect there, and a polyline, the *guide*,
which tells which part of the intersection is meant.

Implicit vertices
-----------------

Let :math:`X_0` be an approximation of the vertex. For each surface :math:`j`,
:math:`S_j` is the foot of the perpendicular from :math:`X_0` and :math:`n_j` the
unit normal there. A curve contributes two unit vectors perpendicular to its
tangent. The Gauss-Newton step is

.. math::
    :label: top_step

    X = X_0 - A^{+} g, \qquad
    A = \sum_j n_j n_j^T, \qquad
    g = \sum_j n_j \, [n_j \cdot (X_0 - S_j)]

:math:`A^{+}` is the pseudo-inverse, so four planes through one corner, or two equal
planes, need no special treatment. The step is repeated with plain numbers until
it is smaller than :math:`10^{-15} (1 + |X|)`, at most 40 times.

Then **one** more step is made with dual numbers in :math:`S_j(p)`. This applies the
implicit function theorem. The constraints
:math:`n_j \cdot (X - S_j(u, v; p)) = 0` hold for all :math:`p`, so

.. math::
    :label: top_implicit

    \sum_j n_j \left[ n_j \cdot \left( \frac{\partial X}{\partial p}
    - \frac{\partial S_j}{\partial p} \right) \right] = 0
    \quad \Rightarrow \quad
    \frac{\partial X}{\partial p} =
    A^{+} \sum_j n_j \left( n_j \cdot \frac{\partial S_j}{\partial p} \right)

and this is what :eq:`top_step` gives. The normals and :math:`A` need no
derivatives, because they are multiplied by residuals that are zero. The iteration
itself is never differentiated.

Edges
-----

A point of an edge is given by a fraction :math:`f` between 0 and 1.

On a curve, the parameters :math:`t_0(p)` and :math:`t_1(p)` of the end vertices are
found by projection, and

.. math::
    :label: top_edge

    X(f; p) = C\left( (1 - f) \, t_0(p) + f \, t_1(p); \, p \right)

On the intersection of two surfaces, :eq:`top_step` is used with these two and one
more row, the plane through a point :math:`G` of the guide,

.. math::
    :label: top_guide

    t \cdot (X - G) = 0, \qquad
    G = G_0(f) + (1 - f) \, \Delta X_0 + f \, \Delta X_1

where :math:`t` is the unit tangent of the guide, and :math:`\Delta X_0` and
:math:`\Delta X_1` are the movements of the two end vertices since the edge was
made. They are zero at first, but their derivatives are not: the points of an
edge stay distributed along it when its ends move.

.. figure:: fig_implicit.png
    :width: 60%

    Two cylinders of radius :math:`R` and :math:`r`. The curves where they meet
    are known only as an intersection. Arrows: velocity of their nodes when
    :math:`r` grows.

.. code-block:: python

    >>> import numpy as np
    >>> import structcad as sc
    >>> m = sc.Model(R=1., r=.6)
    >>> s = m.cylinder(m['R'], 4., origin=(0, 0, -2)) \
    ...   + m.cylinder(m['r'], 2., axis=(1, 0, 0))
    >>> mesh = s.mesh(.2)
    >>> i = np.unique(np.concatenate(
    ...     [mesh.nodes_of(e) for e in s.edges if e.type == 'intersection']))
    >>> x, y, z = mesh.nodes[i].T
    >>> v = mesh.sensitivity('r')[i]
    >>> bool(np.allclose(x**2 + y**2, 1) and np.allclose(y**2 + z**2, .36))
    True
    >>> bool(np.allclose(x*v[:, 0] + y*v[:, 1], 0))         # stays on R
    True
    >>> bool(np.allclose(y*v[:, 1] + z*v[:, 2], .6))        # follows r
    True

The last line is the derivative of :math:`y^2 + z^2 = r^2`.

An intersection that is a line or a circle at the current parameters keeps this
curve as well, so that its points and tangents need no iteration. ``Edge.type`` is then
``'line'`` or ``'circle'``, and ``'intersection'`` for all other curves of this kind. Derivatives still
come from the two surfaces, because the circle can become an ellipse as soon as an
angle changes.

When the derivative does not exist
----------------------------------

If more surfaces meet at a vertex than are needed, :eq:`top_implicit` is a least
squares solution. It satisfies all constraints only if they stay compatible. This
is the case for four planes that always share a point, and not for four planes that
share it by accident. The consequences are the subject of
:ref:`degenerate-topology`.
