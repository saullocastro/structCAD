Booleans
========

Four operations, one algorithm
------------------------------

.. list-table::
    :header-rows: 1
    :widths: 20 25 55

    * - Operation
      - Operator
      - Result
    * - fuse
      - ``a + b``
      - one body, faces between the two disappear
    * - cut
      - ``a - b``
      - what is in ``a`` and not in ``b``
    * - common
      - ``a & b``
      - what is in both
    * - fragment
      - ``a | b``
      - all pieces, joined at shared faces, edges and vertices

.. figure:: fig_booleans.png
    :width: 100%

    The four operations on a rectangle and a disk. The mesh of the fragments
    is conforming.

All four compute the same division of space into cells, called the *general fuse*, and differ in the cells and
faces they keep. Vertices, edges and faces are intersected with each other, in this order. Each face is then
divided in its chart by the edges that lie in it, and each piece is classified as inside, outside or on the border
of the other solids. The ``Notes`` of :meth:`.Shape.fuse` list the steps. Only the last one, the choice of the
pieces that are kept, depends on the operation.

New vertices and edges are the implicit ones of :doc:`04_topology`, which is why the
result can be differentiated.

.. code-block:: python

    >>> import numpy as np
    >>> import structcad as sc
    >>> m = sc.Model(r=1.)
    >>> a = m.rect(4, 2, origin=(0, -1, 0))
    >>> b = m.disk((4, 0, 0), .8)
    >>> for s in (a + b, a - b, a & b, a | b):
    ...     print(len(s.faces), '%.6f' % s.area)
    3 9.005310
    1 6.994690
    1 1.005310
    3 9.005310

Here the disk is cut in half by the end of the rectangle, and
:math:`8 + \pi \, 0.8^2/2 = 9.005310`. The fuse of two sheets keeps the edges that
divide them, like ``fragment``. For solids the difference is the wall between the two
bodies, which only ``fragment`` keeps.

Many tools at once
------------------

``a.cut(b, c, ...)`` takes any number of tools, and so do ``fuse``, ``fragment`` and
``m.fuse([...])``. The tools are first put into groups in which no two bounding boxes meet. Shapes that
are apart cannot affect each other, so a group is treated as one operand, and a
plate with 100 separate holes needs one operation and not 100:

.. code-block:: python

    >>> m = sc.Model(r=.3)
    >>> plate = m.box(10, 10, 1)
    >>> pins = [m.cylinder(m['r'], 1, origin=(i + .5, j + .5, 0))
    ...         for i in range(10) for j in range(10)]
    >>> drilled = plate.cut(*pins)
    >>> print('%.6f %.6f' % (drilled.volume, 100*(1 - np.pi*.3**2)))
    71.725666 71.725666

The result is the same as one after the other. Tools that overlap go to different groups and are
applied in turn. The times are in :doc:`12_occt`.

Tolerance
---------

Two things coincide if they are closer than :math:`10^{-7}` of the diagonal of the
box around the arguments. This tolerance only decides *whether* entities meet. The
position of a new vertex or edge is then solved to rounding.

Surfaces that are nearly the same or nearly touch are the hard case of every CAD kernel. :doc:`../nearly_touching` says what the answer
means there, and when a warning tells that it holds within a larger distance only.

Conforming models for shells and beams
--------------------------------------

A finite element model of a stiffened panel needs common nodes where parts meet.
``fragment`` gives this: the skin is divided along the foot of each stiffener, and
both use the same edge.

.. code-block:: python

    >>> m = sc.Model(L=4., h=.3)
    >>> skin = m.rect(m['L'], 2)
    >>> web = m.rect(2, m['h'], origin=(2, 0, 0), normal=(1, 0, 0),
    ...              xdir=(0, 1, 0))
    >>> panel = skin | web
    >>> panel
    <Shape solids=0 faces=3 edges=10 vertices=8>
    >>> mesh = panel.mesh(.5, element='quad')
    >>> foot = [e for e in panel.edges
    ...         if sum(e in f.edges for f in panel.faces) == 3]
    >>> x = mesh.nodes[mesh.nodes_of(foot[0])]
    >>> len(foot), bool(np.allclose(x[:, [0, 2]], [2, 0]))
    (1, True)

An edge inside a face becomes a line of beam elements in the same way; see
:doc:`../notebooks/ex_stiffened_panel`.

Faces that stay divided
-----------------------

Fusing two boxes side by side leaves an edge on the common planes. ``unify()``
removes it, but only if the planes coincide for **all** values of the parameters.
It tests this at two random changes of the parameters:

.. code-block:: python

    >>> m = sc.Model(h=1.)
    >>> a = m.box(1, 1, m['h'])
    >>> (a + m.box(1, 1, m['h'], origin=(1, 0, 0))).unify()
    <Shape solids=1 faces=6 edges=12 vertices=8>
    >>> (a + m.box(1, 1, 1, origin=(1, 0, 0))).unify()
    <Shape solids=1 faces=7 edges=15 vertices=10>

In the second case the tops have the same height at ``h=1`` only, so the two faces
are kept.

Limits
------

- A closed curve of intersection that is smaller than a facet of the
  triangulated faces can be missed.
- Cuts exactly through the pole of a dome made of splines, and spline faces that nearly
  touch in many places, can be refused with a message.
- Two solids that only touch are joined, but the contact is not reported as a change of topology; see
  the warning at the end of :doc:`09_gradients`.
- Every operation goes through all faces again. To drill many holes, cut them together,
  ``plate.cut(*holes)``, not one by one (:doc:`speed_opencascade`).
