Faces, edges and vertices
=========================

.. currentmodule:: structcad.api

These objects stand for the parts of a shape. They are used to select, to tag and to measure; a shape gives them as
:attr:`Shape.faces`, :attr:`Shape.edges` and :attr:`Shape.vertices`.

Face
----

.. autoclass:: Face

.. autoproperty:: Face.type
.. autoproperty:: Face.tags
.. autoproperty:: Face.point
.. autoproperty:: Face.normal
.. autoproperty:: Face.edges
.. autoproperty:: Face.area
.. autoproperty:: Face.centroid
.. automethod:: Face.measure
.. automethod:: Face.spline
.. automethod:: Face.tag

Edge
----

.. autoclass:: Edge

.. autoproperty:: Edge.type
.. autoproperty:: Edge.tags
.. autoproperty:: Edge.faces
.. autoproperty:: Edge.vertices
.. autoproperty:: Edge.midpoint
.. autoproperty:: Edge.length
.. autoproperty:: Edge.centroid
.. automethod:: Edge.measure
.. autoproperty:: Edge.curvature
.. autoproperty:: Edge.angle
.. autoproperty:: Edge.smooth
.. autoproperty:: Edge.concave
.. autoproperty:: Edge.convex
.. autoproperty:: Edge.tangent
.. automethod:: Edge.point_at
.. automethod:: Edge.tangent_at
.. automethod:: Edge.curvature_at
.. automethod:: Edge.curvature_expr_at
.. automethod:: Edge.expr_at
.. automethod:: Edge.stations
.. automethod:: Edge.tag

Vertex
------

.. autoclass:: Vertex

.. autoproperty:: Vertex.point
.. autoproperty:: Vertex.expr

Angles and warnings
-------------------

.. autofunction:: rad
.. autoexception:: DegenerateTopologyWarning
