Parameters and constructions (``Model``)
========================================

.. currentmodule:: structcad.api

The methods of a model make shapes from numbers, points and other shapes. Operations on a shape that exists already are methods
of :class:`Shape`, see :doc:`shape`.

.. autoclass:: Model

Parameters
----------

.. autosummary::
    :nosignatures:

    Model.param
    Model.names
    Model.values
    Model.gradient
    Model.sensitivity
    Model.at

    Model.carry

.. automethod:: Model.param
.. autoproperty:: Model.names
.. autoproperty:: Model.values
.. automethod:: Model.gradient
.. automethod:: Model.sensitivity
.. automethod:: Model.at

.. automethod:: Model.carry

Points and curves
-----------------

Every curve is a wire of one or more edges.

.. autosummary::
    :nosignatures:

    Model.point
    Model.line
    Model.polyline
    Model.circle
    Model.ellipse
    Model.ellipse_arc
    Model.arc
    Model.arc3
    Model.parabola
    Model.hyperbola
    Model.helix
    Model.spline
    Model.bspline
    Model.approximate
    Model.wire

.. automethod:: Model.point
.. automethod:: Model.line
.. automethod:: Model.polyline
.. automethod:: Model.circle
.. automethod:: Model.ellipse
.. automethod:: Model.ellipse_arc
.. automethod:: Model.arc
.. automethod:: Model.arc3
.. automethod:: Model.parabola
.. automethod:: Model.hyperbola
.. automethod:: Model.helix
.. automethod:: Model.spline
.. automethod:: Model.bspline
.. automethod:: Model.approximate
.. automethod:: Model.wire

Planar faces
------------

.. autosummary::
    :nosignatures:

    Model.face
    Model.polygon
    Model.rect
    Model.disk
    Model.slot
    Model.involute_spline

.. automethod:: Model.face
.. automethod:: Model.polygon
.. automethod:: Model.rect
.. automethod:: Model.disk

.. automethod:: Model.slot

.. automethod:: Model.involute_spline

Curved surfaces
---------------

Surfaces from points, control points or boundary curves; :doc:`../curves_fill` compares them.

.. autosummary::
    :nosignatures:

    Model.nurbs_face
    Model.surface_through
    Model.approximate_surface
    Model.coons
    Model.gordon
    Model.fill

.. automethod:: Model.nurbs_face
.. automethod:: Model.surface_through
.. automethod:: Model.approximate_surface
.. automethod:: Model.coons
.. automethod:: Model.gordon
.. automethod:: Model.fill

Solids
------

.. autosummary::
    :nosignatures:

    Model.box
    Model.wedge
    Model.polyhedron
    Model.cylinder
    Model.cone
    Model.sphere
    Model.torus

.. automethod:: Model.box
.. automethod:: Model.wedge
.. automethod:: Model.polyhedron
.. automethod:: Model.cylinder
.. automethod:: Model.cone
.. automethod:: Model.sphere
.. automethod:: Model.torus

Extrusions, sweeps and lofts
----------------------------

These make solids from faces and sheets from wires; :doc:`../sweeps_lofts_features` helps to choose.

.. autosummary::
    :nosignatures:

    Model.extrude
    Model.revolve
    Model.sweep
    Model.loft

.. automethod:: Model.extrude
.. automethod:: Model.revolve
.. automethod:: Model.sweep
.. automethod:: Model.loft

Several shapes
--------------

.. autosummary::
    :nosignatures:

    Model.fuse
    Model.fragment
    Model.cells
    Model.collect
    Model.clearance

.. automethod:: Model.fuse
.. automethod:: Model.fragment
.. automethod:: Model.cells
.. automethod:: Model.collect
.. automethod:: Model.clearance

Import
------

.. autosummary::
    :nosignatures:

    Model.read_step
    Model.read_iges
    Model.read_stl
    Model.read_obj
    Model.read_gltf
    Model.from_triangles

.. automethod:: Model.read_step
.. automethod:: Model.read_iges

Without a model of one's own, these functions make a new one:

.. currentmodule:: structcad

.. autofunction:: read_step
.. autofunction:: read_iges

.. currentmodule:: structcad.api

Triangles become exact faces, see :doc:`../mesh_import`.

.. automethod:: Model.read_stl
.. automethod:: Model.read_obj
.. automethod:: Model.read_gltf
.. automethod:: Model.from_triangles
