Operations and measures (``Shape``)
===================================

.. currentmodule:: structcad.api

A shape is the result of every construction and operation. Its methods return new shapes, numbers, meshes or files.

.. autoclass:: Shape

Content
-------

.. autosummary::
    :nosignatures:

    Shape.solids
    Shape.faces
    Shape.edges
    Shape.vertices
    Shape.dim
    Shape.loops
    Shape.faces_with
    Shape.edges_with
    Shape.sheet
    Shape.tag

.. autoproperty:: Shape.solids
.. autoproperty:: Shape.faces
.. autoproperty:: Shape.edges
.. autoproperty:: Shape.vertices
.. autoproperty:: Shape.dim
.. autoproperty:: Shape.loops
.. automethod:: Shape.faces_with
.. automethod:: Shape.edges_with
.. automethod:: Shape.sheet
.. automethod:: Shape.tag
.. automethod:: Shape.tag_edges

Booleans
--------

See :doc:`../guide/05_booleans`.

.. autosummary::
    :nosignatures:

    Shape.fuse
    Shape.cut
    Shape.common
    Shape.fragment
    Shape.section
    Shape.unify

.. automethod:: Shape.fuse
.. automethod:: Shape.cut
.. automethod:: Shape.common
.. automethod:: Shape.fragment
.. automethod:: Shape.section
.. automethod:: Shape.unify

Fillets, chamfers and draft
---------------------------

See :doc:`../blends` and :doc:`../draft`.

.. autosummary::
    :nosignatures:

    Shape.fillet
    Shape.chamfer
    Shape.draft

.. automethod:: Shape.fillet
.. automethod:: Shape.chamfer
.. automethod:: Shape.draft

Offsets and shells
------------------

.. autosummary::
    :nosignatures:

    Shape.offset
    Shape.shell
    Shape.thicken

.. automethod:: Shape.offset
.. automethod:: Shape.shell
.. automethod:: Shape.thicken

Holes, ribs and extrusions up to a body
---------------------------------------

See :doc:`../sweeps_lofts_features`.

.. autosummary::
    :nosignatures:

    Shape.hole
    Shape.rib
    Shape.groove
    Shape.thread
    Shape.flange
    Shape.joggle
    Shape.unfold
    Shape.keyway
    Shape.ring_groove
    Shape.oring_groove
    Shape.undercut
    Shape.center_hole
    Shape.bolt_circle
    Shape.fillet_weld
    Shape.butt_weld
    Shape.weld_line
    Shape.until
    Shape.extrude_to
    Shape.extrude
    Shape.revolve

.. automethod:: Shape.hole
.. automethod:: Shape.rib
.. automethod:: Shape.groove

.. automethod:: Shape.thread

.. automethod:: Shape.flange

.. automethod:: Shape.joggle

.. automethod:: Shape.unfold

.. automethod:: Shape.keyway

.. automethod:: Shape.ring_groove

.. automethod:: Shape.oring_groove

.. automethod:: Shape.undercut

.. automethod:: Shape.center_hole

.. automethod:: Shape.bolt_circle

.. automethod:: Shape.fillet_weld

.. automethod:: Shape.butt_weld

.. automethod:: Shape.weld_line

.. automethod:: Shape.until
.. automethod:: Shape.extrude_to
.. automethod:: Shape.extrude
.. automethod:: Shape.revolve

Transformations
---------------

.. autosummary::
    :nosignatures:

    Shape.translate
    Shape.rotate
    Shape.mirror
    Shape.flip
    Shape.scale
    Shape.repeat

.. automethod:: Shape.translate
.. automethod:: Shape.rotate
.. automethod:: Shape.mirror
.. automethod:: Shape.flip
.. automethod:: Shape.scale
.. automethod:: Shape.repeat

Planar wires
------------

See :doc:`../curves_fill`.

.. autosummary::
    :nosignatures:

    Shape.offset_wire
    Shape.fillet_corners
    Shape.chamfer_corners
    Shape.trim
    Shape.between
    Shape.extend

.. automethod:: Shape.offset_wire
.. automethod:: Shape.fillet_corners
.. automethod:: Shape.chamfer_corners
.. automethod:: Shape.trim
.. automethod:: Shape.between
.. automethod:: Shape.extend

Places along a wire
-------------------

See :doc:`../stations`; the classes of the result are in :doc:`stations`.

.. autosummary::
    :nosignatures:

    Shape.stations

.. automethod:: Shape.stations

Open sheets
-----------

.. autosummary::
    :nosignatures:

    Shape.orient
    Shape.outline
    Shape.fill_hole

.. automethod:: Shape.orient
.. automethod:: Shape.outline
.. automethod:: Shape.fill_hole

Measures
--------

See :doc:`../guide/10_mass_properties`.

.. autosummary::
    :nosignatures:

    Shape.volume
    Shape.area
    Shape.length
    Shape.centroid
    Shape.measure
    Shape.inertia
    Shape.bbox
    Shape.contains

.. autoproperty:: Shape.volume
.. autoproperty:: Shape.area
.. autoproperty:: Shape.length
.. autoproperty:: Shape.centroid
.. automethod:: Shape.measure
.. autoproperty:: Shape.inertia
.. autoproperty:: Shape.bbox
.. automethod:: Shape.contains

Distances and wall thickness
----------------------------

See :doc:`../distance`; the classes of the results are in :doc:`near`.

.. autosummary::
    :nosignatures:

    Shape.distance
    Shape.distances
    Shape.interferes
    Shape.thickness
    Shape.min_thickness

.. automethod:: Shape.distance
.. automethod:: Shape.distances
.. automethod:: Shape.interferes
.. automethod:: Shape.thickness
.. automethod:: Shape.min_thickness

Checks and healing
------------------

.. autosummary::
    :nosignatures:

    Shape.degenerate_parameters
    Shape.check
    Shape.heal
    Shape.crossings

.. automethod:: Shape.degenerate_parameters
.. automethod:: Shape.check
.. automethod:: Shape.heal
.. automethod:: Shape.crossings

Changes of single faces
-----------------------

See :doc:`../mesh_import`.

.. autosummary::
    :nosignatures:

    Shape.dimension
    Shape.defeature

.. automethod:: Shape.dimension
.. automethod:: Shape.defeature

Rebuilding, meshes, files and views
-----------------------------------

.. autosummary::
    :nosignatures:

    Shape.rebuild
    Shape.mesh
    Shape.deformed
    Shape.control_points
    Shape.free_form
    Shape.fit
    Shape.tessellate
    Shape.export
    Shape.show
    Shape.project

.. automethod:: Shape.rebuild
.. automethod:: Shape.mesh
.. automethod:: Shape.deformed
.. automethod:: Shape.control_points
.. automethod:: Shape.free_form
.. automethod:: Shape.fit
.. automethod:: Shape.tessellate
.. automethod:: Shape.export
.. automethod:: Shape.show
.. automethod:: Shape.project
