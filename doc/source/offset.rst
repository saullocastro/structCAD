Offsets, shells and thick sheets
================================

Three methods move faces along their normals. :meth:`structcad.api.Shape.offset` moves the faces of a solid,
:meth:`structcad.api.Shape.shell` hollows a solid, and :meth:`structcad.api.Shape.thicken` turns a sheet into a solid. The definitions are in
the ``Notes`` of the methods. This page explains the choices.

Sharp or round joints
---------------------

When the faces of a convex edge move outwards, a gap opens between them. Sharp joints continue both faces until they meet. This is what
a machined part or a mould needs, and the result has the same kinds of faces as the original. Round joints fill the gap with a
pipe around the edge and with spheres around the corners. The result is the set of all points within the distance, which is the
right answer for clearances, coatings and tool paths. At concave edges the two choices change places: they matter when
the faces move inwards.

For a convex body with round joints, the volume is a cubic polynomial of the distance (Steiner's formula). It needs only the volume, the area
and the edges of the original, so it is a good check of a program.

When faces vanish
-----------------

A slot narrower than twice the distance closes. A fillet with a radius smaller than the inward distance disappears, and a thin
web may leave two separate solids. ``offset`` and ``shell`` first try to keep the topology, which is fast. If that is not
possible, they build a layer over every face, add the layers to the solid or cut them from it, and keep what is far enough from the original.
``rebuild`` repeats this search, so the topology may differ for other parameters. Exactly at
the distance where a face vanishes the derivatives are not defined.

A distance for every face
-------------------------

Instead of a number, give a dictionary from rules to distances, for example ``shell({"zmin": 3.0, None: 1.5}, open="zmax")`` for a tray
with a thicker floor. The first rule that selects a face counts, and ``None`` stands for the rest. Faces that join smoothly must
have the same distance, because there is no edge between them at which the thickness could jump.

Sheets with joints
------------------

Stiffened panels have edges with three or four faces. Join the sheets with :meth:`structcad.api.Model.fragment`, then thicken them
together. The solid has no overlaps, and the corners between web and skin are sharp edges, ready for a fillet. With ``side="mid"`` any
joint is possible. ``"above"`` and ``"below"`` need a sheet with two sides; a T joint has none.

Limits
------

A curved face cannot be moved past its centre of curvature. If such a face joins its neighbours smoothly, like a fillet, it vanishes; if
it ends at a sharp edge, the call is refused. Tips of cones can be moved, but not together with a change of topology.
Every refusal says which face, edge or place is the reason.

See also :doc:`draft` and :doc:`blends`.
