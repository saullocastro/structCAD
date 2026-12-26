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

Shells with openings
--------------------

``open`` names the faces that :meth:`.Shape.shell` removes. An opening may end at a fillet. The fillet then keeps the full thickness, and the rim is normal to it:

.. code-block:: python

    >>> import numpy as np
    >>> import structcad as sc
    >>> m = sc.Model(R=.8, t=.2)
    >>> tray = m.box(8, 5, 3).fillet(m['R'], lambda e: abs(e.midpoint[2] - 1.5) < 1e-9)
    >>> s = tray.shell(m['t'], 'ymin')
    >>> A = lambda a, b, r: a*b - (4 - np.pi)*r**2      # section with round corners
    >>> print('%.6f %.6f' % (s.volume, 3*A(8, 5, .8) - 2.6*(A(7.6, 4.6, .6) + 6.4*.2)))
    24.931327 24.931327

At a sharp edge the wall ends at the neighbour itself, whatever the angle. So the side of a cone or of a cylinder can be opened:

.. code-block:: python

    >>> cone = m.cone(8, 0, 20)
    >>> hood = cone.shell(1, open=[max(cone.faces, key=lambda f: f.centroid[2])])      # one of the two halves of its side
    >>> print(round(hood.volume, 6), hood.check())
    402.487276 []

Several open faces that join a fillet smoothly and meet other faces at a slant are refused. Cut such an opening afterwards.

Limits
------

A curved face cannot be moved past its centre of curvature. If such a face joins its neighbours smoothly, like a fillet, it vanishes; if
it ends at a sharp edge, the call is refused. Tips of cones can be moved. Together with a change of topology a tip that moves
outwards needs sharp joints.
Every refusal says which face, edge or place is the reason.

See also :doc:`draft` and :doc:`blends`.
