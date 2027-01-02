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
together. The solid has no overlaps, and the corners between web and skin are sharp edges, ready for a fillet. With ``side="mid"`` the
sheets are the middle surfaces. With ``"above"`` or ``"below"`` faces that go on over a joint in one plane, or meet at an edge without a third face, are thickened to one side;
a web gets its thickness to the side of its own normal. A Moebius strip has no sides and is refused.

Strips from wires
-----------------

Bent sheets, corrugated webs and thin-walled profiles are drawn as a line and a thickness. ``thicken`` of a planar wire makes the section from
them, which is then extruded or revolved. The bends come from :meth:`.Shape.fillet_corners`, with the radius of the line:

.. code-block:: python

    >>> import numpy as np
    >>> import structcad as sc
    >>> m = sc.Model(t=2.)
    >>> line = m.polyline([(-40, 0, 0), (-25, 0, 0), (-15, 30, 0), (15, 30, 0), (25, 0, 0), (40, 0, 0)]).fillet_corners(5)
    >>> hat = line.thicken(m['t'])
    >>> print('%.9f' % (hat.area/(2*line.length)))
    1.000000000
    >>> stringer = hat.extrude((0, 0, 500))

``side='left'`` or ``'right'`` puts the strip on one side of the line, for a drawing that gives inner or outer dimensions. The ends are square. A profile with
branches, such as a T, is a union of strips.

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

Several open faces that join a fillet smoothly and meet other faces at a slant can be refused. Cut such an opening afterwards.

Limits
------

.. figure:: fig_vanish.png
   :width: 100%

   Two parts and their offsets inwards by 1.2, cut open. The boss, the rib and the narrow walls vanish; the faces beside them close the gap.

With round joints, the pipe around an edge that bends more sharply than the distance would run through itself. The part nearer
to the edge than the distance is left out, and the faces of the joint end where the ball touches the edge at two places.

With sharp joints, faces may vanish, split or meet for the first time, and a curved face that is moved past its centre of curvature vanishes.
These are refused:

- an offset inwards, or a wall inside, that leaves nothing: no point of the part is farther from its faces than the distance;
- a face that moves past something standing on the part, as an end face past a boss: the boss would be left without connection;
- moved faces that do not close. Where a round end runs smoothly into a flat side and stops at a step, no moved face borders the space beside the step;
- round joints (``joints="round"``) if a face with a radius below the distance ends at a sharp edge;
- spline faces, if the topology changes and the face is more than the neighbour of a slot or hole that closes;
- inward and outward distances together, if the topology changes.

Every refusal says which face, edge or place is the reason.

See also :doc:`draft` and :doc:`blends`.
