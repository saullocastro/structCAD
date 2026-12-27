Fillets and chamfers
====================

A *fillet* rounds an edge, a *chamfer* cuts it off. Both are called *blends*. They
remove material at a convex edge and add it at a concave one. This page explains how a blend is found, how to
choose between the options, and what happens at corners. The definitions are in the ``Notes`` of
:meth:`.Shape.fillet` and :meth:`.Shape.chamfer`.

.. figure:: fig_blends.png
    :width: 100%

    Blends at corners. From the left: a ball fills the corner of three fillets, a plane triangle that of three
    chamfers. The radius of the third solid is a linear function of :math:`x`, the same for all four edges. At the
    corner of the last solid the upright edge is concave and the two edges along the top are convex.

Which edges
-----------

Without a selection all sharp edges are blended. Otherwise give a list of edges, or a tag or a rule, which is evaluated again
when the shape is rebuilt. A blend goes on along all edges that continue a selected edge smoothly, so one edge of a
rim is enough.

.. code-block:: python

    >>> import numpy as np
    >>> import structcad as sc
    >>> m = sc.Model(c=.2)
    >>> can = m.cylinder(2, 3)
    >>> rim = lambda e: e.midpoint[2] > 2.9
    >>> cut = can.chamfer(m['c'], rim)
    >>> c = .2                                   # the ring cut off, by Pappus
    >>> print('%.6f %.6f' % (can.volume - cut.volume, np.pi*c**2*(2 - c/3)))
    0.242950 0.242950

The floor of a pocket may have a larger radius than its corners. At inner corners the order does not matter: rounding the floor before or after the
corners gives the same solid, in which the ball of each corner has rolled down to the floor. At an outer corner, as that of an island, the solids differ: a foot
blend made last runs around the rounded corner.

``Edge.concave`` and ``Edge.convex`` tell inner corners from outer ones. The rule ``lambda e: e.concave`` finds the feet of all ribs and bosses, where
drawings ask for a fillet. ``Edge.angle`` has no sign: it is a right angle at both kinds.

.. code-block:: python

    >>> part = m.box(60, 40, 5) + m.box(60, 5, 30) + m.cylinder(8, 20, origin=(30, 25, 0))
    >>> foot = part.fillet(3, lambda e: e.concave)
    >>> added = (1 - np.pi/4)*9*60 + 2*np.pi*(9*(8 + 3/2) - np.pi*9/4*(8 + 3) + 27/3)      # beside the wall, around the boss
    >>> abs(foot.volume - part.volume - added) < 1e-9
    True

An edge between two faces that already join smoothly, such as the border of an earlier fillet or the seam of a cylinder, cannot be
blended. A rule or a tag leaves such edges out; a list of edges is taken as it is, and the message names the place of an edge that cannot be blended.
With ``min_angle`` only edges whose :attr:`.Edge.angle` is at least this large are blended, for example to leave out the joints of a loft that is not
quite smooth. The tag of a face stands for the edges around this face, and two tags, as in ``"zmax & ymax"``, for the edges that belong to both.

.. code-block:: python

    >>> block = sc.Model().box(4, 3, 1).fillet(.5, lambda e: abs(e.tangent[2]) > .9)
    >>> upper = lambda e: e.midpoint[2] > .4      # also selects the 8 borders of the first fillets
    >>> len(block.fillet(.1, upper).faces_with('fillet'))
    12

If two blends have no room side by side, the message gives both edges, their distance and the largest size for it:

.. code-block:: python

    >>> sc.Model().box(4, 3, 1).chamfer(.6)      # doctest: +ELLIPSIS
    Traceback (most recent call last):
        ...
    ValueError: chamfer: the distance is too large: the chamfers of the edges at ... overlap: the edges are 1 apart and the chamfers need 0.6 + 0.6 there; there is room for about 0.5 ...

One construction for both
-------------------------

A blend is found in sections across the edge. For a fillet, a section belongs to a position of a ball that
touches both faces. Its centre :math:`C` lies at the distance of one radius from each face, so it is an implicit vertex
(:doc:`guide/04_topology`) of the two faces moved by :math:`r` and of a plane across the edge. The section is the arc
between the two contact points :math:`p` and :math:`q`. As a rational curve of degree 2 it has a middle
control point :math:`M` with the weight :math:`w`. With :math:`a = p - c` and :math:`b = q - c`,

.. math::
    :label: fea_arc

    M = c + (a + b) \, \frac{a \cdot a}{a \cdot a + a \cdot b}, \qquad
    w = \sqrt{\tfrac{1}{2} \left( 1 + \frac{a \cdot b}{a \cdot a} \right)}

where :math:`c` is the centre of the arc. For a constant radius this is the centre of the ball, :math:`c = C`. If
the radius varies along the path, the ball touches the blend along another circle, whose centre the ``Notes`` of
:meth:`.Shape.fillet` give. For a chamfer, a section belongs to a point of the edge, lies in the plane normal to
the edge, and is a straight line.

A surface is laid through the sections, and the two neighbouring faces are trimmed along the contact curves. No
Boolean is needed. This matters for fillets, because the fillet is tangent to the faces, and tangent surfaces are
hard to intersect.

Every section is an expression of the parameters. The derivatives of volumes and mesh nodes are therefore
exact for the interpolated surface, also with respect to the radius, the distances and the angle.

Where a plane, cylinder, cone, sphere or torus is the exact answer, it is used. Elsewhere the surface is a spline of degree
9 along the edge, with an error below :math:`10^{-9}` of the size of the solid.

Blends in place
---------------

A plane, cylinder, cone or torus is known from the edge alone. Such a blend is made without any search: the two faces are cut back to the contact
curves, the edge is replaced by the blend, and the edges that ended there are made shorter. All other faces keep their numbers and
tags. The time grows in proportion to the number of edges, so a plate with a thousand holes is rounded in one call.

This is only right if nothing else comes into the space between the edge and its blend. structCAD checks this for every
blend. Where it fails, the slower methods are used, and they refuse the blend if the result would not be a solid.

The end of a blend may be a plane, another blend, or a curved face such as the wall of a hole that crosses the edge. The solids
that :meth:`.Shape.fragment` makes share faces. They can be rounded together, and a blend may run from one solid into the next through
the shared face. A blend at an edge of the shared face is that of the united part. The new material belongs to the solid on its side of the shared face, continued:
the fillet at the foot of a boss belongs to the boss, and the plate stays as it is. The shared face grows with it, so the meshes of both parts still fit.

.. code-block:: python

    >>> m = sc.Model(r=.1)
    >>> plate = m.box(4, 3, 1) - m.cylinder(.5, 3, origin=(1, 1, -1))
    >>> s = plate.fillet(m['r'], lambda e: e.type != 'line' and e.midpoint[2] > .9)
    >>> kept = {f.index for f in plate.faces} & {f.index for f in s.faces}
    >>> len(plate.faces), len(s.faces), len(kept)     # new: top, two halves of the wall, two of the rim
    (8, 10, 5)

A contact curve can touch another one, or an edge, only for the current value of a parameter, for example when the radius is half the width of a rib. A
smaller radius would then leave a strip of the face. :meth:`.Shape.degenerate_parameters` names the parameters:

.. code-block:: python

    >>> m = sc.Model(r=.5)
    >>> s = m.box(2, 1, 1).fillet(m['r'], lambda e: e.midpoint[0] == 1 and e.midpoint[2] == 1)
    >>> sorted(s.degenerate_parameters())
    ['r']

Which distance a chamfer has
----------------------------

On plane faces there is no doubt. On a curved face the distance could be measured along the face or straight. structCAD
measures it straight, in the plane normal to the edge, as OpenCASCADE does. With two distances, or a distance and an
angle, the two faces play different roles, and ``on`` names the faces that carry ``length``:

.. code-block:: python

    >>> m = sc.Model(a=.3, b=.1)
    >>> edge = lambda e: e.midpoint == (.5, 0., 1.)
    >>> s = m.box(1, 1, 1).chamfer(m['a'], edge, length2=m['b'], on='zmax')
    >>> print('%.6f' % (1 - s.volume))           # a b / 2
    0.015000

Radii that change
-----------------

With ``radius=(r1, r2)`` and ``between=(p1, p2)`` the radius is a linear function of the position in space. All edges of a
solid can be rounded with one such function, corners included, because two fillets that meet see the same radius at the same
ball. With three or more points the radius follows a smooth curve through the given values. The edges may meet at corners; every corner
and every end then needs a point. Where all edges of a corner are rounded, the ball that sits in the corner has the given radius. OpenCASCADE
defines its laws along the edge and not at the centre of the ball, so the two programs give slightly different
solids for the same numbers.

Corners
-------

.. list-table::
    :header-rows: 1
    :widths: 45 55

    * - Edges that meet
      - Result
    * - One blend, the other edges sharp
      - the blend is cut off by the third face, which becomes larger at an inner corner
    * - Two blends and a sharp edge
      - the two are continued until they cross
    * - Three fillets, all convex or all concave
      - a part of the ball that touches all three faces
    * - Three chamfers, all convex or all concave
      - a plane triangle
    * - Three fillets, one concave and two convex, or the reverse
      - the odd one is made first. Its end is an arc that joins the other two smoothly, and they are rolled along it
    * - More than three fillets, touched by one ball whatever the parameters are
      - a part of that ball, for example at the tip of a regular pyramid
    * - Any other number of convex and concave fillets, or different radii
      - a smooth patch
    * - Two or more blends, and other edges that stay sharp
      - every blend goes on until it meets the others or a face
    * - Three chamfers of both kinds, or more than three
      - a plane if there is one through the crossings of the contact curves, else a patch

In general no ball touches four faces at once. The fillets then end a little before the corner, and a patch closes the hole. It is
tangent to all fillets and faces around it, and ``info`` tells how well:

.. code-block:: python

    >>> m = sc.Model(r=.1)
    >>> P = [(0, 0, 0), (1, .8, -1), (-1, 1, -1), (-.9, -1.1, -1), (1.2, -1, -1)]
    >>> tip = m.polyhedron(P, [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 1), (4, 3, 2, 1)])
    >>> s = tip.fillet(m['r'], lambda e: e.midpoint[2] > -.9)
    >>> s.info['angle'] < 1e-7, len(s.degenerate_parameters())      # radians between the normals along the borders
    (True, 0)

Where steep convex and concave edges alternate the patch could fold. Shorter derivatives are tried then; if the patch still folds, or gets a crease, the
call is refused with the place.

The shape of such a patch is a choice. Other programs choose differently, and their volumes differ by a fraction of :math:`r^3`.

If some edges of such a corner stay sharp, there is no patch. Every blend is continued past the corner as if the others were not there, and what lies outside
of any of them is removed. The blends meet each other and the sharp edges in intersection curves. A ball has then rolled over every point of a fillet.

Edges that only divide one surface, as the seam left where two boxes were joined, would stop a blend. They are removed close to the blend if it cannot be made otherwise.
:meth:`.Shape.unify` removes all of them.

Several radii
-------------

A dictionary gives every group of edges its own radius. The keys are tags, rules or tuples of edges, and ``None`` stands for all sharp edges that are left:

.. code-block:: python

    >>> m = sc.Model(R=.3, r=.1)
    >>> b = m.box(4, 3, 1)
    >>> upright = lambda e: abs(e.midpoint[2] - .5) < 1e-9
    >>> s = b.fillet({upright: m['R'], None: m['r']})
    >>> s.volume < b.fillet({upright: m['R']}).volume
    True

Where a large and a small radius meet, the edge with the large one is rounded first if it is the only one, and the small ones run around it. This is what a milling cutter
leaves in a pocket. At other corners a patch joins the different radii. The order of the calls does not matter within one dictionary.

``chamfer`` takes the same dictionary with distances. Different distances may meet at a corner whose edges are all convex if one of them stays sharp. At other corners the result would depend on the order
of the chamfers; such a request is refused, and separate calls say which order is meant.

A radius larger than the face beside the edge
----------------------------------------------

At the foot of a low step, a flat boss or a shallow pocket the wall can be lower than the radius. The ball then no longer touches the wall. It rolls on the floor
and on the far edge of the wall, the wall disappears, and the blend meets the face beyond the far edge at an angle. If the far edge bends towards the ball, as at a
chamfer, the ball rolls over the narrow face onto the next one, and the blend is tangent again.

.. figure:: fig_wide.png
    :width: 100%

    Fillets wider than the face beside the edge. In the last picture the wall is 12 high with a chamfer of 2.5 at its top, and the radius is 11.

No option is needed. For a step of the height :math:`h < r` the ball touches the floor at the distance :math:`c = \sqrt{r^2 - (r - h)^2}` from the edge, and the section
of the added material has the area :math:`r c - \frac{1}{2} \left( c (r - h) + r^2 \arcsin(c / r) \right)`:

.. code-block:: python

    >>> m = sc.Model(r=5., h=3.)
    >>> step = m.box(40, 30, 10) + m.box(20, 30, m['h'], origin=(0, 0, 10))
    >>> foot = lambda e: abs(e.midpoint[0] - 20) + abs(e.midpoint[2] - 10) < 1e-6
    >>> s = step.fillet(m['r'], foot)
    >>> r, h = 5., 3.
    >>> c = np.sqrt(r**2 - (r - h)**2)
    >>> print('%.9f %.9f' % (s.volume - step.volume, 30*(r*c - (c*(r - h) + r**2*np.arcsin(c/r))/2)))
    115.179278122 115.179278122

This works for straight edges between planes and for full circles between faces with one axis. It is refused, with the reason, where no ball fits, for example on a plate thinner than the radius
at an outer edge, and where the far edge lies beside only a part of the edge, such as a low step narrower than its plate. A chamfer always needs a face that is wide enough.

A round boss can also stand so near to the side of its plate that its fillet reaches the edge of the plate. The ball then rolls on over this edge, whether it is sharp, rounded or chamfered, and back
onto the plate. For a cylinder of the radius :math:`R` with its axis at the distance :math:`d` from the edge, the centre of the ball leaves the plate at the angle :math:`\arccos(d / (R + r))`. From there
its height above the plate is :math:`\sqrt{r^2 - (d - (R + r) \cos\psi)^2}`. A boss that touches the side is possible too: the fillet ends in a point there.

.. code-block:: python

    >>> m = sc.Model(r=4.)
    >>> plate = m.box(60, 40, 10) + m.cylinder(6, 15, origin=(52, 20, 10))
    >>> s = plate.fillet(m['r'], lambda e: e.type == 'circle' and abs(e.midpoint[2] - 10) < 1e-6)
    >>> print('%.6f' % (s.volume - plate.volume))
    140.738874

A lever, a crank or a connecting rod has sides that are tangent to its boss, which is thicker than the arm. The foot of the boss is then only a part of a circle. The ball
rolls on over the sides of the arm, and the fillet ends in a point where they touch the boss:

.. code-block:: python

    >>> m = sc.Model(r=3.)
    >>> lever = m.box(100, 40, 12, origin=(0, -20, 5)) + m.cylinder(20, 22)
    >>> s = lever.fillet(m['r'], lambda e: e.concave)
    >>> print('%.6f' % (s.volume - lever.volume), s.check())
    196.834551 []

Both numbers agree with an integral of the definition (``verification/blends/rolled.py``). The edge beside the boss has to be straight. At the corner of the plate, or where another feature stands in the way,
the fillet is refused, and the message gives the radius up to which it stays on the plate.

Holes, pockets and bosses made before the blend
-----------------------------------------------

A blend may run into a hole, a pocket, a slot, a boss or a rib that is already there. The result is the one of the other order: the blend as if the feature were not there, then
the feature, with its walls continued through the blend. A bolt hole next to a wall therefore stays open, and cuts the fillet at the foot of the wall:

.. code-block:: python

    >>> m = sc.Model(r=5.)
    >>> plate = m.box(80, 60, 10) + m.box(10, 60, 30, origin=(0, 0, 10))
    >>> hole = m.cylinder(3, 60, origin=(15.5, 30, -5))
    >>> foot = lambda e: abs(e.midpoint[0] - 10) + abs(e.midpoint[2] - 10) < 1e-6
    >>> a, b = (plate - hole).fillet(m['r'], foot), plate.fillet(m['r'], foot) - hole
    >>> abs(a.volume / b.volume - 1) < 1e-12
    True

.. figure:: fig_beside.png
    :width: 100%

    A fillet at the foot of a wall, made after a hole, a slot or a boss beside it.

Every point of the blend is touched by a ball that rolls on both faces, continued across the feature. The feature must be one that can be taken away: its neighbours have to meet when they
are continued, and its walls, continued through the blend, may not cut another part of the solid. Otherwise the request is refused, and the message names the reason. A countersink next to a
wall is refused, for example, because its cone would grow into the wall. This holds for :meth:`.Shape.fillet` and :meth:`.Shape.chamfer` of single solids and selected edges.

The notebook :doc:`notebooks/draft_fillet_chamfer` compares a drafted and rounded housing with formulas.

Joints that are not smooth, and edges that change sides
-------------------------------------------------------

The faces of a loft can meet at a small angle where its sections have a joint. A chain of edges stops there. With
``chain_angle=1e-3`` :meth:`.Shape.fillet` goes on across joints up to this angle. The blend then differs from that of a rolling
ball by about half the angle times the radius at the joint; ``info`` gives the largest difference. The same option works for varying radii, for
several radii in one call and for :meth:`.Shape.chamfer`.

A twisted wall can have an edge that is convex at one end and concave at the other. At the place of the change its faces are tangent. A chamfer
keeps its width there: it cuts material on the convex side and adds it on the concave side. A fillet would have no width, and is refused with the place.

