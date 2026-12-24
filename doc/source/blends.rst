Fillets and chamfers
====================

:meth:`structcad.api.Shape.fillet` rounds edges with a rolling ball, :meth:`structcad.api.Shape.chamfer` cuts them along
straight lines. Both follow an edge as long as it continues smoothly, and both remove material at convex and add it at
concave edges. This page explains how the two are related and how to choose between the options. The definitions
and equations are in the ``Notes`` of the two methods.

One construction for both
-------------------------

A blend is found in sections along the edge. For a fillet, a section belongs to a position of the ball: its centre lies at the
distance of one radius from both faces, and the section ends at the two contact points. For a chamfer, a section belongs to a
point of the edge and lies in the plane normal to it. A surface is laid through the sections, and the two neighbouring faces
are trimmed along the contact curves. No Boolean operation is needed, which matters for fillets, because the ball and
the faces are tangent and tangent surfaces are hard to intersect.

Each section is an expression of the design parameters. The derivatives of volumes and mesh nodes are therefore exact
for the interpolated sections, also with respect to the radius, the distances and the angle.

Where a plane, cylinder, cone, sphere or torus is the exact answer, it is used. Elsewhere the surface is a spline of degree 9
along the edge, with an error below 1e-9 of the size of the solid.

Which distance does a chamfer have?
-----------------------------------

On plane faces there is no doubt. On a curved face the distance could be measured along the face or straight. structCAD
measures it straight, in the plane normal to the edge, as OpenCASCADE does. With two distances, or a distance and an angle, the
two faces play different roles: ``on`` names the faces that carry ``length``. The rule is evaluated again when the model is
rebuilt, so it should describe the faces (a tag, a normal) rather than list them.

Radii that change
-----------------

With ``radius=(r1, r2)`` and ``between=(p1, p2)`` the radius is a linear function of space. All edges of a solid can be
rounded with one such function, corners included, because two fillets that meet see the same radius at the same ball. With three or more
points the radius follows a curve through the given values along one chain of edges. OpenCASCADE defines its laws along
the edge and not at the ball centre, so the two programs give slightly different solids for the same numbers.

Corners
-------

* One filleted edge that ends at a sharp corner is cut off by the third face.
* Two filleted edges and a sharp one: the two blends are continued until they cross.
* Three filleted edges, all convex or all concave: the corner is a part of the ball that touches all three faces. Three
  chamfers end at a plane triangle instead.
* Three filleted edges, one of them concave and two convex, or the reverse: the odd one is made first. Its end is an arc
  that joins the other two smoothly, and they are rolled along it.
* More than three filleted edges: accepted if one ball touches all faces whatever the parameters are, for example at the tip
  of a regular pyramid.

Other corners are refused with a message that says why. Often it helps to round the edges in two calls, or to call
:meth:`structcad.api.Shape.unify` before, which removes edges that divide a plane.

See :doc:`draft` for walls that need a slope before their edges are rounded.
