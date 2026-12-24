Sweeps, lofts and features
==========================

Three groups of operations make bodies that are more than an extrusion or a revolution. A *sweep* moves one section along a path. A *loft*
joins given sections. A *feature* (hole, rib, groove, extrusion up to a face) changes a body. All record a recipe, so
``rebuild`` repeats them with other parameters, and all numbers may be expressions of the parameters, so volumes and meshes have exact
derivatives.

Which one to use
----------------

* The section keeps its shape, or only turns and scales: ``Model.sweep``. Its volume can be checked with Pappus' rule: area times length of
  the path, if the section is perpendicular to the path and its centroid lies on it.
* The section changes from one given shape to another: ``Model.loft``. If the way between them matters, give a ``spine``.
* The end of an extrusion depends on another body: ``Shape.extrude_to`` for one face, ``Shape.until`` for a whole body.

The frame of a sweep
--------------------

A path fixes the tangent of the section but not its rotation about the tangent. ``frame`` makes this choice.

================  ====================================================  =======================================
``frame``         rotation about the tangent                            typical use
================  ====================================================  =======================================
``"minimal"``     none                                                  pipes, cables, stiffeners
``"frenet"``      follows the curvature vector                          helical springs
``(x, y, z)``     this direction stays in the plane of the section      ramps, rails, stringers that stay upright
``"fixed"``       the section is only translated                        ruled mouldings
``guide=wire``    towards a second wire                                 ducts and fairings between two curves
================  ====================================================  =======================================

With the upright and the fixed frame the section is in general not perpendicular to the path, so the volume is smaller than area times
length. The Frenet frame does not exist where the path is straight; this is refused, not smoothed.

A closed path in space does not bring the minimal frame back to its start. The angle that is missing is a property of the path.
``twist="close"`` distributes it over the length.

Kinks
-----

At a kink the two parts are extended until they meet (``corners="mitre"``), the outer side is revolved about the kink (``"round"``), or the path is
rounded first (``bend=radius``). Next to a curve the mitre is not a plane. If the path also leaves the plane of the kink, the corners of
a section on one side do not meet those on the other. Then only sections without corners, such as pipes, have a common edge; others
are refused.

Correspondence in a loft
------------------------

A loft joins the points at the same place of all sections, so the place of the first point matters. Sections with the same number of
edges are joined edge by edge. Otherwise corners are carried over at equal fractions of the length. Other programs use other rules, so
volumes of the same sections can differ between programs by a percent.

At its ends a smooth loft can leave tangent to neighbouring faces. This removes the crease that would otherwise concentrate stress there.

Limits
------

* Sweeps along splines and laws of twist or scale are interpolated to 1e-11 of the path length, not exact.
* A loft that ends in a point off its axis has a pole. Quadratic tetrahedra next to it can be inverted; the mesh reports them. Cones on their axis do
  not have this problem.
* Ribs and grooves follow planar profiles. For others, fuse or subtract a sweep.

The docstrings of the functions give the equations and sources. ``notebooks/sweeps_lofts_features.ipynb`` compares examples with known volumes.
