Sections, mid-surfaces and stiffened structures
===============================================

A thin-walled structure can be analysed with solids, with shells or with beams. Each needs other data from the same geometry: the solid needs a
mesh, the shell a mid-surface and a thickness, the beam the properties of its section. The functions of :mod:`structcad.structural` derive all of them
from the same parameters, so the models stay consistent when a design changes. The formulas are in the Notes of the functions.

Which function
--------------

.. list-table::
    :header-rows: 1

    * - Task
      - Function
    * - Cut a solid and get the section
      - :meth:`.Shape.section`
    * - Stiffness values of a section for a beam element
      - :func:`structcad.structural.section_properties`
    * - The same for walls given by midlines, much faster
      - :func:`structcad.structural.thin_walled_properties`
    * - Turn a thin-walled solid into sheets, and read the thickness at the nodes
      - :func:`structcad.structural.midsurface`, :func:`structcad.structural.wall_thickness`
    * - Build a stiffened panel as solid, shell or beam model
      - :func:`structcad.structural.stiffened_panel`
    * - Put ribs, spars and stringers into a wing
      - :func:`structcad.structural.rib_spar_grid`
    * - Loads at the nodes, material axes, sets, masses
      - :func:`structcad.structural.nodal_loads`, :func:`structcad.structural.material_directions`, :func:`structcad.structural.mesh_sets`,
        :func:`structcad.structural.mass_properties`

Two kinds of section values
---------------------------

Area, second moments and section moduli are integrals over the known shape, and are exact. The torsion constant, the shear centre, the warping
constant and the shear correction factors need the solution of a differential equation over the section. They come from finite elements and have an error,
which is estimated and returned in ``errors``. For the torsion constant the estimate rests on an upper and a lower bound; for the others it is the change
between two meshes.

The derivatives are exact in another sense: they belong to the computed value, for a mesh that moves with the parameters. An optimiser therefore sees
a function and a derivative that fit together. If a parameter changes much, the section should be computed again with a new mesh.

Shear correction factors have several definitions, which differ by some percent. Those used here follow from the energy of the shear stresses. Compare a
value from a book only with the same definition and the same Poisson's ratio.

How thin is thin
----------------

The thin-walled theory puts all material on the midlines. For a square tube its torsion constant is 4 % below that of the solid section if
the wall is a tenth of the width, and the difference shrinks in proportion to the thickness. The formula of a textbook for a channel or a box is therefore a check of the
model, not a value that the solid section must reach.

What a mid-surface keeps and what it loses
------------------------------------------

The sheets lie halfway between the two sides of every wall and meet in the joints. This has three consequences:

* Where a web meets a flange, the web is extended to the middle of the flange. The sheets overlap there, so a shell model is slightly heavier than the solid.
* Fillets are not represented. Their material can be added as a beam along the joint if it matters.
* The thickness is not a property of the sheet but of its two sides. It is computed at the nodes, for tapered walls too, and it has derivatives.

A step of the thickness on one side of a plate moves its mid-surface by half the step. The two sheets are parallel and do not meet. By default
:func:`structcad.structural.midsurface` refuses this; with ``steps="open"`` the sheets stay apart.

From a solid to a shell model
-----------------------------

:func:`structcad.shellmodel.shell_model` also joins walls whose middles lie at different heights: pads, ply drops, feet of stiffeners, lap joints, and solids that touch. The
user chooses how.

* *Offsets* (the default). All walls of a plate lie on the middle surface of its largest wall. An element has the thickness :math:`t` and the offset :math:`e` of its middle, so its
  sides are at :math:`e \pm t/2`. Neighbours share nodes, and a normal that is straight across the step stays straight, as in the solid.
* *Rigid links.* Every wall keeps its middle. The nodes on the border of one wall follow points of the other like rigid arms. The kinematics are the same as with offsets, but there are
  constraint equations, and in a lap joint of two solids they fill the whole overlap.
* *Strips.* Shell elements stand across the step. This needs neither offsets nor constraints, but the strip bends, and its material is counted in addition.

.. figure:: fig_shells.png
    :width: 100%

    A plate with a pad and a web, and its three shell models. Elements thicker than 4 are orange. With offsets the pad and the plate share one surface; with links and strips each
    wall keeps its own middle.

.. code-block:: python

    >>> import structcad as sc
    >>> from structcad.shellmodel import shell_model
    >>> m = sc.Model(t=3., s=3.)
    >>> part = m.box(90, 60, m['t']) + m.box(34, 60, m['s'], origin=(0, 0, m['t']))
    >>> model = shell_model(part)
    >>> for w in sorted(model.walls, key=lambda w: w['thickness'][0]):
    ...     print('thickness %.6f, offset %.6f' % (w['thickness'][0], abs(w['offset'][0])))
    thickness 3.000000, offset 0.000000
    thickness 6.000000, offset 1.500000
    >>> print(round(model.volume, 6), round(part.volume, 6))
    22320.0 22320.0

Compliance under the own weight, and the first four frequencies, of parts clamped at one end, against quadratic tetrahedra on the same solid (``verification/structural/shell_fe.py``; four-node shells
of structfea; the solids are converged to 0.3 %):

=============================  ==========  ================  =====================
part                           connection  compliance        frequencies
=============================  ==========  ================  =====================
plate with a pad               offsets     +0.3 %            -0.1 to +0.4 %
\                              links       +0.3 %            -0.1 to +0.4 %
\                              strip       +2.5 %            -1.0 to -0.6 %
lap joint                      offsets     +0.3 %            -0.1 to +0.5 %
\                              links       +0.3 %            -0.1 to +0.5 %
\                              strip       +2.6 %            -1.7 to -0.5 %
step to half the thickness     offsets     +0.1 %            0.0 to +0.7 %
\                              strip       +1.5 %            -1.8 to -0.6 %
T stiffener with a foot        offsets     +3.0 %            -0.6 to 0.0 %
\                              links       +2.0 %            -0.6 to 0.0 %
\                              strip       +4.0 %            -1.2 to -0.8 %
Z stiffener with a foot        offsets     +3.2 %            -1.3 to -0.8 %
hat stiffener with feet        offsets     +4.9 %            -4.4 to -2.1 %
three blades                   offsets     +3.8 %            -2.7 to -1.0 %
webs at two places             offsets     +4.1 %            -1.3 to -0.6 %
box beam                       offsets     +2.7 %            -4.6 to -0.5 %
=============================  ==========  ================  =====================

Offsets are recommended: they are as accurate as links, need no constraints, and the elements of a bonded foot and of the skin below it have the same nodes. Where webs meet plates, a shell
model is a little too soft. It has a line where the solid has a corner with a certain width, and in this comparison its own weight is also 1 to 2 % larger.

*How large the error of the volume is.* A web of the thickness :math:`w` that ends on a plate goes on to the sheet of the plate, at the depth :math:`d` below the surface. The volume :math:`w d` for each
unit of length is counted twice. For a T joint without a pad this is :math:`w t / 2`. Two walls that both end in a corner have no error: what the overlap adds, the
missing outer corner takes away. ``ShellModel.joint_volume`` has the sum; where three walls cross, or a web meets sheets at two heights, it is an estimate. Material of fillets is missing.

*What is not thin* is left out, with a warning that names the place, and listed in ``ShellModel.thick``. There is no mixed model of solids and shells yet.

*Checks of every result.* No face of the solid may lie far from all walls, no border of a sheet may lie inside of the solid, the volumes must agree, and solids that touch must be connected in the mesh.
A warning says which of these fails.

Worked example: :doc:`notebooks/ex_solid_to_shell`.

Stringers that follow a skin
----------------------------

:func:`structcad.structural.rib_spar_grid` makes each stringer as a sheet in a plane, from the skin inwards. Its inner border is a copy
of the line on the skin, moved by the height in this plane and normal to the chord of the line. On a strongly curved skin the height normal to the skin is therefore smaller towards the ends. For a height that changes along the span, give a solid instead of a number. Ribs, spars, skins and stringers
have common edges, and a mesh joins them without further work. Holes in the ribs for the stringers are not made.

Sections and plies of the bays
------------------------------

Tag the faces of a bay, ``wing.tag("bay2", lambda f: ...)``: an Abaqus file then has the set of its elements, and a Nastran file its property number (:doc:`guide/07_import_export`).
:func:`structcad.structural.material_directions` gives the axes to which the angles of the plies refer. Limit it to the skin with ``on="skin"`` if the direction is that of the span, which is normal to the ribs.

Loads that keep the equilibrium
-------------------------------

Consistent loads do the same work as the distributed load for all motions that the elements can represent. Their resultant force and moment are those of the load, for
all types of elements. For quadratic elements some of them point against the pressure, or vanish at the corners. This is right for linear analysis, but contact
and explicit analyses need the lumped loads, whose parts all have the same sign. These keep the force; the moment is kept only for uniform loads and symmetric elements.

A pressure follows the surface. If the shape depends on the parameters, so does the load, and the derivative of the response needs the derivative of the load
as well as that of the stiffness.

Worked example: :doc:`notebooks/structural`.
