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
      - :func:`structcad.structural.cut_section`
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

A step of the thickness on one side of a plate moves its mid-surface by half the step. The two sheets are parallel and do not meet. By default this is refused; with
``steps="open"`` the sheets stay apart and the analysis has to link them, for instance with rigid elements. For stiffened panels with feet it is simpler to build the
shell model directly with :func:`structcad.structural.stiffened_panel`, which meshes the foot as a part of the skin with an offset.

Stringers that follow a skin
----------------------------

:func:`structcad.structural.rib_spar_grid` makes each stringer as a sheet in a plane, from the skin inwards. Its inner border is a copy
of the line on the skin, moved by the height in this plane and normal to the chord of the line. On a strongly curved skin the height normal to the skin is therefore smaller towards the ends. For a height that changes along the span, give a solid instead of a number. Ribs, spars, skins and stringers
have common edges, and a mesh joins them without further work. Holes in the ribs for the stringers are not made.

Loads that keep the equilibrium
-------------------------------

Consistent loads do the same work as the distributed load for all motions that the elements can represent. Their resultant force and moment are those of the load, for
all types of elements. For quadratic elements some of them point against the pressure, or vanish at the corners. This is right for linear analysis, but contact
and explicit analyses need the lumped loads, whose parts all have the same sign. These keep the force; the moment is kept only for uniform loads and symmetric elements.

A pressure follows the surface. If the shape depends on the parameters, so does the load, and the derivative of the response needs the derivative of the load
as well as that of the stiffness.

Worked example: ``notebooks/structural.ipynb``.
