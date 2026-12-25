Parameters from a target, and control points
============================================

A CAD model has dimensions; a deformed mesh, a scan or a STEP file has none. This page says how to get from one to the other, and how to give a model more
freedom than its dimensions have. The formulas are in the Notes of the functions. The notebook ``fitted_parameters`` does it for a beam with an analysis.

.. list-table::
    :header-rows: 1

    * - Question
      - Function
    * - Which dimensions come closest to this shape?
      - :meth:`structcad.api.Shape.fit`
    * - What remains, and which dimensions does the target not tell?
      - :class:`structcad.fit.Fit`
    * - How do the dimensions change with the results of the analysis?
      - :meth:`structcad.fit.Fit.derivative`
    * - How can the shape change in ways that no dimension describes?
      - :meth:`structcad.api.Shape.free_form`
    * - How do control points move a mesh, or replace the nodes as unknowns?
      - :meth:`structcad.freeform.ControlPoints.matrix`

.. code-block:: python

    fit = part.fit(mesh.field(U), parameters=["L", "h"], bounds={"h": (5, 20)})
    print(fit, fit.undetermined)         # values, remaining distance, what cannot be told apart
    fit.shape.export("fitted.step")

What is compared
----------------

*Nodes with partners.* If the target is a deformed mesh of the part itself, every node knows where it should be. This is the most robust case, as nothing has to be searched.
Sliding along the surface counts as a distance. A shaft that is twisted keeps its form but not its nodes; for the form alone use ``partners=False``.

*Points.* Without partners only the distance to the nearest place of the exact surface counts. Points do not tell where a sheet ends if it reaches beyond them.
Points inside a solid are drawn to the nearest wall, even if they belong to one farther away. Start with a part that is rather too small than too large.

*Two shapes.* The distances are taken from both sides, so this problem is smaller. A STEP file that is read is a shape like any other.

Starts
------

The iteration walks downhill. A hole that starts far from the measured one is not found: it shrinks, or leaves the plate, since both reduce the mean distance.
This shows in the result as a large distance at one place (``largest``, ``largest_at``), as a parameter at its bound, or as a change of the topology. Give bounds, a better start, or a list of starts.

Reading the result
------------------

``rms`` and ``largest`` say how well the parameters can follow. ``residual`` is what they cannot follow. If it has a clear form, the model lacks a parameter; if it looks like noise, the
fit is as good as the data. Only in the second case are the standard deviations ``std`` meaningful.

``undetermined`` lists changes of parameters that cancel each other, for example the position of a part and the length of its neighbour. ``without_influence`` lists parameters that change nothing
the target can see. Both stay near their start values. Fix some of them, or add ``regularization``, which prefers small changes.

Control points
--------------

A box of control points surrounds the part, or a piece of it. Every point of the part follows the points of the box by smooth functions, so faces stay joined and tangent. The displacements of the control points can be numbers,
expressions, or design parameters of their own:

.. code-block:: python

    control = part.control_points((5, 1, 2))            # along x, y, z
    moves = control.variables("q", directions="z")       # new parameters q0_0_0z, ...
    free = part.free_form(control, moves)
    free.fit(mesh.field(U), parameters=["h", "q4_0_0z", "q4_0_1z"])

*Which box.* Without ``origin`` and ``size`` the box follows the part when its parameters change. With numbers it stays in space. For a change of a region only, place the
box around it and let the displacement fade out at its sides with ``fixed``.

*Which degree.* The default gives one polynomial for up to six points and splines with four continuous derivatives beyond. Degree 3 acts more locally, but the surfaces need more knots
to follow it.

*Mesh.* A fit with control points should use a mesh of the part *before* ``free_form``: there the motion is known exactly. On a mesh of the free-form part it is a linear prediction, and a warning
tells how far the nodes are off.

Control points as unknowns
--------------------------

The nodes are linear in the displacements of the control points, :math:`x = X + T q`. An analysis with a few dozen unknowns :math:`q` instead of all nodes is then
:math:`(T^T K T) \, q = T^T f`. The answer is too stiff, never too soft, and improves with more points. Its deformed CAD needs no fit: it is ``part.free_form(control, q)``.

The matrix :math:`K` still belongs to all elements, so the time for it is not saved. It pays when the same :math:`K` is used often, and in optimisation, where smooth changes are wanted anyway. Stresses near holes and corners need the full model.
