Results of an analysis as geometry
==================================

An analysis on a mesh gives a displacement for each node. This page says how to use it on the part: as a function, as a moved mesh, and as a new
shape that can be meshed, cut and exported. The formulas are in the Notes of the functions. A worked example with an analysis is the notebook
:doc:`notebooks/analysis_to_geometry`.

Which function
--------------

.. list-table::
    :header-rows: 1

    * - Question
      - Function
    * - What is the value or the gradient at this point, on this face, on this edge?
      - :meth:`structcad.mesh.FEMesh.field`
    * - How do results come back from a program that lists them by node number?
      - :meth:`structcad.mesh.FEMesh.reorder`
    * - What is the field on a finer mesh?
      - :meth:`structcad.deformed.NodalField.to`
    * - Where are the nodes after the displacement, and are the elements still valid?
      - :meth:`structcad.mesh.FEMesh.deformed`
    * - What is the deformed part as CAD?
      - :meth:`structcad.api.Shape.deformed`
    * - How is a buckling mode used as an imperfection?
      - :meth:`structcad.mesh.FEMesh.imperfection`
    * - Which shape must be built, so that it has the wanted form under load?
      - :func:`structcad.deformed.jig_shape`

.. code-block:: python

    mesh = part.mesh(5.0, order=2)
    U = solve(mesh)                          # your analysis, (n_nodes, 3)
    u = mesh.field(U)
    bent = part.deformed(u, scale=1.0)
    print(bent.info)                         # measured errors
    bent.export("bent.step")

Mesh or shape
-------------

The moved mesh is exact: its nodes are where the analysis put them. It is the right choice for the next step of a nonlinear analysis, for exact
derivatives and for a quick look. The deformed shape is an approximation, but it is free of the mesh: it can get smaller elements, a cut-out or a neighbour, and
other programs can read it.

Why the shape is not exactly the field
--------------------------------------

The displacement of finite elements has a kink at every element boundary. A surface with these kinks would be useless as CAD, so the field is replaced by a
smooth function of space. All faces, edges and corners move with this one function. Therefore the part stays closed, and tangent faces stay tangent.

The price is a small distance from the nodal values, given as ``field_error``. By default it is a thousandth to a hundredth of the largest displacement
that is not linear in the coordinates. Rigid motions and uniform strains are exact.
Smaller tolerances need more control points and, in the end, smaller elements: the function is not allowed to vary faster than the mesh can show.
A stress concentration or a dimple in a large part is expensive, because the control points form a regular grid along the axes of the part.

Two parts that are close to each other get similar displacements. If a slit opens, or two sheets slide on each other, one smooth function cannot follow.
Such a deformation is refused if the distance is more than a fifth of the displacement, unless a tolerance is given. Deform the parts one by one then, each with its own mesh.

What is refused
---------------

A deformation that turns material inside out has no shape. The place is in the message. Two cases are not refused but reported as a warning: a tolerance that
is not reached, and parts that pass through each other. The second test starts with triangles and can miss a small overlap; what it reports was found on the exact faces, or with
finer triangles where one face crosses itself.

The displacements are true positions in space, not only the linear part of a rotation. A linear analysis that turns a part by 30 degrees makes it
longer, and so does the deformed shape.

Design parameters
-----------------

``part.deformed(u)`` stays a function of the design parameters. Two meanings are possible, and the difference matters in an optimisation:

* Without more information the displacement is a fixed function of space. A larger hole is a hole in the same bent plate.
* With ``mesh.field(U, dU)`` the change of the displacements with the parameters is included. The derivatives are then total, and
  ``rebuild`` continues the displacements linearly. After large changes the analysis has to be repeated.

``dU`` has one column for each parameter, which is expensive for many of them. For a function of the moved nodes,
:meth:`structcad.deformed.DeformedMesh.vjp` takes an adjoint solution instead.

``dU`` must be the derivative at the node, which moves with the design, and not at a fixed point in space.

Node numbers
------------

The writers number the nodes in the order of ``mesh.nodes``: from 1 in ``.inp``, ``.bdf`` and ``.msh`` files, from 0 in ``.vtk`` files. Nodes that belong to
no element are left out. :meth:`structcad.mesh.FEMesh.reorder` does the bookkeeping, also for lists that are incomplete or in another order.

Elements with mid-side nodes
----------------------------

Quadratic tetrahedra represent quadratic displacements exactly if their sides are straight. Bricks with 20 nodes do it only if they are parallelepipeds;
other shapes are exact for linear fields. For smooth fields the errors of values and gradients fall with the third and second power of
the element size, with linear elements with the second and first.
