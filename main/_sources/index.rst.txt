structCAD
=========

``structCAD`` is a Python package for structural engineers who change a design many times: by hand, in a study, or with an optimiser. You describe a part with
parameters. structCAD builds the exact solid or sheet, meshes it with finite elements, and gives the exact derivative of every node position, volume, inertia
and distance with respect to every parameter.

.. figure:: fig_start.png
    :width: 100%

    A bracket, its mesh, and how fast each node moves when the wall gets higher.

.. code-block:: python

    import structcad as sc

    m = sc.Model(L=100.0, W=60.0, t=8.0, r=10.0)
    plate = m.box(m["L"], m["W"], m["t"])
    hole = m.cylinder(m["r"], m["t"], origin=(m["L"] / 2, m["W"] / 2, 0))
    part = plate - hole

    mesh = part.mesh(5.0, order=2)    # quadratic tetrahedra
    dX = mesh.sensitivity("r")        # derivative of the nodes, (n_nodes, 3)
    X = mesh.morph(r=11.0)            # moved nodes, same connectivity
    big = part.rebuild(r=20.0)        # the same recipe, new topology

What it is made for
-------------------

- **Derivatives without a step size**, through Booleans, fillets, lofts and intersections, also as adjoint products with a cost that does not grow with the number of
  parameters (:doc:`guide/09_gradients`). OpenCASCADE itself gives no derivatives.
- **Geometry and mesh from one source.** Tags become sets of nodes, stiffened panels get common nodes, and solids, mid-surfaces and sections come from the same parameters
  (:doc:`structural`).
- **Checked results.** Volumes, derivatives and meshes are compared with formulas and with other programs, and the references are checked as well (:doc:`guide/11_verification`).
- **Speed.** In 164 of 171 test cases that both solve correctly structCAD is faster than OpenCASCADE, in the other 7 the times differ by less than 10 % (:doc:`guide/speed_opencascade`, which says how the cases were chosen).

What it does not do
-------------------

It has no finite element solver and no editing with the mouse, meshes of hexahedra need parts that can be swept, and some corners and offsets are refused.
:doc:`guide/13_limits` names the limits, :doc:`project/coverage` goes through them operation by operation.

Where to begin
--------------

1. :doc:`installation`, or `the viewer in the browser <app/index.html>`__, which needs none.
2. The notebook :doc:`notebooks/ex_first_part`: a part from its parameters to its gradient.
3. The user guide in its order. The :doc:`gallery` shows complete designs, :doc:`five_parts` short scripts, :doc:`guide/14_terms` explains the words, and the :doc:`api` lists every function.


User guide
----------

.. toctree::
    :maxdepth: 1

    installation
    guide/01_overview
    guide/02_parameters
    guide/03_geometry
    guide/04_topology
    guide/05_booleans
    guide/06_features
    guide/07_import_export
    guide/08_meshing
    guide/08_special_meshes
    guide/09_gradients
    guide/10_mass_properties
    guide/11_verification
    guide/12_occt
    guide/speed_opencascade
    guide/speed_tables
    guide/13_limits
    guide/14_terms


Features in depth
-----------------

.. A page that is in no list stops the build, so a new one cannot be forgotten.

.. toctree::
    :maxdepth: 1
    :caption: Shapes

    sweeps_lofts_features
    curves_fill
    stations
    blends
    draft
    offset
    nearly_touching
    distance

.. toctree::
    :maxdepth: 1
    :caption: Structures and analysis

    structural
    deformed
    fit_and_free_form
    splines

.. toctree::
    :maxdepth: 1
    :caption: Assemblies, drawings and files

    placing_parts
    hidden_lines_and_drawings
    making_drawings
    step_annotations
    export
    mesh_import
    web_viewer


Worked examples
---------------

.. The first group is in the order of learning; the pattern adds new notebooks by themselves.

.. toctree::
    :maxdepth: 1
    :glob:

    gallery
    five_parts
    sheet_metal_and_details
    welds
    notebooks/ex_first_part
    notebooks/ex_meshes
    notebooks/ex_quads_and_hexahedra
    notebooks/ex_gradients
    notebooks/ex_solid_to_shell
    notebooks/ex_topology_change
    notebooks/ex_optimal_hole
    notebooks/ex_wing_box
    notebooks/ex_stiffened_panel
    notebooks/ex_import_export
    notebooks/*


API
---

.. toctree::
    :maxdepth: 2

    api.rst


About
-----

.. toctree::
    :maxdepth: 1

    documentation_levels
    project/coverage
    project/design


Authors
-------

- Claude (Anthropic): methodology, implementation
- Saullo G. P. Castro (Delft University of Technology): conceptualisation, requirements definition


License
-------

.. literalinclude:: ../../LICENSE


Indices
-------

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
