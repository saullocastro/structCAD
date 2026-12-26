structCAD: parametric, differentiable CAD and meshing
=====================================================

``structCAD`` builds solids and sheets from design parameters, meshes them with finite elements, and gives the exact
derivative of every node position with respect to every parameter. The kernel is written in C++17, the interface in
Python.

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

The main resources are:

* :class:`structcad.api.Model`: parameters, curves, faces, primitives, extrusions, lofts, sweeps, and import of STEP and
  IGES files;
* :class:`structcad.api.Shape`: Booleans, fillets, chamfers, offsets, shells, distances, measures with derivatives, export and
  views;
* :class:`structcad.mesh.FEMesh`: node positions for other parameters, their derivatives, and adjoint products.

Start with the :doc:`guide/01_overview`, or run the notebook :doc:`notebooks/ex_first_part`.
Without installing anything, `open a model or run a script in the browser <app/index.html>`__; :doc:`web_viewer` describes how.


See the :doc:`gallery` for what can be done with it.


User guide
----------

.. toctree::
    :maxdepth: 1

    guide/01_overview
    guide/02_parameters
    guide/03_geometry
    guide/04_topology
    guide/05_booleans
    guide/06_features
    guide/07_import_export
    guide/08_meshing
    guide/09_gradients
    guide/10_mass_properties
    guide/11_verification
    guide/12_occt
    guide/speed_opencascade


Features in depth
-----------------

.. The pattern adds pages of new features by themselves, except those that begin with a, d or i.

.. toctree::
    :maxdepth: 1
    :glob:

    sweeps_lofts_features
    blends
    draft
    curves_fill
    distance
    export
    web_viewer
    deformed
    [!adi]*


Worked examples
---------------

.. The first group is in the order of learning; the pattern adds new notebooks by themselves.

.. toctree::
    :maxdepth: 1
    :glob:

    gallery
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


Installation
------------

From the source code, with Python 3.10 or newer and GCC 11, Clang or, on Windows, ClangCL::

    python -m pip install .

Another compiler than the default one is chosen with ``CXX=g++-12 python -m pip install .``. The only package needed is NumPy; the
pictures of :mod:`structcad.render` also need Matplotlib and Pillow, ``pip install ".[pictures]"``.

This documentation is built with ``pandoc`` and the packages of ``requirements_doc.txt``::

    python -m pip install -r requirements_doc.txt
    make -C doc html SPHINXOPTS=-W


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
