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
* :class:`structcad.api.Shape`: Booleans, fillets, chamfers, offsets, shells, measures with derivatives, and export;
* :class:`structcad.mesh.FEMesh`: node positions for other parameters, their derivatives, and adjoint products.


User guide
----------

.. The patterns stand for all pages in this folder except api.rst.

.. toctree::
    :maxdepth: 1
    :glob:

    documentation_levels
    guide/*
    [!a]*
    a[!p]*
    ap[!i]*
    project/*


Worked examples
---------------

.. toctree::
    :maxdepth: 1
    :glob:

    notebooks/*


API
---

.. toctree::
    :maxdepth: 2

    api.rst


Installation
------------

From the source code, with a C++17 compiler::

    python -m pip install .

This documentation is built with ``pandoc`` and the packages of ``requirements_doc.txt``::

    python -m pip install -r requirements_doc.txt
    make -C doc html SPHINXOPTS=-W


License
-------

.. literalinclude:: ../../LICENSE


Indices
-------

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
