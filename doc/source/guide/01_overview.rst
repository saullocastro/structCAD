Overview and workflow
=====================

structCAD builds a shape from design parameters, meshes it, and gives the exact
derivative of the position of every node with respect to every parameter.
This guide explains how each step works, with the equations that are in the
code, and where its limits are. The pages under "Features in depth" do the same for single groups
of operations. The options of a function are in the :doc:`API reference <../api>`, and complete
examples are in the notebooks.

The path from parameters to gradients
-------------------------------------

With the vector of design parameters :math:`p`, a mesh is a function

.. math::
    :label: ov_map

    X = X(p), \qquad X \in \mathbb{R}^{n \times 3}

with a fixed connectivity. A structural analysis gives an objective
:math:`J(X)`, and an optimiser needs

.. math::
    :label: ov_chain

    \frac{\mathrm{d} J}{\mathrm{d} p_k}
    = \sum_{i=1}^{n} \frac{\partial J}{\partial X_i} \cdot
      \frac{\partial X_i}{\partial p_k}

The first factor comes from the finite element program, the second one from
structCAD, either as an array or already multiplied (:doc:`09_gradients`).

.. figure:: fig_overview.png
    :width: 100%

    A plate with a hole: the mesh, the speed of its nodes when the radius
    changes, and the same mesh moved to a larger radius.

.. code-block:: python

    >>> import numpy as np
    >>> import structcad as sc
    >>> m = sc.Model(L=100., W=60., t=8., r=10.)
    >>> plate = m.box(m['L'], m['W'], m['t'])
    >>> hole = m.cylinder(m['r'], m['t'], origin=(m['L']/2, m['W']/2, 0))
    >>> part = plate - hole
    >>> part
    <Shape solids=1 faces=8 edges=18 vertices=12>
    >>> mesh = part.mesh(6.)
    >>> dXdr = mesh.sensitivity('r')
    >>> dXdr.shape == mesh.nodes.shape
    True
    >>> on_hole = np.unique(np.concatenate(
    ...     [mesh.nodes_of(f) for f in part.faces if f.type == 'cylinder']))
    >>> speed = np.linalg.norm(dXdr[on_hole], axis=1)
    >>> bool(np.allclose(speed, 1))
    True

The nodes on the hole move with unit speed when the radius grows, as they
should.

``part.show()`` and ``mesh.show(param='r')`` draw interactive views in a notebook; the
notebook :doc:`../notebooks/export_and_view` has examples.

Objects
-------

:class:`.Model`
    Owns the parameters. Its methods make curves, faces and solids.

:class:`.Shape`
    The result of every operation: solids, *sheets* (faces without a volume), *wires*
    (edges in a row) or points. A shape never changes; an operation returns a new one. A shape remembers the
    operation and the arguments it was made from, its *recipe*.

:class:`.Face`, :class:`.Edge`, :class:`.Vertex`
    Parts of a shape, used to select, tag and measure. A *tag* is a name on faces or
    edges. Operations pass it on, and it becomes a set of nodes in a mesh.

:class:`.FEMesh`
    Nodes, elements, and the map :eq:`ov_map` with its derivatives.

Two ways to change a parameter
------------------------------

``mesh.morph(r=11.)`` evaluates :eq:`ov_map` at other values. The connectivity
stays, so it is what the derivatives describe, and it suits small steps.
``part.rebuild(r=20.)`` replays the recipe in a new model. The faces and edges
are computed again and may be other ones, so a new mesh is needed. An optimiser
normally makes several steps with the first and calls the second when the
elements become poor or the topology changes; see
:doc:`../notebooks/ex_topology_change`.

.. code-block:: python

    >>> X = mesh.morph(r=11.)
    >>> big = part.rebuild(r=20.)
    >>> print('%.6f %.6f' % (big.volume, 8*(100*60 - np.pi*20**2)))
    37946.903509 37946.903509

Units and conventions
---------------------

- Lengths have no unit inside structCAD. A unit is chosen when a file is read
  or written (:doc:`07_import_export`).
- Angles are in radians. ``sc.rad`` converts degrees, also for expressions.
- Derivatives with respect to the parameters are always on the last axis, in
  the order of ``m.names``.

How to read this guide
----------------------

Chapters 2 to 4 describe what a shape is, 5 to 7 how it is made and exchanged, 8 to 10 what is
computed from it, 11 how far the results can be trusted, 12 when another program
is the better choice, and 13 what is not possible. A reader who only wants to build and mesh a part needs 1, 2, 5, 6 and 8.
