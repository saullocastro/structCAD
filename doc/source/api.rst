API reference
=============

The names of :mod:`structcad.api` are also available from the ``structcad`` namespace: ``structcad.Model`` is
:class:`structcad.api.Model`. Most work needs only this module: meshing, import and export are methods of the shapes, models
and meshes.

.. toctree::
    :maxdepth: 2

    api/expressions.rst
    api/api.rst
    api/mesh.rst
    api/elements.rst
    api/structural.rst
    api/io.rst
    api/step_in.rst
    api/iges_in.rst

Conventions
-----------

* Lengths have no unit. Angles are in radians, see :func:`structcad.api.rad`.
* Points and vectors are sequences of three numbers or expressions. Directions need not have unit length.
* A dimension described as ``float or Expr`` can be a number or an expression of the parameters. Derivatives exist only
  with respect to what is given as an expression.
* Arrays of derivatives have the parameters on their last axis, in the order of :attr:`structcad.api.Model.names`.
* Invalid input raises a ``ValueError``. An operation that fails inside the kernel raises a ``RuntimeError``.
