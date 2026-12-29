API reference
=============

Most work needs only :class:`structcad.api.Model` and :class:`structcad.api.Shape`: meshing, import, export and views are methods of the
models, shapes and meshes. The names of :mod:`structcad.api` are also available from the ``structcad`` namespace: ``structcad.Model`` is
:class:`structcad.api.Model`.

.. list-table::
    :widths: 45 55

    * - Make a curve, a surface or a solid
      - :doc:`api/model`
    * - Cut, round, offset, measure, check or mesh it
      - :doc:`api/shape`
    * - Select and tag its parts
      - :doc:`api/entities`
    * - Divide a wire into equal lengths
      - :doc:`api/stations`
    * - Calculate with parameters
      - :doc:`api/expressions`
    * - Use the mesh and its derivatives
      - :doc:`api/mesh`, :doc:`api/elements`
    * - Get section values, mid-surfaces, panels, loads and masses
      - :doc:`api/structural`
    * - Get a shell model with thickness and offset from a solid
      - :doc:`api/shellmodel`
    * - Get spline patches, trimming and coupling for isogeometric analysis
      - :doc:`api/splines`
    * - Read the answer about a distance, a wall or a defect
      - :doc:`api/near`
    * - Write files
      - :doc:`api/io`, :doc:`api/iges_out`, :doc:`api/gltf`
    * - Place the parts of an assembly
      - :doc:`api/assembly`
    * - Make a drawing, or annotate the model
      - :doc:`api/drawing`, :doc:`api/pmi`, :doc:`api/tolerance`, :doc:`api/features`
    * - Look at a shape or a mesh
      - :doc:`api/view`, :doc:`api/viewfile`, still pictures: :doc:`api/render`
    * - Know how files are read
      - :doc:`api/step_in`, :doc:`api/iges_in`, :doc:`api/mesh_in`

.. automodule:: structcad.api

.. toctree::
    :maxdepth: 1
    :caption: Geometry

    api/model.rst
    api/shape.rst
    api/entities.rst
    api/stations.rst
    api/expressions.rst

.. toctree::
    :maxdepth: 1
    :caption: Meshes and results

    api/mesh.rst
    api/deformed.rst
    api/freeform.rst
    api/fit.rst
    api/elements.rst
    api/near.rst
    api/structural.rst
    api/shellmodel.rst
    api/splines.rst
    api/view.rst
    api/viewfile.rst
    api/render.rst

.. toctree::
    :maxdepth: 1
    :caption: Files

    api/io.rst
    api/iges_out.rst
    api/gltf.rst
    api/tess.rst
    api/step_in.rst
    api/iges_in.rst
    api/mesh_in.rst
    api/reshape.rst

.. toctree::
    :maxdepth: 1
    :caption: Assemblies, drawings and annotations

    api/assembly.rst
    api/drawing.rst
    api/pmi.rst
    api/tolerance.rst
    api/features.rst
    api/paper.rst

Conventions
-----------

* Lengths have no unit. Angles are in radians, see :func:`structcad.api.rad`.
* Points and vectors are sequences of three numbers or expressions. Directions need not have unit length.
* A dimension described as ``float or Expr`` can be a number or an expression of the parameters. Derivatives exist only
  with respect to what is given as an expression.
* Arrays of derivatives have the parameters on their last axis, in the order of :attr:`structcad.api.Model.names`.
* Invalid input raises a ``ValueError``. An operation that fails inside the kernel raises a ``RuntimeError``.
