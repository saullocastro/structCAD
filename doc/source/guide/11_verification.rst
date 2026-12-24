Accuracy and verification
=========================

What accuracy to expect
-----------------------

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Quantity
      - Relative error
    * - Vertices, edges, volumes and derivatives on planes, cylinders, cones, spheres
        and tori
      - rounding, :math:`10^{-16}` to :math:`10^{-12}`
    * - Integrals on faces that need refined panels
      - about :math:`10^{-11}`
    * - Position of general fillets
      - below :math:`10^{-9}` of the size
    * - Sweeps along splines
      - below :math:`10^{-9}` of the length of the path
    * - Edges in STEP files
      - below :math:`10^{-8}` of the length of the edge
    * - Decision whether two things meet
      - :math:`10^{-7}` of the size
    * - Derivatives of nodal positions
      - exact for ``morph``, up to rounding

The volume of a *mesh* differs from that of the shape by the error of the
discretisation, which is much larger (:doc:`08_meshing`).

Kinds of checks
---------------

**Closed formulas** come first, because they depend on no program. Volumes, areas,
inertia and their derivatives of the basic shapes, Steiner's formula for rounded
convex solids and the examples of this guide are of this kind.

**Finite differences** check derivatives. There are two different ones, and each sees
errors that the other cannot see:

.. math::
    :label: ver_fd

    \frac{X(p + h) - X(p - h)}{2h} \;\; \text{from } \mathtt{morph},
    \qquad
    \frac{V(p + h) - V(p - h)}{2h} \;\; \text{from } \mathtt{rebuild}

The first compares ``jacobian`` with the map it belongs to. If a length was taken
as a constant when the shape was built, both agree and both are wrong. The
second repeats the whole recipe and finds such an error. It is applied to 57
recipes that together use every operation, and volume, centroid and second moments
agree to better than :math:`10^{-6}`.

**Other programs** check shapes for which there is no formula: OpenCASCADE (OCCT) 8.0.1
for 79 Booleans, 23 fillets and 142 imported STEP files, Gmsh for meshes, and
Engineering Sketch Pad (ESP) for the velocities of the surface.

.. figure:: fig_esp.png
    :width: 80%

    Largest difference to the sensitivities of ESP 1.30 at its own points: normal
    velocity on faces, velocity across edges, velocity of vertices. ESP used finite
    differences for ``fillet_box`` and ``torus``. For ``sphere``, ``tjunction`` and
    ``torus`` its points lie beside the exact surfaces, by up to
    :math:`7 \cdot 10^{-6}`.

Checking the references
-----------------------

A second program is not the truth. If two results differ, one of them is
wrong, and it need not be the new one. If they agree, they can still share the
same error, for example when both read the same inaccurate file. Gmsh and ESP use
OCCT for their solids, so they cannot confirm it. Therefore every kind of reference
has its own check that uses no CAD kernel:

.. list-table::
    :header-rows: 1
    :widths: 30 70

    * - Reference
      - Independent check
    * - Booleans
      - Rays through the solid. A shape is a rule that says whether a point is
        inside, and the places where a ray can cross its surface are roots of
        polynomials. Each ray is integrated exactly. Three directions on two grids
        give six results, and their spread is the error.
    * - Fillets
      - The volume between the ball and the two surfaces, integrated along the path
        of its centre.
    * - Imported shapes
      - Formulas, or integrals of the curves with the numbers in the file.
    * - Domes made of splines
      - :math:`V = \pi \int r^2 \, \mathrm{d}z` from the control points, with SciPy.

These checks found errors in the references, all with OCCT 8.0.1:

.. list-table::
    :header-rows: 1
    :widths: 70 30

    * - Shape
      - Relative error of OCCT
    * - Volume of an extruded closed spline, faces not divided
      - :math:`4 \cdot 10^{-3}`
    * - Area of an elliptic prism, faces not divided
      - :math:`3 \cdot 10^{-3}`
    * - Box with a round cylinder tangent to it, integral over divided faces
      - 0.35
    * - Fillet at a T-joint with a large radius
      - :math:`5 \cdot 10^{-4}`
    * - Fillet of a drilled shaft
      - :math:`2 \cdot 10^{-5}`
    * - Four free patches of a public IGES file, area
      - :math:`4 \cdot 10^{-6}`

Most of the errors of integration vanish if the faces are divided before, and one
appears only then. OCCT gives no warning in any of these cases. Its IGES writer also
changed the shape in 8 of 284 files. In each of them the numbers in the file
prove it.

structCAD agrees with the independent values to :math:`10^{-7}` or better in all
cases of these tables but one, where the check itself is accurate to
:math:`3 \cdot 10^{-7}` only.

What has no independent check
-----------------------------

- the areas of the Booleans: OCCT and structCAD agree;
- two fillets on faces made of splines, for which the two programs are each
  other's only check;
- one imported impeller, whose area differs from OCCT by :math:`4 \cdot 10^{-5}`; its
  file has gaps of up to 4 µm between the faces;
- smooth lofts against ESP, which puts another spline through the same sections.

A correct volume also does not prove a correct solid. A hollow loft had a wrong
dividing edge inside a face and passed the check of the volume. Its mesh showed the
error.

Checking your own model
-----------------------

1. Compare the volume with a formula, or with a simpler shape that has one.
2. Look at the numbers of solids and faces.
3. Compare the volume of the mesh with that of the shape, at two sizes.
4. Compare the derivative of the volume with rebuilt shapes:

.. code-block:: python

    >>> import structcad as sc
    >>> m = sc.Model(R=1., r=.6, a=.2)
    >>> s = m.cylinder(m['R'], 4., origin=(0, 0, -2)) \
    ...   - m.cylinder(m['r'], 4., origin=(-2, m['a'], 0), axis=(1, 0, 0))
    >>> d = dict(zip(m.names, s.measure()['d_measure']))
    >>> for name, value in m.values.items():
    ...     V = [s.rebuild(**{name: value + h}).volume for h in (1e-4, -1e-4)]
    ...     print(name, abs((V[0] - V[1])/2e-4 - d[name]) < 1e-6)
    R True
    r True
    a True

Where to find the checks
------------------------

The scripts are in the repository: ``tests/``, and under ``verification/`` the folders
``occt``, ``import``, ``exchange``, ``gmsh``, ``esp``, ``gradients`` and ``reference``.
``jobs/run_tests.sh`` runs the tests and the checks that need no other setup.
