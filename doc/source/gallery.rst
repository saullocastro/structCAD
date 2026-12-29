Gallery
=======

Complete stories, each from a question to a checked answer: the model, the mesh, the analysis, the derivatives, and what they do not cover. In each notebook
the main numbers are compared with independent values. The solvers are short files next to the notebooks, ``solid_fem.py``, ``shell_fem.py`` and ``plane_fem.py``; all pictures come from
:doc:`api/render`. Short scripts for single machine parts are in :doc:`five_parts`.

Wing box of a transport aircraft
--------------------------------

.. image:: gallery/show_wing_box.webp
    :alt: Wing box of a transport aircraft
    :width: 100%
    :class: dark-light
    :target: notebooks/show_wing_box.html

One sheet model of skins, spars, ribs and stringers gives the mesh, the loads and the exact derivatives for 13 thicknesses and 3 shape parameters; about 20 evaluations are enough where central differences would need several hundred analyses, and a buckling analysis on a new mesh checks the result. :doc:`Read the notebook <notebooks/show_wing_box>`. `Turn the model in the browser <app/index.html?example=wing_box>`__.


Leaned fan blade
----------------

.. image:: gallery/show_fan_blade.webp
    :alt: Leaned fan blade
    :width: 100%
    :class: dark-light
    :target: notebooks/show_fan_blade.html

A blade with a dovetail root leans by about 4 mm, so that centrifugal force balances the gas load: the largest stress of aerofoil and fillet falls by about 40 % with 8 analyses. :doc:`Read the notebook <notebooks/show_fan_blade>`. `Turn the model in the browser <app/index.html?example=fan_blade>`__.


Cast bracket for loads from every direction
-------------------------------------------

.. image:: gallery/show_bracket.webp
    :alt: Cast bracket for loads from every direction
    :width: 100%
    :class: dark-light
    :target: notebooks/show_bracket.html

Drafted ribs and one rolling-ball fillet over 50 edges stay parameters, and an eigenvalue at every point covers all load directions at once: about 13 % lighter, and the largest stress falls from about 200 MPa to 170 MPa, below the allowed 180 MPa; a few percent of it depend on the mesh. :doc:`Read the notebook <notebooks/show_bracket>`. `Turn the model in the browser <app/index.html?example=cast_bracket>`__.


Launcher tank
-------------

.. image:: gallery/show_tank.webp
    :alt: Launcher tank
    :width: 100%
    :class: dark-light
    :target: notebooks/show_tank.html

How flat may the dome be? The best one has the axis ratio 1.475, just beyond the ratio at which its rim comes under compression; a flatter dome buckles from inner pressure. :doc:`Read the notebook <notebooks/show_tank>`. `Turn the model in the browser <app/index.html?example=tank>`__.


Planetary gearbox
-----------------

.. image:: gallery/show_gearbox.webp
    :alt: Planetary gearbox
    :width: 100%
    :class: dark-light
    :target: notebooks/show_gearbox.html

Exact distances between involute teeth, with exact derivatives, give the chain of tolerances of 16 parts; the theory of gears confirms each number. :doc:`Read the notebook <notebooks/show_gearbox>`. `Turn the model in the browser <app/index.html?example=gearbox>`__.


Isotropic lattice
-----------------

.. image:: gallery/show_lattice.webp
    :alt: Isotropic lattice
    :width: 100%
    :class: dark-light
    :target: notebooks/show_lattice.html

Four analyses find the strut radii with which a rounded lattice of 10 % density is equally stiff in all directions. :doc:`Read the notebook <notebooks/show_lattice>`. `Turn the model in the browser <app/index.html?example=lattice>`__.


A part without history
----------------------

.. image:: gallery/show_import.webp
    :alt: A part without history
    :width: 100%
    :class: dark-light
    :target: notebooks/show_import.html

An IGES file of loose surfaces is sewn, simplified, which leaves a ninth of the nodes, given parameters, and made about 30 % lighter. :doc:`Read the notebook <notebooks/show_import>`. `Turn the model in the browser <app/index.html?example=rocker>`__.


Folded avionics tray
--------------------

.. image:: gallery/show_sheet_metal.webp
    :alt: Folded avionics tray
    :width: 100%
    :class: dark-light
    :target: notebooks/show_sheet_metal.html

One sheet with walls, lips, a hem, reliefs and a joggle gives the part, its flat blank and the mesh. Exact derivatives show that 2 mm more bend radius cost 8 g and 1 Hz, and trays built anew confirm it. :doc:`Read the notebook <notebooks/show_sheet_metal>`.


Bolted pipe joint
-----------------

.. image:: gallery/show_bolted_joint.webp
    :alt: Bolted pipe joint
    :width: 100%
    :class: dark-light
    :target: notebooks/show_bolted_joint.html

Nineteen parts with real M16 threads fit together without an overlap. Two exact distances tell how far the bolts can move inwards, which makes the joint 1.3 kg lighter; the flange is meshed with hexahedra. :doc:`Read the notebook <notebooks/show_bolted_joint>`.


Impeller
--------

.. image:: gallery/show_impeller.webp
    :alt: Impeller
    :width: 100%
    :class: dark-light
    :target: notebooks/show_impeller.html

The blades cross the hub fillet and have a fillet of their own. Exact derivatives of the moment of inertia tell how many blades the motor can spin up, and one sector with equal nodes on both sides gives the stresses. :doc:`Read the notebook <notebooks/show_impeller>`.


The lightest lug
----------------

.. image:: gallery/show_design_loop.webp
    :alt: The lightest lug
    :width: 100%
    :class: dark-light
    :target: notebooks/show_design_loop.html

A standard optimiser with exact derivatives takes a lug from 209 to 172 g. A grid of 125 lugs built anew confirms the case of two parameters. :doc:`Read the notebook <notebooks/show_design_loop>`.


Welded bracket
--------------

.. image:: gallery/show_welded_bracket.webp
    :alt: Welded bracket
    :width: 100%
    :class: dark-light
    :target: notebooks/show_welded_bracket.html

Beads with mitred corners, stitches and a butt weld are solids of their own, and the same seam is a line on sheets. The rule of the design code asks for a throat of 3.1 mm; the mesh asks for 3.6 mm on a stiff wall plate and 7 mm on a thin one. :doc:`Read the notebook <notebooks/show_welded_bracket>`.


Gearbox shaft
-------------

.. image:: gallery/show_gearbox_shaft.webp
    :alt: Gearbox shaft
    :width: 100%
    :class: dark-light
    :target: notebooks/show_gearbox_shaft.html

Centre holes, undercuts, a keyway, ring grooves and an involute spline come by the names of their standards. The seven parts go together without an overlap, and exact derivatives give the depth of the hole that balances the rotor in one step. :doc:`Read the notebook <notebooks/show_gearbox_shaft>`.


Cam
---

.. image:: gallery/show_cam.webp
    :alt: Cam
    :width: 100%
    :class: dark-light
    :target: notebooks/show_cam.html

The curvature of a closed spline has no jump, and its exact derivatives for the design points make the smallest radius half as large again in three steps, with the same lift. :doc:`Read the notebook <notebooks/show_cam>`.
