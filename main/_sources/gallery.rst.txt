Gallery
=======

Complete stories, each from a question to a checked answer: the model, the mesh, the analysis, the derivatives, and what they do not cover. In each notebook
the main numbers are compared with independent values. The solvers are short files next to the notebooks, ``solid_fem.py`` and ``shell_fem.py``; all pictures come from
:doc:`api/render`. Short scripts for single machine parts are in :doc:`five_parts`.

Wing box of a transport aircraft
--------------------------------

.. image:: gallery/show_wing_box.webp
    :alt: Wing box of a transport aircraft
    :width: 100%
    :class: dark-light
    :target: notebooks/show_wing_box.html

One sheet model of skins, spars, ribs and stringers gives the mesh, the loads and the exact derivatives for 13 thicknesses and 3 shape parameters; 16 evaluations replace about 500, and the result is checked by an independent buckling analysis. :doc:`Read the notebook <notebooks/show_wing_box>`. `Turn the model in the browser <app/index.html?example=wing_box>`__.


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

Drafted ribs and one rolling-ball fillet over 50 edges stay parameters, and an eigenvalue at every point covers all load directions at once: 14 % lighter, and the largest stress falls from about 200 MPa to the allowed 180 MPa, within the few percent that depend on the mesh. :doc:`Read the notebook <notebooks/show_bracket>`. `Turn the model in the browser <app/index.html?example=cast_bracket>`__.


Launcher tank
-------------

.. image:: gallery/show_tank.webp
    :alt: Launcher tank
    :width: 100%
    :class: dark-light
    :target: notebooks/show_tank.html

How flat may the dome be? The best one has the axis ratio 1.47, just beyond the ratio at which its rim comes under compression; a flatter dome buckles from inner pressure. :doc:`Read the notebook <notebooks/show_tank>`. `Turn the model in the browser <app/index.html?example=tank>`__.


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

An IGES file of loose surfaces is sewn, simplified from 224 000 to 16 000 nodes, given parameters, and made 32 % lighter. :doc:`Read the notebook <notebooks/show_import>`. `Turn the model in the browser <app/index.html?example=rocker>`__.
