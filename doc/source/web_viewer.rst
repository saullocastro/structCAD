Models in the browser
=====================

`Open the viewer <app/index.html>`__. It shows structCAD models, STEP, IGES, glTF and STL files, and runs scripts of the API with their parameters as
sliders. Nothing has to be installed. The page has no server behind it: files stay on the computer, there are no cookies and no trackers.
After the first visit it works without a network. The kernel for scripts, STEP and IGES is loaded when it is needed for the first time, about 19 MB.

The list *Example* has small parts to begin with, `a plate <app/index.html?example=plate>`__, `a bracket <app/index.html?example=bracket>`__, `an assembly <app/index.html?example=hinge>`__ and
`stresses on a mesh <app/index.html?example=panel>`__, and the models of the :doc:`gallery`: `wing box <app/index.html?example=wing_box>`__, `fan blade <app/index.html?example=fan_blade>`__,
`cast bracket <app/index.html?example=cast_bracket>`__, `tank <app/index.html?example=tank>`__, `planetary gearbox <app/index.html?example=gearbox>`__,
`lattice cell <app/index.html?example=lattice>`__ and `rocker arm <app/index.html?example=rocker>`__. They open from files of 4 to 360 kB, without the kernel. A slider moves
the surface to first order; the button *Build the exact shape* below the sliders loads the kernel, and from then on every change builds the shape again. If a shape cannot be built, the
old one stays, with the reason.

The same viewer is behind ``show()`` in notebooks. There is no drawing with the mouse: a model is changed by its parameters or by its script.

Which file to give away
-----------------------

.. list-table::
    :header-rows: 1
    :widths: 16 44 40

    * - File
      - What the viewer shows
      - Remarks
    * - ``.scview``
      - faces, edges, tags, colours, parts, exact values for measuring, parameters with the motion of the surface, meshes with fields, the script
      - written by ``export`` or ``save``; small, opens at once
    * - STEP, IGES
      - exact faces, edges, names, colours, parts, exact distances
      - needs the kernel
    * - glTF (``.glb``)
      - triangles, colours, names of the parts; faces and tags if structCAD wrote the file
      - no pictures on surfaces, no compressed meshes, no animation
    * - STL
      - triangles; smooth regions stand for faces
      - no exact values
    * - ``.py``
      - what the script shows
      - runs only after a click

.. code-block:: python

    >>> import os, tempfile
    >>> import structcad as sc
    >>> from structcad.viewfile import read_scene
    >>> m = sc.Model(L=100.0, r=10.0)
    >>> part = m.box(m['L'], 60, 8) - m.cylinder(m['r'], 8, origin=(m['L'] / 2, 30, 0)).tag('hole')
    >>> name = os.path.join(tempfile.mkdtemp(), 'plate.scview')
    >>> _ = part.export(name, units='mm', ranges={'r': (5, 20)})
    >>> [(p['name'], p['value']) for p in read_scene(name)['params']]
    [('L', 100.0), ('r', 10.0)]

With ``script=`` the source goes into the file, and the viewer can build the shape again for other values. Without it the sliders move
the surface to first order, with the exact derivatives. This is right for small steps and wrong for large ones, and the topology stays the same.

Links
-----

============================  ==========================================================================================
Address                       Opens
============================  ==========================================================================================
``app/?url=https://...``      a file from another server, which must allow this (the header ``Access-Control-Allow-Origin``); files in
                              public repositories on GitHub can be opened
``app/?example=plate``        an example
``app/#s=...``                a script that is contained in the link; *Copy link* makes it
============================  ==========================================================================================

*Copy link* adds the view: direction, zoom, section, hidden parts and values of the parameters. A link to a file on your own computer holds the view
only.

Motion of the surface
---------------------

Choose a parameter under *Arrows for*. The arrows show the velocity of the surface when the parameter grows,

.. math::
    :label: web_velocity

    V_n = \frac{\partial \mathbf{x}}{\partial p} \cdot \mathbf{n}

times the normal :math:`\mathbf{n}`, and the colours show :math:`V_n`: red where the surface moves outwards, blue where it moves inwards.
Only this part changes the shape; the tangential part depends on how the points are followed, and is shown if *Normal part only* is off.
The derivative of a volume is the integral of :math:`V_n` over the surface, so the picture shows where a parameter adds material. Mesh nodes have the
same field, see :doc:`guide/09_gradients`.

Measuring
---------

Lengths, areas, radii, angles and the ends of edges are numbers of the exact geometry, not of the triangles. For two choices the viewer gives the
angle and the distance of planes, lines and axes, which are continued without end. If the kernel holds the model, after a script or a STEP file, it adds
the smallest distance of the two faces or edges themselves (:doc:`distance`). Files of triangles give only the area of the triangles, which is said there.
In large models :func:`structcad.view.show` stops with the numerical integrals after two seconds; the values that are missing are not shown. ``exact=True`` waits
for all of them.

Keys
----

Arrow keys turn, with shift they move; ``+`` and ``-`` zoom, ``0`` fits, ``1`` to ``7`` choose a view, ``Esc`` clears the choice, ``Ctrl+Enter`` runs the script.
With the fingers: one turns, two move and zoom. All faces and edges are also in a list that can be searched and used without a pointer.

Safety
------

Every file is taken for hostile. Sizes, counts and indices are checked before use, names are set as text, and addresses inside a file are never loaded.
A script runs in a worker inside a frame without an origin. The policy of this frame forbids every connection, so a script can reach neither the network
nor the page, stored data or files of the computer. It can use time and memory: *Stop* ends it at once, and it is stopped after two minutes.
Scripts from links or files never start by themselves.

Limits: files of 300 MB, 20 million triangles, scripts of 1 MB. The browser must have WebGL 2; without it the values can still be read from the lists. A million triangles from STL or
glTF are on the screen after one to two seconds. An STL file whose triangles form more than 100 000 smooth regions, such as a scan with noise, is shown as one face.

A new version of the application is loaded beside the old one and used when all of its pages are closed; the page says when one is ready. Files of two versions are never mixed.

Scripts by language models
--------------------------

`structCAD for language models <app/llms.html>`__ is a short description of the API and of its usual mistakes, as text in ``app/llms.txt``. The longer file
``app/llms-full.txt`` holds all classes and methods with their examples, made from the docstrings. Give one of them to a language model, ask for a script, and
paste the script into the viewer. Check the result: measure it, and compare volumes with an estimate.

The file format
---------------

:func:`structcad.viewfile.write_scene` describes the container: a short head, a JSON text and a binary part, compressed with gzip.
:func:`structcad.viewfile.read_scene` reads it back. Every array has its own bytes: readers refuse files whose arrays lie over each other. The JSON text has these entries. Points are divided: :math:`(\mathbf{x} - \mathbf{x}_{mid}) / r` with ``mid`` and ``radius``.

.. list-table::
    :header-rows: 1
    :widths: 18 82

    * - Entry
      - Content
    * - ``version``
      - 1; the reader refuses others
    * - ``mid``, ``radius``
      - centre and radius of the picture, in model units
    * - ``name``, ``note``, ``units``, ``view``
      - texts; ``view`` is ``iso``, ``+x``, ``-x``, ...
    * - ``faces``, ``labels``, ``info``
      - the first ``faces`` labels belong to faces, the others to edges; ``info`` has for each one ``index``, ``type``, ``tags`` and the values of
        :func:`structcad.viewfile.exact_values`, or null
    * - ``layers``
      - list of triangles and lines, see below
    * - ``bodies``, ``parts``
      - ``mid`` and ``closed`` of every shape; ``name``, ``body`` and placement ``at`` (3 rows of 4 numbers) of every use of it
    * - ``params``
      - ``name``, ``value``, ``min``, ``max``
    * - ``nodes``
      - for meshes: ``number`` and coordinates ``x`` (not divided), and the ``value`` of the main field
    * - ``field``, ``fields``
      - main field and further ones: ``name``, ``range``, ``ramp`` (colours); the further ones with their ``value`` per node
    * - ``move``
      - ``scale`` of the displacements at the start
    * - ``script``
      - source in Python

.. list-table:: Entries of a layer
    :header-rows: 1
    :widths: 18 82

    * - Entry
      - Content
    * - ``name``, ``kind``
      - ``kind`` is ``triangles`` or ``lines``
    * - ``x``, ``n``, ``t``
      - points, normals, and the points of each triangle or line
    * - ``count``, ``id``, ``color``
      - triangles or lines of each face or edge, number of the first one in ``labels``, and colours from 0 to 255
    * - ``body``
      - number of the shape
    * - ``d``
      - derivatives of the points for each parameter, divided by ``radius``
    * - ``u``
      - displacements of the nodes, divided by ``radius``
    * - ``cells``
      - elements with ``n`` nodes each, their nodes ``t`` and their ``count`` for each face; quadratic ones are drawn curved
    * - ``field``, ``offset``
      - whether the layer shows the field, and the number of its first node in ``nodes``

An application of your own
--------------------------

The application is a folder of files that any web server can offer:

.. code-block:: text

    python web/build.py out                                      # shows .scview, glTF and STL
    pyodide build . --outdir dist                                # the kernel in WebAssembly, needs pyodide-build and Emscripten
    python web/build.py out --wheel dist/structcad-*.whl         # everything
    python -m http.server -d out

The kernel is the same source as on other computers, on one thread. It is Pyodide [1]_ that runs Python in the browser. Pyodide, numpy and scipy are put into the folder unchanged,
with their licences. The tests of the Python package run with this kernel too (``web/tests/kernel.mjs``).

References
----------
.. [1] The Pyodide development team, *Pyodide*, https://pyodide.org
