How the documentation is organised
==================================

The documentation of ``structCAD`` is written in four cumulative levels. Each has its own place, so that a reader, or a
tool, can go from what a function does to why it does it without the levels repeating each other.

.. list-table::
    :header-rows: 1

    * - Level
      - Where
      - Content
    * - 1, functional
      - docstrings of the modules, classes, functions and methods, except their ``Notes`` and ``References``; comments in
        the code; docstrings of the tests; the ``README.md``
      - what each resource does: a one-line summary, ``Parameters`` with type, unit, shape and default, ``Returns``,
        ``Raises``, ``See Also``, and short ``Examples``
    * - 2, theory
      - the ``Notes`` and ``References`` of the same docstrings
      - the theory that each resource implements: the equations, the assumptions and limits, the algorithm, and the
        published sources
    * - 3, theory in a larger context
      - the pages of this documentation, under "User guide" and "Features in depth"
      - how the pieces of level 2 fit together, the workflow from the parameters to the gradient, the conventions shared
        by the modules, and advice, with links to the API instead of a repetition of level 2
    * - 4, worked examples
      - the Jupyter notebooks in ``notebooks/`` at the root of the repository, shown here under "Worked examples"
      - complete tasks with stored outputs, compared with reference values

The API pages show levels 1 and 2 together. To find the theory of a function, read its ``Notes``; to find how it fits into
a design task, read the user guide. Two documents for developers complete them: :doc:`project/design` describes the structure of the
kernel, and :doc:`project/coverage` compares its functions with those of OpenCASCADE and lists the limits.


Adding pages
------------

* A page about one feature goes to ``doc/source/<feature>.rst``. It says when to use the feature, how the pieces fit together
  and where the limits are, and leaves the definitions to the ``Notes``. It is added to its group in ``index.rst``. A chapter of the guide
  goes to ``doc/source/guide/`` and into the list of ``index.rst``.
* The limits of a feature stay on its page; :doc:`guide/13_limits` gets one line for each that a user should know before starting.
  The words are those of :doc:`guide/14_terms`.
* Figures are made by ``python doc/figures.py [name ...]``, one function for each. ``doc/render.py`` draws shaded pictures
  of shapes. A page can only show figures that this script makes, except the gallery: ``python doc/gallery.py`` takes its pictures from the
  outputs stored in the showcase notebooks.
* A notebook goes to ``notebooks/`` and is linked by a file ``doc/source/notebooks/<name>.nblink`` with the content
  ``{"path": "../../../notebooks/<name>.ipynb"}``. It compares its results with known values by a function ``compare`` or by ``assert``.
  ``python notebooks/run_all.py <name>`` runs it and stores its outputs; the site shows them and runs nothing.
* A new public function needs a complete docstring. If it implements theory, its name is added to the list ``THEORY`` of
  ``doc/check_docs.py``. A method of ``Model`` or ``Shape`` is also added to its group in ``doc/source/api/``.


Checks
------

The script ``doc/check_docs.py`` checks that every public object has a docstring with a summary, all parameters with their
types, the results, the exceptions raised in its code and, for operations with theory, ``Notes``. It also runs the examples
of the docstrings, and finds methods that the API pages forget. It is a part of the tests, ``tests/test_docs.py``, which also run the examples
on the pages of the guide and of the features. After a change of the kernel, ``python notebooks/run_all.py --check`` compares all notebooks
with their known values. The site is built with warnings as errors, so a broken
link between pages or docstrings is found as well.


The tests
---------

The docstring of each test in ``tests/`` states what it verifies and against what:

* a closed-form solution, e.g. the volume of a torus and its derivatives;
* a property that holds for any input, e.g. that the volumes of the pieces of a cut add up;
* finite differences or a complete rebuild, for derivatives;
* the result of another program, stored with the test.

Larger comparisons with OpenCASCADE, Gmsh and Engineering Sketch Pad are scripts in ``verification/``.
