Installation
============

structCAD is built from its source code. It needs Python 3.10 or newer and a compiler for C++17: GCC 11, a Clang of the same age or,
on Windows, ClangCL. In the folder of the source code::

    python -m pip install .

Another compiler than the default one is chosen with ``CXX=g++-12 python -m pip install .``. On Windows set ``CMAKE_GENERATOR_TOOLSET=ClangCL`` first.
The only package needed is NumPy. On a Linux that is too old for its ready-made files, ``pip`` starts to build NumPy as well; install it with conda before that. Two extras add what single functions use:

.. list-table::
    :widths: 35 65

    * - ``pip install ".[pictures]"``
      - Matplotlib and Pillow, for the still pictures of :mod:`structcad.render`
    * - ``pip install ".[test]"``
      - what ``pytest`` needs to run the tests

To see whether it works:

.. code-block:: python

    >>> import structcad as sc
    >>> m = sc.Model(L=4.)
    >>> part = m.box(m['L'], 2, 1)
    >>> print('%.6f %.6f' % (part.volume, part.measure()['d_measure'][0]))
    8.000000 2.000000

Python in the folder ``python/`` of the source code finds the package there and not the installed one. It has no kernel until ``jobs/dev_build.sh`` has built one in place, which is
the way for those who change the code. Start Python in another folder otherwise.

Nothing has to be installed to `open a model or run a script in the browser <app/index.html>`__; see :doc:`web_viewer`.

Next: :doc:`guide/01_overview`, or the notebook :doc:`notebooks/ex_first_part`.
