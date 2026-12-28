Installation
============

Not on PyPI yet: the first release is planned for January 2027. Until then the commands with ``pip install structcad`` do not work; install the development version, which needs a compiler (below): ``pip install git+https://github.com/saullocastro/structCAD``.

structCAD needs Python 3.10 or newer and NumPy::

    python -m pip install structcad

There are wheels for Linux (x86_64 and ARM, glibc 2.28 or newer, as in RHEL 8, Debian 10 and Ubuntu 20.04), macOS 13.3 or newer (Intel and ARM) and Windows (x86_64).
The kernel chooses the instructions of the processor when it is loaded; none newer than SSE2 is required. Two extras add what single functions use:

.. list-table::
    :widths: 45 55

    * - ``pip install "structcad[structural]"``
      - SciPy, for section properties, directions along edges and matrices of free-form deformation
    * - ``pip install "structcad[pictures]"``
      - Matplotlib and Pillow, for the still pictures of :mod:`structcad.render`

To see whether it works:

.. code-block:: python

    >>> import structcad as sc
    >>> m = sc.Model(L=4.)
    >>> part = m.box(m['L'], 2, 1)
    >>> print('%.6f %.6f' % (part.volume, part.measure()['d_measure'][0]))
    8.000000 2.000000

On other systems, and for the development version, it is built from its source code. This needs a compiler for C++17: GCC 11, a Clang of the same age or,
on Windows, ClangCL. In the folder of the source code::

    python -m pip install ".[test]"
    python -m pytest tests

Another compiler than the default one is chosen with ``CXX=g++-12 python -m pip install .``. On Windows set ``CMAKE_GENERATOR_TOOLSET=ClangCL`` first.
The kernel takes about ten minutes of processor time to compile, and ``pip`` shows nothing meanwhile.
On a Linux that is too old for the ready-made files of the newest NumPy (glibc before 2.28) ``pip`` starts to compile NumPy as well. This keeps it to the last versions with such files::

    python -m pip install --only-binary=numpy,scipy ".[test]"

Python in the folder ``python/`` of the source code finds the package there and not the installed one. It has no kernel until ``jobs/dev_build.sh`` has built one in place, which is
the way for those who change the code. Start Python in another folder otherwise.

Nothing has to be installed to `open a model or run a script in the browser <app/index.html>`__; see :doc:`web_viewer`.

Next: :doc:`guide/01_overview`, or the notebook :doc:`notebooks/ex_first_part`.
