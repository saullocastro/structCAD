Parameters and expressions
==========================

Expressions
-----------

Every number that defines geometry can be an expression. ``m['L']`` is one, and so
is everything computed from it with ``+ - * / **`` and with the functions
``sqrt``, ``sin``, ``cos``, ``tan``, ``asin``, ``acos``, ``atan``, ``atan2``, ``sinh``,
``cosh``, ``tanh``, ``asinh``, ``acosh``, ``atanh``, ``exp``, ``log``, ``log10``, ``hypot``,
``minimum`` and ``maximum`` of structCAD, and with ``abs``:

.. code-block:: python

    >>> import structcad as sc
    >>> m = sc.Model(span=6., sweep=20.)
    >>> tip = m['span']*sc.tan(sc.rad(m['sweep']))
    >>> print('%.6f' % float(tip))
    2.183821

The functions of ``math`` return plain numbers. A number does not know where
it came from, so its dependence on the parameters is lost. Use the functions of
structCAD for everything that should move.

A number that cannot be meant, such as a zero direction, a negative radius, ``nan`` or a parameter of
another model, is refused where it is given. The message names the function, the argument and the value. ``rebuild`` holds to the same rule: a size of a primitive that must be positive in the
call must be so for the new values. The height of a cylinder or cone and the vector of an extrusion may be negative in both, which is the other way along the axis.

Internally the expressions are the nodes of a graph. A node is a parameter, a
constant, an operation on other nodes, or a coordinate measured on a shape.
A node only refers to nodes created before it, so one pass through the list
evaluates all of them.

Derivatives by dual numbers
---------------------------

The formulas of the kernel are written for any type of number. With ``double`` they
give values. With dual numbers they also give derivatives. A dual number holds
a value and :math:`N` derivatives,

.. math::
    :label: par_dual

    \hat a = a + \sum_{k=1}^{N} a_k \varepsilon_k, \qquad
    \varepsilon_j \varepsilon_k = 0

and the rules of calculus follow from the arithmetic, for example

.. math::
    :label: par_rules

    \hat a \, \hat b = a b + \sum_k (a_k b + a \, b_k) \varepsilon_k, \qquad
    f(\hat a) = f(a) + f'(a) \sum_k a_k \varepsilon_k

This is forward automatic differentiation [Griewank2008]_. The derivatives are
exact to rounding and there is no step size. structCAD carries :math:`N = 8`
parameters in one pass, so :math:`n_p` parameters need
:math:`\lceil n_p/8 \rceil` passes.

:meth:`structcad.api.Model.gradient` gives these derivatives for any expression, or for several at once, with respect to all parameters, and
:meth:`structcad.api.Model.sensitivity` for the parameters that are named. This is for quantities that are no measure of a shape, such as a mass per length or a constraint of an optimiser:

.. code-block:: python

    >>> tube = sc.Model(r=100., t=2.)
    >>> slenderness = tube['r']/tube['t']
    >>> tube.gradient(slenderness).tolist()
    [0.5, -25.0]
    >>> tube.sensitivity([slenderness, 4*tube['t']], 't').tolist()
    [-25.0, 4.0]

Measured quantities
-------------------

A length that is measured on a shape can be used to define further geometry.
It must then stay an expression. The coordinates of vertices, and of points on
edges with ``edge.expr_at(f)``, are available as such. The distance between two shapes, in
contrast, is a result: it has derivatives (:doc:`../distance`), but it cannot define geometry.

.. code-block:: python

    >>> m = sc.Model(r=1., d=0.3)
    >>> D = m.disk(m['r']) - m.rect(2, 4, origin=(m['d'], -2, 0))
    >>> top = max(D.vertices, key=lambda v: v.point[0] + v.point[1])
    >>> x, y, z = top.expr
    >>> print('%.6f %.6f' % (float(x), float(y)))
    0.300000 0.953939

Here :math:`y = \sqrt{r^2 - d^2}` is not written anywhere. It is the solution of
the equations of the vertex, and its derivative is known
(:doc:`04_topology`). A shape built with such computed coordinates can be meshed
and differentiated, but not yet replayed by :meth:`.Shape.rebuild`, which then
stops with a message.

Recipes and rules
-----------------

:meth:`.Shape.rebuild` repeats every operation with the new values. Faces and
edges then have other numbers, so a selection must be a rule or a tag, not a
list of edges:

.. code-block:: python

    >>> m = sc.Model(h=1., q=.1)
    >>> b = m.box(3., 2., m['h'])
    >>> upright = lambda e: abs(e.tangent[2]) > .99
    >>> b.fillet(m['q'], upright).rebuild(q=.2, h=1.5)
    <Shape solids=1 faces=10 edges=24 vertices=16>
    >>> b.fillet(m['q'], b.edges[:1]).rebuild(q=.2)
    Traceback (most recent call last):
        ...
    ValueError: rebuild: select the edge with a tag or a rule, e.g. lambda f: ..., not as an object of the old model

:meth:`.Face.tag` and :meth:`.Edge.tag` name a single part, and ``rebuild`` finds it again:
the old surface is evaluated for the new values, and the faces of the new shape that lie there
get the tag. :meth:`.Shape.faces_with` and :meth:`.Shape.edges_with` give the parts with a tag. :meth:`.Shape.tag` tags all faces that a rule selects, and
:meth:`.Shape.tag_edges` all edges. These two are operations of the recipe: ``rebuild`` looks at the rule again.

.. code-block:: python

    >>> _ = next(f for f in b.faces if f.centroid[0] > 2.9).tag('load')
    >>> b.rebuild(h=2.).faces_with('load')[0].area
    4.0

``rebuild`` makes one shape in a model of its own. For several shapes and expressions that belong together, make the model with :meth:`structcad.api.Model.at` and
repeat them there with :meth:`structcad.api.Model.carry`. It takes them alone or in lists, dictionaries, named tuples and dataclasses, and new shapes can be built with the results. Other
objects that hold something of the old model are refused, so that nothing keeps the old values in silence:

.. code-block:: python

    >>> m = sc.Model(w=4.)
    >>> part = {'plate': m.rect(m['w'], 2), 'pitch': m['w'] / 4}
    >>> n = m.at(w=6.)
    >>> new = n.carry(part)
    >>> hole = n.face(n.circle(new['pitch'] / 3, (new['pitch'], 1, 0)))
    >>> print('%.6f' % (new['plate'] - hole).area)      # 6 x 2, less a circle with the radius 0.5
    11.214602

Only sizes and positions can be parameters. The number of holes or ribs is an ``int`` of the Python function that makes the part: call the function again for another one.

A rule with a fixed number, such as ``e.midpoint[2] > 0.9``, only holds as long as
the part stays near that size. Relative rules and tags are safer. A rule may also compare with a parameter: while it runs
in a rebuild, ``.value`` is the new value.

.. code-block:: python

    >>> m = sc.Model(h=1.)
    >>> s = m.box(3, 2, m['h']).fillet(.1, lambda e: e.midpoint[2] > m['h'].value - 1e-9)
    >>> len(s.faces), len(s.rebuild(h=5.).faces), m['h'].value
    (10, 10, 1.0)

References
----------

.. [Griewank2008] Griewank, A., Walther, A. (2008). Evaluating Derivatives.
   2nd edition. SIAM. `doi:10.1137/1.9780898717761
   <https://doi.org/10.1137/1.9780898717761>`_
