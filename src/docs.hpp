// Documentation of the parts of the kernel that are public in Python: expressions and their functions.
#pragma once
#include <string>
namespace sc {
static const char EXPR_DOC[] = R"doc(Number that depends on the design parameters.

Expressions are parameters, ``model["name"]``, and results of arithmetic with them: ``+``, ``-``, ``*``, ``/``, ``**``, and
the functions of this module such as :func:`structcad.sqrt`. They can be given wherever a dimension, a coordinate or an
angle is expected.

Parameters
----------
x : float
    Value of a constant.

See Also
--------
structcad.api.Model : Parameters.

Notes
-----
An expression is a node of the graph of the operations that made it. The kernel evaluates this graph with dual numbers,
which give the value and the derivatives with respect to the parameters together.

Expressions of two models cannot be combined; this raises a ValueError. They cannot be compared, except by their values,
and ``float(e)`` gives the current value without the dependence on the parameters. An operation outside of its domain,
e.g. the square root of a negative number, gives nan and no error.

Examples
--------
>>> import structcad as sc
>>> m = sc.Model(a=3.0, b=4.0)
>>> c = sc.sqrt(m["a"]**2 + m["b"]**2)
>>> c.value, c.is_constant
(5.0, False)
)doc";
static const char VALUE_DOC[] = R"doc(Value at the current parameters.

Returns
-------
float
    Value.
)doc";
static const char CONST_DOC[] = R"doc(Whether the expression does not depend on parameters.

Returns
-------
bool
    True for a constant.
)doc";
static const char ATAN2_DOC[] = R"doc(atan2(y, x)

Angle of the point (x, y) from the x axis, in radians, from -pi to pi.

Parameters
----------
y, x : float or Expr
    Coordinates.

Returns
-------
Expr
    Result; a constant if both arguments are numbers.
)doc";
static const char HYPOT_DOC[] = R"doc(hypot(x, y)

Square root of the sum of two squares.

Parameters
----------
x, y : float or Expr
    Legs of the right triangle.

Returns
-------
Expr
    Result; a constant if both arguments are numbers.

Notes
-----
There is no derivative where both are zero.
)doc";
static const char MIN_DOC[] = R"doc(minimum(a, b)

The smaller one of two values.

Parameters
----------
a, b : float or Expr
    Values.

Returns
-------
Expr
    Result; a constant if both arguments are numbers.

Notes
-----
At a rebuild and in a moved mesh the choice is made again for the new values. The derivative is that of the argument that is chosen;
where both are equal, that of ``a``, although the derivatives from both sides differ there.
)doc";
static const char MAX_DOC[] = R"doc(maximum(a, b)

The larger one of two values.

Parameters
----------
a, b : float or Expr
    Values.

Returns
-------
Expr
    Result; a constant if both arguments are numbers.

Notes
-----
At a rebuild and in a moved mesh the choice is made again for the new values. The derivative is that of the argument that is chosen;
where both are equal, that of ``a``, although the derivatives from both sides differ there.
)doc";
static std::string fn_doc(const char *name, const char *what, const char *arg) {
  return std::string(name) + "(x)\n\n" + what + ".\n\nParameters\n----------\nx : float or Expr\n    " + arg +
         "\n\nReturns\n-------\nExpr\n    Result; a constant if the argument is a number.\n"; }
}  // namespace sc
