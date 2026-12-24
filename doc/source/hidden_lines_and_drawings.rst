Hidden lines and drawings
=========================

:meth:`structcad.api.Shape.project` gives the edges and outlines of a part as curves in a drawing plane, divided into visible and hidden pieces.
:class:`structcad.drawing.Drawing` puts such views on a sheet, with sections and dimensions, and writes SVG, PDF and DXF files.

.. code-block:: python

    m = sc.Model(L=80.0, r=6.0)
    part = m.box(m["L"], 40, 20) - m.cylinder(m["r"], 20, origin=(m["L"] / 2, 20, 0))

    p = part.project("iso")
    p.length(visible=False)                      # hidden length
    c = p.select("sharp")[0]
    c.at(0.5), c.gradient(0.5)                   # a point, and its derivatives

    d = sc.Drawing(part, title="Plate").standard()
    d.views["front"].linear((0, 0, 0), (m["L"], 0, 0), along="x")
    d.section(((0, 20, 0), (0, -1, 0)), "A")
    d.save("plate.pdf")

Which lines are drawn
---------------------

* *Sharp* edges, where two faces meet at an angle, and free edges of sheets.
* *Smooth* edges, where two faces are tangent, for example at the start of a fillet. Drawings show them as thin lines if they are visible.
* *Outlines*: the places on a curved face where the line of sight touches it.

Edges inside one surface, such as the two lines along a full cylinder, are left out unless ``seams=True``. If several lines give the same line in the
drawing, only the one nearest to the eye is drawn; the others are marked as *covered*.

The way to the result
---------------------

A point of a surface with the normal :math:`n` lies on an outline if :math:`n \cdot w = 0`, where :math:`w` points to the eye. On cylinders, cones and spheres
these are lines and circles. On a spline surface :math:`n \cdot w`, times a positive factor, is a polynomial in each patch. Its Bernstein
coefficients bound it, so patches without an outline are recognized with certainty. The others are divided until the outline is the graph of a function
in each cell, and its points are then solved for with Newton's method.

A curve can change between visible and hidden only at a few places: at its ends, where its image crosses that of an outline or edge that is nearer to the eye, and
at a *cusp*, where the outline runs along the line of sight. These places are solved for, and one ray to the eye decides about each piece in between.

Derivatives
-----------

Every curve gives the derivatives of its points. At the ends they contain the motion of the end itself. If the edge of a front part
crosses an edge behind it, the crossing point is the solution of two equations in the parameters of both curves, and its derivative follows from them.
Between the ends only the part normal to the curve has a geometric meaning. Outlines slide over the surface when a parameter
changes; this is included. Where a line is touched but not crossed no derivative exists, and the result is NaN.

The value of a dimension is measured on the model, not on paper, and is an expression of the parameters, so
:attr:`structcad.drawing.Dimension.gradient` is exact. A text can be put around the number but cannot replace it.

Sections
--------

:meth:`structcad.api.Shape.section` returns the cut face as a shape, with exact area and derivatives, which can be meshed or extruded.
In a drawing, ``section`` cuts away what is in front of the plane, hatches the cut faces and marks the plane in the other views. The parts of an
assembly are hatched in different directions.

Limits
------

* Solids of an assembly that overlap are reported: the curves in which their surfaces meet are not edges of any part, so they are not drawn.
* Closed outlines and gaps smaller than the tolerance, 1e-7 of the size, can be missed.
* Lengths cannot be measured in perspective views, nor in an isometric view unless they are parallel to the drawing plane.
* There are no centre lines, tolerances, threads, broken-out sections or detail views, and dimension lines are not moved apart by themselves, except those
  on the same side of a view.
* A plane that touches a face along a curve, such as the tilted plane that touches a torus at two points, can be refused by the Boolean operation behind ``section``.
