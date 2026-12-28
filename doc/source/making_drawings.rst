Making drawings
===============

A :class:`structcad.drawing.Drawing` is a set of views of one shape or assembly on one or more sheets. You say what is shown and what is measured. The drawing chooses the scale, the
places of the views, and free places for dimensions and symbols.

.. code-block:: python

    import structcad as sc

    m = sc.Model(L=100.0, d=9.0)
    part = m.box(m["L"], 60, 12).hole(m["d"] / 2, (m["L"] - 20, 15, 12), counterbore=(7.5, 5)).hole(m["d"] / 2, (m["L"] - 20, 45, 12), counterbore=(7.5, 5))

    d = sc.Drawing(part, title="Plate", general="m", material="S355").standard()
    d.views["front"].linear((0, 0, 0), (m["L"], 0, 0))
    d.views["top"].holes()                                  # 2 x diameter 9, counterbore 15, depth 5
    d.export("plate.pdf"); d.export("plate.dxf", associative=True)

Nothing is copied from the model as text. A dimension is an expression of the parameters, a callout reads the faces of the hole, a parts list counts the parts. So a drawing made by the same function
from ``part.rebuild(L=140)`` is the right drawing of the new part. The notebook :doc:`notebooks/ex_bracket_drawing` does this.

A part from a STEP file is drawn in the same way (:doc:`guide/07_import_export`). It has no parameters, so its dimensions are numbers: give points as coordinates, or take vertices, circular edges and holes from the
shape. Tags name faces and not points, so they cannot be ends of a dimension.

Views
-----

.. list-table::
    :widths: 40 60

    * - Principal views in first or third angle, isometric
      - :meth:`~structcad.drawing.Drawing.standard`, :meth:`~structcad.drawing.Drawing.view`
    * - Section; bolts and shafts can stay uncut
      - :meth:`~structcad.drawing.Drawing.section`
    * - Half section, broken-out section
      - :meth:`~structcad.drawing.View.half_section`, :meth:`~structcad.drawing.View.broken_out`
    * - A part of a view at a larger scale
      - :meth:`~structcad.drawing.Drawing.detail`
    * - View along the normal of a slanted face
      - :meth:`~structcad.drawing.Drawing.auxiliary`
    * - Long part with a piece left out
      - :meth:`~structcad.drawing.Drawing.shorten`
    * - Another sheet
      - :meth:`~structcad.drawing.Drawing.new_sheet`

In a shortened view the paper distance is not the distance on the part. The dimensions keep the length of the part, because they are measured on the model.

Centre lines come from the surfaces: a round face seen from the side gives its axis, a full circle gives a cross, and equal holes on a circle around a common centre give the circle.

Dimensions
----------

:meth:`~structcad.drawing.View.linear`, :meth:`~structcad.drawing.View.radius`, :meth:`~structcad.drawing.View.diameter` and :meth:`~structcad.drawing.View.angle` give one dimension.
:meth:`~structcad.drawing.View.chain`, :meth:`~structcad.drawing.View.baseline` and :meth:`~structcad.drawing.View.ordinate` give a row: from point to point, from a common origin with one line each, and
with values at the extension lines. :meth:`~structcad.drawing.View.holes` writes one callout for each kind of hole, with the number of equal ones, and :meth:`~structcad.drawing.View.chamfer` measures a chamfer.
``holes(skip="bore")`` leaves holes out, by a tag, a rule or a list. The holes of a blank from :meth:`~structcad.Shape.unfold` get callouts too.
A thread is a note on a hole, ``hole(h, thread="M10")``: the model has the plain cylinder. Cylinders that :meth:`~structcad.Shape.thread` has marked need no note: the callout of the hole finds the name,
:meth:`~structcad.drawing.View.thread` writes that of a shaft with its length, and a view along the axis shows the thin circle. Bend lines of a blank from :meth:`~structcad.Shape.unfold` are thin lines in the layer ``BEND``.

*Places.* Dimension lines are stacked outside the view, the shorter ones inside. Texts, leaders and symbols are tried at several places. The drawing takes the one that covers the fewest lines and texts, and widens the
space between the views where it is too small. Give ``offset`` or ``at`` to decide yourself.

*Tolerances.* ``tol`` is a number, a pair of deviations, or a class such as ``"H7"``. :attr:`structcad.drawing.Dimension.limits` gives the smallest and largest value that the drawing allows; without an own tolerance they come from
the general class of the drawing. The tables are in :mod:`structcad.tolerance`.

Symbols
-------

* :meth:`~structcad.drawing.View.datum` and :meth:`~structcad.drawing.View.geometric`: letters of datums and frames of geometric tolerances. A frame names only datums that the drawing has.
* :meth:`~structcad.drawing.View.finish`: surface texture. The symbol is the usual one with a parameter such as ``Ra 1.6``.
* :meth:`~structcad.drawing.View.weld`: arrow side on the solid line, other side on the dashed one, as in system A of ISO 2553.
* :meth:`~structcad.drawing.View.balloons` and :meth:`~structcad.drawing.Drawing.parts_list`: numbers of the parts of an assembly and the table that belongs to them.

Whether a tolerance makes sense for a function of the part is your decision. The drawing only checks what it can know, for example that a flatness has no datum.

Files
-----

SVG and PDF have one page or file for each sheet. DXF is release 12. With ``associative=True`` the linear, radial and angular dimensions are DIMENSION objects with their definition points, so a CAD program measures them again when a point is
moved. They are not connected to the faces of the model: DXF has no place for that. To attach a dimension to a face, write it to a STEP file (:doc:`step_annotations`).

Limits
------

* Sections are plane. Stepped and aligned sections are not available.
* A thread seen from the side is a note without thin lines along the shaft; only a view along its axis draws the thin circle.
* A weld symbol is an annotation and adds no bead. To have both, make the seam with :meth:`~structcad.Shape.fillet_weld`, whose ``info["welds"]`` holds the arguments of the symbol (:doc:`welds`).
* Views, dimensions and symbols are chosen by you. There is no automatic dimensioning of a whole part.
* A crowded view can still have a leader that crosses a line; the place with the smallest cost is taken. Use ``at``, a detail or a second sheet.
