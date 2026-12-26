Annotations in STEP files
=========================

A drawing says how accurate a part must be, for a person who reads it. The same information can be attached to the faces of the model, for a program. STEP files of the application protocol AP242 carry it:
dimensions with tolerances, datums, geometric tolerances, notes and materials. It is called PMI, *product and manufacturing information*. A :class:`structcad.pmi.Pmi` holds it.

.. code-block:: python

    import structcad as sc
    from structcad.features import holes
    from structcad.pmi import Pmi

    m = sc.Model(L=100.0, d=10.0)
    part = m.box(m["L"], 60, 12).hole(m["d"] / 2, (20, 30, 12))
    hole = holes(part)[0]

    p = Pmi(part).datum("zmin", "A").datum("xmin", "B")
    p.size(hole, "H7").distance("xmin", hole, basic=True)
    p.tolerance(hole, "position", 0.1, ["A", "B"], diameter=True)
    p.note("remove burrs").material("S355", 7850.0)
    part.export("part.step", pmi=p)

    copy = sc.Model().read_step("part.step")
    copy.info["pmi"].items                                  # the same items, on the faces of the copy
    copy.info["validation"]["error"]                        # volume, area and centroid against those stated in the file

The rules are those of the rest of structCAD. A dimension is measured on the faces, so you name the faces and not the number. ``p.rebuild(d=12)`` gives the annotations of the changed part. What makes no sense is refused:
a distance of planes that are not parallel, a position to a datum that is not defined, a flatness with a datum.

What is written
---------------

The meaning is written, not its picture: a program that reads the file knows that the cylinder has the diameter 10 with the class H7. Text and frames that hang in space beside the model are not written, so a viewer that
shows only such *graphic* annotations shows nothing. The structure of the entities follows the recommended practices of the CAx Interoperability Forum [1]_. In an assembly every part has its own ``Pmi``, ``export(path, pmi=[p, q])``.

Validation properties
---------------------

A file that states its volume, area and centroid can be checked by whoever reads it. They are written together with annotations, or with ``validation=True``. ``read_step`` compares them with the shape that it
built and warns if one differs by more than 1e-4 of its size. The errors are in ``info["validation"]``. If a part is lost, or an edge is read wrongly, this shows it.

What is read
------------

All kinds of items above, also from other programs. Layers and colours become tags, as before. An item that belongs to an edge, a point or a derived axis is kept without its faces, and a warning tells so. ``PmiItem.measured`` measures a dimension on the faces that were
read. It can differ from the stated value: a file may state a rounded number, or the largest distance of two holes and not that of their axes.

Limits
------

* Tolerance zones that are projected, limited to a part of the feature, or have a unit basis are read without this addition.
* Not written: annotations of edges, composite tolerances, datum targets, surface texture as its own entity (it becomes a note), views and graphic annotations.
* A file that holds only triangles is refused.

.. [1] CAx Interoperability Forum, *Recommended Practices for the Representation and Presentation of Product Manufacturing Information (PMI) (AP242)*, version 4.1, 2024.
