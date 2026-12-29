Weld seams
==========

A seam is a part of its own: it has a size, it carries the force from one plate to the next, and it is checked apart from them. The functions of this page add seams to parts that stay separate, so
keep the parts together with :meth:`~structcad.Model.collect` or :meth:`~structcad.Model.fragment`, not with a union.

Fillet welds
------------

:meth:`~structcad.Shape.fillet_weld` fills the inner corners between the parts. The size is the throat :math:`a` or the leg :math:`z`. Where two beads meet at a corner of a web they end in a mitre,
and round a tube the bead closes. The inner corners within one part, as along a square tube, get none. If a web leans, the leg below it differs from those at its sides for the same throat; the beads meet all the same.

>>> import structcad as sc
>>> m = sc.Model(a=4.0)
>>> plates = m.collect(m.box(200, 80, 10), m.box(120, 8, 60, origin=(40, 36, 10)))
>>> joint = plates.fillet_weld(throat=m["a"])
>>> z = 4 * 2**0.5
>>> len(joint.solids), round((joint.volume - plates.volume) / (z**2 * (120 + 8) + 4 * z**3 / 3), 9)
(3, 1.0)

All solids share their faces, so :meth:`~structcad.Shape.mesh` gives one mesh with common nodes, and the nodes move with the throat as with any other parameter. The faces of the beads have the tag
``"weld"``:

>>> bead = [s for s in joint.solids if all("weld" in f.tags for f in s.faces)]
>>> len(bead), joint.mesh(10.0).sensitivity("a").shape[1]
(1, 3)

An interrupted seam has pieces of a `length` with a `pitch` from middle to middle. They lie in the middle of the edge, or one of them beside the point `at`; edges in one line count as one:

>>> stitched = plates.fillet_weld(lambda e: abs(e.tangent[0]) > 0.9, throat=4, length=20, pitch=50)
>>> seam = stitched.info["welds"][0]
>>> seam["pieces"], float(seam["length"]), float(seam["area"]), seam["symbol"]["length"]
(6, 120.0, 480.0, '3x20(30)')

Seams of different sizes are added one after the other; ``info["welds"]`` lists all of them. If the angle between the surfaces changes along the edge, as where one tube meets another, only the leg can
be constant, and the throat is refused.

Butt welds
----------

:meth:`~structcad.Shape.butt_weld` cuts the ends of two plates or tubes to a groove and fills it. The edge says where, and from which side:

>>> ends = m.collect(m.box(100, 50, 10), m.box(100, 50, 10, origin=(102, 0, 0)))
>>> upper = lambda e: e.midpoint == (100, 25, 10)
>>> [round(ends.butt_weld(upper, k, root=2, **w).solids[-1].volume, 3) for k, w in (("V", {}), ("X", {}), ("HV", dict(towards=(1, 0, 0))))]
[2847.521, 1923.76, 3771.281]

Models of sheets
----------------

In a model of sheets the plates have no surfaces between which a bead fits. :meth:`~structcad.Shape.weld_line` gives the line of the seam with its throat, and :attr:`~structcad.Shape.inertia` of this
line what a check by hand needs. Two seams of 100 mm, 60 mm apart, under a force of 10 kN with a lever of 80 mm in their plane:

>>> lap = m.rect(100, 60)
>>> line = lap.weld_line(lambda e: abs(e.tangent[0]) > 0.9, throat=4)
>>> J = line.inertia[2, 2]                                  # polar second moment of the line
>>> round(float(J) / (2 * (100**3 / 12 + 100 * 30**2)), 9)
1.0
>>> F, M, x, y = 10e3, 10e3 * 80, 50, 30                                    # at the end of a seam
>>> tau = ((M / J * y / 4)**2 + (F / (4 * line.length) + M / J * x / 4)**2)**0.5
>>> round(float(tau), 2)
44.82

A mesh of ``sheets.fragment(line)`` has nodes at the ends of all pieces.

In drawings
-----------

``info["welds"][i]["symbol"]`` holds the arguments of :meth:`structcad.drawing.Drawing.weld`: ``view.weld(edge, **seam["symbol"])``.

The notebook :doc:`notebooks/show_welded_bracket` compares the check by a line with a mesh of the beads.

What is left out: excess metal, penetration, seams with concave or convex faces, U and J grooves, pieces along curves other than lines and circles, and butt welds between ends that are not equal or not
plane. The parts of a fillet weld are also joined where they touch, as all solids that share a face.
