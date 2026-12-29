Sheet metal, threads and standard details
=========================================

Drawings name many shapes by a word and a size: a bend R2, a thread M10, a keyway for a shaft of 40. The functions of this page make them. All numbers can be
expressions, and the results are ordinary shapes with exact derivatives.

Bent parts
----------

:meth:`~structcad.Shape.flange` bends up a strip at straight edges, of a sheet or of a plate with thickness. The bend goes towards the face to which the chosen edge belongs, so
the edges of the upper face of a box give a tray:

>>> import math
>>> import structcad as sc
>>> m = sc.Model(t=1.5, r=2.0, h=30.0)
>>> plate = m.box(200, 120, m["t"])
>>> tray = plate.flange("zmax", m["h"], m["r"], inside=True, gap=0.5)
>>> [round(float(b - a), 9) for a, b in zip(*tray.bbox)]
[200.0, 120.0, 30.0]

- `length` is the outer height, as a drawing gives it, and ``inside=True`` keeps the outer size of the plate. Without it the flange is added outside of the edge.
- Where two flanges meet, `gap` closes the corner: both end at the plane that divides it. Without `gap` they end with their edges and leave the corner open.
- A sheet without a thickness has the gap of its middle surface, and :meth:`~structcad.Shape.thicken` makes it narrower. With ``flange(..., gap=0.4, thickness=1.2)`` the gap is that of the
  metal, once the sheet is thickened by 1.2. Where parts of a sheet are nearer to each other than the thickness, `thicken` joins them, or refuses with the place.
- `relief` cuts notches at the ends of a bend, and `trim` makes the flange shorter than its edge, at a closed corner too.
- The free edges have the tag ``"tip"``, so lips are one more call: ``tray.flange("tip", 10, 2, gap=0.5)``. The outer edge of the thickness is ``"tip_outside"``; it bends the other way.
- Two tags select the edges between their faces: ``"zmax & ymax"`` is the upper edge at one side of a box.
- A hem is a flange of 180 degrees, measured as its flat part.

>>> hemmed = m.box(100, 40, 1).flange("zmax & ymax", 8, 0.2, sc.rad(180), measure="flat")
>>> round(hemmed.volume / 100 - 40 - 8 - math.pi * 0.7, 9)
0.0

:meth:`~structcad.Shape.unfold` lays the part flat. A bend by the angle :math:`\theta` with the inner radius :math:`R` takes :math:`\theta (R + k t)` of the blank, where `neutral`,
the factor :math:`k`, says which fibre keeps its length. The blank is divided along the bend lines:

>>> blank = tray.unfold(neutral=0.42)
>>> len(blank.edges_with("bend")), [round(sc.rad(1) ** -1 * q["angle"].value, 6) for q in blank.info["bends"]] in ([90.0] * 4, [-90.0] * 4)
(4, True)
>>> q = blank.info["bends"][0]
>>> round(q["allowance"].value - math.pi / 2 * (2 + 0.42 * 1.5), 9)
0.0

It works on any part of plane faces and cylinders, also on one from a file. Refused are tubes and closed rings of bends, sharp folds, varying thickness and blanks that would overlap, with the place.
A washer is a plate. The end of a tube has the same shape, so the smaller of the two thicknesses decides which of them a part is; `face` names the plane face where this is not what you want.

:meth:`~structcad.Shape.joggle` moves a part to the side behind a short step. The section stays the same, so the volume does too. For a constant thickness across the slope make
the step in the sheet and thicken it:

>>> strap = m.rect(100, 20).joggle((0, 0, 2), 12, 3, origin=(40, 0, 0), axis=(1, 0, 0))
>>> solid = strap.thicken(2)
>>> round(solid.volume / (2 * strap.area) - 1, 9), round(strap.unfold().area - strap.area, 9)
(0.0, 0.0)

Threads
-------

:meth:`~structcad.Shape.thread` takes the name of a metric thread. By default it only marks the cylinder: the faces get the tags ``"thread"`` and ``"thread=M10"``, and drawings write the name into the
callout of the hole. With ``real=True`` the groove is cut, with a run-out before a shoulder or the bottom of a hole. Its section stays in the plane of the axis, so every plane normal to the axis cuts the
thread in the same section, only turned. The volume of a thread from end to end is the area of this section times the length:

>>> P, R = 1.5, 5.0
>>> depth = 5 / 16 * math.sqrt(3) * P
>>> a, b = P / 8, 7 * P / 16                                    # half widths of the groove at the bottom and at the surface
>>> pts = [(R - depth, -a), (R - depth, a), (R, b), (R, -b)]
>>> S = abs(sum((p[0] * q[1] - q[0] * p[1]) * (p[0] + q[0]) for p, q in zip(pts, pts[1:] + pts[:1]))) / 6
>>> rod = m.cylinder(R, 15).thread("side", "M10", real=True)
>>> round(rod.volume / (15 * math.pi * (R**2 - 2 * S / P)) - 1, 8)
0.0

Real flanks make many small elements. Mark the thread for a mesh, unless the flanks are the question.

Keyways, grooves for rings, centre holes, undercuts, bolt circles, slots
------------------------------------------------------------------------

- :meth:`~structcad.Shape.keyway`: the width and depth of DIN 6885-1 follow from the diameter. A round end that touches the end of the shaft is refused.
- :meth:`~structcad.Shape.ring_groove`: retaining rings of DIN 471 and DIN 472 by name, others by width and depth. ``at`` is a point beside the groove; it also says which part of a bore is meant when other grooves divide it.
- :meth:`~structcad.Shape.oring_groove`: static O-rings by their number in AS568, in a shaft, a bore or a face. A ring that would be loose or stretched too far is refused, and the message names those that fit.
- :meth:`~structcad.Shape.undercut`: forms E and F of DIN 509 at a shoulder, by the diameter or by name.
- :meth:`~structcad.Shape.center_hole`: forms A, B and R of ISO 6411, as ``"B4"``.
- :meth:`~structcad.Shape.bolt_circle`: clearance holes of ISO 273 by the name of the bolt.
- :meth:`~structcad.Model.involute_spline`: the cross-section of a splined shaft or of the hole in its hub, DIN 5480 and ISO 4156 by name.
- :meth:`~structcad.Model.slot`: a sheet with round ends, for the tool of a cut.

>>> shaft = m.cylinder(20, 100).keyway("side", 50).ring_groove("side", (0, 0, 92), "DIN 471")
>>> flange = m.cylinder(55, 10).bolt_circle(6, 40, "M10", center=(0, 0, 10))
>>> shaft.check(), flange.check()
([], [])

A turned shaft with a ground seat, held between centres, with a groove for an O-ring:

>>> seat = lambda f: f.type == "cylinder" and f.centroid[2] > 10
>>> turned = m.cylinder(20, 60) + m.cylinder(30, 20, origin=(0, 0, -20))
>>> turned = turned.oring_groove(seat, "AS568-219", (20, 0, 45)).undercut(lambda e: e.concave and e.midpoint[2] == 0, "F")
>>> turned = turned.center_hole("B4", (0, 0, 60)).center_hole("B4", (0, 0, -20), axis=(0, 0, 1))
>>> turned.check(), len(turned.faces_with("undercut")) > 0
([], True)

A splined shaft and its hub, with a clearance of 0.1 mm on the pitch circle. The flanks are parallel curves, so the distance is the same all along them:

>>> spline = dict(teeth=14, module=2.0, diameter=30.0)                    # "W30x2x14"
>>> inner = m.involute_spline(**spline, allowance=0.1).extrude(25)
>>> hub = m.cylinder(24, 25) - m.involute_spline(**spline, internal=True).extrude(25)
>>> flanks = lambda f: f.type == "nurbs"
>>> round(inner.sheet(flanks).distance(hub.sheet(flanks)).value / (0.05 * math.cos(math.pi / 6)), 6)
1.0

Parts that only touch
---------------------

A union of parts that touch along a line or in a point only gives a warning with the place: no force goes through such a contact, and the solid has no thickness there.
`fragment` and assemblies are silent, as separate parts are meant there.
