Places along a wire, copies, and the side of sheets
===================================================

Frames, ribs and stiffeners are one shape, many times: in a row, or around a skin. Three functions make such models:

* :meth:`structcad.api.Shape.stations` divides a wire into equal lengths and gives points, tangents and normals;
* :meth:`structcad.api.Shape.repeat` puts copies of a shape in a row or at these places;
* :meth:`structcad.api.Shape.orient` turns the normals of sheets to a chosen side.

All lengths are in the unit of the model. None is written into a file by these functions.

Equal lengths
-------------

:meth:`structcad.api.Edge.point_at` divides the *parameter* of a curve. On an ellipse equal steps of the parameter are not equal lengths. ``stations`` measures along the curve:

.. code-block:: python

    >>> import structcad as sc
    >>> m = sc.Model(a=3.0, b=1.0)
    >>> w = m.ellipse(m["a"], m["b"])
    >>> row = w.stations(8)
    >>> length = [row[k + 1].distance.value - row[k].distance.value for k in range(7)]
    >>> print('%.9f %.9f %.9f' % (min(length), max(length), w.length / 8))
    1.670611653 1.670611653 1.670611653

.. list-table::
    :widths: 45 55

    * - ``stations(8)``
      - 8 places, both ends included; around a closed wire the start is taken once
    * - ``stations(10)[1:-1]``
      - the 8 places between the ends
    * - ``stations(5, start=p, end=q)``
      - from ``p`` to ``q``: lengths from the start of the wire, or points on it
    * - ``stations([0.1, 0.5])``
      - fractions of the length
    * - ``stations(spacing=150.0)``
      - every 150, as many as there is room for
    * - ``solid.stations(8, edges="rim")``
      - along edges of a solid or a sheet, by a tag or a rule

A point for ``start`` or ``end`` must lie on the wire for all values of the parameters, so write it with them: ``(m["a"], 0, 0)`` and not ``(3.0, 0, 0)``. For the polar angle :math:`q` on an ellipse the
distance from the centre is :math:`1/\sqrt{(\cos q/a)^2 + (\sin q/b)^2}`. A closed wire can be passed through its start: an ``end`` that is not after ``start`` is reached that way. An open wire is divided
from ``start`` forwards only.

The places move with the parameters, and their derivatives are exact. Let :math:`S(u, p)` be the length of the curve from its start to :math:`u`. The place at the length :math:`l` obeys :math:`S(u, p) = l(p)`, so

.. math::
    :label: stations_rate

    \frac{dx}{dp} = \frac{\partial x}{\partial p} + \frac{x'}{|x'|}\left(\frac{dl}{dp} - \frac{\partial S}{\partial p}\right) .

The last term slides the place along the curve. It is missing if a place is kept at its fraction of the parameter.

The normal
----------

``tangent``, ``normal`` and ``binormal`` = tangent x normal are three unit vectors at right angles.

.. list-table::
    :header-rows: 1
    :widths: 30 35 35

    * - Wire
      - ``normal``
      - ``side``
    * - closed, plane
      - in the plane
      - ``"outside"`` (default), ``"inside"``
    * - open, plane
      - in the plane
      - ``"left"`` (default), ``"right"``, seen against the normal of the plane
    * - on a sheet or a solid, ``face=``
      - normal of the face
      - ``"above"`` (default) along it, ``"below"`` against it
    * - any other, ``up=``
      - part of ``up`` at right angles to the tangent
      -

A straight wire, or one that is not plane, has no normal without ``face`` or ``up``, and this is said when the normal is asked for. Points and tangents exist for every wire.

At a corner of a wire there are two tangents. ``corner="after"`` takes the edge that begins there, ``"before"`` the one that ends there and ``"mean"`` the direction between them. ``Station.turn`` is the angle, 0 where the
wire is smooth. If a place lies in a corner by accident, a warning names the parameter that would move it away.

Copies
------

``shape.repeat(4, (500, 0, 0))`` is the shape and three copies of it. ``shape.repeat(at=row)`` puts one at every station. For this the shape is drawn at the origin:

.. list-table::
    :widths: 20 80

    * - x axis
      - along the tangent, in the direction of the wire
    * - y axis
      - along the normal: away from the skin on the chosen side
    * - z axis
      - along the binormal

So a profile is drawn in the x-y plane as it stands on the wire, and extruded along z. **Look at the binormal before you extrude.** An ellipse or a circle in the x-y plane runs counterclockwise. Its binormal is +z for ``side="inside"`` and -z
for the default ``"outside"``; there the profile has to be extruded by ``(0, 0, -L)`` to go up. The copies are turned and never mirrored. For the mirrored profile draw it mirrored.

``name="rib"`` gives the faces of each copy the tags ``rib0``, ``rib1`` and so on, besides those they have. ``r.sheet("rib3")`` is the fourth copy as a shape of its own, ``r.faces_with("rib3 & web")`` its faces with the tag ``web``.
The sheets and solids come copy after copy, in the order of the stations.

The result is one shape whose copies are not joined, as from :meth:`structcad.api.Model.collect`. Use ``skin.fragment(r)`` for common edges and nodes.

The part between two places
---------------------------

``between`` cuts a wire at two places and gives what lies between them. A place is a station, a length from the start or a point on the wire. On a closed wire the part may run over the first point:

.. code-block:: python

    >>> ring = m.circle(2.0)
    >>> s = ring.stations(8)
    >>> print('%.6f' % (ring.between(s[7], s[1]).length / 3.141592653589793))
    1.000000

``trim`` takes lengths off the ends instead, or stops at another wire. It refuses a cut in a corner, because after a small change of the parameters the cut would be on another edge. ``between`` knows
whether this can happen: if the place stays in the corner for all parameters, the part ends with the edge, and no edge is divided. Otherwise it is refused as well, with the name of the parameter:

.. code-block:: python

    >>> k = sc.Model(w=4.0)
    >>> u = k.polyline([(0, 3, 0), (0, 0, 0), (k["w"], 0, 0), (k["w"], 3, 0)])
    >>> u.between(3.0, 3 + k["w"])                                # the floor of the U
    <Shape solids=0 faces=0 edges=1 vertices=2>
    >>> u.between(3.0, 7.0)
    Traceback (most recent call last):
    ...
    ValueError: between(): the place at the length 7, (4, 0, 0), lies in a joint of the wire only for the present value of the parameter 'w': a small change would divide another edge

The side of a sheet
-------------------

The normal of a sheet decides to which side ``thicken`` and ``offset`` go, on which side a shell with an offset has its material, and where a pressure or a contact acts. It follows from the way in which the sheet was made. ``orient`` chooses it:

.. code-block:: python

    >>> tube = m.circle(2.0).extrude(5)
    >>> outwards = tube.orient(away=((0, 0, 0), (0, 0, 1)))       # an axis: point and direction
    >>> inwards = tube.orient(towards=((0, 0, 0), (0, 0, 1)))
    >>> print('%.6f %.6f' % (outwards.thicken(0.1, "above").volume / 3.141592653589793, inwards.thicken(0.1, "above").volume / 3.141592653589793))
    2.050000 1.950000
    >>> m.rect(1, 1).orient((0, 0, -1)).info["changes"]
    ['1 of 1 faces were turned']

The rule is a direction, or ``away`` or ``towards`` with a point or an axis. A face must look to one side with all its points. If its normal is at right angles to the direction, or passes the right angle, the face has no clear side: the call is refused and names it. There are three ways on:

* ``faces=`` leaves such faces out, or gives them a rule of their own in a second call;
* another direction, e.g. ``(1, 1, 0)`` for the web and the flanges of one profile;
* ``whole=True`` first makes connected faces agree and then decides each connected sheet by the area that looks to the chosen side minus the area that looks away. If both are the same, this is refused as well.

``flip`` turns the normals without a rule, of all faces or of those with a tag: ``tube.flip()``. A mirrored sheet needs it, as ``mirror`` turns the normals: the image of a tube with normals outwards has them inwards.

``heal(orient=True)`` makes neighbours agree, but does not choose the side. Orient a profile before it is repeated: one decision then holds for all copies, as they are turned and not mirrored.

A complete example
------------------

A stiffened oval section: skin, 24 stiffeners at equal lengths along the skin, and three ring frames. It runs as it stands.

.. code-block:: python

    import structcad as sc

    m = sc.Model(a=900.0, b=750.0, L=1200.0, pitch=400.0, h=25.0)
    Z = (0, 0, 1)

    # the skin: an oval tube along z, normals outwards
    oval = m.ellipse(m["a"], m["b"])
    skin = oval.extrude(m["L"]).orient(away=((0, 0, 0), Z)).tag("skin")

    # 24 stiffeners inside the skin: a Z section drawn in the plane of tangent (x) and normal (y), and extruded along the binormal, +z here
    row = oval.stations(24, side="inside")
    section = m.polyline([(15, 0, 0), (0, 0, 0), (0, m["h"], 0), (-15, m["h"], 0)])
    stiffener = section.extrude((0, 0, m["L"])).orient((1, 1, 0))
    stiffeners = stiffener.repeat(at=row, name="stiffener")

    # ring frames, one every pitch
    ring = m.face(oval.offset_wire(-m["h"]), oval.offset_wire(-m["h"] - 60)).translate(0, 0, m["pitch"] / 2)
    frames = ring.orient(Z).repeat(3, (0, 0, m["pitch"]), name="frame")

    model = m.collect(skin, stiffeners, frames)
    assert len(model.faces) == 2 + 24 * 3 + 3 and len(model.faces_with("stiffener7")) == 3

    # the feet lie on the skin, at equal lengths
    assert abs(row[7].distance.value - 7 * oval.length / 24) < 1e-9
    x, y, _ = (float(c) for c in row[7].point)
    assert abs((x / 900) ** 2 + (y / 750) ** 2 - 1) < 1e-12

    # exact derivatives of the nodes, and the same model for a wider section
    mesh = stiffeners.mesh(100.0)
    dX = mesh.sensitivity("a")
    wider = model.rebuild(a=1000.0)
    assert len(wider.faces_with("stiffener7")) == 3 and abs(wider.bbox[1][0] - 1000) < 1e-6

Limits
------

* On ellipses, splines and intersections the curve is represented by polynomials whose last coefficients are below 1e-12, see the notes of :meth:`structcad.api.Shape.stations`. Places on an ellipse agree with its integral to 1e-14 of the size.
* A place that a parameter moves over a corner of the wire has a derivative on each side. :meth:`structcad.mesh.FEMesh.morph` keeps it on its edge, or on the line on which the edge goes on; :meth:`structcad.api.Shape.rebuild` finds the right edge.
* The number of places from a spacing changes in a rebuild, not in a morph.
* The copies are rigid. A profile that shall follow the curvature of the skin is made by :meth:`structcad.api.Model.sweep`.
* ``orient`` looks at a curved face in the points of a triangulation with 0.1 radians between neighbours.
