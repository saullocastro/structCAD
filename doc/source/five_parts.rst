Five parts from a drawing
=========================

Short scripts for common parts, each as it follows from the dimensions of a drawing. Every volume is compared with a closed formula, which was written
from the drawing and not from the script.

.. figure:: fig_parts.png
    :width: 100%

    Crankshaft, flanged elbow, threaded nut, machined frame, and girder with a corrugated web.

The theorem of Pappus gives most of the formulas: an area :math:`A` whose centroid moves by the length :math:`s` normal to it covers the volume :math:`A s`. A fillet of
the radius :math:`r` between two walls at a right angle has the area :math:`(1 - \pi/4) r^2`.

Crankshaft
----------

Two webs, two journals and a pin. The fillets where the journals meet the webs decide the fatigue life, so a drawing always gives them. ``e.concave`` selects them all.

.. code-block:: python

    >>> import numpy as np
    >>> import structcad as sc
    >>> m = sc.Model(throw=50., r=2.)
    >>> x = (1, 0, 0)
    >>> z = m['throw']
    >>> web = m.fuse([m.box(14, 40, z, origin=(0, -20, 0)), m.cylinder(20, 14, axis=x), m.cylinder(20, 14, origin=(0, 0, z), axis=x)])
    >>> crank = m.fuse([m.cylinder(15, 25, origin=(-25, 0, 0), axis=x), web, m.cylinder(13, 30, origin=(14, 0, z), axis=x),
    ...                 web.translate(44, 0, 0), m.cylinder(15, 25, origin=(58, 0, 0), axis=x)])
    >>> crank = crank.fillet(m['r'], lambda e: e.concave)

A ring of fillet around a journal of the radius :math:`R` has the volume :math:`2\pi [r^2 (R + r/2) - \pi r^2 (R + r)/4 + r^3/3]`:

.. code-block:: python

    >>> ring = lambda R, r: 2*np.pi*(r**2*(R + r/2) - np.pi*r**2/4*(R + r) + r**3/3)
    >>> V = 2*np.pi*15**2*25 + np.pi*13**2*30 + 2*14*(40*50 + np.pi*20**2) + 2*ring(15, 2) + 2*ring(13, 2)
    >>> bool(abs(crank.volume/V - 1) < 1e-12)
    True

A longer throw only lengthens the webs, so the derivative of the volume is twice the section of a web:

.. code-block:: python

    >>> print('%.6f' % crank.measure()['d_measure'][m.names.index('throw')])
    1120.000000

Flanged elbow
-------------

The tube follows an arc, and its two radii are enough as a section. The flanges stand on its ends, and the bolt holes come last.

.. code-block:: python

    >>> m = sc.Model(R=100., t=5.)
    >>> tube = m.sweep((30, 30 - m['t']), m.arc(m['R'], 0, np.pi/2, (0, 0, 0)))
    >>> y = (0, 1, 0)
    >>> centre = (m['R'], -12, 0)
    >>> flange = m.cylinder(55, 12, origin=centre, axis=y) - m.cylinder(30 - m['t'], 12, origin=centre, axis=y)
    >>> bolts = [m.cylinder(5.5, 12, origin=(m['R'] + 42.5*np.cos(a), -12, 42.5*np.sin(a)), axis=y) for a in np.pi/4 + np.pi/2*np.arange(4)]
    >>> flange = flange.cut(*bolts)
    >>> other = flange.mirror((1, -1, 0))                        # the plane between the two ends
    >>> elbow = m.fuse([tube, flange, other])
    >>> V = np.pi*(30**2 - 25**2)*np.pi/2*100 + 2*12*np.pi*(55**2 - 25**2 - 4*5.5**2)
    >>> bool(abs(elbow.volume/V - 1) < 1e-12)
    True
    >>> safe = elbow.fillet(5, lambda e: e.concave)               # the neck of both flanges
    >>> safe.check()
    []

Threaded nut
------------

An M12 nut with real threads of the pitch 1.75. The groove is a tooth that moves along a helix. It begins and ends outside of the nut, and stands a little into the bore, so
that no faces coincide.

.. code-block:: python

    >>> m = sc.Model(s=19.)
    >>> p, h = 1.75, 10.8
    >>> r1 = 6 - 5/8*p*np.sqrt(3)/2                                # radius of the bore
    >>> width = lambda r: p/8 + 2*(6 - r)*np.tan(np.pi/6)          # of the groove at a radius
    >>> corners = [(m['s']/np.sqrt(3)*np.cos(a), m['s']/np.sqrt(3)*np.sin(a), 0) for a in np.pi/3*np.arange(6)]
    >>> blank = m.polygon(corners).extrude((0, 0, h)) - m.cylinder(r1, h)
    >>> a = r1 - .2
    >>> tooth = m.polygon([(a, 0, -p - width(a)/2), (6, 0, -p - p/16), (6, 0, -p + p/16), (a, 0, -p + width(a)/2)])
    >>> nut = blank - m.sweep(tooth, m.helix(6, pitch=p, turns=8, origin=(0, 0, -p)), frame=(0, 0, 1))

Every plane normal to the axis cuts a thread in the same section, only turned. The volume is therefore that of the groove with the pitch divided out,
:math:`\int 2 \pi r \, w(r)/p \; \mathrm{d}r` for each unit of height:

.. code-block:: python

    >>> r, w = np.polynomial.legendre.leggauss(4)
    >>> r, w = r1 + (6 - r1)*(r + 1)/2, w*(6 - r1)/2
    >>> V = h*(np.sqrt(3)/2*19**2 - np.pi*r1**2 - 2*np.pi/p*np.sum(w*r*width(r)))
    >>> bool(abs(nut.volume/V - 1) < 1e-10)
    True

Machined frame
--------------

Eight pockets in a plate. The cutter leaves a radius of 8 in the corners and of 3 at the floor. Round the tools before the cut: the corners first, then the
edges around the floor, which are smooth by then. One call cuts all pockets.

.. code-block:: python

    >>> m = sc.Model(floor=3., rib=4.)
    >>> a, b, t = (390 - 3*m['rib'])/4, (110 - m['rib'])/2, m['floor']
    >>> pocket = m.box(a, b, 30 - t).fillet(8, lambda e: abs(e.tangent[2]) > .99).fillet(3, 'zmin')
    >>> tools = [pocket.translate(5 + i*(a + m['rib']), 5 + j*(b + m['rib']), t) for i in range(4) for j in range(2)]
    >>> frame = m.box(400, 120, 30).cut(*tools)

At the depth where the floor radius moves the wall inwards by :math:`d`, the section of a pocket is the same outline with the corner radius :math:`8 - d`:

.. code-block:: python

    >>> area = lambda d: (94.5 - 2*d)*(53 - 2*d) - (4 - np.pi)*(8 - d)**2
    >>> q, w = np.polynomial.legendre.leggauss(20)
    >>> q, w = np.pi/4*(q + 1), np.pi/4*w                         # angle along the floor radius
    >>> one = area(0)*24 + np.sum(w*area(3*(1 - np.sin(q)))*3*np.sin(q))
    >>> bool(abs(frame.volume/(400*120*30 - 8*one) - 1) < 1e-12)
    True

In the mesh the small floor radii would get most of the elements, and a warning says so. ``min_size`` keeps them larger. Quadratic elements follow a radius with few of them:

.. code-block:: python

    >>> mesh = frame.mesh(10., order=2, min_size=2.)
    >>> mesh.quality()['tet10']['inverted']
    0

Girder with a corrugated web
----------------------------

The web is a folded sheet, drawn as a line and a thickness. As shells the same line gives sheets with common edges at the flanges.

.. code-block:: python

    >>> m = sc.Model(h=400., t=2.5)
    >>> line = [(0, 25, 0)]
    >>> for x in 240*np.arange(4):
    ...     line += [(x + 70, 25, 0), (x + 120, -25, 0), (x + 190, -25, 0), (x + 240, 25, 0)]
    >>> line = m.polyline(line)
    >>> web = line.thicken(m['t']).extrude((0, 0, m['h']))
    >>> flange = m.box(960, 200, 15, origin=(0, -100, -15))
    >>> girder = m.fuse([web, flange, flange.translate(0, 0, m['h'] + 15)])
    >>> length = 4*(2*70 + 2*np.hypot(50, 50))
    >>> bool(abs(girder.volume/(2*960*200*15 + 400*2.5*length) - 1) < 1e-12)
    True
    >>> plate = m.rect(960, 200, origin=(0, -100, 0))
    >>> shell = m.fragment([line.extrude((0, 0, m['h'])), plate, plate.translate(0, 0, m['h'])])
    >>> mesh = shell.mesh(25., element='quad', order=2)
    >>> print('%.9f' % (mesh.measure()/(400*length + 2*960*200)))
    1.000000000
