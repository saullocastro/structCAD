"""structCAD side: write STEP and mesh files with the exact measures; read.py checks them with OCCT and Gmsh."""
import collections
import json
import os
import sys
from math import pi
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "python"))
import structcad as sc

out = os.path.join(os.path.dirname(__file__), "out")
m = sc.Model()
B = m.box(4, 3, 1)
S = {
    "box": B, "hole": B - m.cylinder(.5, 1, origin=(2, 1.5, 0)), "cyl": m.cylinder(1, 3, axis=(1, 1, 1)), "cone": m.cone(2, 0, 3), "frustum": m.cone(2, 1, 3),
    "frustum-up": m.cone(1, 2, 3), "sphere": m.sphere(1.3, (1, 2, 3)), "torus": m.torus(3, 1), "T": m.cylinder(1, 6, origin=(0, 0, -3)) + m.cylinder(.6, 3, axis=(1, 0, 0)),
    "cavity": m.box(2, 2, 2) - m.sphere(.5, (1, 1, 1)), "fillet": B.fillet(.2), "chamfer": B.chamfer(.1, lambda e: abs(e.midpoint[2] - 1) < 1e-9),
    "loft": m.loft([m.circle((0, 0, 0), 1), m.circle((0, 0, 2), .6), m.circle((.5, 0, 4), .8)]), "partial": m.rect(1, 1, origin=(2, 0, 0), normal=(0, -1, 0), xdir=(1, 0, 0)).revolve(2.0),
    "ellipse": m.face(m.ellipse((0, 0, 0), 1, 2)).extrude(1), "mirror": (B - m.cone(1, .5, 1, origin=(2, 1.5, 0))).mirror((1, 0, 0)), "sheet": m.rect(4, 2) - m.disk((1, 1, 0), .4),
    "wing": m.loft([m.wire(m.spline([(1, 0, 0), (.5, .09, 0), (.1, .06, 0), (0, 0, 0)]), m.spline([(0, 0, 0), (.1, -.04, 0), (.5, -.05, 0), (1, 0, 0)])),
                    m.wire(m.spline([(1.5, 0, 4), (1.25, .04, 4), (1.05, .03, 4), (1, 0, 4)]), m.spline([(1, 0, 4), (1.05, -.02, 4), (1.25, -.025, 4), (1.5, 0, 4)]))], ruled=True)}
top = lambda z: lambda f: all(abs(e.midpoint[2] - z) < 1e-9 for e in f.edges)
S.update({"shell-box": B.shell(.1, top(1)), "shell-hole": S["hole"].shell(.1, top(1)), "shell-cup": m.cylinder(1, 3).shell(.1, top(3), outward=True),
          "shell-closed-cone": m.cone(2, 0, 3).shell(.1), "shell-fillet": m.box(4, 5, 3).fillet(.5).shell(.1), "shell-torus": m.torus(3, 1).shell(.1),
          "shell-T": (m.cylinder(1, 6, origin=(0, 0, -3)) + m.cylinder(.6, 3, axis=(1, 0, 0))).shell(.1, lambda f: f.type == "plane")})
S.update({"thick-plate": S["sheet"].thicken(.1), "thick-tube": m.circle((0, 0, 0), 1).extrude(3).thicken(.1), "thick-cone": m.polyline([(2, 0, 0), (1, 0, 3)]).revolve().thicken(.1),
          "thick-Z": m.polyline([(0, 0, 0), (2, 0, 0), (3, 1.5, 0), (4, 1.5, 0)]).extrude(3).thicken(.1), "thick-ellipse": m.face(m.ellipse((0, 0, 0), 2, 1)).thicken(.1)})
X, pi = (1, 0, 0), 3.141592653589793
tube = lambda o, r: m.face(m.circle(o, r, normal=X), m.circle(o, r / 2, normal=X))
D = m.wire(m.line((-2, 0, 0), (2, 0, 0)), m.arc((0, 0, 0), 2, 0, pi))
S.update({"sweep-bend": m.sweep(tube((0, 0, 0), .3), m.wire(m.line((0, 0, 0), (2, 0, 0)), m.arc((2, 1, 0), 1, -pi / 2, 0), m.line((3, 1, 0), (3, 3, 0)))),
          "sweep-mitre": m.sweep(tube((0, 0, 0), .2), m.polyline([(0, 0, 0), (3, 0, 0), (4, 2, 1)])), "sweep-frame": m.sweep(m.disk((0, 0, 0), .2, normal=X), m.polyline([(0, 0, 0), (3, 0, 0), (3, 2, 0), (0, 2, 0)], closed=True)),
          "sweep-D-disk": m.sweep(m.disk((-2, 0, 0), .2, normal=X), D), "sweep-D-tube": m.sweep(tube((-2, 0, 0), .2), D),
          "sweep-spline": m.sweep(m.disk((0, 0, 0), .1, normal=X), m.spline([(0, 0, 0), (1, .6, 0), (2, 0, 1), (4, 1, 1)], tangents=((5, 0, 0), (5, 0, 0))))})
bump = m.nurbs_face([[(x, y, 1 if 0 < x < 3 and 0 < y < 3 else 0) for y in range(4)] for x in range(4)])
S.update({"thick-bump": bump.thicken(.1), "thick-bump-hole": (bump - m.cylinder(.5, 4, origin=(1.5, 1.4, -1))).thicken(.1, side="above"),
          "thick-loft": m.loft([m.circle((0, 0, 0), 1), m.circle((0, 0, 1), .7), m.circle((0, 0, 3), 1)], solid=False).thicken(.1),
          "thick-spline": m.spline([(0, 0, 0), (1, .5, 0), (2, 0, 0), (3, 1, 0)]).extrude(2).thicken(.1, side="below"),
          "offset-spline": m.face(m.spline([(0, 0, 0), (2, -.5, 0), (3, 1, 0), (1, 2, 0), (0, 1, 0)], closed=True)).extrude(1).offset(.05),
          "shell-spline": m.face(m.spline([(0, 0, 0), (2, -.5, 0), (3, 1, 0), (1, 2, 0), (0, 1, 0)], closed=True)).extrude(1).shell(.05, top(1)),
          "offset-prism": m.face(m.wire(m.spline([(0, 0, 0), (1, .8, 0), (2, .8, 0), (3, 0, 0)]), m.line((3, 0, 0), (0, 0, 0)))).extrude(1).offset(.05)})
sec = lambda c, x, z, h: m.wire(m.spline([(x + c, h, z), (x + .6 * c, .07, z), (x + .2 * c, .08, z), (x, 0, z)], tangents=((-.6 * c, .1, 0), (0, -.25, 0))),
                                m.spline([(x, 0, z), (x + .2 * c, -.06, z), (x + .6 * c, -.04, z), (x + c, -h, z)], tangents=((0, -.25, 0), (.6 * c, .06, 0))))
S["thick-wing"] = m.loft([sec(1, 0, 0, .01), sec(.9, .1, 1, .01), sec(.6, .4, 3, .01)], solid=False).thicken(.003)
S["shell-wing"] = m.loft([m.wire(sec(*a, .01), m.line((1, -.01, a[2]), (1, .01, a[2]))) for a in ((1, 0, 0), (.9, .1, 1), (.6, .4, 3))]).shell(.002, lambda f: f.type == "plane")
kind = lambda d: "circle" if d["type"] == "ellipse" and d["a"] == d["b"] else {"nurbs": "spline"}.get(d["type"], d["type"])
ref = {}
for k, s in S.items():
    s.export(f"{out}/{k}.step")
    for t in (186, 144, 143):                               # read by roundtrip.py and ../export/occt_iges.py --exchange
        s.export(f"{out}/{k}-{t}.igs", solids=t, sheets=min(t, 144))
    ref[k] = dict(v=s.volume if s.solids else 0, a=s.area, solids=len(s.solids), faces=collections.Counter({"nurbs": "spline"}.get(f.type, f.type) for f in s.faces),
                  edges=collections.Counter(kind(sc._core.curve_data(m._m, e.index)) for e in s.edges))
    if s.solids:
        s.export(f"{out}/{k}.stl", angle=.6 if "wing" in k else .2)
mesh = {}
P = B - m.cylinder(.5, 1, origin=(2, 1.5, 0))
for n, M in {"tet4": P.mesh(.5), "tet10": P.mesh(.5, order=2), "hex8": P.mesh(.5, element="hex"), "hex20": P.mesh(.5, element="hex", order=2), "wedge6": P.mesh(.5, element="wedge"),
             "wedge15": P.mesh(.5, element="wedge", order=2), "tri6": S["sheet"].mesh(.4, order=2), "quad8": S["sheet"].mesh(.4, element="quad", order=2), "quad9": S["sheet"].mesh(.4, element="quad", order=2, centre=True)}.items():
    M.export(f"{out}/{n}.msh")
    M.export(f"{out}/{n}.vtk")
    M.export(f"{out}/{n}.inp")
    if n != "quad9":
        M.export(f"{out}/{n}.bdf")
    mesh[n] = dict(v=M.measure(), n=sum(len(c) for c in M.cells.values()))
json.dump(dict(shapes=ref, meshes=mesh), open(f"{out}/ref.json", "w"))
