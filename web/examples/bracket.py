# A bracket: base plate, wall, two ribs and holes, joined and rounded.
import structcad as sc

m = sc.Model(a=80.0, h=70.0, t=8.0, r=5.0, s=6.0)
a, h, t, r, s = (m[k] for k in ("a", "h", "t", "r", "s"))
base = m.box(a, a, t).tag("base").tag("color=#8fb3d9")
wall = m.box(a, t, h).tag("wall").tag("color=#8fb3d9")

def rib(x):
    side = m.polygon([(x, t, t), (x, a * 0.8, t), (x, t, h * 0.8)])
    return side.extrude((s, 0, 0)).tag("rib").tag("color=#e0a458")

part = m.fuse([base, wall, rib(a * 0.12), rib(a * 0.88 - s)])
holes = [m.cylinder(r, t, origin=(a / 2 + d, a * 0.6, 0)).tag("bolt hole") for d in (-a / 6, a / 6)]
bore = m.cylinder(2 * r, t, origin=(a / 2, 0, h * 0.65), axis=(0, 1, 0)).tag("bore")
part = part.cut(*holes, bore)

print("mass in g, aluminium:", round(part.volume * 2.7e-3, 1))
part.show(name="Bracket", units="mm", ranges={"a": (60, 120), "h": (50, 110), "t": (4, 14), "r": (2, 7), "s": (3, 12)})
