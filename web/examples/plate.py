# A plate with a hole. Move the sliders: the shape is built again from this script.
import structcad as sc

m = sc.Model(L=100.0, W=60.0, t=8.0, r=10.0)
plate = m.box(m["L"], m["W"], m["t"])
hole = m.cylinder(m["r"], m["t"], origin=(m["L"] / 2, m["W"] / 2, 0)).tag("hole")
part = plate - hole

# round the outline at the top; the rule selects the edges again after every change
part = part.fillet(2.0, lambda e: e.type == "line" and abs(e.midpoint[2] - m["t"].value) < 1e-9)

print("volume", round(part.volume, 3))
print("its derivatives", dict(zip(m.names, part.measure()["d_measure"].round(3).tolist())))
part.show(name="Plate with a hole", units="mm", ranges={"L": (60, 160), "W": (40, 100), "t": (4, 20), "r": (3, 18)})
