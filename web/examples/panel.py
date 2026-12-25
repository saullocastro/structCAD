# Stresses around a hole in a large plate that is pulled along x: the solution of Kirsch (1898) at the nodes of a mesh with quadratic elements.
import numpy as np
import structcad as sc

m = sc.Model(r=1.0, L=8.0)
sheet = m.rect(m["L"], m["L"], origin=(-m["L"] / 2, -m["L"] / 2, 0)) - m.disk((0, 0, 0), m["r"])
mesh = sheet.mesh(0.9, element="quad", order=2, sizes={e: 0.35 for e in sheet.edges if e.type != "line"})

x, y, _ = mesh.nodes.T
r, q, a = np.hypot(x, y), np.arctan2(y, x), m["r"].value
E, nu, load = 70e3, 0.33, 100.0
sr = load / 2 * (1 - a**2 / r**2) + load / 2 * (1 - 4 * a**2 / r**2 + 3 * a**4 / r**4) * np.cos(2 * q)
st = load / 2 * (1 + a**2 / r**2) - load / 2 * (1 + 3 * a**4 / r**4) * np.cos(2 * q)
srt = -load / 2 * (1 + 2 * a**2 / r**2 - 3 * a**4 / r**4) * np.sin(2 * q)
sx = sr * np.cos(q)**2 + st * np.sin(q)**2 - 2 * srt * np.sin(q) * np.cos(q)
mises = np.sqrt(sr**2 - sr * st + st**2 + 3 * srt**2)

G, k = E / (2 * (1 + nu)), (3 - nu) / (1 + nu)
ur = load / (8 * G * r) * (r**2 * (k - 1 + 2 * np.cos(2 * q)) + 2 * a**2 * (1 + (k + 1) * np.cos(2 * q) - a**2 / r**2 * np.cos(2 * q)))
ut = load / (8 * G * r) * (-2 * r**2 - 2 * a**2 * (k - 1) - 2 * a**4 / r**2) * np.sin(2 * q)
U = np.c_[ur * np.cos(q) - ut * np.sin(q), ur * np.sin(q) + ut * np.cos(q), 0 * r]

print("largest stress / load:", round(sx.max() / load, 6), "(3 at the hole)")
mesh.show(field=sx, name="stress along x", fields={"von Mises stress": mises}, displacements=U, title="Plate with a hole under tension", units="mm", view="+z", motion=True)
