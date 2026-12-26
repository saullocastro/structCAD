# Cell of a lattice of struts along the axes and the diagonals, with rounded nodes.
# From the notebook show_lattice, which also has the analysis: https://saullocastro.github.io/structCAD/main/notebooks/show_lattice.html
import numpy as np
import structcad as sc

def cell(m):
    """One eighth of the unit cell: a cube with the side 1/2."""
    node, fillet = 0.05 + 1.2*m['a'] + 0.9*m['d'], 0.25*(m['a'] + m['d'])
    parts = [m.cylinder(m['d'], 3**0.5/2, axis=(1, 1, 1))]
    for o, k in ((0.0, 1), (0.5, -1)):
        parts.append(m.sphere(node, center=(o, o, o)))
        parts += [m.cylinder(m['a'], 0.75, origin=(o, o, o), axis=tuple(k*(i == j) for j in range(3))) for i in range(3)]
    size = node.value

    def joint(e):
        """A circle where a strut leaves a sphere, not a seam of the sphere."""
        x = np.array([e.point_at(t) for t in (0.1, 0.5, 0.8)])
        for o in (0.0, 0.5):
            if e.type != 'line' and abs(np.linalg.norm(x - o, axis=1) - size).max() < 1e-6:
                along = abs((x - o) @ np.array([(1, 0, 0), (0, 1, 0), (0, 0, 1), (3**-0.5,)*3]).T)
                return ((np.ptp(along, axis=0) < 1e-6) & (along[0] > 0.5*size)).any()
        return False
    return m.fuse(parts).fillet(fillet, joint) & m.box(0.5, 0.5, 0.5)


eighth = whole = cell(sc.Model(a=0.055, d=0.05))
for axis in range(3):                                              # eight mirrored parts make the cell
    whole = whole + whole.mirror(tuple(float(i == axis) for i in range(3)))
print("relative density %.4f" % (8*eighth.volume))
whole.show(name="Lattice cell", ranges={"a": (0.03, 0.07), "d": (0.03, 0.07)}, colors={"fillet": "#6aabf1"})
