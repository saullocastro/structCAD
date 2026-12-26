"""Files of shell meshes with thickness, offset, solids and links; see :meth:`structcad.shellmodel.ShellMesh.export`."""
import os as _os
import numpy as _np
from .io import _GMSH, _GPERM, _VTK

__all__ = []


def write(mesh, path, material):
    """Write a ShellMesh; the extension gives the format."""
    ext = _os.path.splitext(str(path))[1].lower()
    f = {".inp": _abaqus, ".bdf": _nastran, ".nas": _nastran, ".vtk": _vtk, ".msh": _msh}.get(ext)
    if f is None:
        raise ValueError(f"a shell mesh can be written to .inp, .bdf, .nas, .vtk and .msh files, not to {ext or 'a file without extension'}")
    if mesh.links and f in (_vtk, _msh):
        raise ValueError(f"a {ext} file cannot hold the {len(mesh.links)} links of this mesh; use .inp or .bdf, or joints='offset'")
    names = {_abaqus: _INP, _nastran: _BDF}.get(f, _VTK)
    for k in mesh.cells:
        if k not in names:
            raise ValueError(f"{ext} files have no element for {k}")
    text = f(mesh, *([material] if f in (_abaqus, _nastran) else []))
    with open(path, "w") as h:
        h.write(text)
    return path


_INP = {"tri3": "S3", "tri6": "STRI65", "quad4": "S4", "quad8": "S8R", "quad9": "S9R5"}
_BDF = {"tri3": "CTRIA3", "tri6": "CTRIA6", "quad4": "CQUAD4", "quad8": "CQUAD8"}


def _rows(mesh):
    """Elements in order: type, nodes from 1, thickness, offset, solid."""
    return [(k, c + 1, t, e, s) for k in mesh.cells for c, t, e, s in zip(mesh.cells[k], mesh.thickness[k], mesh.offset[k], mesh.solid[k])]


def _abaqus(mesh, material):
    L = ["*HEADING", "structCAD shell model", "*NODE"] + [f"{i + 1}, " + ", ".join("%.12g" % v for v in x) for i, x in enumerate(mesh.nodes)]
    groups, last = {}, None
    for i, (k, c, t, e, s) in enumerate(_rows(mesh)):
        if k != last:
            L.append(f"*ELEMENT, TYPE={_INP[k]}")
            last = k
        L.append(f"{i + 1}, " + ", ".join(map(str, c)))
        t, e = t.mean(), e.mean()
        groups.setdefault(("%.9g" % t, "%.9g" % (-e / t if abs(e) > 1e-9 * t else 0), int(s)), []).append(i + 1)
    for j, ((t, e, s), ids) in enumerate(groups.items()):
        L.append(f"*ELSET, ELSET=WALL{j + 1}_SOLID{s + 1}")
        L += [", ".join(map(str, ids[a:a + 12])) for a in range(0, len(ids), 12)]
        L += [f"*SHELL SECTION, ELSET=WALL{j + 1}_SOLID{s + 1}, MATERIAL=MATERIAL1, OFFSET={e}", f"{t}, 5"]
    L += ["*MATERIAL, NAME=MATERIAL1", "*ELASTIC", "%.9g, %.9g" % tuple(material[:2]), "*DENSITY", "%.9g" % material[2]]
    for q in mesh.link_equations() if mesh.links else ():
        L += ["*EQUATION", str(len(q))]
        t = [f"{n + 1}, {d + 1}, {v:.12g}" for n, d, v in q]
        L += [", ".join(t[a:a + 4]) for a in range(0, len(t), 4)]
    return "\n".join(L) + "\n"


def _real(x):
    """Number of at most 8 characters for the small field format."""
    x = float(x)
    if x == 0:
        return "0."
    best = None
    for p in range(8, 0, -1):
        for s in ("%.*g" % (p, x), "%.*e" % (p - 1, x)):
            if "e" in s:
                a, b = s.split("e")
                s = (a if "." in a else a + ".") + "%+d" % int(b)
            elif "." not in s:
                s += "."
            s = s.replace("0.", ".", 1) if s.startswith("0.") or s.startswith("-0.") else s
            if len(s) <= 8 and (best is None):
                best = s
    return best


def _cards(name, fields):
    """One card in the small field format."""
    L = [fields[i:i + 8] for i in range(0, len(fields), 8)]
    return f"{name:<8}" + "\n        ".join("".join(f"{q:>8}" for q in q_) for q_ in L)


def _nastran(mesh, material):
    num = lambda v: ("%.9E" % v).rjust(16)
    eq = mesh.link_equations() if mesh.links else []
    L = ["$ structCAD shell model; property n is solid n"] + (["MPC = 1"] if eq else []) + ["BEGIN BULK", _cards("MAT1", [1, _real(material[0]), "", _real(material[1]), _real(material[2])])]
    for i, x in enumerate(mesh.nodes):
        L.append(f"{'GRID*':<8}{i + 1:>16}{0:>16}{num(x[0])}{num(x[1])}*\n{'*':<8}{num(x[2])}")
    rows = _rows(mesh)
    for s in sorted({int(q[4]) for q in rows}):
        L.append(_cards("PSHELL", [s + 1, 1, _real(next(q[2].mean() for q in rows if q[4] == s)), 1, "", 1]))
    for i, (k, c, t, e, s) in enumerate(rows):
        z, n = _real(e.mean()) if abs(e.mean()) > 1e-9 * t.mean() else "0.", 3 if k.startswith("tri") else 4
        T = [_real(v) for v in t[:n]]
        head = [i + 1, int(s) + 1, *c]
        head += {"tri3": ["", z, "", "", "", "", *T], "quad4": ["", z, "", "", *T], "tri6": ["", z, *T], "quad8": [*T, "", z]}[k]
        L.append(_cards(_BDF[k], head))
    for q in eq:                                                       # MPC in the large field format: grid, component, coefficient; two terms for each pair of lines
        t = [(n + 1, d + 1, v) for n, d, v in q]
        lines = []
        for a in range(0, len(t), 2):
            p = t[a:a + 2]
            first = f"{'MPC*':<8}{1:>16}" if a == 0 else f"{'*':<8}{'':>16}"
            lines.append(first + f"{p[0][0]:>16}{p[0][1]:>16}{num(p[0][2])}*")
            lines.append(f"{'*':<8}" + (f"{p[1][0]:>16}{p[1][1]:>16}{num(p[1][2])}" + " " * 16 if len(p) > 1 else ""))
        for j in range(1, len(lines) - 1, 2):
            lines[j] += "*"
        L += lines
    return "\n".join(L + ["ENDDATA"]) + "\n"


def _vtk(mesh):
    rows = _rows(mesh)
    L = ["# vtk DataFile Version 3.0", "structCAD shell model", "ASCII", "DATASET UNSTRUCTURED_GRID", f"POINTS {len(mesh.nodes)} double"]
    L += [" ".join("%.12g" % v for v in x) for x in mesh.nodes] + [f"CELLS {len(rows)} {sum(len(q[1]) + 1 for q in rows)}"]
    L += [f"{len(q[1])} " + " ".join(map(str, q[1] - 1)) for q in rows] + [f"CELL_TYPES {len(rows)}"] + [str(_VTK[q[0]]) for q in rows] + [f"CELL_DATA {len(rows)}"]
    for name, v in (("thickness", [q[2].mean() for q in rows]), ("offset", [q[3].mean() for q in rows]), ("solid", [q[4] for q in rows])):
        L += [f"SCALARS {name} double 1", "LOOKUP_TABLE default"] + ["%.12g" % a for a in v]
    return "\n".join(L) + "\n"


def _msh(mesh):
    rows = _rows(mesh)
    solids = sorted({int(q[4]) for q in rows})
    L = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$PhysicalNames", str(len(solids))] + [f'2 {s + 1} "solid{s + 1}"' for s in solids] + ["$EndPhysicalNames", "$Nodes", str(len(mesh.nodes))]
    L += [f"{i + 1} " + " ".join("%.12g" % v for v in x) for i, x in enumerate(mesh.nodes)] + ["$EndNodes", "$Elements", str(len(rows))]
    L += [f"{i + 1} {_GMSH[q[0]]} 2 {q[4] + 1} {q[4] + 1} " + " ".join(map(str, q[1][_GPERM.get(q[0], slice(None))])) for i, q in enumerate(rows)] + ["$EndElements"]
    for name, j in (("thickness", 2), ("offset", 3)):
        L += ["$ElementNodeData", "1", f'"{name}"', "1", "0.0", "3", "0", "1", str(len(rows))]
        L += [f"{i + 1} {len(q[j])} " + " ".join("%.12g" % v for v in q[j][_GPERM.get(q[0], slice(None))]) for i, q in enumerate(rows)] + ["$EndElementNodeData"]
    return "\n".join(L) + "\n"
