"""What is put on paper: lines, arcs, Bezier curves, texts and symbols in millimetres, and the SVG, PDF and DXF files made of them.

This module knows nothing of shapes. :mod:`structcad.drawing` makes the primitives, which are tuples ``(layer, kind, ..)``:

- ``line p q``, ``path (n, 4, 2)`` with cubic Bezier pieces, ``fill points``;
- ``arc centre radius a0 a1``, counterclockwise;
- ``text point height angle anchor string``;
- ``group primitives meta``: a dimension with what a DXF file has to know to measure it again.

It also has the parts that need geometry in the plane: cutting primitives along an outline, and finding out what covers a text.
"""
import math
import os
import re
import zlib
import numpy as np

__all__ = ["write_files"]

# layer: (line width, dashes, AutoCAD colour)
LAYERS = dict(VISIBLE=(0.5, (), 7), OUTLINE=(0.5, (), 7), SMOOTH=(0.18, (), 8), HIDDEN=(0.25, (3, 1.5), 8), BEND=(0.25, (), 3), THREAD=(0.25, (), 7), HATCH=(0.18, (), 8), DIMENSION=(0.18, (), 5),
              CENTER=(0.18, (8, 1.5, 1, 1.5), 1), CUTTING=(0.35, (8, 1.5, 1, 1.5), 1), BREAK=(0.18, (), 8), OTHERSIDE=(0.18, (2, 1), 5), SHEET=(0.35, (), 7))
TEXT = 3.5                                                         # height of capitals
CAP = 0.718                                                        # the same as a fraction of the size of the font Helvetica
# advance widths of Helvetica, characters 32 to 126, in thousandths
WIDTHS = [int(x) for x in ("278 278 355 556 556 889 667 191 333 333 389 584 278 333 278 278 556 556 556 556 556 556 556 556 556 556 278 278 584 584 584 556 1015 "
          "667 667 722 722 667 611 778 722 278 500 667 556 833 722 778 667 778 722 667 611 722 667 944 667 667 611 278 278 278 469 556 333 556 556 500 556 556 278 "
          "556 556 222 222 500 222 833 556 556 556 556 333 500 278 556 500 722 500 500 500 334 260 334 584").split()]


def _width(text, h=TEXT):
    return h / CAP * sum(WIDTHS[ord(c) - 32] if 32 <= ord(c) < 127 else {"\xb0": 400, "\xd8": 778, "\xb1": 584, "\xd7": 584, "\xb5": 556, "\xb7": 278}.get(c, 600) for c in text) / 1000


def _flat(B, n=8):
    """Points along Bezier pieces."""
    t = np.linspace(0, 1, n + 1)[1:]
    return np.concatenate([B[:1, 0], np.einsum("ik,nij->nkj", np.stack([(1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t ** 3]), B).reshape(-1, 2)])


def _moved(prims, d):
    r = []
    for layer, kind, *a in prims:
        if kind == "group":
            a = [_moved(a[0], d), dict(a[1], at=[p + d for p in a[1]["at"]])]
        else:
            a = [a[0] + d, a[1] + d] if kind == "line" else [a[0] + d, *a[1:]]
        r.append((layer, kind, *a))
    return r


def _plain(prims):
    """The primitives with those of the groups in place of the groups."""
    if not any(p[1] == "group" for p in prims):
        return prims
    return [q for p in prims for q in (p[2] if p[1] == "group" else (p,))]


def _corners(p, h, t, anchor, text):
    """Four corners of a text."""
    w, u, v = _width(text, h), np.array([math.cos(t), math.sin(t)]), np.array([-math.sin(t), math.cos(t)])
    x0 = p - u * w * dict(start=0, middle=0.5, end=1)[anchor]
    return np.array([x0, x0 + u * w, x0 + u * w + v * h, x0 + v * h])


def _extent(prims):
    """Box around primitives; that of an arc is the box of its circle."""
    q = [np.zeros((0, 2))]
    for _, kind, *a in _plain(prims):
        q.append(np.array([a[0] - a[1], a[0] + a[1]]) if kind == "arc" else _corners(*a) if kind == "text" else np.reshape(a, (-1, 2)))
    q = np.concatenate(q)
    return q.min(0), q.max(0)


def _write(path, prims, lo, hi):
    return write_files(path, [(prims, lo, hi)])


def write_files(path, sheets, associative=False, digits=2):
    """Write sheets to one file or, if the format holds a single one, to several.

    Parameters
    ----------
    path : str
        File; the extension ``.svg``, ``.pdf`` or ``.dxf`` gives the format.
    sheets : list of tuple
        ``(primitives, lower left corner, upper right corner)`` for each sheet.
    associative : bool, default False
        DXF: dimensions as such, and not as lines and texts.
    digits : int, default 2
        DXF: decimals of dimensions that a program measures again.

    Returns
    -------
    str or list of str
        The path; a list of them for several sheets as SVG or DXF, which get ``-1``, ``-2`` .. at the end of their names.

    Raises
    ------
    ValueError
        If the extension is unknown, or `associative` is asked for in another format than DXF.
    """
    root, ext = os.path.splitext(str(path))
    ext = ext.lower()
    if ext not in (".svg", ".pdf", ".dxf"):
        raise ValueError(f"{path}: drawings are written as .svg, .pdf or .dxf")
    if associative and ext != ".dxf":
        raise ValueError(f"{path}: only DXF files hold dimensions as such")
    if ext == ".pdf":
        files = {str(path): _pdf([(_plain(p), a, b) for p, a, b in sheets])}
    else:
        names = [str(path)] if len(sheets) == 1 else [f"{root}-{i + 1}{os.path.splitext(str(path))[1]}" for i in range(len(sheets))]
        files = {n: _svg(_plain(p), a, b).encode() if ext == ".svg" else _dxf(p if associative else _plain(p), a, b, digits).encode("cp1252") for n, (p, a, b) in zip(names, sheets)}
    for n, data in files.items():
        with open(n, "wb") as f:
            f.write(data)
    return next(iter(files)) if len(files) == 1 else list(files)


def _arc_path(c, r, a0, a1):
    n = max(1, math.ceil((a1 - a0) / (math.pi / 4) - 1e-9))        # cubic pieces of 45 degrees: 4e-6 of the radius
    a = np.linspace(a0, a1, n + 1)
    P, T = c + r * np.stack([np.cos(a), np.sin(a)], 1), r * 4 / 3 * math.tan((a1 - a0) / n / 4) * np.stack([-np.sin(a), np.cos(a)], 1)
    return np.stack([P[:-1], P[:-1] + T[:-1], P[1:] - T[1:], P[1:]], 1)


def _svg(prims, lo, hi):
    f = "{:.4f}".format
    w, h = hi - lo
    esc = lambda t: t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    pt = lambda p: f"{f(p[0] - lo[0])} {f(hi[1] - p[1])}"
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{f(w)}mm" height="{f(h)}mm" viewBox="0 0 {f(w)} {f(h)}">', f'<rect width="{f(w)}" height="{f(h)}" fill="white"/>']
    for name, (width, dash, _) in LAYERS.items():
        mine = [p[1:] for p in prims if p[0] == name]
        if not mine:
            continue
        out.append(f'<g id="{name}" fill="none" stroke="black" stroke-width="{width}" stroke-linecap="round" stroke-linejoin="round"' + (f' stroke-dasharray="{" ".join(map(str, dash))}"' if dash else "") + ">")
        for kind, *a in mine:
            if kind == "text":
                (x, y), size, t, anchor, text = a
                x, y = f(x - lo[0]), f(hi[1] - y)
                out.append(f'<text x="{x}" y="{y}" font-family="Helvetica, Arial, sans-serif" font-size="{f(size / CAP)}" text-anchor="{anchor}" fill="black" stroke="none"'
                           + (f' transform="rotate({f(-math.degrees(t))} {x} {y})"' if t else "") + f">{esc(text)}</text>")
            elif kind == "line":
                out.append(f'<path d="M{pt(a[0])}L{pt(a[1])}"/>')
            elif kind == "fill":
                out.append(f'<path d="M{"L".join(pt(p) for p in a[0])}Z" fill="black" stroke="none"/>')
            elif kind == "arc" and a[3] - a[2] < 6.28:
                c, r, a0, a1 = a
                p, q = (c + r * np.array([math.cos(t), math.sin(t)]) for t in (a0, a1))
                out.append(f'<path d="M{pt(p)}A{f(r)} {f(r)} 0 {int(a1 - a0 > math.pi)} 0 {pt(q)}"/>')
            else:
                B = a[0] if kind == "path" else _arc_path(*a)
                out.append(f'<path d="M{pt(B[0, 0])}' + "".join("C" + " ".join(pt(p) for p in b[1:]) for b in B) + '"/>')
        out.append("</g>")
    return "\n".join(out + ["</svg>", ""])


def _pdf_page(prims, lo, hi):
    f = "{:.4f}".format
    pt = lambda p: f"{f(p[0] - lo[0])} {f(p[1] - lo[1])}"
    k = 72 / 25.4
    c = [f"{k:.6f} 0 0 {k:.6f} 0 0 cm 1 J 1 j"]
    for name, (width, dash, _) in LAYERS.items():
        c.append(f"{width} w [{' '.join(map(str, dash))}] 0 d")
        for kind, *a in (p[1:] for p in prims if p[0] == name):
            if kind == "text":
                p, size, t, anchor, text = a
                u = np.array([math.cos(t), math.sin(t)])
                p = p - u * _width(text, size) * dict(start=0, middle=0.5, end=1)[anchor]
                raw = text.encode("cp1252").decode("latin-1").replace("\\", r"\\").replace("(", r"\(").replace(")", r"\)")
                c.append(f"BT /F {f(size / CAP)} Tf {u[0]:.6f} {u[1]:.6f} {-u[1]:.6f} {u[0]:.6f} {pt(p)} Tm ({raw}) Tj ET")
            elif kind == "line":
                c.append(f"{pt(a[0])} m {pt(a[1])} l S")
            elif kind == "fill":
                c.append(f"{pt(a[0][0])} m " + " ".join(f"{pt(p)} l" for p in a[0][1:]) + " f")
            else:
                B = a[0] if kind == "path" else _arc_path(*a)
                c.append(f"{pt(B[0, 0])} m " + " ".join(" ".join(pt(p) for p in b[1:]) + " c" for b in B) + " S")
    body = zlib.compress("\n".join(c).encode("latin-1"), 9)
    return body, (hi - lo) * k


def _pdf(sheets):
    pages = [_pdf_page(*q) for q in sheets]
    n = len(pages)
    objs = [b"<< /Type /Catalog /Pages 2 0 R >>", f"<< /Type /Pages /Kids [{' '.join(f'{4 + 2 * i} 0 R' for i in range(n))}] /Count {n} >>".encode(),
            b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>"]
    for i, (body, (w, h)) in enumerate(pages):
        objs += [f"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {w:.4f} {h:.4f}] /Contents {5 + 2 * i} 0 R /Resources << /Font << /F 3 0 R >> >> >>".encode(),
                 f"<< /Length {len(body)} /Filter /FlateDecode >>\nstream\n".encode() + body + b"\nendstream"]
    out, at = b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n", []
    for i, o in enumerate(objs, 1):
        at.append(len(out))
        out += f"{i} 0 obj\n".encode() + o + b"\nendobj\n"
    table = "".join(f"{x:010d} 00000 n \n" for x in at)
    return out + f"xref\n0 {len(objs) + 1}\n0000000000 65535 f \n{table}trailer\n<< /Size {len(objs) + 1} /Root 1 0 R >>\nstartxref\n{len(out)}\n%%EOF\n".encode()


def _dxf(prims, lo, hi, digits=2):
    """AutoCAD R12, which every program reads: ellipses and splines are polylines. Groups become DIMENSION entities, each with a block that shows it."""
    r = []
    add = lambda *v: r.extend(f"{c:3d}\n{x:.10g}" if isinstance(x, float) else f"{c:3d}\n{x}" for c, x in zip(v[::2], v[1::2]))
    xy = lambda p, c=10: (c, float(p[0]), c + 10, float(p[1]), c + 20, 0.0)
    ascii_ = lambda t: t.replace("\xd8", "%%c").replace("\xb0", "%%d").replace("\xb1", "%%p")
    groups = [p for p in prims if p[1] == "group"]
    factors = sorted({p[3]["factor"] for p in groups})
    style = lambda f: f"SC{factors.index(f) + 1}"

    def draw(prims):
        for layer, kind, *a in prims:
            if kind == "line":
                add(0, "LINE", 8, layer, *xy(a[0]), *xy(a[1], 11))
            elif kind == "arc":
                c, q, a0, a1 = a
                if a1 - a0 > 2 * math.pi - 1e-9:
                    add(0, "CIRCLE", 8, layer, *xy(c), 40, float(q))
                else:
                    add(0, "ARC", 8, layer, *xy(c), 40, float(q), 50, math.degrees(a0) % 360, 51, math.degrees(a1) % 360)
            elif kind == "path":
                add(0, "POLYLINE", 8, layer, 66, 1, *xy((0, 0)), 70, 0)
                for p in _flat(a[0]):
                    add(0, "VERTEX", 8, layer, *xy(p))
                add(0, "SEQEND", 8, layer)
            elif kind == "fill":
                for i in range(1, len(a[0]) - 1, 2):       # a fan of triangles and quadrangles
                    p = [a[0][0], *a[0][i:i + 3]]
                    p += [p[-1]] * (4 - len(p))
                    add(0, "SOLID", 8, layer, *xy(p[0]), *xy(p[1], 11), *xy(p[3], 12), *xy(p[2], 13))
            else:
                p, h, t, anchor, text = a
                add(0, "TEXT", 8, layer, *xy(p), 40, float(h), 1, ascii_(text), 50, math.degrees(t), 72, dict(start=0, middle=1, end=2)[anchor], *xy(p, 11))
    add(0, "SECTION", 2, "HEADER", 9, "$ACADVER", 1, "AC1009", 9, "$DWGCODEPAGE", 3, "ANSI_1252", 9, "$EXTMIN", *xy(lo), 9, "$EXTMAX", *xy(hi), 9, "$LTSCALE", 40, 1.0,
        9, "$LUPREC", 70, digits, 9, "$DIMASO", 70, 1, 0, "ENDSEC")
    dashes = {"CONTINUOUS": (), **{n: d for n, (_, d, _) in LAYERS.items() if d}}
    add(0, "SECTION", 2, "TABLES", 0, "TABLE", 2, "LTYPE", 70, len(dashes))
    for n, d in dashes.items():
        add(0, "LTYPE", 2, n, 70, 0, 3, "", 72, 65, 73, len(d), 40, float(sum(d)))
        for i, x in enumerate(d):
            add(49, float(-x if i % 2 else x))
    add(0, "ENDTAB", 0, "TABLE", 2, "LAYER", 70, len(LAYERS))
    for n, (_, d, colour) in LAYERS.items():
        add(0, "LAYER", 2, n, 70, 0, 62, colour, 6, n if d else "CONTINUOUS")
    add(0, "ENDTAB", 0, "TABLE", 2, "STYLE", 70, 1, 0, "STYLE", 2, "STANDARD", 70, 0, 40, 0.0, 41, 1.0, 50, 0.0, 71, 0, 42, TEXT, 3, "arial.ttf", 4, "", 0, "ENDTAB")
    if groups:                                              # sizes of arrows, lines and texts, and the length of the model for a millimetre of paper
        add(0, "TABLE", 2, "DIMSTYLE", 70, len(factors))
        for f in factors:
            add(0, "DIMSTYLE", 2, style(f), 70, 0, 3, "", 40, 1.0, 41, 3.0, 42, 1.0, 44, 2.0, 140, TEXT, 144, float(f), 73, 0, 74, 0, 77, 1, 78, 8)
        add(0, "ENDTAB")
    add(0, "ENDSEC")
    if groups:
        add(0, "SECTION", 2, "BLOCKS")
        for i, (layer, _, parts, _) in enumerate(groups):
            add(0, "BLOCK", 8, layer, 2, f"*D{i + 1}", 70, 1, *xy((0, 0)), 3, f"*D{i + 1}")
            draw(parts)
            add(0, "ENDBLK", 8, layer)
        add(0, "ENDSEC")
    add(0, "SECTION", 2, "ENTITIES")
    n = 0
    for p in prims:
        if p[1] != "group":
            draw([p])
            continue
        n += 1
        g = p[3]
        kind, at = g["kind"], g["at"]
        # points: linear: two on the part, one on the line; radius: centre, circle; diameter: two of the circle; angle: two and the vertex, one on the arc; ordinate: origin, place, end
        code = dict(linear=0, aligned=1, diameter=3, radius=4, angle=5, ordinate=6)[kind]
        where = dict(linear=(13, 14, 10), aligned=(13, 14, 10), diameter=(15, 10), radius=(10, 15), angle=(13, 14, 15, 10), ordinate=(10, 13, 14))[kind]
        add(0, "DIMENSION", 8, p[0], 2, f"*D{n}", 3, style(g["factor"]))
        for c, q in sorted(zip(where, at), key=lambda z: z[0]):
            add(*xy(q, c))
        add(*xy(at[-1], 11), 70, code + 128 + (64 if g.get("x") else 0), 1, ascii_(g["text"]))
        if kind == "linear":
            add(50, math.degrees(g["turn"]) % 180)
        if kind in ("diameter", "radius"):
            add(40, 9.0)
    add(0, "ENDSEC", 0, "EOF")
    return "\n".join(r) + "\n"


# -- texts with symbols: lists of strings, ("sym", name) and ("stack", upper, lower)
def _poly(*p):
    return "line", np.array(p, float)


def _ring(x, y, r, a=0.0, b=2 * math.pi):
    return "arc", (x, y), r, a, b


# symbols for a height of 1: width, then strokes
SYMBOLS = dict(
    depth=(0.9, _poly((0, 1), (0.9, 1)), _poly((0.45, 1), (0.45, 0)), _poly((0.25, 0.35), (0.45, 0), (0.65, 0.35))),
    cbore=(1.0, _poly((0, 0.7), (0, 0), (1, 0), (1, 0.7))),
    csink=(1.0, _poly((0, 0.8), (0.5, 0), (1, 0.8))),
    straightness=(1.2, _poly((0, 0.5), (1.2, 0.5))),
    flatness=(1.4, _poly((0, 0.1), (1, 0.1), (1.4, 0.9), (0.4, 0.9), (0, 0.1))),
    roundness=(1.0, _ring(0.5, 0.5, 0.5)),
    cylindricity=(1.6, _ring(0.8, 0.5, 0.36), _poly((0.1, 0), (0.6, 1)), _poly((1.0, 0), (1.5, 1))),
    line_profile=(1.2, _ring(0.6, 0.2, 0.6, 0, math.pi)),
    surface_profile=(1.2, _ring(0.6, 0.2, 0.6, 0, math.pi), _poly((0, 0.2), (1.2, 0.2))),
    parallelism=(1.0, _poly((0, 0), (0.5, 1)), _poly((0.5, 0), (1, 1))),
    perpendicularity=(1.2, _poly((0, 0), (1.2, 0)), _poly((0.6, 0), (0.6, 1))),
    angularity=(1.3, _poly((1.3, 0), (0, 0), (1.1, 0.9))),
    position=(1.2, _ring(0.6, 0.5, 0.38), _poly((0, 0.5), (1.2, 0.5)), _poly((0.6, -0.1), (0.6, 1.1))),
    concentricity=(1.0, _ring(0.5, 0.5, 0.5), _ring(0.5, 0.5, 0.25)),
    symmetry=(1.2, _poly((0.2, 0.15), (1.0, 0.15)), _poly((0, 0.5), (1.2, 0.5)), _poly((0.2, 0.85), (1.0, 0.85))),
    circular_runout=(1.0, _poly((0.1, 0), (0.9, 1)), _poly((0.45, 0.8), (0.9, 1), (0.83, 0.5))),
    total_runout=(1.7, _poly((0.1, 0), (0.9, 1)), _poly((0.45, 0.8), (0.9, 1), (0.83, 0.5)), _poly((0.8, 0), (1.6, 1)), _poly((1.15, 0.8), (1.6, 1), (1.53, 0.5)), _poly((0.1, 0), (0.8, 0))))
CIRCLED = "MLEPFR"                                                   # letters in a circle


def _symbol(name):
    if name in SYMBOLS:
        return SYMBOLS[name]
    if len(name) == 1 and name in CIRCLED:
        return 1.3, _ring(0.65, 0.5, 0.65), ("text", name)
    raise ValueError(f"unknown symbol {name!r}: use {', '.join([*SYMBOLS, *CIRCLED])}")


def _tokens(t):
    """A string with ``<name>`` for symbols as a list; lists stay as they are."""
    if not isinstance(t, str):
        return list(t)
    r = []
    for i, q in enumerate(re.split(r"<(\w+)>", t)):
        if i % 2:
            r.append(("sym", q) if q in SYMBOLS or q in CIRCLED else f"<{q}>")
        elif q:
            r.append(q)
    return r


def _said(tokens):
    """The same as plain text."""
    names = dict(depth="depth ", cbore="counterbore ", csink="countersink ")
    return "".join(q if isinstance(q, str) else f" {q[1]}/{q[2]}" if q[0] == "stack" else names.get(q[1], f"({q[1]})") for q in tokens)


SMALL = 0.7                                                          # letters of stacked limits, relative to the others


def _token_width(q, h):
    return _width(q, h) if isinstance(q, str) else (_symbol(q[1])[0] + 0.25) * h if q[0] == "sym" else max(_width(x, SMALL * h) for x in q[1:]) + 0.25 * h


def _long(tokens, h=TEXT):
    return sum(_token_width(q, h) for q in tokens)


def _rich(tokens, p, h=TEXT, t=0.0, anchor="start", layer="DIMENSION"):
    """Primitives of a text with symbols; p: on the base line."""
    if len(tokens) == 1 and isinstance(tokens[0], str):
        return [(layer, "text", np.asarray(p, float), h, t, anchor, tokens[0])]
    u, v, out = np.array([math.cos(t), math.sin(t)]), np.array([-math.sin(t), math.cos(t)]), []
    p = np.asarray(p, float) - u * _long(tokens, h) * dict(start=0, middle=0.5, end=1)[anchor]
    for q in tokens:
        w = _token_width(q, h)
        if isinstance(q, str):
            out.append((layer, "text", p, h, t, "start", q))
        elif q[0] == "stack":
            out += [(layer, "text", p + 0.12 * h * u + y * h * v, SMALL * h, t, "start", x) for y, x in ((0.62, q[1]), (-0.22, q[2]))]
        else:
            o = p + 0.12 * h * u
            for k, *a in _symbol(q[1])[1:]:
                if k == "line":
                    z = o + h * (a[0][:, :1] * u + a[0][:, 1:] * v)
                    out += [(layer, "line", x, y) for x, y in zip(z, z[1:])]
                elif k == "arc":
                    out.append((layer, "arc", o + h * (a[0][0] * u + a[0][1] * v), h * a[1], t + a[2], t + a[3]))
                else:
                    out.append((layer, "text", o + h * (0.65 * u + 0.17 * v), 0.66 * h, t, "middle", a[0]))
        p = p + w * u
    return out


# -- what covers what
def _separate(A, B, axes):
    """For each axis, shape (.., k, 2): do the convex outlines A (.., m, 2) and B (.., n, 2) lie on two sides of a gap?"""
    a, b = np.einsum("...mi,...ki->...km", A, axes), np.einsum("...mi,...ki->...km", B, axes)
    return ((a.max(-1) <= b.min(-1) + 1e-6) | (b.max(-1) <= a.min(-1) + 1e-6)).any(-1)


class _Field:
    """Lines and texts that are on the paper already, to find a free place for the next text."""

    def __init__(self):
        self.box, self.line, self.weight = np.zeros((0, 4, 2)), np.zeros((0, 2, 2)), np.zeros(0)

    def add(self, prims, weight):
        """weight: what it costs to put a text on one of the lines."""
        L, B = [], []
        for _, kind, *a in _plain(prims):
            if kind == "line":
                L.append(np.array(a))
            elif kind == "text":
                B.append(_corners(*a))
            elif kind == "fill":
                L.append(np.array([a[0][0], (a[0][1] + a[0][-1]) / 2]))
            else:
                q = _flat(a[0] if kind == "path" else _arc_path(*a), 3)
                L.extend(np.stack([q[:-1], q[1:]], 1))
        if L:
            self.line, self.weight = np.concatenate([self.line, np.array(L)]), np.append(self.weight, np.full(len(L), float(weight)))
        if B:
            self.box = np.concatenate([self.box, np.array(B)])

    def block(self, lo, hi):
        """Room for a frame or symbol between two corners."""
        self.box = np.concatenate([self.box, [[lo, (hi[0], lo[1]), hi, (lo[0], hi[1])]]])

    def cost(self, prims, gap=0.8):
        """What the new primitives cover, and what covers them."""
        c = 0.0
        for _, kind, *a in _plain(prims):
            if kind == "text":
                c += self.covers(_corners(*a), gap)
            elif kind == "line":
                c += self.crosses(*a)
        return c

    def covers(self, q, gap=0.8):
        """The same for a rectangle with the corners q in turn, made larger by a gap."""
        u = (q[1] - q[0]) / (np.linalg.norm(q[1] - q[0]) or 1)
        v = np.array([-u[1], u[0]])
        v = v if (q[3] - q[0]) @ v > 0 else -v
        q = q + gap * np.array([-u - v, u - v, u + v, v - u])
        c = 0.0
        if len(self.box):
            B = self.box
            w = B[:, 1] - B[:, 0]
            z = np.stack([np.broadcast_to(u, w.shape), np.broadcast_to(v, w.shape), w, np.stack([-w[:, 1], w[:, 0]], 1)], 1)
            c += 1000.0 * np.count_nonzero(~_separate(q, B, z))
        if len(self.line):
            w = self.line[:, 1] - self.line[:, 0]
            z = np.stack([np.broadcast_to(u, w.shape), np.broadcast_to(v, w.shape), np.stack([-w[:, 1], w[:, 0]], 1)], 1)
            c += float(self.weight[~_separate(q, self.line, z)].sum())
        return c

    def crosses(self, p, q):
        """What a new line costs that covers texts or crosses lines."""
        c, w = 0.0, q - p
        if len(self.box):
            B = self.box
            e = B[:, 1] - B[:, 0]
            n = np.array([-w[1], w[0]])
            c += 1000.0 * np.count_nonzero(~_separate(np.array([p, q]), B, np.stack([np.broadcast_to(n, e.shape), e, np.stack([-e[:, 1], e[:, 0]], 1)], 1)))
        if len(self.line):
            a, b = self.line[:, 0] - p, self.line[:, 1] - p
            s = lambda x: w[0] * x[:, 1] - w[1] * x[:, 0]
            e = b - a
            t = lambda x: e[:, 0] * (x[1] - a[:, 1]) - e[:, 1] * (x[0] - a[:, 0])
            c += 0.02 * float(self.weight[(s(a) * s(b) < 0) & (t(np.zeros(2)) * t(w) < 0)].sum())
        return c


# -- cutting along an outline
class _Region:
    """Inside of a circle, or of a closed polygon with the corners in turn. sign of side(): 1 inside, 0 on the outline, -1 outside."""

    def __init__(self, points=None, centre=None, radius=0.0):
        self.c, self.r = centre, radius
        if centre is None:
            self.a = np.asarray(points, float)
            self.b = np.roll(self.a, -1, 0)

    def scaled(self, s):
        return _Region(centre=s * np.asarray(self.c), radius=s * self.r) if self.c is not None else _Region(s * self.a)

    def outline(self, layer):
        if self.c is not None:
            return [(layer, "arc", self.c, self.r, 0.0, 2 * math.pi)]
        return [(layer, "line", p, q) for p, q in zip(self.a, self.b)]

    def side(self, p, tol=1e-6):
        if self.c is not None:
            d = self.r - math.hypot(*(p - self.c))
            return 0 if abs(d) <= tol else 1 if d > 0 else -1
        e, w = self.b - self.a, p - self.a
        t = np.clip(np.einsum("ij,ij->i", e, w) / np.maximum(np.einsum("ij,ij->i", e, e), 1e-300), 0, 1)
        if np.linalg.norm(w - t[:, None] * e, axis=1).min() <= tol:
            return 0
        up = (self.a[:, 1] > p[1]) != (self.b[:, 1] > p[1])
        x = self.a[up, 0] + (p[1] - self.a[up, 1]) / e[up, 1] * e[up, 0]
        return 1 if np.count_nonzero(x > p[0]) % 2 else -1

    def cuts(self, kind, a):
        """Parameters between 0 and 1 where a primitive meets the outline; for a path whole numbers count the pieces."""
        if kind == "line":
            p, d = a[0], a[1] - a[0]
            if self.c is not None:
                w = p - self.c
                return _real_roots([d @ d, 2 * w @ d, w @ w - self.r ** 2])
            e, w = self.b - self.a, self.a - p
            D = d[0] * e[:, 1] - d[1] * e[:, 0]
            ok = np.abs(D) > 1e-14 * np.linalg.norm(d) * np.linalg.norm(e, axis=1)
            t = (w[ok, 0] * e[ok, 1] - w[ok, 1] * e[ok, 0]) / D[ok]
            s = (w[ok, 0] * d[1] - w[ok, 1] * d[0]) / D[ok]
            return t[(s >= -1e-12) & (s <= 1 + 1e-12)].tolist()
        if kind == "arc":
            c, r, a0, a1 = a
            if self.c is not None:
                w = np.asarray(self.c) - c
                d = math.hypot(*w)
                q = (d * d + r * r - self.r ** 2) / (2 * d * r) if d * r > 0 else 2.0
                z = [] if abs(q) > 1 else [math.atan2(w[1], w[0]) + s * math.acos(q) for s in (1, -1)]
            else:
                z, e, w = [], self.b - self.a, self.a - c
                A, B, C = np.einsum("ij,ij->i", e, e), np.einsum("ij,ij->i", e, w), np.einsum("ij,ij->i", w, w) - r * r
                D = B * B - A * C
                for i in np.nonzero((D >= 0) & (A > 0))[0]:
                    for s in (1, -1):
                        t = (-B[i] + s * math.sqrt(D[i])) / A[i]
                        if -1e-12 <= t <= 1 + 1e-12:
                            z.append(math.atan2(*(w[i] + t * e[i])[::-1]))
            return [((x - a0) % (2 * math.pi)) / (a1 - a0) for x in z]
        out, M = [], np.array([[-1, 3, -3, 1], [3, -6, 3, 0], [-3, 3, 0, 0], [1, 0, 0, 0]], float)
        for i, B in enumerate(a[0]):
            P, lo, hi = M @ B, B.min(0), B.max(0)
            if self.c is not None:
                q = P - np.outer([0, 0, 0, 1], self.c)
                out += [i + t for t in _real_roots(np.polyadd(np.polymul(q[:, 0], q[:, 0]), np.polyadd(np.polymul(q[:, 1], q[:, 1]), [-self.r ** 2])))]
                continue
            near = ((np.minimum(self.a, self.b) <= hi) & (np.maximum(self.a, self.b) >= lo)).all(1)
            for p, q in zip(self.a[near], self.b[near]):
                e = q - p
                n = np.array([-e[1], e[0]])
                for t in _real_roots(P @ n - np.array([0, 0, 0, p @ n])):
                    x = np.array([t ** 3, t * t, t, 1]) @ P
                    if -1e-12 <= (x - p) @ e / (e @ e) <= 1 + 1e-12:
                        out.append(i + t)
        return out

    def clip(self, prims, keep=1):
        """The parts of lines, arcs and paths inside (keep = 1) or outside (-1); what runs along the outline is left out."""
        out = []
        for layer, kind, *a in prims:
            n = len(a[0]) if kind == "path" else 1
            t = sorted({0.0, float(n), *(x for x in self.cuts(kind, a) if 0 < x < n)})
            run = []
            for x, y in zip(t, t[1:]):
                if y - x > 1e-12 and self.side(_at(kind, a, 0.5 * (x + y) + 0.013 * (y - x))) == keep:
                    if run and run[-1][1] == x:
                        run[-1][1] = y
                    else:
                        run.append([x, y])
            for x, y in run:
                out.append((layer, kind, *(a if (x, y) == (0, n) else _between(kind, a, x, y))))
        return out


def _real_roots(c):
    c = np.asarray(c, float)
    k = np.nonzero(np.abs(c) > 1e-14 * np.abs(c).max(initial=0))[0]
    if not len(k) or k[0] == len(c) - 1:
        return []
    if len(c) - k[0] == 3:                                 # quadratic, without the general solver
        a, b, d = c[k[0]:]
        D = b * b - 4 * a * d
        if D < 0:
            return []
        q = -(b + math.copysign(math.sqrt(D), b)) / 2
        r = [q / a] + ([d / q] if q else [])
    else:
        z = np.roots(c[k[0]:])
        r = z.real[np.abs(z.imag) < 1e-7]
    return [float(x) for x in r if -1e-12 <= x <= 1 + 1e-12]


def _at(kind, a, t):
    if kind == "line":
        return a[0] + t * (a[1] - a[0])
    if kind == "arc":
        f = a[2] + t * (a[3] - a[2])
        return a[0] + a[1] * np.array([math.cos(f), math.sin(f)])
    i = min(int(t), len(a[0]) - 1)
    t -= i
    return np.array([(1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t ** 3]) @ a[0][i]


def _between(kind, a, x, y):
    if kind == "line":
        return _at(kind, a, x), _at(kind, a, y)
    if kind == "arc":
        return a[0], a[1], a[2] + x * (a[3] - a[2]), a[2] + y * (a[3] - a[2])
    out = []
    for i in range(int(x), math.ceil(y - 1e-12)):
        B, s, t = a[0][i], max(0.0, x - i), min(1.0, y - i)

        def split(B, t):                                    # de Casteljau
            q = [B]
            while len(q[-1]) > 1:
                q.append((1 - t) * q[-1][:-1] + t * q[-1][1:])
            return np.array([z[0] for z in q]), np.array([z[-1] for z in q[::-1]])
        if t < 1:
            B = split(B, t)[0]
        if s > 0:
            B = split(B, s / t)[1]
        out.append(B)
    return (np.array(out),)


def _freehand(p, q, height=1.2):
    """Break line: a wavy line between two points."""
    d = q - p
    L = np.linalg.norm(d)
    if L < 1e-9:
        return []
    n = max(1, round(L / 12))
    u, v = d / n, np.array([-d[1], d[0]]) / L * height
    out, s = [], [0.9, 0.5, 1.0, 0.65]
    for i in range(n):
        a, k = p + i * u, s[i % 4] * (1 if i % 2 == 0 else -1)
        out.append([a, a + u / 3 + 1.3 * k * v, a + 2 * u / 3 + 1.3 * k * v, a + u])
    return [("BREAK", "path", np.array(out))]
