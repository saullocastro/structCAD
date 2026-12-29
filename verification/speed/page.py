"""The pages doc/source/guide/speed_opencascade.rst and speed_tables.rst and their figures, from a file of "bench.py join". Every number comes from that file.

    python page.py results/FILE.json        # python with matplotlib

REASONS says why one kernel is slower in a case. A reason is printed only if the file says that OCCT is faster there."""
import json
import math
import os
import re
import subprocess
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                             # noqa: E402
here = os.path.dirname(os.path.abspath(__file__))
guide = os.path.join(here, "..", "..", "doc", "source", "guide")
BLUE, ORANGE, INK, SOFT, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e3e3e3"        # structCAD, OCCT
FASTER = 1.1                                                # times closer than this count as equal
UNIT = {"triangles, torus": "deflection", "points": "points", "loft": "sections", "star": "corners", "interpolated": "points", "panel": "stiffeners", "pipe with": "branches",
        "cubes": "cubes", "derivatives": "parameters"}                        # holes in all other cases
from reasons import REASONS                                 # noqa: E402

INTRO = {
    "Primitives": "Time for one primitive, averaged over 20 in a row.",
    "Booleans of two bodies: tangent": "Bodies that touch along a line or a circle.",
    "Booleans of two bodies: coplanar faces": "Bodies that share planes or a cylinder.",
    "Booleans of many bodies": "\"Together\" is one operation with all tools, as the documentation of OCCT recommends. \"One by one\" cuts the holes in turn.",
    "Fillets and chamfers": "The edges are selected before the clock starts.",
    "Lofts, sweeps and curves": "Both kernels get the same control points, so the shapes are the same. Interpolating a spline is measured by itself, in the last rows.",
    "Mass properties": "Volume, centroid and second moments of a finished shape. OCCT is asked for a relative tolerance of 1e-9; structCAD always integrates until the result changes by less than about 1e-11.",
    "Distances and points": "Points are given all at once to structCAD for distances, and one after the other in all other cases. The shape is loaded into the OCCT algorithms once.",
    "Sections by a plane": "The common part of a plane face and a solid: a face, not only its outline.",
    "Files": "Files are on the local disk. Both kernels read the files that OCCT wrote; every written file is read back by its own kernel and checked.",
    "Triangles for display": "Both kernels get the same largest distance from the surface, and 0.35 rad between neighbouring normals. "
                             "The errors are those of the volume inside the triangles; they show what the deflection costs, not a mistake.",
}


def ms(t):
    t *= 1e3
    return f"{t:.3f}" if t < 1 else f"{t:.2f}" if t < 10 else f"{t:.1f}" if t < 100 else f"{t:.0f}"


def err(q):
    e = [x for x in q.get("error", {}).values() if x is not None] if q else []
    return "" if not e else "< 1e-14" if max(e) < 1e-14 else re.sub(r"e-0", "e-", f"{max(e):.0e}")


def cell(q):
    if not q:
        return ""
    if "refused" in q:
        return "refused"
    if "skipped" in q:
        return "not run"
    return f"{ms(q['best'])} / {ms(q['median'])}" + ("" if q["ok"] else " **wrong**")


good = lambda q: bool(q) and q.get("ok", False)
ratio = lambda p, q: q["best"] / p["best"] if good(p) and good(q) else None
show = lambda r: "" if r is None else f"{r:.2f}" if r < 10 else f"{r:.0f}"


def table(head, rows, widths):
    out = [".. list-table::", "    :header-rows: 1", "    :widths: " + " ".join(map(str, widths)), ""]
    for r in [head] + rows:
        out += [f"    {'* -' if i == 0 else '  -'} {c}".rstrip() for i, c in enumerate(r)]
    return "\n".join(out) + "\n"


def title(t, c):
    return f"{t}\n{c * len(t)}\n"


def label(name, n):
    """A case with its size in words."""
    name = name.replace("star with n corners", "star").replace("loft of n sections", "loft").replace("spline through n points", "interpolated spline").replace(", n parameters", "")
    if n is None:
        return name
    u = next((v for k, v in UNIT.items() if k in name), "holes")
    return f"{name} (deflection {n:g})" if u == "deflection" else f"{name} ({n:g} {u})"


def slope(q):
    """Exponent of the time between the last two sizes that were run."""
    q = [(c["n"], c["best"]) for c in q if good(c)]
    return math.log(q[-1][1] / q[-2][1]) / math.log(q[-1][0] / q[-2][0]) if len(q) > 1 else None


def figure_ratios(rows, path):
    """One dot per case, the largest size only, grouped by topic."""
    n, y, ticks = len(rows) + len({r[0] for r in rows}), 0, []
    fig, ax = plt.subplots(figsize=(8, .185 * n + .9))
    last = None
    for topic, name, r in rows:
        if topic != last:
            y -= 1
            ax.text(-.01, y, topic, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=8, color=INK, weight="bold")
            last = topic
        y -= 1
        c = BLUE if r < 1 else ORANGE
        ax.plot([1, r], [y, y], color=c, lw=1.5, solid_capstyle="round", zorder=2)
        ax.plot(r, y, "o", color=c, ms=6, mec="white", mew=1, zorder=3)
        ticks.append((y, name))
    ax.set_xscale("log")
    ax.set_yticks([t[0] for t in ticks], [t[1] for t in ticks], fontsize=7.5, color=SOFT)
    ax.set_ylim(y - .8, -.3)
    x0, x1 = min(r[2] for r in rows), max(r[2] for r in rows)
    t = [v for v in (.01, .03, .1, .3, 1, 3, 10, 30, 100, 300, 1000) if x0 / 1.5 < v < x1 * 1.5]
    ax.set_xticks(t, [f"{v:g}" for v in t], fontsize=8, color=SOFT)
    ax.minorticks_off()
    ax.axvline(1, color=SOFT, lw=1)
    ax.grid(axis="x", color=GRID, lw=.7)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xlabel("time of structCAD / time of OCCT", fontsize=8.5, color=INK)
    h = [plt.Line2D([], [], color=c, marker="o", ms=6, lw=1.5) for c in (BLUE, ORANGE)]
    ax.legend(h, ["structCAD is faster", "OCCT is faster"], loc="lower right", bbox_to_anchor=(1, 1), borderaxespad=.2, ncol=2, frameon=False, fontsize=8.5)
    fig.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(fig)


def figure_sizes(A, B, names, path):
    fig, axs = plt.subplots(2, 3, figsize=(9, 5.4), sharex=True, sharey=True, layout="constrained")
    for ax, name in zip(axs.flat, names):
        for D, c, l in ((A, ORANGE, "OCCT"), (B, BLUE, "structCAD")):
            q = [(v["n"], v["best"] * 1e3) for v in D.values() if v["name"] == name and good(v)]
            ax.plot(*zip(*q), "-o", color=c, lw=2, ms=7, mec="white", mew=1.2, label=l)
        ax.set_title(name, fontsize=9, color=INK, loc="left")
        ax.set(xscale="log", yscale="log")
        ax.set_xticks([10, 100, 400, 1000], ["10", "100", "400", "1000"])
        ax.minorticks_off()
        ax.grid(color=GRID, lw=.7)
        ax.tick_params(length=0, labelsize=8, labelcolor=SOFT)
        for s in ax.spines.values():
            s.set_visible(False)
    axs.flat[0].yaxis.set_major_formatter(lambda v, _: f"{v:,.0f}" if v >= 1 else f"{v:g}")
    for ax in axs[1]:
        ax.set_xlabel("holes", fontsize=8.5, color=INK)
    for ax in axs[:, 0]:
        ax.set_ylabel("ms", fontsize=8.5, color=INK)
    h, l = axs.flat[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside upper right", ncol=2, frameon=False, fontsize=9)
    fig.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(fig)


def changed(path, J):
    """Cases that one kernel made in the committed measurements and does not make now, or the reverse: a mistake in bench.py looks like this too."""
    git = subprocess.run(["git", "show", "HEAD:./" + os.path.basename(path)], cwd=os.path.dirname(path), stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    if git.returncode:
        return
    old = json.loads(git.stdout.decode())["results"]
    for kernel, now in J["results"].items():
        for k, q in now.items():
            if k in old[kernel] and good(q) != good(old[kernel][k]):
                print(f"CHANGED {kernel}: {k} is {'right' if good(q) else 'not right'} now: {q.get('refused', q.get('error', ''))}")


def main(path):
    J = json.load(open(path))
    changed(path, J)
    A, B = J["results"]["occ"], J["results"]["sc"]
    keys = [k for k in A if k in B]
    timed = [k for k in keys if ratio(A[k], B[k]) is not None]
    ours, theirs = [k for k in timed if ratio(A[k], B[k]) < 1 / FASTER], [k for k in timed if ratio(A[k], B[k]) > FASTER]
    h, o = J["hardware"], J["occt"]
    p = [f".. Written by verification/speed/page.py from {os.path.relpath(path, os.path.join(here, '..', '..'))}. Do not edit: change page.py or reasons.py and run it again.\n"]
    p.append(title("Speed compared with OpenCASCADE", "="))
    p.append("This page compares the running times of structCAD and OpenCASCADE (OCCT) for the operations that both have, and checks every result "
             "against a value that comes from neither. All numbers and figures are written by a program from one series of measurements; "
             ":doc:`12_occt` compares the two kernels in other respects.\n")
    if J["shared"]:
        p.append(".. note::\n\n    Preliminary: these times were measured on a shared computer, where other programs were running "
                 f"(load average {h['load'][0]:.0f}). The clock of the processor changes with the load, so short times in particular can be off.\n")
    p.append(f"Of the {len(timed)} cases that both kernels solve correctly, structCAD is faster in {len(ours)}, OCCT in {len(theirs)}, and "
             f"{len(timed) - len(ours) - len(theirs)} differ by less than {100 * (FASTER - 1):.0f} %. The cases were chosen to cover the operations, not to be typical of a model, "
             "so these counts say less than the single lines.\n")
    # ratios of the largest size of every family
    big = {}
    for k in timed:
        big[A[k]["name"]] = k
    rows = [(A[k]["topic"].replace("Booleans of two bodies", "Two bodies").replace("Booleans of many bodies", "Many bodies"), label(A[k]["name"], A[k]["n"]), ratio(A[k], B[k]))
            for k in big.values() if A[k]["topic"] != "Derivatives of a volume"]
    figure_ratios(rows, os.path.join(guide, "fig_speed_ratios.png"))
    p.append(".. figure:: fig_speed_ratios.png\n\n    Time of structCAD divided by the time of OCCT, logarithmic. Of cases with several sizes only the largest is shown.\n")
    # conditions
    p.append(title("How it was measured", "-"))
    over = J["overhead"] or {}
    threads = max((q["cpu"] / q["best"] for D in (A, B) for q in D.values() if q.get("best", 0) * 1 > .01), default=None)
    p.append("- Each kernel runs in one process and one thread, on the same computer; "
             + ("the two series ran side by side on different cores" if J["shared"] else "one kernel after the other, on the same core") + ".\n"
             f"  In no case above 10 ms did the processor time exceed {threads:.2f} times the elapsed time, so no second thread was at work.\n"
             "- Loading the libraries and preparing the input (tools, sections, selected edges) are not counted. Every repetition starts from\n  nothing, in structCAD with a new model.\n"
             "- A case is repeated up to 25 times within a time limit, one below a millisecond up to 400 times; the longest cases run once. The tables give best and median times. Ratios are those of the\n  best times, structCAD divided by OCCT: above 1, OCCT is faster.\n"
             "- OCCT is used as its documentation recommends: one Boolean operation with all tools instead of many operations. The options are the\n  defaults: "
             "``SetRunParallel(False)``, ``SetFuzzyValue(0)``, ``SetNonDestructive(False)``, ``SetGlue(BOPAlgo_GlueOff)``,\n  ``SetUseOBB(False)``, ``SetCheckInverted(True)``; the history is recorded.\n"
             "- structCAD is used with plain numbers. It records the recipe and the expressions of the coordinates in any case, which OCCT does not do.\n"
             "- \"Error\" is the larger relative error of volume and area, or the relative error of the value that is asked for. The reference is a closed formula, "
             "or an\n  integral written from the definition of the shape and evaluated without a CAD kernel (``verification/speed/exact.py``). Evaluated on two grids, these integrals\n"
             f"  differ by at most {max(J['grids'].values()):.0e}. A result with an error above {J['wrong']:.0e} is marked **wrong** and gets no ratio.\n")
    rows = [["Processor", h["cpu"]], ["System", f"{h['system']}, {h['memory_gb']} GB of memory"], ["structCAD", f"commit ``{J['commit'][:9]}``, {J['structcad']['compiler']}, ``{J['structcad']['flags']}``"
            + (", with local changes" if J["changed"] else "")],
            ["OCCT", f"{o['occt']['version']} (package {o['occt']['build']}), {J['occt_compiler']}; called through pythonocc {o['pythonocc-core']['version']}"], ["Date", J["date"] + (f", {J['label']}" if J["label"] else "")]]
    p.append(table(["Item", "Value"], rows, (20, 80)))
    if over:
        q = [k for k in over if k in A and good(A[k])]
        p.append("OCCT is called from Python, which costs something for every call. The same OCCT cases written in C++ (``overhead.cpp``) show how much. It matters only for single primitives; "
                 "structCAD is called from Python as well.\n")
        p.append(table(["OCCT case, best time in ms", "C++", "Python", "Python / C++"], [[label(A[k]["name"], A[k]["n"]), ms(over[k]["best"]), ms(A[k]["best"]), f"{A[k]['best'] / over[k]['best']:.2f}"] for k in q], (46, 18, 18, 18)))
    # growth
    p.append(title("Growth with the size", "-"))
    fam = ["plate, holes one by one", "plate, holes together", "hole rims rounded", "mass properties, plate", "STEP, read", "triangles, plate"]
    figure_sizes(A, B, fam, os.path.join(guide, "fig_speed_sizes.png"))
    p.append(".. figure:: fig_speed_sizes.png\n\n    Best times against the number of holes in a plate.\n")
    names = [n for n in dict.fromkeys(A[k]["name"] for k in keys if A[k]["n"]) if n != "triangles, torus"]
    rows = []
    for n in names:
        s = [slope([q for q in D.values() if q["name"] == n]) for D in (A, B)]
        last = [max((q["n"] for q in D.values() if q["name"] == n and good(q)), default=None) for D in (A, B)]
        rows.append([label(n, None), *("" if x is None else f"{x:.1f}" for x in s), *("" if x is None else f"{x:g}" for x in last)])
    p.append("Exponent :math:`e` of :math:`t \\sim n^e` between the last two sizes that were run. 1 means proportional to the size, 2 four times the time for twice the size.\n")
    p.append(table(["Case", "OCCT", "structCAD", "Largest size, OCCT", "Largest size, structCAD"], rows, (40, 12, 14, 17, 17)))
    # tables by topic
    first, p = p, [p[0], title("Times of all cases", "="), "The single measurements behind :doc:`speed_opencascade`, which says how they were made. Times in milliseconds, best / median.\n"]
    for t in dict.fromkeys(A[k]["topic"] for k in keys if A[k]["topic"] != "Derivatives of a volume"):
        p.append(title(t, "-"))
        if t in INTRO:
            p.append(INTRO[t] + "\n")
        q = [k for k in keys if A[k]["topic"] == t]
        p.append(table(["Case", "OCCT", "structCAD", "Ratio", "Error, OCCT", "Error, structCAD"], [
            [label(A[k]["name"], A[k]["n"]), cell(A[k]), cell(B[k]), show(ratio(A[k], B[k])), err(A[k]), err(B[k])] for k in q], (34, 19, 19, 8, 10, 10)))
        alt = [k for k in q if "alt" in A[k]]
        if alt and t == "Mass properties":
            p.append(f"Without a tolerance, OCCT uses a fixed rule. It is usually faster, but nothing tells how far it is off; the largest error here is {max(A[k]['alt']['error'] for k in alt):.0e}:\n")
            p.append(table(["Case", "OCCT, fixed rule", "structCAD", "Error of the fixed rule"], [[label(A[k]["name"], A[k]["n"]), f"{ms(A[k]['alt']['best'])} / {ms(A[k]['alt']['median'])}", cell(B[k]),
                                                                                                        err(dict(error=dict(v=A[k]["alt"]["error"])))] for k in alt], (40, 22, 22, 16)))
        elif alt:
            p.append("If only the outline is needed, ``BRepAlgoAPI_Section`` gives it without a face; structCAD has no such operation:\n")
            p.append(table(["Case", "OCCT, outline only"], [[label(A[k]["name"], A[k]["n"]), f"{ms(A[k]['alt']['best'])} / {ms(A[k]['alt']['median'])}"] for k in alt], (60, 40)))
        if t == "Files":
            p.append("Sizes of the written files in kB:\n")
            p.append(table(["Case", "OCCT", "structCAD"], [[label(A[k]["name"], A[k]["n"]), *(f"{D[k]['bytes'] / 1e3:,.0f}" if "bytes" in D[k] else "" for D in (A, B))] for k in q if "bytes" in A[k]], (50, 25, 25)))
        if t == "Triangles for display":
            p.append("The number of triangles differs, because each program divides the faces in its own way:\n")
            p.append(table(["Case", "Triangles, OCCT", "Triangles, structCAD"], [[label(A[k]["name"], A[k]["n"]), *(f"{D[k]['triangles']:,}" if "triangles" in D[k] else "" for D in (A, B))] for k in q], (50, 25, 25)))
    with open(os.path.join(guide, "speed_tables.rst"), "w") as f:
        f.write("\n".join(p))
    p = first + ["The times of all cases, with their errors, are in :doc:`speed_tables`.\n"]
    # where OCCT is faster
    p.append(title("Where OCCT is faster, and why", "-"))
    slow = {}
    for k in sorted(theirs, key=lambda k: -ratio(A[k], B[k])):
        slow.setdefault(A[k]["name"], k)
    unsaid = [n for n in slow if n not in REASONS and A[slow[n]]["topic"] != "Derivatives of a volume"]
    if unsaid:
        print("no reason given for:", *unsaid, sep="\n  ")
    rows = [[label(n, A[k]["n"]), show(ratio(A[k], B[k])), REASONS.get(n, "")] for n, k in slow.items() if A[k]["topic"] != "Derivatives of a volume"]
    if rows:
        p.append(f"All cases in which OCCT is faster by more than {100 * (FASTER - 1):.0f} %, with the size that has the largest ratio, in the order of the ratio. "
                 "The reasons were found by counting the instructions of each kernel function (``verification/speed/where.py``).\n")
        p.append(table(["Case", "Ratio", "Where structCAD spends the time"], rows, (32, 10, 58)))
    else:
        p.append(f"In none of these cases is OCCT faster by more than {100 * (FASTER - 1):.0f} %. Shapes that were not measured may still be slower in structCAD.\n")
    # failures
    p.append(title("Results that are wrong or missing", "-"))
    rows = []
    for D, who in ((A, "OCCT"), (B, "structCAD")):
        for k, q in D.items():
            if q.get("ok"):
                continue
            why = f"message: {q['refused'].split(': ', 1)[-1]}" if "refused" in q else f"not run: {q['skipped']}" if "skipped" in q else (
                f"wrong: {'volume ' if 'volume' in q['error'] else ''}{q.get('value', float('nan')):.6g}, relative error {err(q)}")
            rows.append([label(q["name"], q["n"]), who, why])
    p.append(table(["Case", "Kernel", "What happened"], rows, (36, 14, 50)) if rows else "None.\n")
    if "wing, hollow, open at the tip" in A and not good(A["wing, hollow, open at the tip"]):
        v, full = A["wing, hollow, open at the tip"].get("value"), A.get("wing, loft of n sections | 5", {}).get("value")
        same = v and full and abs(v / full - 1) < 1e-6
        p.append("The hollow wing is a loft of three sections with walls of 0.001 for a chord of 1. "
                 + ("OCCT reports no error and returns the full wing unchanged. " if same else "OCCT does not return the walls. ") +
                 "The independent value is the volume of the wing less that of its cavity, which is bounded by the parallel surfaces at the distance of the wall.\n")
    # only structCAD
    p.append(title("What OCCT does not have", "-"))
    p.append("OCCT has no derivatives with respect to the numbers that define a shape. The usual substitute is a central difference: two more shapes for every parameter. "
             "The case is a plate with a radius of its own for every hole, and the derivatives of the volume with respect to all radii. The structCAD times contain the "
             "building of the shape, and those of OCCT all shapes that are needed.\n")
    q = [k for k in keys if A[k]["topic"] == "Derivatives of a volume"]
    p.append(table(["Parameters", "OCCT, differences", "structCAD, exact", "Ratio", "Error, OCCT", "Error, structCAD"],
                   [[f"{A[k]['n']:g}", cell(A[k]), cell(B[k]), show(ratio(A[k], B[k])), err(A[k]), err(B[k])] for k in q], (14, 21, 21, 10, 17, 17)))
    M = [q for q in B.values() if q["topic"] == "Moving a mesh" and good(q)]
    what = list(dict.fromkeys(q["name"] for q in M))
    at = {(q["name"], q["n"]): q for q in M}
    p.append("A finite element mesh can follow a change of a parameter with the same elements. The alternative, also in structCAD, is to rebuild the shape and mesh it again. "
             "The case is a block with a hole and four parameters, with quadratic tetrahedra; the radius of the hole changes by 10 %. Best times in ms:\n")
    p.append(table(["Nodes"] + [w[0].upper() + w[1:] for w in what], [[f"{at[what[0], h]['nodes']:,}"] + [ms(at[w, h]["best"]) if (w, h) in at else "" for w in what]
                                                                     for h in dict.fromkeys(q["n"] for q in M)], (12, *[17] * len(what))))
    p.append(title("Repeating the measurements", "-"))
    p.append("``verification/speed/bench.sub`` builds one commit and runs everything on a node of a cluster; the head of ``bench.py`` lists the single steps. "
             "``page.py`` then writes this page and the tables. All measured values, with those not shown here, are in ``" + os.path.relpath(path, os.path.join(here, "..", "..")) + "``.\n")
    with open(os.path.join(guide, "speed_opencascade.rst"), "w") as f:
        f.write("\n".join(p))
    print(f"{len(timed)} cases compared; {len(slow)} kinds of cases where OCCT is faster")
    for n, k in list(slow.items())[:12]:
        print(f"{ratio(A[k], B[k]):7.1f}  {k}")


if __name__ == "__main__":
    main(os.path.abspath(sys.argv[1]))
