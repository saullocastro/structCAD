"""IGES files written by other programs, from public repositories (kept in out/downloaded, not in this repository): public.py [names].

ref is the area given by OpenCASCADE 8.0.1; raw the one of raw_area.py, integrated along the trimming curves in the parameter plane with scipy, straight from the
numbers in the file. These files contradict themselves by the length given as gap: the trimming curves in space, which structCAD uses, and those in the parameter
plane, which OpenCASCADE uses, are that far apart. The area may therefore differ by about gap times the length of the outlines."""
import multiprocessing
import os
import subprocess
import sys
import time
import warnings
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "python"))
import structcad as sc  # noqa: E402
W = "mathLab/WaveBEM/master/iges-files/"
FILES = {                                                   # name: (path, faces, OCCT area, allowed relative difference, remark)
    "example.igs": ("robEllenberg/MATLAB/master/toolbox/igesToolBox/", 22, 14618293.9, 5e-7, "raw 14618290.5"),
    "example2.igs": ("robEllenberg/MATLAB/master/toolbox/igesToolBox/", 4, 23771.396, 5e-7, "raw 23771.393 to 23771.400 (whole patches); OCCT gives 23771.3077"),
    "goteborg.iges": (W, 3, 3868542.23, 2e-6, "gap 7e-3"),
    "goteborgExperiments.iges": (W, 3, 3868538.4, 1e-6, "gap 9e-6"),
    "goteborgSinkTrimFr041.iges": (W, 3, 3868538.4, 1e-6, "gap 9e-6"),
    "goteborgTransom.iges": (W, 3, 3868542.23, 2e-6, "gap 7e-3"),
    "kcs.iges": (W, 55, 6942081.86, 1e-6, ""),
    "kvlcc2m.iges": (W, 14, 4647388.14, 1e-7, ""),
    "series_60.iges": (W, 1, 1.71429861e9, 1e-7, ""),
    "singolo.iges": (W, 3, 1530263.01, 1e-5, "raw 1530263.01"),
    "testHull.iges": (W, 21, 855193.347, 1e-6, ""),
    "vela_enave.iges": (W, 1, 28869232.2, 2e-5, "raw 28869232.2, gap 0.8"),
    "wigley.iges": (W, 1, 858198.117016552, 1e-11, "exact: Gauss integration of the whole patch; OCCT gives 858198.065"),
    "impeller.igs": ("pyvista/pyiges/main/src/pyiges/examples/", 277, 28617.1033, 1e-4, "gaps up to 4e-3 in the outlines; slow, 5 min"),
}


def run(name):
    path, n, ref, tol, remark = FILES[name]
    p, t = f"{here}/out/downloaded/{name}", time.time()
    try:
        if not os.path.exists(p):
            subprocess.run(["curl", "-sfL", "-m", "120", "-o", p, f"https://raw.githubusercontent.com/{path}{name}"], check=True)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = sc.Model().read_iges(p)
            A = sum(f.area for f in s.faces)
        ok = len(s.faces) >= n and abs(A / ref - 1) < tol
        return ok, f"{name:28s} faces {len(s.faces)}/{n} solids {len(s.solids)} area {A:.10g} {A / ref - 1:+.1e} {time.time() - t:.0f}s  {remark}"
    except Exception as e:
        return False, f"{name:28s} {type(e).__name__}: {str(e)[:150]}"


if __name__ == "__main__":
    os.makedirs(f"{here}/out/downloaded", exist_ok=True)
    with multiprocessing.Pool(2) as p:
        R = []
        for ok, s in p.imap_unordered(run, [k for k in FILES if not sys.argv[1:] or any(a in k for a in sys.argv[1:])]):
            print("ok  " if ok else "FAIL", s, flush=True)
            R.append(ok)
    print(sum(R), "of", len(R))
    sys.exit(not all(R))
