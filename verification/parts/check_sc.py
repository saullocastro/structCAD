"""Builds the parts of parts.py and checks each one: the volume against its formula, also after `rebuild` with other values; check(); the derivatives of the
volume against central differences of rebuilt parts; quadratic tetrahedra; STEP and IGES files read back. The files go to out/ for check_occ.py.
Usage: check_sc.py [names or i/n]"""
import json
import os
import sys
import time
import traceback
import warnings
from types import SimpleNamespace

here = os.path.dirname(os.path.abspath(__file__))
try:
    import structcad as sc
except ImportError:
    sys.path.insert(0, os.path.join(here, "..", "..", "python"))
    import structcad as sc
from parts import PARTS  # noqa: E402


def save(name, s):
    with open(f"{here}/out/{name}.json", "w") as f:
        json.dump([s.volume, s.area], f)


def check(name):
    P, bad, t0, note = PARTS[name], [], time.time(), []
    say = lambda what, ok, text="": ok or bad.append(f"{what} {text}")
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        s = P["build"](sc.Model(**P["values"]))
        V, A, q = s.volume, s.area, s.measure()
        say("solids", len(s.solids) == 1, len(s.solids))
        say("check", not s.check(), s.check()[:2])
        if P["volume"]:
            e = V/P["volume"](SimpleNamespace(**P["values"])) - 1
            say("volume", abs(e) < P["tol"], f"{e:.1e}")
        for o in P["others"]:
            p = {**P["values"], **o}
            try:
                b = s.rebuild(**o)
                say(f"rebuild {o}", len(b.solids) == 1 and not b.check(), f"{len(b.solids)} solids, {b.check()[:1]}")
                if P["volume"]:
                    e = b.volume/P["volume"](SimpleNamespace(**p)) - 1
                    say(f"rebuild {o}", abs(e) < P["tol"], f"volume {e:.1e}")
                os.makedirs(f"{here}/out", exist_ok=True)
                b.export(f"{here}/out/{name}@{P['others'].index(o)}.step")
                save(f"{name}@{P['others'].index(o)}", b)
            except Exception as e:
                say(f"rebuild {o}", False, f"{type(e).__name__}: {str(e)[:260]}")
        for i, (k, v) in enumerate(P["values"].items()):
            h, d = 1e-4*v, q["d_measure"][i]
            fd = (s.rebuild(**{k: v + h}).volume - s.rebuild(**{k: v - h}).volume)/(2*h)
            say(f"dV/d{k}", abs(fd - d)*v < 1e-6*V, f"{d:.8g}, differences {fd:.8g}")
        t1 = time.time()
        for order in (1, 2):
            M = s.mesh(P["size"], order=order)
            say(f"mesh of order {order}", M.n_inverted() == 0 and abs(M.measure()/V - 1) < (.1 if order == 1 else .01), f"inverted {M.n_inverted()}, volume {M.measure()/V - 1:.1e}")
        note.append(f"{sum(map(len, M.cells.values()))} tet10 {time.time() - t1:.1f} s")
        for f in (".step", ".igs"):
            s.export(f"{here}/out/{name}{f}")
            b = getattr(sc.Model(), "read_step" if f == ".step" else "read_iges")(f"{here}/out/{name}{f}")
            say(f"read {f}", len(b.solids) == 1 and abs(b.volume/V - 1) < 1e-7 and abs(b.area/A - 1) < 1e-7, f"{len(b.solids)} solids, volume {b.volume/V - 1:.1e}, area {b.area/A - 1:.1e}")
        save(name, s)
    note += sorted({f"warning: {str(w.message)[:200]}" for w in W})
    return bad, f"{time.time() - t0:.1f} s, " + "; ".join(note)


if __name__ == "__main__":
    a, names = sys.argv[1:], list(PARTS)
    if a and "/" in a[0]:
        i, n = map(int, a[0].split("/"))
        names = names[i - 1::n]
    elif a:
        names = a
    wrong = 0
    for n in names:
        try:
            bad, note = check(n)
        except Exception:
            bad, note = [traceback.format_exc()[-700:]], ""
        wrong += bool(bad)
        print("FAIL" if bad else "ok  ", n, note, *("\n      " + b for b in bad), flush=True)
    print(len(names) - wrong, "of", len(names))
    sys.exit(wrong > 0)
