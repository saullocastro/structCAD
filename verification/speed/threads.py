"""Meshes with 1, 2, 4 and 7 threads: equal to the last bit, and the time: python threads.py [--root=OTHER COPY] [--small]

--small meshes two small models once with the threads of OMP_NUM_THREADS, for a run under valgrind (helgrind or drd, --fair-sched=yes)."""
import hashlib
import os
import sys
import time
import warnings
q = dict((x[2:].split("=") + [""])[:2] for x in sys.argv[1:] if x[:2] == "--")
sys.path.insert(0, os.path.join(q.get("root") or os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."), "python"))
import numpy as np  # noqa: E402
import structcad as sc  # noqa: E402
warnings.simplefilter("ignore")


def stack(m, n, holes=True):
    """n x n x 2 blocks that share faces, with holes and balls inside."""
    at = [(i, j, k) for i in range(n) for j in range(n) for k in range(2)]
    s = [m.box(1, 1, 1, origin=p) for p in at]
    if holes:
        s = [b - (m.sphere(.3, center=(x + .5, y + .5, z + .5)) if (x + y + z) % 3 == 0 else m.cylinder(.2, 1, origin=(x + .5, y + .5, z))) for b, (x, y, z) in zip(s, at)]
    a = s[0]
    for b in s[1:]:
        a = a.fragment(b)
    return a


def apart(m, n):
    return m.collect([(m.box(1, 1, 1, origin=(2 * i, 0, 0)) - m.cylinder(.2 + .02 * i, 1, origin=(2 * i + .5, .5, 0))).fillet(.05) for i in range(n)])


def digest(M):
    h = hashlib.sha256(np.ascontiguousarray(M.nodes).tobytes())
    for k in sorted(M.cells):
        h.update(np.ascontiguousarray(M.cells[k]).tobytes())
    h.update(np.ascontiguousarray(M.jacobian()).tobytes())
    return h.hexdigest()[:12]


if __name__ == "__main__":
    m = sc.Model(r=.2)
    if "small" in q:
        for o in (1, 2):
            print(digest(apart(m, 3).mesh(.5, order=o)), digest(stack(m, 1).mesh(.5, order=o)))
        sys.exit()
    for name, s, h in (("18 blocks that share faces", stack(m, 3), .12), ("8 parts side by side", apart(m, 8), .08), ("one part", stack(m, 1, False).solids[0] - m.sphere(.3, center=(.5, .5, .5)), .06)):
        for o in (1, 2):
            R, T = [], []
            for n in (1, 2, 4, 7):
                os.environ["OMP_NUM_THREADS"] = str(n)
                t = time.perf_counter()
                M = s.mesh(h, order=o)
                T.append(time.perf_counter() - t)
                R.append(digest(M))
            print(f"{name}, order {o}: {len(M.nodes)} nodes, {'equal' if len(set(R)) == 1 else 'DIFFERENT'} {R[0]}, " + " ".join(f"{t:.2f}" for t in T) + " s with 1, 2, 4, 7 threads", flush=True)
