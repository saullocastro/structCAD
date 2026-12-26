"""Fillets with a radius larger than the face beside the edge, on ordinary parts: python larger.py [folder]

Every result is compared with the definition, without the kernel: `rule` is the region between the edge and the rolling ball as an inequality for points, and its volume a sum over a fine grid of a
closed formula or an integral. The folder gets STEP files and the edges for larger_occ.py."""
import json
import math
import os
import sys
import time
import warnings
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import structcad as sc  # noqa: E402
import structcad.io  # noqa: E402
import rolled  # noqa: E402


def near(f):
    return lambda e: all(abs(f(*e.point_at(t))) < 1e-6 for t in (.1, .5, .8))


def cliff_area(h, r, a=math.pi / 2):
    """Area and first moments (along the floor and up) between a floor, a wall of height h at the angle a, and a ball of radius r on the floor and on the top of the wall."""
    q = np.array([h * math.cos(a), h * math.sin(a)])
    c = np.array([q[0] + math.sqrt(r * r - (r - q[1])**2), r])
    P = [np.zeros(2), np.array([c[0], 0.]), q]                      # triangle less the segment of the circle
    A = .5 * (P[1][0] * P[2][1] - P[1][1] * P[2][0])
    S = A * sum(P) / 3
    d = np.linalg.norm(P[1] - P[2])
    w = 2 * math.asin(d / 2 / r)
    B = r * r / 2 * (w - math.sin(w))
    m = (P[1] + P[2]) / 2 - c
    g = c + m / np.linalg.norm(m) * (4 * r * math.sin(w / 2)**3 / (3 * (w - math.sin(w))))
    return A - B, S - B * g


def cases():
    """name, part, radius, edges, change of the volume by a formula (None: no formula; "none": no ball fits)."""
    m, box = sc.Model(), lambda *a: sc.Model.box(m, *a[:3], origin=a[3:] or (0, 0, 0))
    A = cliff_area(3, 5)[0]
    yield "step lower than r", box(40, 30, 10) + box(20, 30, 3, 0, 0, 10), 5, near(lambda x, y, z: abs(x - 20) + abs(z - 10)), 30 * A
    A2, S2 = cliff_area(3, 5)
    yield "boss lower than r", box(60, 60, 10) + m.cylinder(10, 3, origin=(30, 30, 10)), 5, near(lambda x, y, z: abs(math.hypot(x - 30, y - 30) - 10) + abs(z - 10)), 2 * math.pi * (10 * A2 + S2[0])
    b = box(40, 30, 10)
    t = 8 * math.tan(math.pi / 8)
    yield "edge beside a chamfer", b.chamfer(3, near(lambda x, y, z: abs(x - 40) + abs(z - 10))), 8, near(lambda x, y, z: abs(x - 37) + abs(z - 10)), -30 * (8 * t - 64 * math.pi / 8)
    yield "narrow ledge, wall behind", box(40, 30, 10) + box(37, 30, 10, 0, 0, 10), 5, near(lambda x, y, z: abs(x - 40) + abs(z - 10)), -30 * A
    yield "flange narrower than r", box(23, 30, 10) + box(20, 30, 20, 0, 0, 10), 5, near(lambda x, y, z: abs(x - 20) + abs(z - 10)), 30 * A

    def pocket(n=200000):                                           # the walls do not meet: height below the ball above the floor of 30 by 20
        c = math.sqrt(25 - 4)
        f = lambda x: np.where(x < c, 5 - np.sqrt(25 - (np.minimum(x, c) - c)**2), 0)      # height of the blend at a distance x from a wall
        g, w = np.polynomial.legendre.leggauss(60)
        u, w = (g + 1) * c / 2, w * c / 2                            # the blend at x reaches over 30 - 2 x: integral of the height over the frame where the distance is x
        return float(np.sum(w * f(u) * (2 * (30 - 2 * u) + 2 * (20 - 2 * u))))
    yield "pocket shallower than r", box(60, 40, 10) - box(30, 20, 9, 15, 10, 7), 5, near(lambda x, y, z: z - 7), pocket()
    yield "top beside small fillet", box(4, 30, 10).fillet(2, near(lambda x, y, z: abs(x - 4) + abs(z - 10))), 3, near(lambda x, y, z: abs(x) + abs(z - 10)), "none"
    yield "thin plate edge", box(40, 30, 4), 5, near(lambda x, y, z: abs(x - 40) + abs(z - 4)), "none"
    yield "rib thinner than 2r", box(6, 30, 20), 3.5, near(lambda x, y, z: abs(z - 20) + min(abs(x), abs(x - 6))), "none"
    yield "wall near plate edge", box(43, 30, 10) + box(20, 30, 20, 20, 0, 10), 5, near(lambda x, y, z: abs(x - 40) + abs(z - 10)), 30 * A
    def ring(R, r, wall):
        """Fillet of radius r at the foot of a cylinder R, without the part beyond a plane at the distance `wall` from the axis: by angle and distance from the axis."""
        g, w = np.polynomial.legendre.leggauss(40)
        e = math.acos(wall / (R + r))                                   # within this angle the plane cuts the ring
        s = 0.
        for lo, hi, cut in ((0., e, True), (e, math.pi, False)):
            for a, wa in zip((g + 1) / 2 * (hi - lo) + lo, w * (hi - lo) / 2):
                X = (wall / math.cos(a) if cut else R + r) - R
                t = (g + 1) / 2                                          # x = R + X t: the height r - sqrt(r^2 - (r - X t)^2) has a root at t = 0
                x = X * t * t
                s += 2 * wa * np.sum(w / 2 * 2 * t * X * (r - np.sqrt(np.maximum(0, r * r - (r - x)**2))) * (R + x))
        return float(s)
    yield "boss at rib", box(60, 60, 10) + m.cylinder(8, 20, origin=(30, 30, 10)) + box(10, 30, 20, 40, 15, 10), 3, near(lambda x, y, z: abs(math.hypot(x - 30, y - 30) - 8) + abs(z - 10)), ring(8, 3, 10)
    yield "counterbore floor", box(60, 60, 20) - m.cylinder(6, 40, origin=(30, 30, -5)) - m.cylinder(9, 40, origin=(30, 30, 14)), 4, near(lambda x, y, z: abs(math.hypot(x - 30, y - 30) - 9) + abs(z - 14)), 2 * math.pi * (9 * cliff_area(3, 4)[0] - cliff_area(3, 4)[1][1])
    yield "pocket near side", box(60, 40, 20) - box(30, 20, 30, 27, 10, 10), 4, near(lambda x, y, z: abs(x - 60) + abs(z - 20)), None
    yield "boss near side", box(60, 40, 10) + m.cylinder(6, 15, origin=(52, 20, 10)), 4, near(lambda x, y, z: abs(math.hypot(x - 52, y - 20) - 6) + abs(z - 10)), rolled.volume(6, 8, 4)
    yield "boss over edge", box(60, 40, 10) + (m.cylinder(10, 15, origin=(52, 20, 10)) & box(60, 40, 60)), 4, near(lambda x, y, z: abs(math.hypot(x - 52, y - 20) - 10) + abs(z - 10)), None
    yield "two steps", box(40, 30, 10) + box(23, 30, 3, 0, 0, 10) + box(20, 30, 20, 0, 0, 10), 8, near(lambda x, y, z: abs(x - 23) + abs(z - 10)), 30 * cliff_area(3, 8)[0]
    # over a small face onto the next one: the blend of the sharp corner
    corner = 1 - math.pi / 4
    b = box(40, 30, 20)
    yield "over a chamfer", b.chamfer(3, near(lambda x, y, z: abs(x - 40) + abs(z - 20))), 12, near(lambda x, y, z: abs(x - 37) + abs(z - 20)), 30 * (4.5 - 144 * corner)
    yield "over a chamfer, too small", b.chamfer(3, near(lambda x, y, z: abs(x - 40) + abs(z - 20))), 40, near(lambda x, y, z: abs(x - 37) + abs(z - 20)), "none"
    w = box(40, 30, 10) + box(10, 30, 20, 0, 0, 10)
    yield "over a chamfered foot", w.chamfer(2, near(lambda x, y, z: abs(x - 10) + abs(z - 10))), 7, near(lambda x, y, z: abs(x - 12) + abs(z - 10)), 30 * (49 * corner - 2)
    c = m.cylinder(10, 20)
    yield "over a chamfered rim", c.chamfer(1, near(lambda x, y, z: z - 20)), 4, near(lambda x, y, z: abs(math.hypot(x, y) - 9) + abs(z - 20)), 2 * math.pi * (.5 * (10 - 1 / 3) - (16 * corner * 10 - 16 * 4 * (1 / 2 - math.pi / 4 + 1 / 3)))


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    out, data = sys.argv[1] if len(sys.argv) > 1 else None, []
    for i, (name, s, r, f, want) in enumerate(cases()):
        E = [e for e in s.edges if f(e)]
        t = time.perf_counter()
        try:
            q = s.fillet(r, E)
            dv = q.volume - s.volume
            text = f"{dv:+.9f}, formula " + (f"{want:+.9f}, difference {dv - want:.1e}" if isinstance(want, float) else str(want)) + f", check {len(q.check())}"
        except (ValueError, RuntimeError) as x:
            text = "refused: " + (str(x) if "with the ball" not in str(x) else "with the ball" + str(x).split("with the ball")[1])[:230]
        print(f"{i:2d} {name:26s} {1e3 * (time.perf_counter() - t):6.1f} ms  {text}", flush=True)
        if out:
            os.makedirs(out, exist_ok=True)
            sc.io.write_step(s, f"{out}/{i}.step")
            data.append(dict(n=name, r=r, e=[[list(map(float, e.point_at(t))) for t in (.2, .5, .8)] for e in E]))
    if out:
        json.dump(data, open(f"{out}/list.json", "w"))
