"""The requests that only the arrangement of the moved surfaces makes (src/arrange.inl), again with other last digits, at other scales, and with derivatives against rebuilds.

    python variants.py rule|structural seed [seed ...] [--n=50]    one line for each seed: made with equal volume (variants), volume ratio at scales 1e-3 and 1e3, error of dV/dt"""
import sys
import warnings
import numpy as np
import rule
import structural
import structcad as sc


def solid(m, P, k):
    def made(p):
        v = [[c * k for c in x] if isinstance(x, (tuple, list)) else x for x in p.v]
        if p.kind == "box":
            return m.box(*(float(b - a) for a, b in zip(*v)), origin=tuple(map(float, v[0])))
        if p.kind == "sphere":
            return m.sphere(v[1] * k, center=tuple(map(float, v[0])))
        o, a, l, r0, r1 = v[0], p.v[1], v[2] * k, v[3] * k, v[4] * k
        return m.cylinder(r0, l, origin=tuple(o), axis=tuple(a)) if r0 == r1 else m.cone(r0, r1, l, origin=tuple(o), axis=tuple(a))
    s = made(P[0])
    for p in P[1:]:
        s = s + made(p) if p.sign > 0 else s - made(p)
    return s


def moved(P, side, kind, t, pick, k=1.):
    m = sc.Model(t=t * k)
    s = solid(m, P, k)
    if kind == "offset":
        return m, s.offset(side * m["t"])
    smooth = {e.index for e in s.edges if e.angle is not None and e.angle < 1e-2}
    flat = [f for f in s.faces if f.type == "plane" and not any(e.index in smooth for e in f.edges)]
    o = flat[pick(len(flat))]
    on = [f for f in flat if abs(np.dot(np.array(f.point) - o.point, o.normal)) < 1e-9 * k and np.dot(f.normal, o.normal) > .999]
    return m, s.shell(m["t"], open=on, outward=side > 0)


def look(seed, draw, n):
    def one(t=1., k=1.):
        g = np.random.default_rng(seed)
        P, _, side, _, kind, d = draw(g)
        return moved(P, side, kind, d * t, lambda c: int(g.integers(c)), k)
    m, r = one()
    V, t0, bad = r.volume, m["t"].value, 0
    dV = float(r._props()[1][0, 0])
    g = np.random.default_rng(1)
    for _ in range(n):
        try:
            bad += abs(one(1 + g.uniform(-1, 1) * 1e-9)[1].volume / V - 1) > 1e-6
        except (ValueError, RuntimeError):
            bad += 1
    scale = [one(k=k)[1].volume / V / k**3 - 1 for k in (1e-3, 1e3)]
    h = 1e-4
    diff = (one(1 + h)[1].volume - one(1 - h)[1].volume) / (2 * h * t0)
    return f"{seed} variants {n - bad}/{n} scales {scale[0]:.1e} {scale[1]:.1e} dV/dt {dV:.8g} rebuilt {diff:.8g} error {abs(diff - dV) / max(abs(dV), 1e-9):.1e}"


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    count = next((int(x[4:]) for x in sys.argv if x.startswith("--n=")), 50)
    for q in sys.argv[2:]:
        if q[0] != "-":
            try:
                print(look(int(q), {"rule": rule.request, "structural": structural.request}[sys.argv[1]], count), flush=True)
            except (ValueError, RuntimeError) as e:
                print(q, "FAILED", str(e)[-160:], flush=True)
