"""Boolean cases, written once against a small backend interface implemented for structCAD and for OCCT."""
import math
import random


def cases(k):
    """k: backend with box(o, d), cyl(o, axis, r, h), cone(o, axis, r1, r2, h), sphere(c, r), torus(c, axis, R, r),
    rot(s, origin, axis, angle), fuse, cut, common. Yields (name, thunk)."""
    B, C, S = k.box, k.cyl, k.sphere
    X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    yield "box-hole", lambda: k.cut(B((0, 0, 0), (4, 3, 1)), C((2, 1.5, 0), Z, .5, 1))
    yield "box-hole-long-tool", lambda: k.cut(B((0, 0, 0), (4, 3, 1)), C((2, 1.5, -1), Z, .5, 3))
    yield "box-blind-hole", lambda: k.cut(B((0, 0, 0), (4, 3, 1)), C((2, 1.5, .4), Z, .5, 2))
    yield "box+box-overlap", lambda: k.fuse(B((0, 0, 0), (2, 2, 2)), B((1, 1, 1), (2, 2, 2)))
    yield "box-box-overlap", lambda: k.cut(B((0, 0, 0), (2, 2, 2)), B((1, 1, 1), (2, 2, 2)))
    yield "box&box-overlap", lambda: k.common(B((0, 0, 0), (2, 2, 2)), B((1, 1, 1), (2, 2, 2)))
    yield "box+box-shared-face", lambda: k.fuse(B((0, 0, 0), (2, 2, 2)), B((2, 0, 0), (1, 2, 2)))
    yield "box+box-part-face", lambda: k.fuse(B((0, 0, 0), (2, 2, 2)), B((2, .5, .5), (1, 1, 1)))
    yield "box+box-coplanar-sides", lambda: k.fuse(B((0, 0, 0), (2, 2, 2)), B((1, 0, 0), (3, 1, 1)))
    yield "box-box-slot", lambda: k.cut(B((0, 0, 0), (4, 2, 2)), B((1, 0, 1), (1, 2, 1)))
    yield "box-box-inside", lambda: k.cut(B((0, 0, 0), (4, 4, 4)), B((1, 1, 1), (1, 1, 1)))
    yield "box-box-two-pieces", lambda: k.cut(B((0, 0, 0), (4, 1, 1)), B((1, -1, -1), (1, 3, 3)))
    yield "box=box", lambda: k.fuse(B((0, 0, 0), (2, 2, 2)), B((0, 0, 0), (2, 2, 2)))
    yield "box+cyl-boss", lambda: k.fuse(B((0, 0, 0), (4, 4, 1)), C((2, 2, 1), Z, 1, 2))
    yield "box+cyl-embedded", lambda: k.fuse(B((0, 0, 0), (4, 4, 1)), C((2, 2, .3), Z, 1, 2))
    yield "box-cyl-edge", lambda: k.cut(B((0, 0, 0), (4, 4, 1)), C((4, 2, 0), Z, 1, 1))
    yield "box-cyl-corner", lambda: k.cut(B((0, 0, 0), (4, 4, 1)), C((4, 4, 0), Z, 1, 1))
    yield "cyl+cyl-T", lambda: k.fuse(C((0, 0, -3), Z, 1, 6), C((0, 0, 0), X, .6, 3))
    yield "cyl&cyl-skew", lambda: k.common(C((0, 0, -3), Z, 1, 6), C((-3, .35, .1), X, .8, 6))
    yield "cyl-cyl-cross", lambda: k.cut(C((0, 0, -3), Z, 1, 6), C((-3, 0, 0), X, .5, 6))
    yield "cyl+cyl-oblique", lambda: k.fuse(C((0, 0, 0), Z, 1, 6), C((0, 0, 3), (1, 0, 1), .5, 4))
    yield "tube", lambda: k.cut(C((0, 0, 0), Z, 1, 4), C((0, 0, 0), Z, .9, 4))
    yield "cyl+cyl-coaxial-stack", lambda: k.fuse(C((0, 0, 0), Z, 1, 2), C((0, 0, 2), Z, 1, 2))
    yield "cyl+cyl-step", lambda: k.fuse(C((0, 0, 0), Z, 1, 2), C((0, 0, 2), Z, .5, 2))
    yield "box&sphere", lambda: k.common(B((0, 0, 0), (2, 2, 2)), S((1, 1, 1), 1.2))
    yield "box-sphere-corner", lambda: k.cut(B((0, 0, 0), (2, 2, 2)), S((2, 2, 2), 1))
    yield "box-sphere-cavity", lambda: k.cut(B((0, 0, 0), (2, 2, 2)), S((1, 1, 1), .5))
    yield "sphere-cyl", lambda: k.cut(S((0, 0, 0), 2), C((0, 0, -3), Z, .7, 6))
    yield "sphere-cyl-offset", lambda: k.cut(S((0, 0, 0), 2), C((.4, .3, -3), Z, .7, 6))
    yield "sphere+sphere", lambda: k.fuse(S((0, 0, 0), 1), S((1.2, .3, .1), .8))
    yield "cone-cyl", lambda: k.cut(k.cone((0, 0, 0), Z, 2, 1, 3), C((-3, 0, 1.2), X, .5, 6))
    yield "cone-apex&box", lambda: k.common(k.cone((0, 0, 0), Z, 2, 0, 3), B((-3, -3, .5), (6, 6, 4)))
    yield "cone-apex-box-side", lambda: k.cut(k.cone((0, 0, 0), Z, 2, 0, 3), B((.4, -3, -1), (6, 6, 6)))
    yield "torus-box", lambda: k.cut(k.torus((0, 0, 0), Z, 3, 1), B((0, 0, -2), (5, 5, 4)))
    yield "torus+cyl", lambda: k.fuse(k.torus((0, 0, 0), Z, 3, 1), C((-5, .2, .1), X, .5, 10))
    yield "torus&sphere", lambda: k.common(k.torus((0, 0, 0), Z, 3, 1), S((3, .3, .2), 1.2))

    def plate():
        s = B((0, 0, 0), (10, 6, .5))
        for i in range(4):
            for j in range(2):
                s = k.cut(s, C((1.5 + 2.3 * i, 1.7 + 2.6 * j, -.1), Z, .3 + .1 * i, 1))
        return s
    yield "plate-8-holes", plate

    def bracket():
        s = k.fuse(B((0, 0, 0), (6, 4, .5)), B((0, 0, .5), (.5, 4, 3)))
        s = k.fuse(s, k.rot(B((.5, 1.75, .5), (1.5, .5, 1.5)), (.5, 0, .5), Y, .2))
        s = k.cut(s, C((4, 2, 0), Z, .6, .5))
        return k.cut(s, C((0, 2, 2.4), X, .5, .5))
    yield "bracket", bracket
    # tangent or degenerate configurations
    yield "hard-cyl+cyl-equal-cross", lambda: k.fuse(C((0, 0, -3), Z, 1, 6), C((-3, 0, 0), X, 1, 6))
    yield "hard-cyl&cyl-equal-cross", lambda: k.common(C((0, 0, -3), Z, 1, 6), C((-3, 0, 0), X, 1, 6))
    yield "hard-box+cyl-tangent-side", lambda: k.fuse(B((0, 0, 0), (2, 2, 2)), C((1, 1, 2), Z, 1, 1))
    yield "hard-box-cyl-tangent-round", lambda: k.common(B((0, 0, 0), (2, 2, 2)), C((1, 1, 0), Z, 1, 2))
    yield "hard-fillet-tool", lambda: k.cut(B((0, 0, 0), (2, 2, 2)), k.cut(B((0, 0, 0), (.5, .5, 2)), C((.5, .5, 0), Z, .5, 2)))
    yield "hard-sphere-tangent-plane", lambda: k.fuse(B((0, 0, 0), (2, 2, 1)), S((1, 1, 1.5), .5))
    yield "hard-cyl+sphere-cap", lambda: k.fuse(C((0, 0, 0), Z, 1, 3), S((0, 0, 3), 1))
    yield "hard-touching-edge", lambda: k.fuse(B((0, 0, 0), (1, 1, 1)), B((1, 1, 0), (1, 1, 1)))
    yield "hard-near-coincident", lambda: k.fuse(B((0, 0, 0), (1, 1, 1)), B((1 - 1e-5, .2, .2), (1, .5, .5)))
    N = lambda o, r1, r2, h, axis=Z: k.cone(o, axis, r1, r2, h)
    yield "cone-cone-nested", lambda: k.cut(N((0, 0, 0), 2, 0, 3), N((0, 0, .1), 1.2, 0, 1.8))
    yield "cone-cone-parallel-wall", lambda: k.cut(N((0, 0, 0), 2, 0, 3), N((0, 0, 0), 1.8, 0, 2.7))
    yield "cone&cone-opposed", lambda: k.common(N((0, 0, 0), 2, 0, 3), N((0, 0, 3), 2, 0, 3, (0, 0, -1)))
    yield "cone+cone-apex-through-base", lambda: k.fuse(N((0, 0, 0), 2, 0, 3), N((0, .3, 1), 1, 0, 4, (0, 0, -1)))
    yield "box-cone-apex-inside", lambda: k.cut(B((-3, -3, 0), (6, 6, 4)), N((.2, .1, 0), 2, 0, 3))
    yield "sphere-cone-apex-inside", lambda: k.cut(S((0, 0, 0), 2), N((0, 0, -3), 1, 0, 3.5))
    yield "cyl+cone-apex-inside", lambda: k.fuse(C((0, 0, 0), Z, 1, 2), N((3, 0, 1), .6, 0, 2.7, (-1, 0, 0)))
    yield "hard-small-hole", lambda: k.cut(B((0, 0, 0), (100, 100, 1)), C((50, 50, 0), Z, .05, 1))
    rnd = random.Random(1)
    for i in range(24):
        def one(i=i, d=[rnd.random() for _ in range(16)]):
            a = B((0, 0, 0), (1 + d[0], 1 + d[1], 1 + d[2]))
            kind = i % 4
            o = (d[3], d[4], d[5])
            if kind == 0:
                b = k.rot(B(o, (.4 + d[6], .4 + d[7], .4 + d[8])), o, (d[9] - .5, d[10] - .5, d[11] + .1), 3 * d[12])
            elif kind == 1:
                b = C(o, (d[6] - .5, d[7] - .5, d[8] - .5), .2 + .5 * d[9], .5 + 2 * d[10])
            elif kind == 2:
                b = k.cone(o, (d[6] - .5, d[7] - .5, d[8] - .5), .2 + .5 * d[9], .1 + .3 * d[11], .5 + 2 * d[10])
            else:
                b = k.torus(o, (d[6] - .5, d[7] - .5, d[8] - .5), .5 + .4 * d[9], .1 + .25 * d[10])
            return (k.fuse, k.cut, k.common)[i // 4 % 3](a, b)
        yield f"random-{i:02d}-{('box', 'cyl', 'cone', 'torus')[i % 4]}-{('fuse', 'cut', 'common')[i // 4 % 3]}", one
