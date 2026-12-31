"""Eleven equally spaced states. The guilloche interprets the first harmonic."""

from math import cos, pi, sin

from edition import arc, mix, polar


def plate(p):
    x, y = 288, 190
    a, b, c = p.bg, p.fg, p.mark

    def at(r, t):
        return polar(x, y, r, t - pi / 2)

    def circle(r, col, w=0.55):
        p.dot(x, y, r, None, col, w)

    # Fine index marks on the rim, grouped into eleven divisions.
    for radius, shade, width in [
        (176, 0.24, 0.5),
        (166, 0.35, 0.5),
        (158, 0.7, 0.6),
        (150, 0.3, 0.5),
        (138, 0.5, 0.52),
        (134, 0.25, 0.6),
        (48, 0.6, 0.7),
        (39, 0.28, 0.55),
    ]:
        circle(radius, mix(a, c, shade), width)
    for j in range(11 * 20):
        t = j * 2 * pi / 220
        hi = 173 if j % 5 == 0 else 170
        p.line(
            [at(167, t), at(hi, t)],
            mix(a, c, 0.78 if j % 5 == 0 else 0.47),
            0.75 if j % 5 == 0 else 0.44,
        )
    # Harmonic traces span the annulus. Every line closes after eleven cycles.
    for j in range(75):
        q = j / 74
        col = mix("#5ba0a3", b, 0.23 + 0.65 * q)
        pts = []
        for i in range(793):
            t = 2 * pi * i / 792
            r = (
                91
                + 36 * cos(11 * t - 2.9 * q)
                + 10 * sin(11 * t + 1.4 * q)
                + 14 * (q - 0.5)
            )
            pts.append(at(r, t - 0.11 * q))
        p.line(pts, col, 0.37)
    for j in range(11):
        t = j * 2 * pi / 11
        t2 = (j + 1) * 2 * pi / 11
        p.line([at(40, t), at(147, t)], mix(a, c, 0.64), 0.44)
        p.line([at(53, t), at(134, t2)], mix(a, b, 0.40), 0.45)
        p.line([at(50, t), at(134, t2 + 2 * pi / 11)], mix(a, b, 0.30), 0.42)
        path = arc(x, y, 150, t - pi / 2 + 0.09, t2 - pi / 2 - 0.1)
        p.line(path, c, 1)
        tx, ty = path[-1]
        p.line([at(148, t2 - 0.14), (tx, ty), at(152, t2 - 0.14)], fill=c, close=True)
        for r, rr, ink in [
            (150, 10.6, a),
            (150, 7.9, c),
            (150, 5.7, a),
            (150, 3.5, b),
            (137, 1.45, b),
            (47, 1.1, c),
        ]:
            p.dot(*at(r, t), rr, ink)
    for j in range(66):
        t = 2 * pi * j / 66
        p.line([at(18, t), at(35 if j % 6 == 0 else 29, t)], mix(a, c, 0.88), 0.48)
    circle(14, c, 0.66)
    p.dot(x, y, 4, c)
    # Axial fiducials.
    for side in (-1, 1):
        p.line([(x + side * 188, y), (x + side * 243, y)], mix(a, b, 0.44), 0.6)
        p.dot(x + side * 188, y, 1.6, c)
        for d in (0, 1, 2):
            p.dot(x + side * (252 + d * 6), y, 1.25 - 0.32 * d, c)
