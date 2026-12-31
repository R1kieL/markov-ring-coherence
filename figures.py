"""Vector figures from the proof and numerical illustrations."""

import os
from math import cos, pi, sin, sqrt
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

from examples import coefficient, estimate
from witnesses import SCALE, SPECTRUM32

OUT = Path(__file__).resolve().parent / "paper" / "figures"
INK = HexColor("#162536")
MUTE = HexColor("#526070")
GRID = HexColor("#d5dce2")
SEA = HexColor("#006f73")
PALE = HexColor("#e4f4f1")
RED = HexColor("#ac441e")
WARM = HexColor("#fff1e6")
WHITE = HexColor("#ffffff")


def start(name, height):
    OUT.mkdir(exist_ok=True, parents=True)
    c = Canvas(str(OUT / f"{name}.pdf"), pagesize=(460, height), invariant=True)
    c.setAuthor("")
    c.setTitle(name)
    return c


def label(c, x, y, text, size=8.5, color=INK, font="Helvetica", align="left"):
    c.setFont(font, size)
    c.setFillColor(color)
    fn = {
        "left": c.drawString,
        "right": c.drawRightString,
        "center": c.drawCentredString,
    }
    fn[align](x, y, text)


def line(c, x1, y1, x2, y2, color=INK, width=0.75, dash=False):
    c.setStrokeColor(color)
    c.setLineWidth(width)
    c.setDash([3, 2] if dash else [])
    c.line(x1, y1, x2, y2)
    c.setDash([])


def dot(c, x, y, color=SEA, size=2.7, hollow=False):
    c.setFillColor(WHITE if hollow else color)
    c.setStrokeColor(color)
    c.setLineWidth(1)
    c.circle(x, y, size, fill=1, stroke=1)


def path(c, pts, color, width=1.5, fill=None):
    c.setStrokeColor(color)
    c.setLineWidth(width)
    p = c.beginPath()
    p.moveTo(*pts[0])
    for pt in pts[1:]:
        p.lineTo(*pt)
    if fill is not None:
        p.close()
        c.setFillColor(fill)
    c.drawPath(p, stroke=1, fill=int(fill is not None))


def arrow(c, x1, y1, x2, y2, color=MUTE):
    line(c, x1, y1, x2, y2, color, 0.8)
    d = sqrt((x2 - x1) ** 2 + (y2 - y1) ** 2)
    nx, ny = (x2 - x1) / d, (y2 - y1) / d
    for j in (-1, 1):
        line(c, x2, y2, x2 - 4 * nx + j * 2 * ny, y2 - 4 * ny - j * 2 * nx, color, 0.8)


def slit():
    c = start("slit", 113)
    label(c, 5, 101, "A    The surviving gap", 9.5, INK, "Helvetica-Bold")
    c.setFillColor(PALE)
    c.rect(25, 16, 164, 75, stroke=0, fill=1)
    arrow(c, 25, 16, 197, 16, INK)
    arrow(c, 25, 16, 25, 94, INK)
    for j in range(3):
        x = 25 + j * 55
        label(c, x, 5, str(j), align="center")
    line(c, 80, 16, 80, 59, RED, 2.7)
    label(c, 88, 54, "height h", 8.2, RED)
    line(c, 25, 73, 135, 73, SEA, 0.9, True)
    dot(c, 25, 73)
    dot(c, 135, 73)
    label(c, 31, 79, "im", 9, SEA, "Helvetica-Oblique")
    label(c, 141, 70, "2 + im", 9, SEA, "Helvetica-Oblique")
    label(c, 190, 4, "Re q", 8, MUTE)
    line(c, 220, 4, 220, 109, GRID)
    label(c, 244, 101, "B    Reflected slits", 9.5, INK, "Helvetica-Bold")
    arrow(c, 251, 46, 451, 46, INK)
    arrow(c, 349, 5, 349, 94, INK)
    for j in (-1, 1):
        x = 349 + 55 * j
        line(c, x, 13, x, 79, RED, 2.5)
        label(c, x + 6, 34, str(j), 8.5, MUTE)
    arrow(c, 343, 86, 294, 86)
    arrow(c, 355, 86, 404, 86)
    c.setFillColor(WHITE)
    c.rect(343, 80, 12, 12, stroke=0, fill=1)
    label(c, 349, 82, "2", 9.5, INK, "Helvetica-Bold", "center")
    dot(c, 404, 63, RED, 2.1)
    label(c, 411, 61, "1 + is", 9, RED, "Helvetica-Oblique")
    label(c, 431, 34, "Re q", 8, MUTE)
    c.save()


def disks():
    c = start("disks", 115)
    label(c, 4, 102, "A    Project a uniform disk", 9.4, INK, "Helvetica-Bold")
    c.setFillColor(PALE)
    c.setStrokeColor(SEA)
    c.setLineWidth(1)
    c.circle(64, 64, 29, fill=1)
    for x in range(-24, 25, 6):
        h = sqrt(29**2 - x**2)
        line(c, 64 + x, 64 - h, 64 + x, 64 + h, SEA, 0.45)
    line(c, 29, 7, 99, 7, INK)
    pts = [
        (64 + 29 * cos(i * pi / 100), 7 + 15 * sin(i * pi / 100)) for i in range(101)
    ]
    path(c, pts, SEA, 1.1, PALE)
    arrow(c, 64, 32, 64, 24)
    label(c, 105, 9, "B(R)", 8, SEA)
    line(c, 144, 4, 144, 109, GRID)
    label(c, 157, 102, "B    Convolve in the plane", 9.4, INK, "Helvetica-Bold")
    for j in range(15, 0, -1):
        c.setFillColorRGB(
            1 - 0.78 * (16 - j) / 16, 1 - 0.38 * (16 - j) / 16, 1 - 0.36 * (16 - j) / 16
        )
        c.circle(226, 53, 2.6 * j, stroke=0, fill=1)
    for rad in (13, 26, 39):
        c.setStrokeColor(SEA)
        c.setLineWidth(0.6)
        c.circle(226, 53, rad)
    line(c, 305, 4, 305, 109, GRID)
    label(c, 320, 102, "C    Clip each radius", 9.4, INK, "Helvetica-Bold")
    line(c, 324, 23, 449, 23, MUTE)
    for radius, col in [(56, SEA), (34, RED)]:
        pts = [
            (385 + radius * cos(i * pi / 100), 23 + radius * sin(i * pi / 100))
            for i in range(101)
        ]
        path(c, pts, col, 1.35, PALE if col == SEA else WARM)
    label(c, 385, 83, "original", 8, SEA, align="center")
    label(c, 385, 37, "clipped", 8, RED, align="center")
    label(c, 351, 10, "-h", 8, RED, align="center")
    label(c, 419, 10, "h", 8, RED, align="center")
    c.save()


def threshold():
    c = start("threshold", 143)

    def x(m):
        return 42 + (m - 0.2) * 223

    def y(q):
        return 21 + (q + 0.12) * 580

    label(
        c,
        6,
        132,
        "Quadratic response of the log cost ratio",
        9.7,
        INK,
        "Helvetica-Bold",
    )
    for q in (-0.10, -0.05, 0, 0.05):
        line(c, x(0.2), y(q), x(2), y(q), MUTE if q == 0 else GRID, 0.65)
        label(
            c, x(0.2) - 7, y(q) - 3, f"{q:+.2f}" if q else "0", 8, MUTE, align="right"
        )
    for m in (0.2, 0.5, 1, 1.5, 2):
        label(c, x(m), 10, f"{m:g}", 8, MUTE, align="center")
    line(c, x(1), 20, x(1), 121, MUTE, 0.7, True)
    path(
        c,
        [(x(0.2 + j * 0.01), y(coefficient(0.2 + j * 0.01))) for j in range(181)],
        SEA,
    )
    for j in range(3, 20, 2):
        dot(c, x(j / 10), y(estimate(j / 10)), RED, 2.25, True)
    label(c, 442, 1, "Drift m", 8, MUTE, align="right")
    line(c, 276, 119, 293, 119, SEA, 1.4)
    label(c, 299, 116, "Continuum expansion", 8.5, INK)
    dot(c, 285, 106, RED, 2.25, True)
    label(c, 299, 103, "256 sites, speed amplitude 0.025", 8.5, INK)
    label(c, 47, 66, "The sign changes at m = 1", 8, INK)
    c.save()


def spectrum():
    c = start("spectrum", 115)

    def xp(z):
        return 22 + 185 * z

    def yp(z):
        return 53 + 59 * z

    line(c, 13, 53, 444, 53, GRID)
    line(c, 22, 8, 22, 100, GRID)
    for i, (a, b) in enumerate(SPECTRUM32):
        color = SEA if i == 1 else RED if i == 4 else INK
        for sign in (1, -1) if b else (1,):
            dot(
                c,
                xp(a / SCALE),
                yp(sign * b / SCALE),
                color,
                2.9 if i in (1, 4) else 1.45,
            )
    label(c, 2, 104, "Frequency", 8.4, MUTE)
    label(c, 441, 40, "Decay", 8.4, MUTE, align="right")
    label(c, 30, 88, "Fourth pair", 8.6, RED, "Helvetica-Bold")
    arrow(c, 76, 89, xp(0.383) - 4, yp(0.487) + 1, RED)
    label(c, 232, 63, "One ring, two spectral estimates", 8.7, INK, align="center")
    label(c, 23, 13, "First pair", 8.6, SEA, "Helvetica-Bold")
    arrow(c, 33, 24, xp(0.092) - 1, yp(-0.1) - 4, SEA)
    for j in (1, 2):
        label(c, xp(j), 42, str(j), 8, MUTE, align="center")
    c.save()


if __name__ == "__main__":
    os.environ.setdefault("SOURCE_DATE_EPOCH", "1798675200")
    slit()
    disks()
    threshold()
    spectrum()
