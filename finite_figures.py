"""Deterministic vector illustrations for the fixed-period manuscript."""

from math import atanh, cos, exp, pi, sin, sinh, tan, tanh
import os
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

OUT = Path(__file__).resolve().parent / "paper" / "figures"
INK = HexColor("#162635")
LIGHT = HexColor("#d5dfe4")
GREY = HexColor("#536677")
SEA = HexColor("#006d72")
RED = HexColor("#b04621")
PALE = HexColor("#e3f4f1")
WARM = HexColor("#fff2e7")
WHITE = HexColor("#ffffff")


def canvas(name, height, title):
    c = Canvas(
        str(OUT / ("finite-" + name + ".pdf")), pagesize=(460, height), invariant=True
    )
    c.setTitle(title)
    c.setAuthor("")
    return c


def line(c, x, y, X, Y, col=INK, width=0.75, dash=False):
    c.setLineWidth(width)
    c.setStrokeColor(col)
    c.setDash([3, 2] if dash else [])
    c.line(x, y, X, Y)
    c.setDash([])


def path(c, points, col, width=1.5, fill=None):
    p = c.beginPath()
    p.moveTo(*points[0])
    for a, b in points[1:]:
        p.lineTo(a, b)
    c.setStrokeColor(col)
    c.setLineWidth(width)
    if fill is not None:
        c.setFillColor(fill)
        p.close()
    c.drawPath(p, stroke=1, fill=int(fill is not None))


def dot(c, x, y, col=SEA, r=2, hollow=False):
    c.setLineWidth(0.9)
    c.setStrokeColor(col)
    c.setFillColor(WHITE if hollow else col)
    c.circle(x, y, r, fill=1, stroke=1)


def label(c, x, y, txt, size=8.5, col=INK, bold=False, align="left"):
    c.setFillColor(col)
    c.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    method = {
        "left": c.drawString,
        "center": c.drawCentredString,
        "right": c.drawRightString,
    }
    method[align](x, y, txt)


def cost():
    c = canvas("cost", 142, "Finite-state dissipation")

    def x(n):
        return 29 + 19.3 * (n - 5)

    def y(v):
        return 19 + 56 * (v - 1)

    def val(q, n):
        h = pi / n
        b = q * tan(h)
        return atanh(b) / b / (cos(h) ** 2)

    label(c, 0, 131, "Minimum cost divided by the large-ring limit", 9.7, INK, True)
    for v in [1, 1.25, 1.5, 2, 2.5]:
        line(c, x(5), y(v), x(26), y(v), GREY if v == 1.25 else LIGHT, 0.75, v == 1.25)
        label(c, x(5) - 6, y(v) - 3, f"{v:.2f}", 8, GREY, align="right")
    for n in [5, 8, 10, 11, 14, 18, 22, 26]:
        label(c, x(n), 7, str(n), 8, GREY, align="center")
    label(c, x(26) + 12, 7, "N", 8, GREY)
    for q, col in [(1, GREY), (3, RED), (2, SEA)]:
        pts = [(x(n), y(val(q, n))) for n in range(5, 27) if q * tan(pi / n) < 1]
        path(c, pts, col, 1.25)
        for xp, yp in pts:
            dot(c, xp, yp, col, 1.2)
        x0 = 272 + 57 * (q - 1)
        line(c, x0, 115, x0 + 11, 115, col, 1.5)
        label(c, x0 + 15, 112, f"q = {q}", 8.5, col)
    for n in (10, 11):
        dot(c, x(n), y(val(2, n)), SEA, 2.5, True)
    label(c, 429, 38, "Budget 1.25", 8, GREY, align="right")
    label(c, 267, 130, "q = frequency / decay", 8, GREY)
    c.save()


def images():
    c = canvas("images", 104, "The periodic images of an open gap")

    def x(j):
        return 45 + 30 * j

    c.setFillColor(PALE)
    c.rect(x(0), 50, x(5) - x(0), 45, fill=1, stroke=0)
    line(c, 4, 50, 453, 50, GREY, 0.7)
    for j in (0, 5, 10):
        line(c, x(j), 33 if j == 5 else 11, x(j), 95, GREY, 0.65, True)
        label(c, x(j) + 4, 39, str(j), 8, GREY)
    for j in (-1, 1, 9, 11):
        plus = j in (1, 11)
        col = SEA if plus else RED
        line(c, x(j), 20, x(j), 80, col, 2.3)
        dot(c, x(j), 80, col, 1.9)
        dot(c, x(j), 20, col, 1.9)
        label(c, x(j), 7, str(j), 8.5, col, align="center")
        label(c, x(j), 87, "+" if plus else "-", 12, col, True, "center")
    label(c, 95, 84, "Original strip", 9, INK, True)
    label(c, 95, 70, "N = 5", 8.5, GREY)
    label(c, 220, 76, "Reflection at 5", 8.5, GREY)
    label(c, 199, 22, "A period spans ten units", 8, GREY, align="center")
    line(c, x(1), 29, x(11), 29, LIGHT, 0.7)
    label(c, 446, 40, "Re q", 8, GREY, align="right")
    c.save()


def bessel(x):
    a = 1.0
    s = a
    for n in range(1, 44):
        a *= x * x / (4 * n * n)
        s += a
    return s


def disks():
    c = canvas("disks", 133, "Radial smoothing and clipping")
    k = pi / 8
    R = 3.5
    t = 1.0

    def conv(r):
        return sum(
            u
            / (2 * t)
            * exp(-(u * u + r * r) / (4 * t))
            * bessel(r * u / (2 * t))
            * bessel(k * u)
            * R
            / 180
            for u in [(j + 0.5) * R / 180 for j in range(180)]
        )

    grid = [j / 20 for j in range(121)]
    data = [conv(r) for r in grid]
    for offset, title in [
        (0, "A    The weighted disk"),
        (234, "B    Divide the smoothed density by its weight"),
    ]:
        label(c, offset + 2, 121, title, 8.7, INK, True)

        def x(r):
            return offset + 21 + r * 31

        def y(v):
            return 19 + 53 * v

        for v in [0, 0.5, 1, 1.5]:
            line(c, x(0), y(v), x(6), y(v), LIGHT, 0.65)
            label(c, x(0) - 5, y(v) - 3, f"{v:g}", 7.5, GREY, align="right")
        for r in [0, 1, 2, 3.5, 5, 6]:
            label(c, x(r), 8, f"{r:g}", 7.5, GREY, align="center")
        label(c, x(6) + 7, 8, "r", 8, GREY)
        line(c, x(R), y(0), x(R), y(1.65), GREY, 0.7, True)
        if offset == 0:
            path(
                c,
                [(x(r), y(bessel(k * r))) for r in grid if r <= R]
                + [(x(R), y(0)), (x(6), y(0))],
                SEA,
                1.4,
            )
            path(c, [(x(r), y(z)) for r, z in zip(grid, data)], RED, 1.5)
            label(c, x(4), 92, "Original", 8, SEA)
            label(c, x(3.9), 54, "Smoothed", 8, RED)
        else:
            pts = [(x(r), y(z / bessel(k * r))) for r, z in zip(grid, data)]
            path(c, [(x(0), y(0))] + pts[:71] + [(x(R), y(0))], PALE, 0.3, PALE)
            path(c, pts, RED, 1.4)
            path(c, pts[:71], SEA, 1.7)
            label(c, x(3.35), 92, "Retained", 8, SEA, align="right")
            label(c, x(3.7), 92, "Clipped", 8, RED)
    c.save()


def critical(n):
    k = pi / n
    a, b = 0, k
    for _ in range(60):
        x = (a + b) / 2
        if sinh(x) / x * (1 + (sinh(x) / sin(k)) ** 2) < 2 * cos(k):
            a = x
        else:
            b = x
    return tanh((a + b) / 2) / tan(k)


def onset():
    c = canvas("onset", 160, "Threshold for local optimality of the homogeneous ring")

    def x(n):
        return 26 + 11.5 * (n - 4)

    def y(q):
        return 21 + 145 * (q - 0.3)

    points = [(x(n), y(critical(n))) for n in range(4, 41)]
    path(c, [(x(4), y(1))] + points + [(x(40), y(1))], PALE, 0.5, PALE)
    for q in [0.4, 0.6, 0.8, 1.0]:
        line(c, x(4), y(q), x(40), y(q), GREY if q == 1.0 else LIGHT, 0.7, q == 1.0)
        label(c, 19, y(q) - 3, f"{q:.1f}", 8, GREY, align="right")
    for n in [4, 6, 8, 10, 16, 20, 24, 28, 32, 36, 40]:
        label(c, x(n), 8, str(n), 8, GREY, align="center")
    path(c, points, SEA, 1.3)
    for a, b in points:
        dot(c, a, b, SEA, 1.4)
    label(c, 449, 8, "N", 8, GREY)
    label(c, 4, 148, "Frequency divided by decay", 9.5, INK, True)
    label(c, 270, 131, "Global optimum for every feasible pair", 8.7, INK, True)
    label(c, 159, 71, "A small modulation can lower the cost", 8.5, RED, True)
    label(
        c,
        159,
        57,
        "The perturbation couples the first pair of band-edge modes.",
        8,
        GREY,
    )
    c.save()


if __name__ == "__main__":
    os.environ.setdefault("SOURCE_DATE_EPOCH", "1798675200")
    OUT.mkdir(parents=True, exist_ok=True)
    cost()
    images()
    disks()
    onset()
