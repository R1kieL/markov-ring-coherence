"""Regenerate the two vector figures used in the low-frequency paper."""

from pathlib import Path
from math import exp, log10, pi, sinh, tanh
import os

os.environ.setdefault("SOURCE_DATE_EPOCH", "1798675200")
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas
from low import Quadrature


OUT = Path(__file__).resolve().parent / "paper" / "figures"
INK, TEAL, BLUE, ORANGE, GRAY, RULE = (
    "#1D2C35",
    "#03695D",
    "#385E8B",
    "#A9481C",
    "#4B5B65",
    "#C9D5D7",
)


def make(name, title, h=248):
    OUT.mkdir(parents=True, exist_ok=True)
    p = Canvas(str(OUT / (name + ".pdf")), pagesize=(570, h), invariant=1)
    p.setTitle(title)
    p.setAuthor("")
    p.setLineCap(1)
    p.setLineJoin(1)
    return p


def label(p, x, y, text, size=10, color=INK, side=0, bold=False):
    p.setFillColor(HexColor(color))
    p.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    [p.drawString, p.drawCentredString, p.drawRightString][side](x, y, text)


def line(p, xy, color=RULE, width=0.7, dash=None):
    path = p.beginPath()
    path.moveTo(*xy[0])
    for pt in xy[1:]:
        path.lineTo(*pt)
    p.saveState()
    if dash:
        p.setDash(dash)
    p.setStrokeColor(HexColor(color))
    p.setLineWidth(width)
    p.drawPath(path)
    p.restoreState()


def dot(p, x, y, color, r=2.6):
    p.setFillColor(HexColor(color))
    p.circle(x, y, r, stroke=0, fill=1)


def cost():
    p = make("low-cost", "Entropy production divided by the decay rate")
    points = Quadrature().estimate(
        [
            1.05,
            1.1,
            1.2,
            1.35,
            1.5,
            1.7,
            2,
            2.3,
            2.6,
            3,
            3.4,
            3.8,
            4.2,
            4.6,
            5,
            5.5,
            6,
            6.5,
            7,
            7.5,
            8,
        ]
    )

    def X(t):
        return 54 + 493 * (t - 1) / 7

    def Y(v):
        return 210 + 20 * log10(v)

    label(p, 54, 233, "Entropy production / decay rate", 12, INK, bold=True)
    label(p, 548, 233, "Log scale", 10, GRAY, 2)
    for v, caption in [
        (1.0, "1"),
        (0.01, "0.01"),
        (1e-4, "0.0001"),
        (1e-6, "0.000001"),
        (1e-8, "0.00000001"),
    ]:
        y = Y(v)
        line(p, [(X(1), y), (X(8), y)])
        if v >= 0.01:
            label(p, 48, y - 3, caption, 9.8, GRAY, 2)
        else:
            label(p, 37, y - 3, "10", 10.3, GRAY, 2)
            label(p, 38, y + 1, str(round(log10(v))), 8.3, GRAY)
    for t in range(1, 9):
        label(p, X(t), 24, str(t), 10, GRAY, 1)
    label(p, 300, 5, "Decay rate / angular frequency", 10.5, GRAY, 1)
    xs = [1 + 7 * i / 180 for i in range(181)]
    line(p, [(X(t), Y(t**-2)) for t in xs], BLUE, 1.75)
    line(
        p, [(X(t), Y((pi * t) ** 2 * exp(-pi * t))) for t in xs], ORANGE, 1.65, [3.5, 3]
    )
    curve = [(X(1), Y(1))] + [(X(row.p), Y(row.cost)) for row in points]
    line(p, curve, TEAL, 1.85)
    for row in points:
        if row.p in (1.5, 2, 3, 5, 8):
            dot(p, X(row.p), Y(row.cost), TEAL)
    label(p, X(7.85), Y(0.055), "Homogeneous diffusion", 11, BLUE, 2, True)
    label(p, X(1.05), Y(0.0009), "Leading asymptote", 10.5, ORANGE, bold=True)
    line(
        p, [(X(2.04), Y(0.002)), (X(2.12), Y(0.005)), (X(2.12), Y(0.041))], ORANGE, 0.8
    )
    label(p, X(5.4), Y(0.0011), "One-gap diffusion", 11, TEAL, bold=True)
    line(
        p, [(X(5.34), Y(0.0013)), (X(4.84), Y(0.0013)), (X(4.2), Y(0.00036))], TEAL, 0.9
    )
    p.save()
    print("Curve calculated at", len(points), "trial angles.")


def phi(k):
    if k == 0:
        return 1.0, 1.0
    lo, hi = 0.0, 4.0
    for _ in range(60):
        m = (lo + hi) / 2
        if sinh(m) ** 2 < m * k:
            lo = m
        else:
            hi = m
    alpha = m / k
    return alpha, alpha * exp(k / tanh(m) - 1)


def finite():
    p = make("low-size", "Finite-size penalty and optimal affinity", 197)
    label(p, 35, 179, "Cost relative to the large-ring minimum", 11, INK, bold=True)
    label(p, 327, 179, "Affinity relative to its large-ring value", 11, INK, bold=True)
    xx = [i / 100 for i in range(201)]
    vals = [phi(k) for k in xx]
    for j, (left, lo, hi, yticks, col) in enumerate(
        [(35, 1, 2.5, [1, 1.5, 2, 2.5], TEAL), (327, 0.5, 1, [0.5, 0.75, 1], BLUE)]
    ):

        def X(k):
            return left + 108 * k

        def Y(v):
            return 42 + 112 * (v - lo) / (hi - lo)

        for y in yticks:
            line(p, [(X(0), Y(y)), (X(2), Y(y))])
            label(p, left - 7, Y(y) - 3, f"{y:g}", 10, GRAY, 2)
        for x in [0, 0.5, 1, 1.5, 2]:
            label(p, X(x), 26, f"{x:g}", 10, GRAY, 1)
        line(p, [(X(x), Y(v[1 - j])) for x, v in zip(xx, vals, strict=True)], col, 2)
        v = vals[100][1 - j]
        dot(p, X(1), Y(v), col)
        label(
            p, X(1) - 7, Y(v) + (19 if j == 0 else -26), f"{v:.4f}", 10.3, col, 2, True
        )
        label(p, left + 108, 5, "Scaled inverse size K", 10.5, GRAY, 1)
    p.save()


if __name__ == "__main__":
    cost()
    finite()
