"""Rebuild the illustrated guide and the repository plate. Run with Python 3.12."""

import sys
from math import atanh, cos, exp, log10, pi, sin, sqrt, tan
from pathlib import Path

from edition import ITALIC, B, Book, D, Edition, F, M, R, S, arc, mix, polar
from experiment import publish
from plate import plate

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from witnesses import SCALE, SPECTRUM32

META = Edition(
    *[
        1,
        "Stochastic thermodynamics",
        "The cost of a clock",
        "#0b666a",
        "#a44520",
        "#082e36",
        "#9bd8d1",
        "#faf8f1",
        "#082e36",
        "#f1ecd9",
        "#f2bb76",
        "How many states does a clock need?",
        "Set the decay, angular frequency and entropy budget. Compare the last ring over budget with the first that fits.",
        {"coherence": 18, "finite": 24, "low": 29},
        "The cost of a clock",
    ]
)


def cost(n):
    k = pi / n
    return 4 * atanh(2 * tan(k)) / sin(2 * k)


def clock(b, cx, cy, r, n, col, slow=False):
    for i in range(n):
        a = -pi / 2 + i * 2 * pi / n
        e = a + 2 * pi / n
        b.line(arc(cx, cy, r, a, e, 14), col, 1.1)
        p, q = (
            polar(cx, cy, r, a + 0.45 * (e - a)),
            polar(cx, cy, r, a + 0.59 * (e - a)),
        )
        b.arrow(*p, *q, col, 1.01, 5.8)
        b.line(arc(cx, cy, r * 0.91, a, e, 14), b.faint, 0.75)
        p, q = (
            polar(cx, cy, r * 0.91, a + 0.58 * (e - a)),
            polar(cx, cy, r * 0.91, a + 0.46 * (e - a)),
        )
        b.arrow(*p, *q, b.gray, 0.75, 4.1)
    for i in range(n):
        pt = polar(cx, cy, r, -pi / 2 + i * 2 * pi / n)
        if slow and i == 0:
            b.dot(*pt, 12.6, b.bg, b.b, 0.77)
            b.dot(*pt, 8.9, b.b)
        else:
            b.dot(*pt, 4.6, b.bg, col, 1.1)
            b.dot(*pt, 2.4, col)


def decision(b):
    b.leaf(
        "The entropy budget",
        "Can ten states do the job?",
        "The slowest nonstationary mode decays at rate 1 and has angular frequency 2. The clock may produce at most 5 units of entropy per unit time. Spend as few states as possible.",
    )
    for j, n in enumerate([10, 11]):
        x = 156 + 262 * j
        c = [b.b, b.a][j]
        clock(b, x, 308, 87, n, c)
        b.mid(x, 320, n, 47, D, c)
        b.cap(x, 346, "States", b.gray, 9.7, "mid")
        b.mid(x, 450, f"{cost(n):.4f}", 32, D, c)
        b.mid(x, 478, "Over budget" if not j else "Within budget", 13.2, F, c)
    b.rule(510)
    b.heading(555, "The extra state pays for itself")
    b.para(
        M,
        586,
        490,
        "Each number is the least possible entropy production rate for that size. Rearranging the ten-state rates cannot rescue the smaller ring. The eleven-state solution simply repeats the same two rates.",
        limit=637,
    )
    b.para(
        M,
        665,
        490,
        "Use one continuous-time ring with positive nearest-neighbor rates in both directions, no other edges or states, and entropy in Boltzmann units.",
        12.7,
        S,
        b.gray,
        17.3,
        692,
    )
    b.finish("finite", 16, "pp. 1-2 and 16   /   The bound and the state count")


def readout(b):
    b.leaf(
        "Reading a clock",
        "Which oscillation counts?",
        "A steady clock can show a damped oscillation as it relaxes after a disturbance. Two numbers describe a single oscillating mode.",
    )
    b.cap(M, 212, "Mode amplitude")
    b.right(R, 212, "exp(−t) cos(2t)", 12.4, F, b.a)

    def x(t):
        return 72 + 443 * t / 5

    def y(a):
        return 350 - 100 * a

    for value in (-1, 0, 1):
        b.right(62, y(value) + 4, str(value).replace("-", "−"), 11.2, S, b.gray)
        b.rule(y(value), 72, 515)
    for v in range(6):
        b.line([(x(v), 448), (x(v), 454)], b.faint, 0.7)
        b.mid(x(v), 471, v, 11, S, b.gray)
    for sign in [-1, 1]:
        b.line(
            [(x(t), y(sign * exp(-t))) for t in (i / 80 for i in range(401))],
            b.b,
            0.93,
            [3.1, 3.8],
        )
    b.line(
        [(x(t), y(exp(-t) * cos(2 * t))) for t in (i / 80 for i in range(401))],
        b.a,
        1.72,
    )
    b.line([(x(0), 229), (x(0), 245)], b.gray, 0.85)
    b.arrow(x(0), 237, x(pi), 237, b.gray, 0.9, 5.3)
    b.line([(x(pi), 229), (x(pi), 245)], b.gray, 0.85)
    b.mid((x(0) + x(pi)) / 2, 226, "One period = π", 11.9, F, b.ink)
    b.text(170, 424, "Decay envelope", 12.15, F, b.b)
    b.arrow(164, 420, 123, 408, b.b, 0.91, 4.7)
    b.mid(291, 495, "Time", 11.75, F, b.gray)
    b.heading(540, "The pair is −γ ± iω")
    b.para(
        M,
        569,
        490,
        "The decay rate γ sets the shrinking envelope. The angular frequency ω gives the period 2π/ω. Here their ratio q = ω/γ is 2.",
        limit=619,
    )
    b.para(
        M,
        647,
        490,
        "Check all nonzero eigenvalues of the generator. This pair must decay at least as slowly as every other mode, including nonoscillating ones. A visible signal can miss a slow mode.",
        12.9,
        S,
        b.ink,
        17.4,
        694,
    )
    b.finish(
        "coherence", 2, "pp. 1-3   /   The leading pair and the spectral coordinate"
    )


def sizes(b):
    b.leaf(
        "Two constraints",
        "Seven states or eleven?",
        "The angle of the leading pair tells us whether a ring can oscillate this fast. Entropy production tells us whether we can afford that ring.",
    )
    b.cap(M, 219, "Least entropy production per unit time")

    def x(n):
        return 78 + 435 * (n - 7) / 13

    def y(c):
        return 450 - 202 * (c - 4) / (cost(7) - 4)

    for v in [4, 5, 6, 7, 8, 9, 10]:
        if v > cost(7) + 0.3:
            break
        b.right(66, y(v) + 4, v, 11.3, S, b.gray)
        b.line(
            [(78, y(v)), (513, y(v))],
            b.b if v == 5 else b.faint,
            0.85 if v == 5 else 0.58,
            [4, 3] if v == 5 else None,
        )
    pts = [(x(n), y(cost(n))) for n in range(7, 21)]
    b.line(pts, b.gray, 0.94)
    for j, pt in enumerate(pts):
        c = b.b if j < 4 else b.a
        b.dot(*pt, 3.75 if j in [3, 4] else 2.91, c, b.bg, 0.7)
        if j in [3, 4]:
            b.dot(*pt, 6.35, None, c, 1)
    for n in [7, 8, 9, 10, 11, 12, 14, 16, 18, 20]:
        b.mid(x(n), 473, n, 11.55, F if n == 11 else S, b.a if n == 11 else b.gray)
    b.right(511, y(5) - 8, "Budget 5", 11.7, F, b.b)
    b.arrow(x(11) + 59, y(cost(11)) - 43, x(11) + 5, y(cost(11)) - 6, b.a, 0.85, 4.25)
    b.text(x(11) + 64, y(cost(11)) - 43, "First affordable ring", 12, F, b.a)
    b.mid(296, 500, "Number of states N", 11.55, F, b.gray)
    b.heading(546, "First check the angle")
    b.para(
        M,
        574,
        490,
        "A pair is feasible exactly when q tan(π/N) < 1. The first feasible size here is seven. For q ≥ 1 the cost then falls strictly toward ω²/γ as N grows. Every finite ring stays above this limit.",
        limit=628,
    )
    b.para(
        M,
        660,
        490,
        "The first affordable size is eleven. Try a budget of 4.01 in the experiment and it jumps to 97. At the limit of 4 no finite ring works.",
        12.8,
        S,
        b.a,
        17.5,
        692,
    )
    b.finish("finite", 16, "p. 16   /   Strict decrease with the number of states")


def rates(b):
    b.leaf(
        "Build the clock",
        "Two rates set the price",
        "For q = ω/γ ≥ 1 and a feasible number of states N, the cheapest ring has a common forward rate u and a common reverse rate w. Choose the direction so that u exceeds w.",
        dark=True,
    )
    b.cap(M, 227, "Every edge   /   eleven states")
    for x in (102, 474):
        b.dot(x, 312, 22, b.tint, b.a, 1.05)
        b.dot(x, 312, 11, b.a)
    b.arrow(137, 296, 439, 296, b.a, 2.4, 9.2)
    b.arrow(439, 328, 137, 328, b.b, 1.1, 6.7)
    b.mid(288, 278, "u = 4.9993333", 18, F, b.a)
    b.mid(288, 359, "w = 1.3000195", 16, F, b.b)
    b.rule(392)
    b.text(M, 420, "Set κ = π/N", 13, F, b.a)
    b.mid(288, 462, "u + w  =  γ / [1 − cos(2κ)]", 21, D, b.ink)
    b.mid(288, 497, "u − w  =  ω / sin(2κ)", 21, D, b.ink)
    b.para(
        M,
        539,
        490,
        "The current across each edge is J = (u − w)/N. The affinity A is the log ratio of the products of rates around the cycle, here N ln(u/w). Their product is the entropy rate.",
        13.45,
        B,
        b.ink,
        18.35,
        590,
    )
    b.mid(288, 635, "σ = JA = 2ω artanh(q tan κ) / sin(2κ)", 23, D, b.b)
    b.mid(
        288,
        677,
        "At N = 11,  J ≈ 0.33630  and  A ≈ 14.81618.  Their product is about 4.9827.",
        12.45,
        S,
        b.gray,
    )
    b.finish("finite", 1, "pp. 1-2   /   The exact minimum and the equality conditions")


def slits(b):
    b.leaf(
        "Inside the proof",
        "Can uneven rates do better?",
        "The uniform formula was known. To rule out a cheaper ring, the proof lets every rate vary. A change of coordinates turns the question into one about the shape of a region.",
    )
    b.cap(M, 224, "Spectral coordinates   /   schematic")
    for j, hs in enumerate([(67, 31, 89, 13, 44), (89, 0, 0, 0, 0), (0, 0, 0, 0, 0)]):
        x = 49 + 170 * j
        y = 385
        dx = 22
        b.box(x, y - 125, 132, 125, b.tint)
        b.line([(x, y - 125), (x, y), (x + 132, y), (x + 132, y - 125)], b.gray, 0.94)
        for i, h in enumerate(hs):
            z = x + (i + 1) * dx
            b.line([(z, y + 2), (z, y + 6)], b.gray, 0.73)
            if h:
                b.line([(z, y), (z, y - h)], b.a, 2.2)
        b.line([(x, y - 71), (x + 132, y - 71)], b.faint, 1, [3, 3])
        b.dot(x + 2 * dx, y - 71, 4.6, b.b, b.bg, 1)
        b.mid(
            x + 66,
            y + 31,
            ["Several gaps", "First gap only", "All gaps closed"][j],
            13,
            F,
            b.a,
        )
    b.para(
        M,
        450,
        490,
        "The dot marks the first oscillatory branch. Each vertical slit represents an open spectral gap. A variation that keeps the frequency-to-decay ratio fixed rules out every later gap at an optimum.",
        limit=500,
    )
    b.heading(550, "One final gap")
    b.para(
        M,
        580,
        490,
        "The remaining slit may have positive height. Showing that this also costs extra is the hardest step. Finite size produces repeated images of the slit, so the proof has to account for all of them.",
        limit=633,
    )
    b.para(
        M,
        664,
        490,
        "Once the last gap closes, equality in two arithmetic-geometric mean inequalities forces both rate profiles to be constant.",
        12.55,
        S,
        b.gray,
        17.1,
        688,
    )
    b.finish("finite", 3, "pp. 3-7 and 15-16   /   Gap selection and equality")


def bessel(t):
    term = val = 1.0
    for j in range(1, 19):
        term *= t * t / (4 * j * j)
        val += term
    return val


def profile(v, k):
    # Radii measured in units of the disk radius. Integrate the half chord.
    r = sqrt(max(0, 1 - v * v))
    return (
        r
        * sum(bessel(k * sqrt(v * v + (r * (j + 0.5) / 120) ** 2)) for j in range(120))
        / 120
    )


def disks(b):
    b.leaf(
        "A geometric step",
        "The shadow of a disk",
        "To measure the cost of that last gap, the proof needs a sign for an integral. There is a geometric way to simplify its unknown density. Project a disk onto a line.",
    )
    b.cap(M, 220, "Radial weights")
    b.cap(301, 220, "Projected density")
    cx, cy, r = 150, 352, 90
    for j in range(70, 0, -1):
        u = j / 70
        b.dot(
            cx,
            cy,
            r * u,
            mix(b.bg, b.a, 0.06 + 0.66 * (bessel(2 * u) - 1) / (bessel(2) - 1)),
        )
    b.dot(cx, cy, r, None, b.a, 0.86)
    for j in range(-14, 15):
        t = j / 15
        dy = r * sqrt(1 - t * t)
        v = cx + r * t
        b.line(
            [(v, cy - dy), (v, cy + dy)],
            b.b if j == 6 else mix(b.bg, b.a, 0.77),
            2.02 if j == 6 else 0.39,
        )
    b.arrow(253, 352, 284, 352, b.gray, 1.08, 5.4)

    def x(v):
        return 415 + 105 * v

    def y(v):
        return 442 - 112 * v

    b.rule(442, 305, 525, b.gray)
    for k, c in [(0, b.gray), (2, b.a)]:
        b.line(
            [
                (x(t), y(profile(t, k)))
                for t in (sin(-pi / 2 + j * pi / 160) for j in range(161))
            ],
            c,
            1.42,
            [4, 3] if not k else None,
        )
    b.line([(x(0.4), 442), (x(0.4), y(profile(0.4, 2)))], b.b, 1.6)
    b.dot(x(0.4), y(profile(0.4, 2)), 3.75, b.b)
    b.mid(415, 472, "Same horizontal position", 11.75, F, b.b)
    b.mid(150, 472, "Add along the chord", 11.75, F, b.b)
    b.para(
        M,
        512,
        490,
        "A uniform disk gives the dashed semicircle. Finite rings give more weight near the rim, through a modified Bessel function. The solid curve uses κ times radius equal to 2 for illustration.",
        limit=558,
    )
    b.rule(582)
    b.heading(618, "Why that helps")
    b.para(
        M,
        647,
        490,
        "The image kernel is a positive mixture of Gaussians. It preserves the class of mixtures of these disk projections. This reduces the sign question to one disk at a time.",
        13.15,
        B,
        b.ink,
        18.1,
        691,
    )
    b.finish("finite", 10, "pp. 10-15   /   Gaussian mixture and weighted disks")


def modes(b):
    b.leaf(
        "A wrong inference",
        "The danger of the loudest mode",
        "A 32-state ring has rates 1 and 1/8 out of every site except one. Divide both rates at that site by 150. The first and fourth pairs now tell very different stories.",
        size=34.2,
    )
    b.cap(M, 228, "All 32 modes   /   angular frequency against decay rate")

    def x(d):
        return 74 + 205 * d

    def y(v):
        return 352 - 117 * v

    b.rule(352, 74, 518, b.gray)
    b.line([(74, 250), (74, 454)], b.gray, 0.75)
    for v in [-0.7, 0, 0.7]:
        b.right(62, y(v) + 3, f"{v:g}".replace("-", "−"), 10.95, S, b.gray)
    for v in [0.5, 1, 1.5, 2]:
        b.mid(x(v), 368, f"{v:g}", 11, S, b.gray)
    for j, (d, f) in enumerate(SPECTRUM32):
        for s in [1, -1] if f else [1]:
            pt = (x(d / SCALE), y(s * f / SCALE))
            c = b.a if j == 1 else (b.b if j == 4 else b.gray)
            if j in [1, 4]:
                b.dot(*pt, 6.45, None, c, 0.91)
            b.dot(*pt, 3.38 if j in [1, 4] else 2.72, c)
    b.arrow(89, 311, 92, 330, b.a, 0.9, 4.4)
    b.text(81, 302, "First", 11.75, F, b.a)
    b.arrow(151, 263, 152, 285, b.b, 0.85, 4.4)
    b.mid(151, 254, "Fourth", 11.75, F, b.b)
    b.mid(
        290,
        478,
        "The leftmost dot on the axis is the stationary mode.",
        11.45,
        S,
        b.gray,
    )
    b.rule(498)
    for j, (lab, value) in enumerate(
        [("First pair", "0.33519"), ("Fourth pair", "1.92819")]
    ):
        c = b.a if j == 0 else b.b
        b.text(55 + j * 259, 536, lab, 13.15, F, b.ink)
        b.text(55 + j * 259, 578, value, 33.2, D, c)
    b.para(
        M,
        620,
        490,
        "The numbers are (ω²/γ) divided by the actual entropy rate. Both have ω > γ. Only the first pair is leading. The fourth would imply a spurious lower bound nearly twice the true cost.",
        limit=674,
    )
    b.finish(
        "coherence",
        17,
        "pp. 16-17   /   The slow site and the faster-pair counterexample",
    )


def weak(b):
    b.leaf(
        "Weak oscillations",
        "Below the threshold",
        "What if the oscillation fades faster than it turns? When ω < γ, even a leading pair can cost less than ω²/γ. Now use p = γ/ω, the reciprocal of q.",
        dark=True,
    )
    b.cap(M, 220, "Entropy rate divided by decay rate   /   log scale")

    def x(t):
        return 93 + 413 * (t - 1) / 7

    def y(t):
        return 264 - 25.75 * log10(t)

    for v, lab in [
        (1, "1"),
        (1e-2, "10⁻²"),
        (1e-4, "10⁻⁴"),
        (1e-6, "10⁻⁶"),
        (1e-8, "10⁻⁸"),
    ]:
        b.right(78, y(v) + 4, lab, 11.7, S, b.gray)
        b.rule(y(v), 92, 507)
    for p in [1, 2, 3, 4, 5, 6, 7, 8]:
        b.mid(x(p), 497, p, 11.45, S, b.gray)
    values = [
        (1.1, 0.81261),
        (1.5, 0.33063),
        (2, 0.10061),
        (3, 0.0082391),
        (4, 0.00059384),
        (6, 2.3875e-6),
        (8, 7.8113e-9),
    ]
    b.line([(x(t), y(t**-2)) for t in (1 + j / 40 for j in range(281))], b.a, 1.52)
    b.text(x(4.5), y(4.5**-2) - 14, "Quadratic estimate  1/p²", 12.2, F, b.a)
    b.line([(x(p), y(v)) for p, v in values], b.b, 1, [3.1, 3.1])
    for p, val in values:
        b.dot(x(p), y(val), 3.6, b.b, b.bg, 0.7)
    b.text(126, 406, "Trial diffusions", 12.2, F, b.b)
    b.arrow(213, 402, 316, 380, b.b, 0.94, 5)
    b.mid(297, 524, "Decay divided by angular frequency, p", 11.8, F, b.gray)
    b.heading(570, "At p = 4")
    b.para(
        M,
        599,
        490,
        "The quadratic estimate gives 0.0625. A trial circle diffusion costs about 0.000594, less than a hundredth as much. The points are numerical evaluations at chosen affinities.",
        limit=652,
    )
    b.para(
        M,
        680,
        490,
        "The proof of the strict improvement covers every p > 1 and includes finite rings.",
        11.95,
        S,
        b.a,
        16,
        690,
    )
    b.finish(
        "low", 28, "pp. 2 and 28   /   Scalar minimization and numerical illustrations"
    )


def slow(b):
    b.leaf(
        "The limiting law",
        "One slow site is enough",
        "A positive price survives at every fixed p. As p grows, that price becomes exponentially small. A nearly uniform ring with a single bottleneck can reach the leading asymptotic cost.",
    )
    clock(b, 162, 346, 91, 18, b.a, True)
    b.mid(162, 475, "One site is slowed in both directions.", 11.25, F, b.gray)
    b.heading(274, "A small current", 303, 228, 20)
    b.para(
        303,
        304,
        222,
        "The affinity can be huge. The particle waits so long at one site that the stationary current shrinks even faster.",
        13.6,
        B,
        b.ink,
        19.35,
        395,
    )
    b.para(
        303,
        415,
        222,
        "Their product, the entropy rate, becomes very small.",
        13.65,
        B,
        b.ink,
        19.35,
        478,
    )
    b.rule(503)
    b.cap(
        M, 531, "Cost divided by decay rate   /   unrestricted state count", b.gray, 9.4
    )
    b.mid(288, 579, "π² p² exp(−πp)", 31, D, b.a)
    b.para(
        M,
        616,
        490,
        "The ratio of the optimal cost to this expression tends to one as p grows. To attain that precision the number of states must grow faster than p². A fixed multiple of p² still costs extra.",
        limit=670,
    )
    b.finish(
        "low", 2, "pp. 2-11   /   The exponential law and the state-count transition"
    )


def sources(b):
    b.leaf(
        "Further reading",
        "Read the assumptions first",
        "Oberreiter, Seifert and Barato obtained the homogeneous formula. The fixed-size paper proves optimality among positive rates on one simple ring for ω ≥ γ.",
    )
    b.routes(
        [
            (2, "How many states does the clock need?", "finite", 16, "p. 16"),
            (5, "Where does the price come from?", "finite", 1, "pp. 1-2"),
            (7, "Why weighted disks?", "finite", 12, "pp. 12-15"),
            (8, "Can a faster pair fool us?", "coherence", 17, "p. 17"),
            (9, "When does the bound fail?", "coherence", 15, "p. 15"),
            (10, "What replaces it below the threshold?", "low", 2, "pp. 2-11"),
        ],
        213,
        39,
    )
    b.heading(501, "Find the first affordable ring")
    b.text(M, 529, "python -I -S -B reading/demo.py", 14, F, b.a)
    b.para(
        M,
        552,
        490,
        "Run this from the project root for rational bounds at ten and eleven states. Open reading/experiment.html to change the pair or budget offline.",
        12.7,
        S,
        b.ink,
        16.6,
        590,
    )
    b.para(
        M,
        610,
        490,
        "A network with several cycles falls outside the theorem. The original network conjecture has counterexamples. The distinction matters even with a measured leading pair.",
        12.25,
        S,
        b.gray,
        16.4,
        651,
    )
    b.references(
        [
            (
                "Oberreiter, Seifert and Barato  ·  Homogeneous formula, equation (10)",
                "https://arxiv.org/pdf/2112.01607#page=3",
            ),
            (
                "Shiraishi  ·  A multicycle counterexample",
                "https://arxiv.org/abs/2609.34352",
            ),
        ],
        669,
    )
    b.finish()


def build():
    b = Book(META)
    b.cover(
        plate,
        [("The cost of", D), ("a clock", ITALIC)],
        "A molecular clock ticks at a known rate. How many hidden states are needed to keep it within an entropy budget?",
        "Eleven stations on a clock face, joined by a family of harmonic traces.",
        56,
    )
    for page in (
        decision,
        readout,
        sizes,
        rates,
        slits,
        disks,
        modes,
        weak,
        slow,
        sources,
    ):
        page(b)
    b.end(11)
    publish(
        META,
        "finite",
        16,
        "The script encloses the minimum cost at ten and eleven states with rational intervals, then computes the stationary current from the two rates. The strict decrease in cost comes from the fixed-size theorem.",
    )


if __name__ == "__main__":
    build()
