"""Exact certificates for finite Markov rings.

This standalone script uses only integers and rational arithmetic to
decide signs. The only floating conversions are for printed diagnostics.
The phase rows are part of the input printed in the supplement.
"""

from fractions import Fraction as Q
from math import factorial, comb
from functools import lru_cache

# Each group covers every integer from first through last (None means unbounded).
# Pairs (P,B) give the right endpoint P/1000 and angle B/10000.
ROWS = (
    (8, 8, [(840, 20448), (934, 21460), (1000, 22316)]),
    (9, 9, [(880, 20720), (1000, 22016)]),
    (10, 11, [(857, 20901), (953, 21937), (1000, 22697)]),
    (12, 13, [(886, 21127), (1000, 22325)]),
    (14, 15, [(902, 21261), (1000, 22529)]),
    (16, 22, [(859, 21350), (942, 22268), (1000, 22860)]),
    (23, 35, [(868, 21512), (952, 22446), (1000, 23012)]),
    (36, 79, [(856, 21621), (928, 22437), (974, 22920), (1000, 23203)]),
    (80, 259, [(853, 21711), (921, 22480), (963, 22927), (988, 23182), (1000, 23328)]),
    (
        260,
        None,
        [
            (847, 21756),
            (910, 22471),
            (948, 22884),
            (971, 23117),
            (984, 23251),
            (992, 23326),
            (996, 23371),
            (998, 23393),
            (1000, 23405),
        ],
    ),
)
PI = Q("3.14159265358979"), Q("3.14159265358980")


def check(test, why):
    if not test:
        raise ArithmeticError(why)


def down(q):
    return Q(int(q * 10**18 // 1), 10**18)


def up(q):
    return -down(-q)


@lru_cache(None)
def trig(x, j):
    check(0 <= x <= Q(5, 2) and j in (0, 1), "trig domain")
    v = sum((-1) ** k * x ** (2 * k + j) / factorial(2 * k + j) for k in range(12))
    return down(v), up(v + x ** (24 + j) / factorial(24 + j))


def exp(x):
    check(0 <= x < 42, "exponential domain")
    lo = sum(x**j / factorial(j) for j in range(41))
    return down(lo), up(lo + x**41 / factorial(41) / (1 - x / 42))


def tanh_lo(x):
    a = exp(2 * x)[0]
    return (a - 1) / (a + 1)


def constants():
    # Verify the pi enclosure by Machin's formula.
    def arctan(x):
        a = sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(14))
        return a, a + x**29 / 29

    al, ah = arctan(Q(1, 5))
    bl, bh = arctan(Q(1, 239))
    check(PI[0] < 16 * al - 4 * bh < 16 * ah - 4 * bl < PI[1], "pi")
    check(
        (PI[1] / 8) ** 2 < Q(160, 1000) and (PI[1] / 9) ** 2 < Q(124, 1000),
        "phase boxes",
    )
    check(
        16 * Q(131, 20) / (5 * exp(Q(1))[0])
        < exp(7 * PI[0] / 10)[0] / (1 + 1 / exp(2 * PI[0])[0]),
        "slit height",
    )


def phase():
    n = 8
    count = 0
    margin1 = 100
    margin2 = 100
    pl, ph = PI
    upper = (2 * ph - 2) / 7
    check(trig(upper, 1)[1] < Q(3, 4) * trig(upper, 0)[0], "increasing D")
    for first, last, rows in ROWS:
        check(n == first, "degree coverage")
        n = last + 1 if last else None
        p = Q(3, 4)
        for hh, angle in rows:
            b = Q(hh, 1000)
            ell = Q(angle, 10000)
            check(p < b <= 1 and 2 < ell < Q(5, 2), "angle and p")
            D = trig(ell, 0)[0] + p * trig(ell, 1)[0]
            H = (2 * pl - ell) / (first - 1)
            B = trig(H, 0)[0] + p * trig(H, 1)[0]
            check(D > 0 and D * B ** (first - 1) > 1, "lower angle")
            margin1 = min(margin1, D * B ** (first - 1) - 1)
            L = 2 * ph - ell
            if last is None:
                U = exp(b * L)[1]
            else:
                H = L / (last - 1)
                U = (trig(H, 0)[1] + b * trig(H, 1)[1]) ** (last - 1)
            X = L + trig(ell, 1)[1] * U
            M = Q(5) if first == 8 else Q(131, 20)
            Y = (
                2
                * p
                * first
                * trig(ph / first, 0)[0] ** 2
                * tanh_lo(M * pl / first)
                * tanh_lo(M * pl)
            )
            margin2 = min(margin2, Y - X)
            check(X < Y, "frequency")
            p = b
            count += 1
        check(p == 1, "p coverage")
    check(n is None, "infinite end")
    check(count == 36, "phase counts")
    print("Phase rows", count, "margins", float(margin1), float(margin2))


def small():
    for n in (5, 6, 7):
        a = PI[0] / n
        b = PI[1] / n
        s0, s1 = trig(a, 1)[0], trig(b, 1)[1]
        c0, c1 = trig(b, 0)[0], trig(a, 0)[1]
        coeff = [
            2 * (1 - c1) * (1 + 2 * c0),
            4 * s0 * s0 - 8 * s1 * c1 * c1,
            3 - 4 * s1 * c1 * c1,
            Q(1),
        ]

        def chart(ell, r):
            return [
                sum(
                    coeff[i] * comb(i, j) * ell ** (i - j) * r**j * comb(3 - i, k - j)
                    for i in range(4)
                    for j in range(max(0, k - 3 + i), min(k, i) + 1)
                )
                for k in range(4)
            ]

        groups = [chart(Q(j, 4), Q(j + 1, 4)) for j in range(4)]
        groups.append(
            [sum(coeff[i] * comb(i, j) for i in range(j, 4)) for j in range(4)]
        )
        lower = min(map(min, groups))
        check(lower > Q(1, 25), "small degree")
        print("Small period", n, "minimum coefficient", float(lower))


S = 1 << 46


class Interval:
    """Closed intervals in units of 2**(-46), with outward rounding."""

    __slots__ = ("a", "b")

    def __init__(s, a, b):
        if a > b:
            raise ArithmeticError("empty interval")
        s.a, s.b = a, b

    def __add__(s, t):
        if isinstance(t, int):
            return Interval(s.a + t * S, s.b + t * S)
        return Interval(s.a + t.a, s.b + t.b)

    __radd__ = __add__

    def __neg__(s):
        return Interval(-s.b, -s.a)

    def __sub__(s, t):
        return s + -t

    def __rsub__(s, t):
        return -s + t

    def __mul__(s, t):
        if isinstance(t, int):
            return Interval(s.a * t, s.b * t) if t >= 0 else Interval(s.b * t, s.a * t)
        a, b, c, d = s.a, s.b, t.a, t.b
        if a >= 0 and c >= 0:
            return Interval(a * c // S, -((-b * d) // S))
        return Interval(
            min(a * c, b * d, a * d, b * c) // S,
            -((-max(a * c, b * d, a * d, b * c)) // S),
        )

    __rmul__ = __mul__

    def __truediv__(s, t):
        if isinstance(t, int):
            if t <= 0:
                raise ArithmeticError("nonpositive divisor")
            return Interval(s.a // t, -((-s.b) // t))
        if t.a <= 0:
            raise ArithmeticError(t.a / S)
        return Interval(
            s.a * S // (t.a if s.a < 0 else t.b),
            -((-s.b * S) // (t.b if s.b < 0 else t.a)),
        )

    def __rtruediv__(s, t):
        return Interval(t * S, t * S) / s

    def sq(s):
        a, b = s.a, s.b
        return Interval(
            (0 if a <= 0 <= b else min(a * a, b * b)) // S, -((-max(a * a, b * b)) // S)
        )

    def __str__(s):
        return f"{s.a / S},{s.b / S}"

    def __repr__(s):
        return str(s)

    def half(s):
        m = (s.a + s.b) // 2
        return Interval(s.a, m), Interval(m, s.b)


# C1 = (cosh(sqrt x)-1)/x ; S1=(sinh(sqrt x)/sqrt x-1)/x ; C2=(C1-1/2)/x
def mono(t, j):
    check(j in (2, 3, 4), "series mode")
    # Nested series through order 18. |t| <= 25.
    if not -2 * S <= t.a <= t.b <= 25 * S:
        raise ArithmeticError(t)
    u = Interval(S * 98 // 100, -((-S * 102) // 100))
    for i in range(18, 0, -1):
        u = 1 + t * u / ((2 * i + j) * (2 * i + j - 1))
    return u / factorial(j)


@lru_cache(None)
def basic(low, high):
    x = Interval(low, high)
    C = mono(-x, 2)
    B = mono(-x, 3)
    c = 1 - x * C
    s = 1 - x * B
    return C, B, c, s, mono(-x, 4), mono(-9 * x, 4)


def tests(x, m, w):
    # Here x=kappa**2, W=w**2, A and B3 are the two
    # divided differences D1,D3, M=1/R, and H=((1-3*x/4)*M-1)/x.
    # L bounds the first normalized target after dividing by x*R.
    C, B, c, s, C2, C3 = basic(x.a, x.b)
    W = w.sq()
    c1 = mono(x * W, 2)
    s1 = mono(x * W, 3)
    c2 = mono(x * W, 4)
    A1 = 2 * (W * W * c2 - C2) / (W + 1)
    A3 = 2 * (W * W * c2 - 81 * C3) / (W + 9)
    A = 1 + x * A1
    B3 = 1 + x * A3
    if A.a <= 0 or B3.a <= 0 or s.a <= 0:
        return False
    Sw = 1 + x * W * s1
    M = (A * B3) / (s * s * s)
    H = ((A1 * B3 + A3 + B * (1 + s + s * s)) / (s * s * s)) - 3 * M / 4
    R = (W * s1 * s * c * c - B * c * c - C * (1 + c) - A1) / A
    L = W * c1 - 2 * C - 3 * H - 8 * w / (1 + W) * (R - H) + w / m * (W * s1 - H)
    if w.a >= 0:
        L += w * m * Sw / (3 + x * m * m / 5)
    elif w.b <= 0:
        L += w * m * Sw / 3
    else:
        raise ArithmeticError("sign of w")
    if L.a <= 0:
        return False
    G = 3 + w / m - 8 * w / (1 + W)
    if G.a >= 0:
        return True
    v = (m - w).sq() / 6
    u = x * v
    L2 = L + G * (1 - x * 3 / 4) * M * v * (1 - u / 2 + u * u / 6)
    return L2.a > 0


def solve(X, M):
    todo = [
        (Interval(0, X * S // 1000 + 1), Interval(S, M * S // 100 + 1), w, 0)
        for w in (Interval(-7 * S // 10, 0), Interval(0, (2 * M + 70) * S // 100 + 1))
    ]
    count = depth = 0
    while todo:
        x, m, w, d = todo.pop()
        count += 1
        if d > depth:
            depth = d
        if d > 48:
            raise RuntimeError(x, m, w, tests(x, m, w))
        if w.a > 2 * m.b + 7 * S // 10 + 1:
            continue
        if x.b * max(w.a * w.a, w.b * w.b) > 25 * S**3:
            raise ValueError("range")
        if tests(x, m, w):
            continue
        axis = max((16 * (x.b - x.a), 0), (m.b - m.a, 1), (5 * (w.b - w.a), 2))[1]
        for part in (x, m, w)[axis].half():
            new = [x, m, w, d + 1]
            new[axis] = part
            todo.append(tuple(new))
    print("Kernel rectangle", X, M, ":", count, "boxes at depth", depth)
    return count, depth


def budget():
    def data(n):
        lower, h = PI[0] / n, PI[1] / n
        cl, ch = trig(h, 0)[0], trig(lower, 0)[1]
        sl, sh = trig(lower, 1)[0], trig(h, 1)[1]
        return 2 * sl / ch, 2 * sh / cl, cl, ch

    check(data(6)[0] > 1 and data(7)[1] < 1, "state feasibility")
    for n, low, high in [(10, "1.3185", "1.3186"), (11, "1.2456", "1.2457")]:
        a, b, cl, ch = data(n)
        r = 64
        lower = sum(a ** (2 * j) / (2 * j + 1) for j in range(r)) / ch**2
        upper = (
            sum(b ** (2 * j) / (2 * j + 1) for j in range(r))
            + b ** (2 * r) / ((2 * r + 1) * (1 - b**2))
        ) / cl**2
        check(Q(low) < lower < upper < Q(high), "state budget")
    print("State-count example passed.")


if __name__ == "__main__":
    constants()
    phase()
    small()
    budget()
    check(solve(124, 655) == (21570, 32), "N>=9 enclosure")
    check(solve(160, 500) == (1834, 16), "N=8 enclosure")
    print("PASS: finite-ring scalar certificates")
