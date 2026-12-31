"""Exact finite checks for the dissipation--coherence proof. Only the standard library."""

from fractions import Fraction as Q
from math import factorial


def require(ok, source):
    if not ok:
        raise ArithmeticError(source)


def plus(*polys):
    result = {}
    for poly in polys:
        for key, val in poly.items():
            result[key] = result.get(key, 0) + val
    return result


def times(*polys):
    result = {(0, 0): Q(1)}
    for poly in polys:
        terms = {}
        for (a, b), x in result.items():
            for (c, d), y in poly.items():
                key = (a + c, b + d)
                terms[key] = terms.get(key, 0) + x * y
        result = terms
    return result


def scaled(v, poly):
    return {key: v * w for key, w in poly.items()}


def power(poly, degree):
    return times(*([poly] * degree))


def chart(a, b, c, d):
    # t = U/V, r = W/L, with the bottom edge at Y = 0.
    U = {(0, 0): a, (1, 0): b}
    V = {(0, 0): 1, (1, 0): 1}
    W = {(0, 0): c, (1, 0): d, (0, 1): 1, (1, 1): 1}
    L = {(0, 0): 1, (1, 0): 1, (0, 1): 1, (1, 1): 1}
    # B = (9+t^2)r^2 - (1+t^2) = 8D.
    A = plus(scaled(9, power(V, 2)), power(U, 2))
    B = plus(
        times(A, power(W, 2)),
        scaled(-1, times(plus(power(V, 2), power(U, 2)), power(L, 2))),
    )
    H = plus(B, scaled(-1, times(U, V, W, L)))
    # P = (1+t^2 r^2)[8r(3+t)+B] - 4 t r^2 (1+r)(9+t^2).
    P = plus(
        times(
            plus(power(times(V, L), 2), power(times(U, W), 2)),
            plus(scaled(8, times(W, L, plus(scaled(3, V), U), V)), B),
        ),
        scaled(-4, times(U, V, L, power(W, 2), plus(W, L), A)),
    )
    require(all(i <= 8 and j <= 4 for i, j in P), "degree")
    edge = [H[i, 0] for i in range(5)]
    all_coeffs = [P[i, j] for i in range(9) for j in range(5)]
    require(max(edge) <= 0, "lower boundary")
    require(min(all_coeffs) >= 0, "nonnegative coefficients")
    require(min(P[i, 0] for i in range(9)) > 0, "strict below r=1")
    return max(edge), min(all_coeffs), min(P[i, 0] for i in range(9))


def exp_bounds(x):
    require(0 <= x <= 5, "exp range")
    s = sum(x**j / factorial(j) for j in range(21))
    return s, s + x**21 / factorial(21) / (1 - x / 22)


def trig_bounds(x, start):
    # At x in [2, 5/2] the terms decrease from the third one onward.
    s = sum(
        (-1) ** j * x ** (2 * j + start) / factorial(2 * j + start) for j in range(10)
    )
    return s, s + x ** (20 + start) / factorial(20 + start)


def phase_row(a, b, u, cap):
    pi_low, pi_high = Q(3141, 1000), Q(22, 7)
    sin_low, sin_high = trig_bounds(u, 1)
    cos_low, _ = trig_bounds(u, 0)
    lo = exp_bounds(a * (2 * pi_low - u))[0]
    hi = exp_bounds(b * (2 * pi_high - u))[1]
    require((cos_low + a * sin_low) * lo > 1, "angle lower bound")
    require(2 * pi_high - u + sin_high * hi < cap, "phase cap")
    require(cap < 16 * pi_low * a * Q(99, 100), "large-affinity margin")


def main():
    print("Polynomial chart: max H on bottom, min P, min P on bottom")
    for row in (
        ("0", "1", "1/3", "1/3"),
        ("1", "7/4", "1/2", "13/20"),
        ("7/4", "15/8", "13/20", "17/25"),
        ("15/8", "2", "17/25", "7/10"),
        ("2", "8", "7/10", "1"),
    ):
        print("  ", row, "  ", *chart(*map(Q, row)))
    for row in (
        ("3/4", "17/20", "43/20", "33"),
        ("17/20", "19/20", "56/25", "41"),
        ("19/20", "1", "231/100", "44"),
    ):
        phase_row(*map(Q, row))
        print("Phase bound passed:", row)
    print("PASS: 225 coefficients, 25 boundary coefficients and three phase ranges.")


if __name__ == "__main__":
    main()
