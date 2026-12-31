"""Cross-checks for the finite-ring manuscript.

The symbolic portion verifies rational identities and the ordinary
semicircle sign.  The separate direct-matrix portion is only diagnostic.
No code from finite_check.py or other project scripts is imported.
"""

from math import atanh, cos, exp, pi, sin, sinh, tan, tanh

import numpy as np
from sympy import I, Poly, Rational, cancel, im, re, symbols, together


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def zero(expr):
    residual = cancel(together(expr))
    check(residual == 0, residual)


def gap_and_jump():
    gamma, omega, r = symbols("gamma omega r", positive=True)
    z = gamma + I * omega
    motion = -(z**2) / (1 - r * z)
    D = (1 - r * gamma) ** 2 + (r * omega) ** 2
    a, b = re(motion.expand(complex=True)), im(motion.expand(complex=True))
    zero(D * (a / omega - gamma * b / omega**2) - (gamma**2 + omega**2) / omega)
    zero(
        D * (2 * b / omega - a / gamma)
        - r * (gamma**2 + omega**2)
        + 3 * gamma
        + omega**2 / gamma
    )
    c, k, C, S, A = symbols("c k C S cothX", positive=True)
    # Reduce every occurrence of sin(k)^2 as 1-c^2. Divide real
    # shifts by sin(k) so that the resulting identities are rational.
    s2 = 1 - c * c
    c3 = c - 4 * c * s2
    P1 = k / (2 * (C - c))
    P3 = k * (3 - 4 * s2) / (2 * (C - c3))
    Q = k * S / 2 * (1 / (C - c) - 1 / (C - c3))
    K = 2 * k * s2 / ((C - c) * (C - c3))
    zero(3 * P1 - P3 - K * (C + 2 * c))
    zero(Q - K * c * S)
    dP1 = k * S * P1.diff(C)
    # Clear the single remaining sin(k) in p Q and the derivative.
    zero(Q + 4 * s2 * c / k * dP1 + 4 * K * s2 * c * c * S / (C - c))
    zero(3 * P1 - P3 + A / c * Q - K * (C + 2 * c + A * S))
    # Small-period cubic after u = exp(k*w)-1.
    u, s = symbols("u s", positive=True)
    C = ((1 + u) + 1 / (1 + u)) / 2
    S = (1 + u) - C
    T = 2 * (1 + u) * ((C + 2 * c + S) * (C - c) - 4 * s * c * c * S)
    zero(
        T
        - (
            u**3
            + (3 - 4 * s * c * c) * u**2
            + (4 * s2 - 8 * s * c * c) * u
            + 2 * (1 - c) * (1 + 2 * c)
        )
    )
    # The first gap maximizes the derivative at fixed p.
    U, Y = symbols("coshX sinhX", positive=True)
    value = 2 * c * Y / (U - c) - 2 * c * U * Y / (U**2 - c**2)
    zero(value - 2 * c**2 * Y / (U**2 - c**2))
    print("Gap motion, periodic jump, cubic and local derivative passed.")


def regularization():
    x, m, w, B, C, L1, L3, E, F, f = symbols("x m w B C L1 L3 E F f")
    # Independent placeholders for series remainders. Read C and B
    # as E2(-x), E3(-x), and E and F as E2(x*w*w), E3(x*w*w).
    a, c, e, beta = 1 - x * B, 1 - x * C, 1 + x * w * w * F, 1 - 3 * x / 4
    D1, D3 = 1 + x * L1, 1 + x * L3
    M = D1 * D3 / a**3
    H = (L1 * D3 + L3 + B * (1 + a + a * a)) / a**3 - 3 * M / 4
    T = (w * w * F * a * c * c - B * c * c - C * (1 + c) - L1) / D1
    zero(x * H - beta * M + 1)
    zero(x * T - a * c * c * e / D1 + 1)
    # Compare coefficients after clearing the two removable differences.
    H, T = symbols("H T")
    kernel = (
        1
        + x * w * w * E
        + 2 * c
        + w / m * e * (1 + x * m * m * f)
        - 8 * w / (1 + w * w) * (1 + x * T)
    )
    G = 3 + w / m - 8 * w / (1 + w * w)
    L = (
        w * w * E
        - 2 * C
        - 3 * H
        - 8 * w / (1 + w * w) * (T - H)
        + w / m * (w * w * F - H)
        + w * m * e * f
    )
    zero(kernel - (1 + x * H) * G - x * L)
    v = (m - w) ** 2 / 6
    A = 1 - x * v + (x * v) ** 2 / 2 - (x * v) ** 3 / 6
    zero(
        kernel
        - (1 + x * H) * G * A
        - x * (L + (1 + x * H) * G * v * (1 - x * v / 2 + (x * v) ** 2 / 6))
    )
    print("Divided differences and both normalized kernel targets passed.")


def ordinary():
    t, r, u, v, a = symbols("t r u v a")
    B = (9 + t * t) * r * r - (1 + t * t)
    H = B - t * r
    P = (1 + t * t * r * r) * (8 * r * (3 + t) + B) - 4 * t * r * r * (1 + r) * (
        9 + t * t
    )
    d, m = r * a, t * r * a * a
    radius = (a * a - 1) * (1 + m * m / (a * a))
    zero(radius - (d * d - 1) * (9 + m * m / (d * d)) - (8 - B * a * a))
    I0 = (
        3 * (a - d)
        + (m + 1) * (1 / d - 1 / a)
        - 4 * m * (a - 1 / a) / (a * a + m * m / (a * a))
    )
    J = cancel(8 * r * (1 + t * t * r * r) * I0 / (a - d))
    zero(J.subs(a**2, 8 / B) - P)
    rows = (
        ("0", "1", "1/3", "1/3"),
        ("1", "7/4", "1/2", "13/20"),
        ("7/4", "15/8", "13/20", "17/25"),
        ("15/8", "2", "17/25", "7/10"),
        ("2", "8", "7/10", "1"),
    )
    prev = Rational(0)
    for row in rows:
        left, right, low, high = map(Rational, row)
        check(left == prev and left < right and 0 < low <= high <= 1, row)
        prev = right
        poly = sum(
            coeff
            * (left + right * u) ** i
            * (low + high * u + v * (1 + u)) ** j
            * (1 + u) ** (8 - i - j)
            * (1 + v) ** (4 - j)
            for (i, j), coeff in Poly(P, t, r).terms()
        )
        Q = Poly(poly, u, v)
        check(Q.TC() > 0 and min(Q.coeffs()) >= 0, row)
        lower = sum(
            coeff
            * (left + right * u) ** i
            * (low + high * u) ** j
            * (1 + u) ** (4 - i - j)
            for (i, j), coeff in Poly(H, t, r).terms()
        )
        check(max(Poly(lower, u).coeffs()) <= 0, row)
    check(prev == 8, "semicircle endpoint")
    print("Ordinary semicircle reduction and all five charts passed.")


def matrix(u, w):
    # Each w[j] is the rate j+1 -> j. Solve for the stationary law
    # without using a closed-form expression for it or the current.
    n = len(u)
    j = np.arange(n)
    L = np.zeros((n, n))
    L[j, (j + 1) % n] = u
    L[(j + 1) % n, j] = w
    L[j, j] = -L.sum(1)
    A = L.T.copy()
    A[-1, :] = 1
    law = np.linalg.solve(A, np.eye(n)[-1])
    current = u * law - w * np.roll(law, -1)
    check(min(law) > 0 and np.ptp(current) < 1e-11, "stationary current")
    entropy = np.log(u / w).sum() * np.mean(current)
    eig = sorted(np.linalg.eigvals(-L), key=lambda z: z.real)
    check(
        abs(eig[0]) < 1e-10 and abs(eig[1] - eig[2].conjugate()) < 1e-9, "leading pair"
    )
    g, o = eig[1].real, abs(eig[1].imag)
    check(g > 0 and o > 0 and entropy > 0, "nonzero pair")
    return o / g, entropy / o


def root(fn, a, b):
    check(fn(a) < 0 < fn(b), "bisection")
    for _ in range(52):
        m = (a + b) / 2
        if fn(m) > 0:
            b = m
        else:
            a = m
    return (a + b) / 2


def diagnostic():
    rng = np.random.default_rng(361095)
    count = 0
    for n in (5, 7, 10, 11, 16, 25, 32):
        k = pi / n
        for q in (1.1, 2, 3):
            if q * tan(k) >= 1:
                continue
            x = atanh(q * tan(k))
            u = exp(x) * np.ones(n)
            w = exp(-x) * np.ones(n)
            ratio, cost = matrix(u, w)
            check(
                abs(ratio - q) < 1e-10 and abs(cost - 2 * x / sin(2 * k)) < 1e-10,
                "uniform",
            )
            for _ in range(8):
                u1 = u * np.exp(0.08 * rng.normal(size=n))
                w1 = w * np.exp(0.08 * rng.normal(size=n))
                ratio, cost = matrix(u1, w1)
                if ratio < 1:
                    continue
                x1 = np.log(u1 / w1).sum() / (2 * n)
                check(ratio / cost < cos(k) ** 2 * tanh(x1) / x1, "affinity")
                check(cost > 2 * atanh(ratio * tan(k)) / sin(2 * k), "fixed pair")
                count += 1
    print(f"Direct generator diagnostics passed for {count} heterogeneous rings.")

    for n in (4, 5, 6, 7, 8, 10, 16, 24):
        k = pi / n
        j = np.arange(n)
        xc = root(
            lambda x: sinh(x) / x * (1 + (sinh(x) / sin(k)) ** 2) - 2 * cos(k), 1e-4, k
        )

        def calc(x, eps):
            b = eps * np.cos(2 * k * (j + 0.5))
            d = 1 + eps * np.cos(2 * k * j)
            return matrix((exp(x) + b) / d, (exp(-x) + b) / np.roll(d, -1))

        signs = []
        for x in (0.8 * xc, 1.2 * xc):
            q, cost = calc(x, 0)
            eps = 0.005
            y = root(lambda z: calc(z, eps)[0] - q, 0.9 * x, 1.1 * x)
            q1, cost1 = calc(y, eps)
            check(abs(q - q1) < 1e-10, "fixed ratio")
            signs.append((cost1 / cost - 1) / eps**2)
        check(signs[0] < -1e-6 and signs[1] > 1e-6, "local signs")
        print(
            f"N={n:2}  q_c={tanh(xc) / tan(k):.8f}  scaled cost changes {signs[0]:+.6f}  {signs[1]:+.6f}"
        )


if __name__ == "__main__":
    gap_and_jump()
    regularization()
    ordinary()
    diagnostic()
