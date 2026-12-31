"""Symbolic replay of the main rational identities, independent of verify.py."""

from sympy import I, Matrix, Poly, Rational, cancel, expand, im, re, symbols, together


def zero(expression):
    result = cancel(together(expand(expression, complex=True)))
    if result != 0:
        raise ArithmeticError(result)


def gap_and_phase():
    g, w, r, p, x = symbols("g w r p x", positive=True)
    z = g + I * w
    den = (1 - r * g) ** 2 + r**2 * w**2
    motion = -(z**2) / (1 - r * z)
    dg, dw = re(motion), im(motion)
    zero(den * (dg / w - g * dw / w**2) - (g**2 + w**2) / w)
    zero(den * (2 * dw / w - dg / g) - r * (g**2 + w**2) + 3 * g + w**2 / g)
    dx = (1 - p * x) ** 2 + x**2
    zero((dx - 1) / ((1 + p**2) * x) - x + 2 * p / (1 + p**2))
    print("Gap variation, derivative ratio and phase convexity identity passed.")


def slit():
    m, s, p = symbols("m s p", real=True)
    w = m - s
    kernel = 1 / (1 + w**2) - 1 / (9 + w**2)

    def jump(q):
        return 1 / (q - 1 - I * s) - 1 / (q + 1 - I * s)

    delta = jump(2 + I * m) - jump(I * m)
    zero(re(delta) - 3 * kernel)
    zero(im(delta) + w * kernel)
    sigma_shift = -2 * m * re(jump(I * m)).diff(m)
    zero(sigma_shift + 8 * m * w / (1 + w**2) ** 2)
    # 4m(mp-1) is replaced by m[Re(delta)-p*Im(delta)].
    cost = m * (re(delta) - p * im(delta)) + p * sigma_shift - im(delta)
    zero(cost - kernel * (w + 3 * m - 8 * m * p * w / (1 + w**2)))
    print("Jump, time normalization and cost kernel passed.")


def semicircle():
    m, x, y, t, r = symbols("m x y t r", positive=True)
    # Check the Z term by implicit differentiation at fixed radius.
    radius = (x**2 - 1) * (1 + m**2 / x**2)
    Z = radius.diff(m) / (2 * radius.diff(x))
    zero(Z - m * (x - 1 / x) / (2 * (x**2 + m**2 / x**2)))
    gap = radius - (y**2 - 1) * (9 + m**2 / y**2)
    substitution = {m: t * r * x**2, y: r * x}
    eight_D = (9 + t**2) * r**2 - (1 + t**2)
    zero(gap.subs(substitution) - (8 - eight_D * x**2))
    integral = 3 * m * (x - y) + (m + 1) * m * (1 / y - 1 / x) - 8 * m * Z
    factor = 8 * r * (1 + t**2 * r**2) / (m * (x - y))
    reduced = cancel((factor * integral).subs(substitution))
    polynomial = cancel(reduced.subs(x**2, 8 / eight_D))
    expected = (1 + t**2 * r**2) * (8 * r * (3 + t) + eight_D) - 4 * t * r**2 * (
        1 + r
    ) * (9 + t**2)
    zero(polynomial - expected)
    # Use Bernstein subdivision of the full rectangle, independently of the five charts.
    poly = Poly(polynomial, t, r)
    constraint = Poly(eight_D - t * r, t, r)

    def coefficients(poly, a, b, c, d):
        # Compute tensor-product Bernstein coefficients on this rectangle.
        expr = poly.as_expr().subs({t: a + (b - a) * t, r: c + (d - c) * r})
        mon = Poly(expand(expr), t, r)
        from math import comb

        return [
            sum(
                v
                * Rational(comb(i, k), comb(4, k))
                * Rational(comb(j, ell), comb(4, ell))
                for (k, ell), v in mon.terms()
                if k <= i and ell <= j
            )
            for i in range(5)
            for j in range(5)
        ]

    def check(a, b, c, d, depth=0):
        coeff = coefficients(poly, a, b, c, d)
        if min(coeff) >= 0:
            # Nonnegative basis functions sum to one. At each point at least
            # one corner weight is positive, and the only possible zero corner
            # is on the excluded upper boundary r=1.
            corners = [
                coeff[i * 5 + j] for i in (0, 4) for j in (0, 4) if j == 0 or d < 1
            ]
            if min(corners) <= 0:
                raise ArithmeticError("strict sign not certified")
            return (1, 0, depth)
        if max(coefficients(constraint, a, b, c, d)) < 0:
            return (0, 1, depth)
        if depth > 12:
            raise ArithmeticError("unresolved cell")
        u, v = (a + b) / 2, (c + d) / 2
        pieces = [
            check(A, B, C, D, depth + 1)
            for A, B in ((a, u), (u, b))
            for C, D in ((c, v), (v, d))
        ]
        return (
            sum(z[0] for z in pieces),
            sum(z[1] for z in pieces),
            max(z[2] for z in pieces),
        )

    counts = check(*map(Rational, (0, 8, 0, 1)))
    if counts != (81, 67, 10):
        raise ArithmeticError(counts)
    print(
        "Semicircle reduction passed, 81 nonnegative and 67 excluded cells, depth 10."
    )


def perturbation_and_trap():
    m = symbols("m", positive=True)

    def root(n):
        return n**2 + I * n * m

    dz = root(1) ** 2 / 4 * sum(1 / (root(1) - root(n)) for n in (0, 2))
    zero(dz - root(1) / (2 * (3 + I * m)))
    zero(2 * im(dz) / m - re(dz) - (1 - m**2) / (2 * (9 + m**2)))
    q, e, z, t = symbols("q e z t", real=True)
    for n in range(3, 9):

        def entry(i, j):
            return {0: 1 + q - z, 1: -1, n - 1: -q}.get((j - i) % n, 0)

        A = Matrix(n, n, entry)
        determinant = A.det(method="berkowitz")
        zero(determinant.subs(z, 1 + q - t - q / t) - (t**n + (q / t) ** n - 1 - q**n))
        A[0, :] = e * A[0, :]
        A[0, 0] -= (1 - e) * z
        zero(
            A.det(method="berkowitz")
            - e * determinant
            - (1 - e) * z * determinant.diff(z) / n
        )
    print("Speed perturbation and direct determinants of sizes 3 through 8 passed.")


if __name__ == "__main__":
    gap_and_phase()
    slit()
    semicircle()
    perturbation_and_trap()
