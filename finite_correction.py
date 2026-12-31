"""Exact coefficient checks for the first correction at finite size."""

import sympy as sp


def equal(a, b, step):
    if sp.simplify(a - b) != 0:
        raise ArithmeticError(step)


def check_finite_correction():
    b, v, r, y, s, R, K, h, L = sp.symbols("b v r y s R K h L", positive=True)
    # For 0<=b,v<=1, with v=1/p^2, the right hand side is nonnegative.
    den = (1 - b) ** 2 + v * b**2
    equal(
        (1 + v) * b - (b + b**2) * den,
        b * ((1 - v) * b * (1 + b - b**2) + v * (1 - b) * (1 + 2 * b + 2 * b**2)),
        "lower bound on derivative of phase loss",
    )
    equal(
        sp.series(b / (1 - b) ** 2, b, 0, 3).removeO(),
        b + 2 * b**2,
        "quadratic and cubic losses after integration",
    )

    # Integrate the positive logarithm on [r/2,1] with separate primitives.
    def primitive(u):
        return y**2 * sp.log(y) - (y**2 - r**2) * sp.log(u) + r * y

    for u in (r - y, y - r):
        equal(
            sp.diff(primitive(u), y), 2 * y * (sp.log(y) - sp.log(u)), "log primitive"
        )
    integral = primitive(y - r).subs(y, 1) - primitive(r - y).subs(y, r / 2)
    leading = 2 * r - r**2 * sp.log(r) + r**2 * sp.log(2)
    equal(sp.series(integral, r, 0, 3).removeO(), leading, "log integral")
    # h=1/P and L=log P. Retain terms through h^2 with formal logarithms.
    # The constant coefficient at order h^2 is outside the claimed precision.
    lam = 2 * R * h**2 + 4 * (K**2 - R**2) * (1 + s) * h**3
    S1 = 1 / h + 1 - 2 * R - 2 * s * R + 1 / s
    gap = s**-2 - lam * (2 / (h * s) + 2 * R * L) + 4 * K**2 * L * h**2

    def keep(expr):
        pol = sp.expand(expr)
        return (
            pol.coeff(h, 0)
            + h * pol.coeff(h, 1)
            + h**2 * L * pol.coeff(h, 2).coeff(L, 1)
        )

    M = keep(lam * S1**2 + gap - s**-2)
    equal(sp.diff(M, s, 2), 0, "second difference")
    B2 = 2 * M.subs(s, 1) - M.subs(s, 2)
    B3 = (M.subs(s, 1) - M.subs(s, 2)) / 2
    equal(B3, h * (6 * R**2 - 2 * K**2), "third moment")
    loss = B2 / 2 + 2 * B3 / 3
    equal(
        loss,
        R + h * (2 * R - 2 * R**2 + 2 * K**2 / 3) - 2 * (R**2 - K**2) * L * h**2,
        "finite-size cost coefficients",
    )
    equal(loss.subs({K: 0, R: 1}), 1 - 2 * L * h**2, "infinite-size logarithmic term")
    print("Phase loss, logarithmic integral, moments and cost correction verified.")


if __name__ == "__main__":
    check_finite_correction()
