"""Independent checks for weakly coherent rings with a single slow site.

Run python -B bottleneck.py. Algebraic checks are exact. The separate
high-precision examples illustrate the finite-size law. Their determinant
residuals are evaluated by a matrix power, independently of the inverse
hyperbolic function used to tune the site.
"""

from mpmath import mp
import sympy as sp


def require(value, message):
    if not value:
        raise ArithmeticError(message)


def exact_discriminants():
    """Compare tilted generator determinants as polynomials in v."""
    v = sp.symbols("v")
    eta, tilt = sp.Rational(2, 5), sp.Rational(3, 2)
    for n in (3, 4, 5, 8):
        # Reference rates (4, 1) give exp(X)=2 and T=n/3.
        slow = 1 + n * eta
        m = sp.zeros(n)
        masses = [slow] + [sp.Integer(1)] * (n - 1)
        for j, weight in enumerate(masses):
            m[j, j] = 5 / weight
            m[j, (j + 1) % n] = -4 / weight
            m[j, (j - 1) % n] = -1 / weight
        require((sp.Matrix([masses]) * m).is_zero_matrix, "stationarity")
        current = 3 / sum(masses)
        m[0, 1] *= tilt
        m[1, 0] /= tilt
        char = (m - v * sp.eye(n)).det(method="berkowitz")
        D = sp.chebyshevt(n, (5 - v) / 4)
        modified = D + eta * v * sp.diff(D, v)
        q = 2**n * tilt
        expected = 2 * 2**n / slow * (modified - (q + 1 / q) / 2)
        require(sp.expand(char - expected) == 0, ("determinant", n))
        q = sp.Integer(2) ** n
        require(
            -current * sp.diff(modified, v).subs(v, 0) == (q - 1 / q) / 2,
            ("current", n),
        )
    print("Exact tilted determinants and currents verified for N = 3, 4, 5, 8.")


def algebra():
    b, p, f, n, r, s = sp.symbols("b p f n r s", positive=True)
    modulus2 = (1 - b) ** 2 + (b / p) ** 2
    loss_prime = 1 / modulus2 + sp.diff(modulus2, b) / (2 * modulus2)
    require(sp.cancel(loss_prime - (1 + p**-2) * b / modulus2) == 0, "phase loss")
    slack = 1 + loss_prime + sp.diff(modulus2, b) / (2 * modulus2)
    require(
        sp.cancel(slack * modulus2 - (b * (1 + p**-2) + 2 * p**-2) * b) == 0,
        "phase estimate",
    )

    # Here r=S_1 and s=S_2, so f'=coth(f)r and r'=-s.
    def deriv(expr):
        return sp.diff(expr, f) * sp.coth(f) * r - sp.diff(expr, r) * s

    curvature = -deriv(deriv(sp.cosh(f / n)))
    rhs = (sp.coth(f / n) * sp.coth(f) / n - sp.sinh(f) ** -2) * r**2
    rhs += n * curvature / (sp.sinh(f / n) * sp.coth(f))
    require(sp.simplify(rhs - s) == 0, "curvature identity")
    K, a = sp.symbols("K a", positive=True)
    d = sp.diff(sp.log(a) + K * sp.coth(K * a), a)
    require(
        sp.simplify(d - 1 / a + K**2 / sp.sinh(K * a) ** 2) == 0, "optimal affinity"
    )
    A = 1 - K**2 / 3
    require(
        sp.series(sp.sinh(K * A) ** 2 / (K * A) - K, K, 0, 5).removeO() == 0,
        "root expansion",
    )
    test = sp.log(A) + K * sp.coth(K * A) - 1 - K**2 / 3
    require(sp.series(test, K, 0, 4).removeO() == 0, "small-K cost expansion")
    print("Phase loss, curvature, affinity and small-K series verified symbolically.")


def bisect(fun, lo, hi, steps=180):
    require(fun(lo) < 0 < fun(hi), "the tuning interval does not bracket a zero")
    for _ in range(steps):
        mid = (lo + hi) / 2
        if fun(mid) > 0:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def slow_site(p, n):
    """Tune a large-p example. The caller sets mpmath precision."""
    P = mp.pi * p
    K = P**2 / (2 * n)
    alpha = bisect(
        lambda v: mp.sinh(K * v) ** 2 / (K * v) - K, mp.mpf("1e-12"), mp.mpf(2)
    )
    a = alpha * P**2 / 2
    X = a / n
    R = K * mp.coth(X)
    z = 1 + mp.j / p
    c, s = mp.cosh(X), mp.sinh(X)

    def strength(t):
        y = (P + t) * z
        F = n * mp.acosh(c - s * y / n)
        minus_deriv = (1 - 2 * mp.coth(X) * y / n + (y / n) ** 2) ** (-mp.mpf("0.5"))
        return (mp.cosh(F) - mp.cosh(a)) / (y * minus_deriv * mp.sinh(F))

    t = bisect(lambda v: mp.im(strength(v)), -2 * R, 2 - 2 * R)
    T = P + t
    eta = mp.re(strength(t))
    require(eta > 0 and T > 0, "positive waiting times")
    # Independent Chebyshev evaluation of D and D' by repeated squaring.
    x = c - s * T * z / n
    transfer = mp.matrix([[x, 1], [x**2 - 1, x]]) ** n
    D = transfer[0, 0]
    dD = -T * s * transfer[0, 1]
    residual = abs((D + eta * z * dD) / mp.cosh(a) - 1)
    require(residual < mp.mpf("1e-42"), "root residual")
    b2 = T * mp.coth(X / 2) / n
    require(b2 < 1 and T / (p * (1 - b2)) < 3 * mp.pi, "leading-branch check")
    J = 1 / (T * (1 + eta))
    ratio = 2 * a * J * mp.exp(P) / P**2
    prediction = alpha * mp.exp(R - 1)
    return ratio, prediction, residual


def examples():
    with mp.workdps(85):
        print("Numerical examples in units of (pi*p)^2 exp(-pi*p)")
        print("   p           N    one slow site       Phi(K)        residual")
        for p in (16, 64, 256):
            P = mp.pi * p
            for n in (int(mp.ceil(P**2 / 2)), int(mp.ceil(P ** mp.mpf("2.5")))):
                ratio, limit, error = slow_site(p, n)
                print(
                    f"{p:4d}{n:12d}{mp.nstr(ratio, 10):>17s}{mp.nstr(limit, 10):>15s}{mp.nstr(error, 3):>16s}"
                )


def check_bottleneck():
    exact_discriminants()
    algebra()
    examples()


if __name__ == "__main__":
    check_bottleneck()
