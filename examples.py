"""Independent floating-point examples for the paper. Uses NumPy for full matrices."""

from cmath import sqrt
from math import cos, log, pi, sin, tanh

from witnesses import SCALE, SLOW32, SPEED128, SPECTRUM32, WEAK


def matrix_root(s, forward, reverse):
    """Build the row generator, solve for stationarity and order the roots directly."""
    import numpy as np

    n = len(s)
    diag = np.eye(n)
    generator = (
        forward * np.roll(diag, 1, axis=1)
        + reverse * np.roll(diag, -1, axis=1)
        - (forward + reverse) * diag
    ) / np.asarray(s)[:, None]
    system = generator.T.copy()
    system[-1] = 1
    rhs = np.zeros(n)
    rhs[-1] = 1
    stationary = np.linalg.solve(system, rhs)
    if min(stationary) <= 0:
        raise ArithmeticError("stationarity")
    edges = np.arange(n)
    f = stationary * generator[edges, (edges + 1) % n]
    b = stationary * generator[edges, (edges - 1) % n]
    b = np.roll(b, -1)
    sigma = float(np.sum((f - b) * np.log(f / b)))
    roots = sorted(np.linalg.eigvals(-generator), key=lambda z: z.real)
    return roots, sigma


def transfer(z, m, eps, n):
    """Recurrence in the (f,g) basis of the circle-diffusion proof."""
    h = 2 * pi / n
    f1, g1, f2, g2 = 1, 0, 0, 1
    r = (1 - m * h / 2) / (1 + m * h / 2)
    for j in range(n):
        zstep = h * z * (1 + eps * cos(h * j)) / (1 + m * h / 2)
        g1, g2 = r * g1 - zstep * f1, r * g2 - zstep * f2
        f1, f2 = f1 + h * g1, f2 + h * g2
    return f1 + g2 - 1 - r**n


def mesh_root(m, eps, n):
    h = 2 * pi / n
    a = complex(4 * sin(h / 2) ** 2 / h**2, m * sin(h) / h)
    b = a * (1 + eps**2 / 4)
    f = transfer(a, m, eps, n)
    for _ in range(30):
        g = transfer(b, m, eps, n)
        if abs(g) < 1e-12:
            return b
        a, b, f = b, b - (b - a) * g / (g - f), g
    raise ArithmeticError("transfer root")


def coefficient(m):
    return (1 - m**4) / (2 * ((3 - m**2) ** 2 + 16 * m**2))


def estimate(m, eps=0.025, n=256):
    """Log-ratio change relative to the homogeneous mesh, per eps squared."""
    z = mesh_root(m, eps, n)
    h = 2 * pi / n
    ratio0 = m * m * cos(h / 2) ** 2
    return log(z.imag**2 / z.real / ratio0) / eps**2


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


def direct_checks():
    for speeds, base, forward, reverse, expected in (
        (SPEED128, 100000, 81 / 80, 79 / 80, (WEAK,)),
        (SLOW32, 1, 1, 1 / 8, SPECTRUM32[1:-1]),
    ):
        n = len(speeds)
        roots, sigma = matrix_root([s / base for s in speeds], forward, reverse)
        stationary_formula = (
            (forward - reverse) * n * log(forward / reverse) * base / sum(speeds)
        )
        check(abs(sigma - stationary_formula) < 2e-13, "entropy check")
        for j, center in enumerate(expected):
            pt = complex(*center) / SCALE
            check(abs(pt.real - roots[2 * j + 1].real) < 2e-10, "ordering")
            check(min(abs(z - pt) for z in roots) < 2e-10, "Rouche center")
        print(f"N={n}: direct matrix agrees, sigma={sigma:.12g}")
    for m in [0.4, 0.9, 1.5, 2.5]:
        for eps in [0.08, 0.18]:
            n = 96
            h = 2 * pi / n
            u, w = 1 / h**2 + m / (2 * h), 1 / h**2 - m / (2 * h)
            speed = [1 + eps * cos(h * j) for j in range(n)]
            roots, _ = matrix_root(speed, u, w)
            z = mesh_root(m, eps, n)
            check(min(abs(z - r) for r in roots[1:3]) < 2e-9, "transfer vs matrix")
    print("8 speed profiles: ordered generator pair matches transfer recurrence")
    for m in [j / 10 for j in range(3, 20, 2)]:
        approx = estimate(m)
        exact = coefficient(m)
        check(abs(approx - exact) < 0.0007, "second-order coefficient")
        print(f"m={m:.1f}: predicted {exact:+.6f}, estimated {approx:+.6f}")


def trap_checks():
    q = 1 / 8
    for n in (12, 30, 48):
        for slow in (1 / 5, 1 / 150, 1 / 1000):
            roots, sigma = matrix_root([1 / slow] + [1] * (n - 1), 1, q)
            for z in roots:
                t = (1 + q - z + sqrt((1 + q - z) ** 2 - 4 * q)) / 2
                other = q / t
                d = t**n + other**n - 1 - q**n
                dp = -(t**n - other**n) / (t - other)
                check(
                    abs(slow * d + (1 - slow) * z * dp) < 2e-10, "slow-site determinant"
                )
            check(
                abs(sigma - (1 - q) * n * log(1 / q) / (n - 1 + 1 / slow)) < 1e-12,
                "cost",
            )
    print("9 slow-site spectra: every direct root satisfies the scalar determinant")


def uniform_checks():
    for n in (8, 16, 32, 64):
        for m in (0.2, 1, 2, 5):
            v = tanh(pi * m / n)
            roots, sigma = matrix_root([1] * n, 1 + v, 1 - v)
            z = roots[1]
            predicted = n * v * cos(pi / n) ** 2 / (pi * m)
            check(abs(z.imag**2 / (z.real * sigma) - predicted) < 2e-12, "uniform")
    print("16 uniform rings: closed-form cost agrees with direct matrices")


if __name__ == "__main__":
    direct_checks()
    trap_checks()
    uniform_checks()
