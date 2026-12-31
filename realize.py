"""Numerical construction and checks of positive Markov rings.

Run python -B realize.py for the fixed examples, or python -B realize.py
N p a for one ring.  The half-affinity a must be at least
N*atanh(tan(pi/N)/p).  The convention for w[j] is the rate j+1 -> j.
Only mpmath is required.

The general proof uses critical-value coordinates and the Jacobi inverse.
The continuation implemented here is a diagnostic for moderate parameters,
not a validated solver. It may fail on poorly conditioned inputs. A failure
to converge does not test feasibility. Output rates have decay gamma = 1.
"""

from dataclasses import dataclass
from sys import argv

from mpmath import mp


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


@dataclass(frozen=True)
class Ring:
    n: int
    p: mp.mpf
    a: mp.mpf
    omega_unit_current: mp.mpf
    height: mp.mpf
    forward: tuple
    reverse: tuple
    current: mp.mpf
    cost: mp.mpf
    residual: mp.mpf


def derivative(critical):
    """Coefficients in ascending order of prod(1-v/c)."""
    coeff = [mp.mpf(1)]
    for x in critical:
        coeff.append(mp.mpf(0))
        for i in range(len(coeff) - 1, 0, -1):
            coeff[i] -= coeff[i - 1] / x
    return coeff


def integral(coeff, x, shift=0):
    """Integrate v^shift times an ascending-order polynomial from 0 to x."""
    terms = [a / (i + 1 + shift) for i, a in enumerate(coeff)]
    return x ** (1 + shift) * mp.polyval(terms[::-1], x)


def newton(c, omega, p, a):
    # Delta(v)=cosh(a)-sinh(a)*F(v), F'=prod(1-v/c).
    # Unknowns are all positive critical points c and the frequency.
    # Impose the closed critical levels from the second one onwards,
    # and F((p+i)*omega)=0. Use relative increments dc_i/c_i and
    # domega/omega to condition the Jacobian.
    n = len(c) + 1
    for _ in range(15):
        z = (p + mp.j) * omega
        poly = derivative(c)
        root = integral(poly, z)
        res = [
            integral(poly, c[j]) - (mp.tanh(a / 2) if j % 2 else mp.coth(a / 2))
            for j in range(1, n - 1)
        ] + [root.real, root.imag]
        if max(map(abs, res)) < mp.mpf("1e-46"):
            return c, omega
        J = mp.zeros(n)
        for i, x in enumerate(c):
            # F'(c_j)=0 eliminates the moving-endpoint terms.
            sub = derivative(c[:i] + c[i + 1 :])
            for j in range(1, n - 1):
                J[j - 1, i] = integral(sub, c[j], 1) / x
            val = integral(sub, z, 1) / x
            J[n - 2, i] = val.real
            J[n - 1, i] = val.imag
        val = z * mp.polyval(poly[::-1], z)
        J[n - 2, n - 1] = val.real
        J[n - 1, n - 1] = val.imag
        delta = mp.lu_solve(J, -mp.matrix(res))
        c = [x * (1 + delta[i]) for i, x in enumerate(c)]
        omega *= 1 + delta[n - 1]
        if c[0] <= 0 or omega <= 0 or any(x >= y for x, y in zip(c, c[1:])):
            return None
    return None


def onegap(n, p, a):
    """Follow the first-gap family from the Chebyshev point at fixed a."""
    k = mp.pi / n
    X = a / n
    p0 = mp.tan(k) * mp.coth(X)
    c = [n * (mp.cosh(X) - mp.cos(j * k)) / mp.sinh(X) for j in range(1, n)]
    omega = n * mp.sin(2 * k)
    if abs(p - p0) < mp.mpf("1e-42"):
        return c, omega
    if n == 3:
        # The second critical value is +1. Its critical point is y*omega.
        r = mp.sqrt(p * p - 3)
        y = (2 * p + r) / 3
        omega = (1 + p * p) * mp.tanh(a / 2) / (y * ((y - p) ** 2 + 1))
        return [omega * (2 * p - r) / 3, omega * y], omega
    here = p0
    step = (p - p0) / 4
    for _ in range(200):
        target = min(p, here + step)
        try:
            trial = newton(c, omega, target, a)
        except ZeroDivisionError:
            trial = None
        if trial is None:
            step /= 2
        else:
            c, omega = trial
            here = target
            if here == p:
                return c, omega
            step *= 2
    raise ArithmeticError("Angle continuation failed")


def jacobi(c, heights, d, a, delta):
    """Recover a unit-current ring by endpoint masses and a Jacobi matrix."""
    n = len(c) + 1
    derivabs = [
        mp.fprod(abs(y - x) for j, y in enumerate(c) if i != j) for i, x in enumerate(c)
    ]
    q = [d * (H + mp.sqrt(max(0, H * H - 1))) / D for D, H in zip(derivabs, heights)]
    gN = mp.sqrt(mp.fsum(q))
    sites = mp.diag(mp.matrix(c))
    u = mp.matrix([mp.sqrt(x) / gN for x in q])
    H = mp.zeros(n)
    prev = mp.zeros(n - 1, 1)
    g = mp.mpf(0)
    for j in range(n - 1):
        r = sites * u + g * prev
        H[j, j] = mp.fdot(u, r)
        r -= H[j, j] * u
        if j < n - 2:
            g = mp.norm(r)
            H[j, j + 1] = H[j + 1, j] = -g
            prev, u = u, -r / g
    gR = d / (gN * mp.fprod(-H[i, i + 1] for i in range(n - 2)))
    H[n - 1, n - 2] = H[n - 2, n - 1] = -gR
    H[n - 1, 0] = -gN * mp.exp(a)
    H[0, n - 1] = -gN * mp.exp(-a)
    # Evaluate the matched rational functions at -1 to recover their
    # constant difference. This avoids a separate trace expansion.
    path = H[: n - 1, : n - 1]
    C = (path + mp.eye(n - 1)) ** -1
    H[n - 1, n - 1] = (
        2 * d * delta(-1) / mp.fprod(1 + x for x in c)
        - 1
        + gN**2 * C[0, 0]
        + gR**2 * C[n - 2, n - 2]
    )
    f = mp.matrix(n, 1)
    f[n - 1] = 1
    f[: n - 1, :] = mp.lu_solve(path, -H[: n - 1, n - 1 : n])
    require(min(f) > 0, "No positive null vector")
    forward = tuple(-H[i, (i + 1) % n] * f[(i + 1) % n] / f[i] for i in range(n))
    reverse = tuple(-H[(i + 1) % n, i] * f[i] / f[(i + 1) % n] for i in range(n))
    require(min(forward + reverse) > 0, "Nonpositive rate")
    return forward, reverse


def inspect(u, w, a, delta, d):
    """Rebuild from the rates, solve stationarity and check the determinant."""
    n = len(u)
    B = mp.zeros(n)
    for j in range(n):
        B[j, (j + 1) % n] = -u[j]
        B[(j + 1) % n, j] = -w[j]
        B[j, j] = u[j] + w[j - 1]
    F = B.T
    for j in range(n):
        F[n - 1, j] = 1
    rhs = mp.zeros(n, 1)
    rhs[n - 1] = 1
    law = mp.lu_solve(F, rhs)
    require(min(law) > 0, "Stationary law")
    J = [law[j] * u[j] - law[(j + 1) % n] * w[j] for j in range(n)]
    errs = [abs(x - 1) for x in J]
    errs.append(abs(mp.fsum(mp.log(x / y) for x, y in zip(u, w)) - 2 * a))
    for v in (-1, 0, mp.j, mp.mpc("0.3", "-0.2")):
        value = delta(v)
        check = mp.det(B - v * mp.eye(n)) / (2 * d) + mp.cosh(a)
        errs.append(abs(check - value) / max(1, abs(value)))
    return B, J[0], max(errs)


def realize(n, p, a):
    """Return a Ring at gamma=1. Pass p and a as strings to retain decimals."""
    with mp.workdps(75):
        p, a = mp.mpf(p), mp.mpf(a)
        if (
            n < 3
            or not mp.isfinite(a)
            or not mp.isfinite(p)
            or a <= 0
            or p <= mp.tan(mp.pi / n)
        ):
            raise ValueError("Require N >= 3, p > tan(pi/N) and a > 0")
        if p < mp.tan(mp.pi / n) * mp.coth(a / n) - mp.mpf("1e-42"):
            raise ValueError("Half-affinity below the homogeneous threshold")
        c, omega = onegap(n, p, a)
        poly = derivative(c)

        def delta(v):
            return mp.cosh(a) - mp.sinh(a) * integral(poly, v)

        levels = [(-1) ** (j + 1) * delta(x) for j, x in enumerate(c)]
        require(levels[0] >= 1 - mp.mpf("1e-36"), "First gap")
        H = [
            mp.mpf(1) if abs(levels[0] - 1) < mp.mpf("1e-45") else max(1, levels[0])
        ] + [mp.mpf(1)] * (n - 2)
        d = n * mp.fprod(c) / (2 * mp.sinh(a))
        u, w = jacobi(c, H, d, a, delta)
        B, J, err = inspect(u, w, a, delta, d)
        err = max(err, max(abs(x - y) for x, y in zip(H, levels)))
        roots = sorted(mp.eig(B, left=False, right=False), key=lambda z: z.real)
        z = (p + mp.j) * omega
        err = max(err, abs(roots[0]))
        for v in roots[1:3]:
            err = max(err, abs(mp.mpc(v.real, abs(v.imag)) / z - 1))
        require(roots[1].imag * roots[2].imag < 0, "Missing conjugate pair")
        require(n == 3 or roots[3].real > z.real, "Competing slow mode")
        require(err < mp.mpf("1e-26"), "High-precision construction residual")
        scale = 1 / z.real
        return Ring(
            n,
            p,
            a,
            omega,
            mp.acosh(H[0]) / mp.pi,
            tuple(x * scale for x in u),
            tuple(x * scale for x in w),
            J * scale,
            2 * a * J * scale,
            err,
        )


def arbitrary_gaps(n):
    """A separate inverse test starting from a heterogeneous ring."""
    u = [mp.mpf(20 + (7 * i + 3) % 11) / 7 for i in range(n)]
    w = [mp.mpf(9 + (5 * i + 2) % 7) / 13 for i in range(n)]
    a = mp.log(mp.fprod(u) / mp.fprod(w)) / 2
    A = mp.diag(mp.matrix([u[j] + w[j - 1] for j in range(n)]))
    for j in range(n):
        A[j, (j + 1) % n] = -mp.sqrt(u[j] * w[j]) * mp.exp(mp.j * mp.pi / (2 * n))
        A[(j + 1) % n, j] = mp.conj(A[j, (j + 1) % n])
    roots = list(mp.eighe(A, eigvals_only=True))
    J = mp.tanh(a) / mp.fsum(1 / x for x in roots)
    roots = [x / J for x in roots]

    def delta(v):
        return mp.cosh(a) * mp.fprod(1 - v / x for x in roots)

    c = []
    for lo, hi in zip(roots, roots[1:]):
        for _ in range(165):
            mid = (lo + hi) / 2
            if mp.fsum(1 / (mid - x) for x in roots) > 0:
                lo = mid
            else:
                hi = mid
        c.append((lo + hi) / 2)
    H = [(-1) ** (j + 1) * delta(x) for j, x in enumerate(c)]
    require(min(H) > 1 - mp.mpf("1e-36"), "Admissible critical heights")
    d = mp.fprod(roots) / (2 * mp.cosh(a))
    U, W = jacobi(c, H, d, a, delta)
    _, _, err = inspect(U, W, a, delta, d)
    require(err < mp.mpf("1e-26"), "Separate inverse residual")
    return err


def show(row, details=False):
    print(
        "N, p, a, h, sigma/gamma, max error",
        row.n,
        *(mp.nstr(t, 12) for t in (row.p, row.a, row.height, row.cost)),
        mp.nstr(row.residual, 4),
    )
    if details:
        print("gamma = 1. Edge j has forward u[j] and reverse w[j].")
        for tag, rates in (("u", row.forward), ("w", row.reverse)):
            print(tag, " ".join(mp.nstr(x, 20) for x in rates))


def main():
    if len(argv) == 4:
        show(realize(int(argv[1]), argv[2], argv[3]), True)
        return
    if len(argv) != 1:
        raise SystemExit("Usage: python realize.py [N p a]")
    with mp.workdps(75):
        for n in (3, 4, 5, 8, 12, 16):
            err = arbitrary_gaps(n)
            print(
                f"Jacobi inverse from a heterogeneous {n}-ring, error {mp.nstr(err, 4)}"
            )
        for n in (3, 4, 5, 8):
            show(realize(n, mp.tan(mp.pi / n) * mp.coth(mp.mpf(2) / n), 2))
        for args in (
            (3, 2, 5),
            (3, 8, 1),
            (4, 3, "1.45"),
            (5, 3, "1.5"),
            (6, 2, 2),
            (8, 2, "2.4"),
            (6, "0.9", 5),
        ):
            show(realize(*args), args[0] == 4)
    print("All numerical inverse diagnostics passed.")


if __name__ == "__main__":
    main()
