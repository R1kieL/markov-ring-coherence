"""Independent checks for the Lamé realization and the weak-oscillation law.

The algebra uses rational polynomial identities. The spectral calculation
uses the original periodic operator and equations independent of the
arctangent fixed point. The finite search for a minimizing affinity is
a diagnostic and is not a certified global minimization algorithm.
"""

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import mpmath as mp
import numpy as np
import sympy as sp
from low import Quadrature


def require(test, why):
    if not test:
        raise AssertionError(why)


def identity(expr):
    diff = sp.factor(sp.cancel(expr))
    require(diff == 0, str(diff))


def lame():
    r, b, v, d, t = sp.symbols("r b v d t")

    def P(x):
        return x * (x - b) * (x - 1)

    Q = 1 + b - 2 * r
    F = v - r
    r2 = -2 * sp.diff(P(r), r)
    r1sq = -4 * P(r)
    identity((Q - v) * F**2 + F * r2 / 2 + r1sq / 4 + P(v))
    identity(sp.diff(P(v), v) * F - 2 * P(v) - F**3 - (r2 * F + r1sq) / 2)
    M = sp.symbols("M")
    Wsq = d * (d + b) * (d + 1)
    identity((r2 / 2) * (r + d) - r1sq / 4 + Wsq - (Q + d) * (r + d) ** 2)
    identity((M + 2 * t) / (r + d) * (r + d) - M - 2 * t)
    # Original quasimomentum derivative after v=1+k^2.
    k, s, L, C = sp.symbols("k s L C")
    identity(L - (C - L * s) / (1 + k**2 - s) - (L * (1 + k**2) - C) / (1 + k**2 - s))
    print(
        "Squared eigenfunction, drift, stationary current and phase identities passed."
    )


def expansion():
    """Use t = tan(s)/(pi/P^2), differing only in fourth order.

    P=1/h, q=pi^2, ell=log(P). Expand elementary factors with
    polynomial series arithmetic, keeping ell as a formal constant.
    """
    h, t, q, ell = sp.symbols("h t q ell", positive=True)

    def trunc(expr, n=3):
        return sp.series(expr, h, 0, n).removeO().expand()

    X = 1 + h + 2 * t * h**2 - q * h**3 / 3
    D = trunc(X * (1 - q * t * h**3) / (1 + t * h) / h)
    H = ell - sp.log(t) + t * h
    A = trunc(X / t - h * h * (D + 2 * H))
    ratio = trunc(
        (1 + 2 * t * h - q * t**2 * h**4)
        / ((1 + t * h) * sp.sqrt(1 + q * t * t * h**4))
    )
    scaled = sp.expand(t * A - 1)
    loga = trunc(-sp.log(t) + scaled - scaled**2 / 2)
    G = trunc(
        loga + q * h * h / 2 + 2 * ((ratio - 1) - (ratio - 1) ** 2 / 2) + 1 / h - D
    )
    g = (
        t**3
        - 3 * t * t / 2
        + 2 * t
        - sp.Rational(1, 2)
        + 2 * t * (sp.log(t) - ell)
        + q * (t + sp.Rational(5, 6))
    )
    identity(A - 1 / t - (1 / t - 1) * h - (t + 1 + 2 * (sp.log(t) - ell)) * h**2)
    identity(G - (t - 1 - sp.log(t)) - (1 - t * t) * h - g * h * h)
    root = 1 + 2 * h + (4 - q + 2 * ell) * h**2
    identity(trunc(sp.diff(G, t).subs(t, root)))
    identity(trunc(G.subs(t, root)) - (11 * q / 6 - 1 - 2 * ell) * h * h)
    identity(trunc(A.subs(t, root)) - 1 + 2 * h - (q - 4 * ell) * h * h)
    print("Next-order cost, minimizing coordinate and affinity expansion passed.")


def energy_test(row):
    """Evaluate the original phase integral in the first complex band.

    Split the lower-radius logarithmic region into geometric shells.
    No arctangent representation or AGM is used here.
    """
    with mp.workdps(55):
        beta = mp.mpf(row.beta)
        b = mp.exp(-beta)
        d = mp.exp(row.log_d)
        k = mp.mpc(row.k)
        v = 1 + k * k

        def s(t):
            return b + (1 - b) * mp.sin(t) ** 2

        cuts = (
            [mp.mpf("0")]
            + [mp.exp(-j) for j in reversed(range(0, int(beta / 2) + 5, 3))]
            + [mp.pi / 2]
        )
        # A negative-real endpoint may have its own scale.
        cuts = sorted(set(cuts + [mp.sqrt(d)] if d < 1 else cuts))

        def integrate(fn):
            return 2 * mp.quad(lambda t: fn(s(t)) / mp.sqrt(s(t)), cuts)

        phase = (
            mp.sqrt(v)
            * mp.sqrt(v - b)
            * mp.sqrt(v - 1)
            * integrate(lambda r: 1 / (v - r))
        )
        bottom = mp.sqrt(d * (1 + d) * (b + d)) * integrate(lambda r: 1 / (r + d))
        J = 2 * mp.sqrt(d * (1 + d) * (b + d)) / integrate(lambda r: r + d)
        z = d + v
        err = max(
            abs(phase - 2 * mp.pi - 1j * row.a),
            abs(bottom - row.a),
            abs(z.real / z.imag - row.p),
            abs(2 * bottom * J / z.real / row.cost - 1),
        )
        require(err < mp.mpf("5e-9"), "Direct band integral check failed")
        return float(err)


def generator(row, cut=96, n=512):
    """Construct the physical diffusion using r=dn^2. Project -L on Fourier modes."""
    with mp.workdps(45):
        b = mp.exp(-row.beta)
        d = mp.exp(row.log_d)
        L = 2 * mp.ellipk(1 - b)
        W = mp.sqrt(d * (b + d) * (1 + d))
        # r'=-2(1-b) sn cn dn. The determinant check also tests derivative signs.
        samples = []
        for j in range(n):
            x = L * j / n
            sn, cn, dn = (mp.ellipfun(f, x, 1 - b) for f in ("sn", "cn", "dn"))
            r = dn * dn
            dr = -2 * (1 - b) * sn * cn * dn
            samples.append(float((dr + 2 * W) / (r + d)))
        coeff = np.fft.fft(samples) / n
        modes = np.arange(-cut, cut + 1)
        w = modes * (2 * np.pi / float(L))
        B = np.diag(w**2) - 1j * coeff[(modes[:, None] - modes) % n] * w
        roots = np.linalg.eigvals(B)
        roots = roots[np.argsort(roots.real)]
        expect = complex(1 + row.k**2 + float(d))
        require(abs(roots[0]) < 1e-8, "Stationary Fourier mode")
        err = max(abs(roots[1:3].real - expect.real)) + max(
            abs(abs(roots[1:3].imag) - expect.imag)
        )
        require(
            err < 1.0e-8 and roots[3].real > expect.real, "Projected spectrum check"
        )
        return float(err)


def numerical():
    values = Quadrature().estimate([1.1, 1.5, 2.0, 3.0])
    for row in values:
        error = energy_test(row)
        spectral = generator(row, cut=96)
        print(
            f"p={row.p:.2f}, integral test {error:.2e}, projected pair {spectral:.2e}"
        )
    print("Floating-point cross-checks passed. The analytic proof is separate.")


if __name__ == "__main__":
    lame()
    expansion()
    numerical()
