"""Diagnostic computation of the minimum on the continuous one-gap family.

All logarithms are natural. Use Python 3.12 and the pinned NumPy version.
The table is numerical. The proof of optimality uses the scalar variational
principle, not the finite search window in this program.
"""

from __future__ import annotations
from dataclasses import dataclass
from math import pi
import numpy as np


@dataclass(frozen=True)
class Result:
    p: float
    a: float
    beta: float
    cost: float
    length: float
    log_d: float
    k: complex


def complete(beta):
    """L=2K(1-b) and C=2E(1-b) by the arithmetic-geometric mean."""
    beta = np.asarray(beta, dtype=float)
    b = np.exp(-beta)
    x, y = np.ones_like(beta), np.exp(-beta / 2)
    z = (1 + b) / 2
    for j in range(12):
        c = (x - y) / 2
        z -= 2**j * c * c
        x, y = (x + y) / 2, np.sqrt(x * y)
    ell = pi / x
    # The discarded terms are O(beta exp(-beta)).
    return np.where(beta > 39, beta + np.log(16), ell), np.where(
        beta > 39, 2.0, ell * z
    )


class Quadrature:
    def __init__(self, n=64):
        nodes, weights = np.polynomial.legendre.leggauss(n)
        self.u = (1 + nodes) * 0.5
        self.w = weights * 0.5
        self.s = np.sin(self.u * pi / 2) ** 2

    def measure(self, beta, L, C):
        b = np.exp(-beta)
        s = b[:, None] * self.s
        c = np.sqrt(1 - s)
        weights = self.w * (C[:, None] - L[:, None] * s) / (2 * c)
        return c, weights / weights.sum(axis=1, keepdims=True)

    def momentum(self, beta, L, C, a):
        c, weights = self.measure(beta, L, C)
        k = (pi + 1j * a) / L
        for _ in range(40):
            old = k
            z = k[:, None] / c
            value = 2 * np.sum(np.arctan(z) * weights, axis=1)
            k = (pi + 1j * a + value) / L
            if np.max(abs(k - old) * L) < 3e-14:
                break
        return k

    def bottom(self, beta, L, C, a):
        """Solve K(-d)=ia in t=asinh sqrt(d/b) with a bracketed Newton step."""
        root_b = np.exp(-beta / 2)
        left = np.zeros_like(beta)
        end = np.minimum(a / C, beta / 2 + np.log(3 + 3 * a))
        t = end.copy()
        for _ in range(45):
            d = (np.sinh(t) * root_b) ** 2
            x = (np.sinh(t[:, None] * self.u) * root_b[:, None]) ** 2
            f = (
                t
                * np.sum(
                    self.w * (C[:, None] + L[:, None] * x) / np.sqrt(1 + x), axis=1
                )
                - a
            )
            slope = (C + L * d) / np.sqrt(1 + d)
            done = np.abs(f / slope) < 5e-15 * (1 + t)
            if np.all(done):
                break
            left = np.where(f < 0, t, left)
            end = np.where(f >= 0, t, end)
            nxt = t - f / slope
            t = np.where(
                done, t, np.where((left < nxt) & (nxt < end), nxt, (left + end) / 2)
            )
        if not np.all(done):
            raise ArithmeticError("Bottom branch did not converge")
        return t

    def parameters(self, beta, a):
        beta, a = np.broadcast_arrays(
            np.atleast_1d(beta).astype(float), np.atleast_1d(a).astype(float)
        )
        if np.any(beta <= 0) or np.any(beta > 1250) or np.any(a <= 0):
            raise ValueError("Need 0 < beta <= 1250 and a > 0")
        L, C = complete(beta)
        k = self.momentum(beta, L, C, a)
        t = self.bottom(beta, L, C, a)
        logd = 2 * np.log(np.sinh(t)) - beta
        d = np.exp(logd)
        root = np.exp(logd / 2)
        # sqrt(d+b) is evaluated separately to preserve the dynamic range.
        logJ = (
            np.log(2)
            + 0.5 * logd
            + np.log(np.hypot(root, np.exp(-beta / 2)))
            + 0.5 * np.log1p(d)
            - np.log(C + L * d)
        )
        dist = 1 + d + (k.real - k.imag) * (k.real + k.imag)
        p = dist / (2 * k.real * k.imag)
        cost = 2 * a * np.exp(logJ) / dist
        return p, cost, L, logd, k

    def at_affinity(self, p, a):
        """Invert the angle at fixed half-affinity for p in [1,8]."""
        p, a = np.broadcast_arrays(
            np.atleast_1d(p).astype(float), np.atleast_1d(a).astype(float)
        )
        if np.any(a <= pi / p):
            raise ValueError("Use the explicit closed-gap formula at equality.")
        lower = np.full_like(a, 1.0e-9)
        upper = a + 2 * pi * p + 12
        if np.any(self.parameters(upper, a)[0] < p):
            raise ValueError("The numerical bracket is too short")
        for _ in range(48):
            mid = (lower + upper) / 2
            less = self.parameters(mid, a)[0] < p
            lower = np.where(less, mid, lower)
            upper = np.where(less, upper, mid)
        beta = (lower + upper) / 2
        ratio, cost, L, d, k = self.parameters(beta, a)
        if np.max(abs(ratio / p - 1)) > 3e-8:
            raise ArithmeticError("Angle mismatch. Increase quadrature order.")
        return beta, cost, L, d, k

    def estimate(self, p_values):
        """A logarithmic scan, followed by local refinement of the best cell."""
        p = np.asarray(p_values, dtype=float)
        if (
            p.ndim != 1
            or not len(p)
            or np.any(p < 1.01)
            or np.any(p > 8)
            or not np.all(np.isfinite(p))
        ):
            raise ValueError("Supply ratios p in [1.01,8] for this diagnostic.")
        left = np.log(pi / p) + 0.00005
        r = np.log(np.maximum(12, 14 * p * p))
        for n in [39, 13, 11, 9, 7, 7, 7, 7, 7, 7, 7, 7]:
            y = np.linspace(left, r, n)
            # Within a block, each row corresponds to a different affinity.
            cost = self.at_affinity(np.tile(p, n), np.exp(y.ravel()))[1].reshape(
                y.shape
            )
            best = np.argmin(cost, axis=0)
            column = np.arange(len(p))
            left = y[np.maximum(0, best - 1), column]
            r = y[np.minimum(n - 1, best + 1), column]
        a = np.exp(y[best, column])
        beta, cost, L, d, k = self.at_affinity(p, a)
        return [
            Result(
                float(pp),
                float(aa),
                float(bb),
                float(cc),
                float(ll),
                float(dd),
                complex(kk),
            )
            for pp, aa, bb, cc, ll, dd, kk in zip(
                p, a, beta, cost, L, d, k, strict=True
            )
        ]


def print_table(ps):
    print("Numerical search on the Lamé family. A=2a, beta=-log(b).")
    print(
        "      p            A         beta           cost    cost x p^2    /asymptote"
    )
    for t in Quadrature().estimate(ps):
        x = pi * t.p
        print(
            f"{t.p:7g}  {2 * t.a:11.5f}  {t.beta:11.5f}  {t.cost:13.6g}    {t.cost * t.p**2:10.6g}    {t.cost / (x * x * np.exp(-x)):10.6f}"
        )


if __name__ == "__main__":
    import sys

    args = list(map(float, sys.argv[1:]))
    print_table(args or [1.1, 1.25, 1.5, 2, 3, 4, 6, 8])
