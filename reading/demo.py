"""A rational check of the eleven-state example in finite.pdf.

Run from the project root with python -I -S -B reading/demo.py.
All feasibility and budget comparisons use exact fractions. The final
rate reconstruction uses ordinary arithmetic for illustration.
"""

from fractions import Fraction as Q
from math import atanh, cos, factorial, log, pi, sin, tan


def require(ok):
    if not ok:
        raise ArithmeticError("The requested enclosure failed.")


def atan_bounds(n):
    """Twelve and thirteen terms of the alternating series at 1/n."""
    x = Q(1, n)
    low = sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(12))
    return low, low + x**25 / 25


def pi_bounds():
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    lo, hi = Q("3.14159265358979"), Q("3.14159265358980")
    require(lo < 16 * a - 4 * d < 16 * b - 4 * c < hi)
    return lo, hi


def trig(x, parity):
    """Outward bounds at 18 decimals, using monotone Taylor terms on [0,1]."""
    require(0 <= x <= 1 and parity in (0, 1))
    z = sum(
        (-1) ** j * x ** (2 * j + parity) / factorial(2 * j + parity) for j in range(10)
    )
    hi = z + x ** (20 + parity) / factorial(20 + parity)
    scale = 10**18
    return Q(z * scale // 1, scale), Q(-(-hi * scale // 1), scale)


def angles(n):
    lo, hi = (a / n for a in pi_bounds())
    s, S = trig(lo, 1)[0], trig(hi, 1)[1]
    c, C = trig(hi, 0)[0], trig(lo, 0)[1]
    return 2 * s / C, 2 * S / c, s * c, S * C


def cost(n):
    # sigma_min = 2 atanh(2 tan k) / (sin k cos k), k = pi/N.
    a, b, lo, hi = angles(n)
    require(0 < a < b < 1)
    terms = 40

    def partial(t):
        return sum(t ** (2 * j + 1) / (2 * j + 1) for j in range(terms))

    tail = b ** (2 * terms + 1) / ((2 * terms + 1) * (1 - b**2))
    return 2 * partial(a) / hi, 2 * (partial(b) + tail) / lo


def main():
    print("Leading pair -1 +/- 2i. Entropy budget 5 per unit time.")
    require(angles(6)[0] > 1 > angles(7)[1])
    print("The strict angle test alone requires at least 7 states.")
    for n in (10, 11):
        lo, hi = cost(n)
        a, b = lo * 10**7 // 1, -(-hi * 10**7 // 1)
        require(a < b and (a > 5 * 10**7 if n == 10 else b < 5 * 10**7))
        print(f"N = {n}    {a / 1e7:.7f} < minimum < {b / 1e7:.7f}")
    print(
        "The sharp cost decreases with N. The first ring within budget has 11 states."
    )

    # Independently recover the lead from the homogeneous Fourier spectrum.
    n = 11
    k = pi / n
    total, difference = 1 / (2 * sin(k) ** 2), 2 / sin(2 * k)
    u, w = (total + difference) / 2, (total - difference) / 2
    J, A = difference / n, n * log(u / w)
    roots = [
        complex((u + w) * (1 - cos(2 * k * j)), (u - w) * sin(2 * k * j))
        for j in range(1, n)
    ]
    lead = sorted(roots, key=lambda z: z.real)[:2]
    require(w > 0 and lead[0].imag * lead[1].imag < 0)
    require(all(abs(complex(z.real, abs(z.imag)) - (1 + 2j)) < 1e-12 for z in lead))
    require(abs(A * J - 4 * atanh(2 * tan(k)) / sin(2 * k)) < 1e-12)
    print(f"Uniform rates u = {u:.7f}, w = {w:.7f}. Current J = {J:.7f}.")
    print(f"Affinity A = {A:.7f}. Entropy production J A = {J * A:.7f}.")
    print("See finite.pdf, Theorem 1 and the state-count example on page 16.")


if __name__ == "__main__":
    main()
