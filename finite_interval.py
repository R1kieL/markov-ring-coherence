"""Independent rational replay of Appendix B.

All intervals are integer pairs in units of 10**-18.  Compared with
finite_check.py the series use monotonicity and endpoint evaluations,
the normalized targets are factored differently, and the split weights
are 11, 1, 4.  No floating-point arithmetic or third-party packages.
"""

from functools import lru_cache
from math import factorial

S = 10**18


def constant(n):
    return n * S, n * S


def add(*args):
    return sum(a for a, b in args), sum(b for a, b in args)


def neg(a):
    return -a[1], -a[0]


def prod(*args):
    x, y = args[0]
    for u, v in args[1:]:
        if x >= 0 and u >= 0:
            x, y = x * u // S, -(-y * v // S)
        else:
            a, b, c, d = x * u, x * v, y * u, y * v
            x, y = min(a, b, c, d) // S, -(-max(a, b, c, d) // S)
    return x, y


def ratio(a, b):
    lower, h = a
    r, s = b
    if not 0 < r <= s:
        raise ArithmeticError(b)
    p, q = lower * S, h * S
    return min(p // s, p // r), max(-(-q // r), -(-q // s))


def sq(a):
    x, y = a
    return (0 if x <= 0 <= y else min(x * x, y * y) // S), -(-max(x * x, y * y) // S)


@lru_cache(None)
def E1(j, x):
    # E_j is increasing. On [-2,0), its derivative has alternating
    # terms with successive absolute ratios at most 4/(5*6). On
    # [0,25] it has positive derivative. In the initial nested-series
    # tail the absolute ratios are at most 25/(46*45), so 2% suffices.
    if not (j in (2, 3, 4) and -2 * S <= x <= 25 * S):
        raise ArithmeticError((j, x))
    u, v = 49 * S // 50, 51 * S // 50
    for n in range(21, 0, -1):
        r = 2 * n + j
        den = S * r * (r - 1)
        u, v = S + min(u * x, v * x) // den, S - (-max(u * x, v * x) // den)
    return u // factorial(j), -(-v // factorial(j))


def E(j, X):
    return E1(j, X[0])[0], E1(j, X[1])[1]


@lru_cache(None)
def X_only(X):
    B = E(3, neg(X))
    C = E(2, neg(X))
    a = add(constant(1), neg(prod(B, X)))
    c = add(constant(1), neg(prod(C, X)))
    return B, C, a, c, E(4, neg(X)), prod(constant(81), E(4, prod(constant(-9), X)))


def endpoint(w):
    d = S * S + w * w
    return w * S * S // d, -(-w * S * S // d)


def check(X, m, w):
    B, C, a, c, j1, j3 = X_only(X)
    W = sq(w)
    Y = prod(W, X)
    s = prod(W, E(3, Y))
    e = add(constant(1), prod(X, s))
    v = prod(sq(W), E(4, Y))
    L1 = ratio(prod(constant(2), add(v, neg(j1))), add(constant(1), W))
    L3 = ratio(prod(constant(2), add(v, neg(j3))), add(constant(9), W))
    D1 = add(constant(1), prod(X, L1))
    D3 = add(constant(1), prod(X, L3))
    if min(D1[0], D3[0], a[0]) <= 0:
        return False
    h0 = add(
        L1,
        L3,
        prod(X, L1, L3),
        prod(B, add(constant(1), a, sq(a))),
        prod(constant(-3), D1, D3, (S // 4, S // 4)),
    )
    H = ratio(h0, prod(a, a, a))
    # Expand e - 1 first in a*c^2*e/D1 - 1. Here s = (e-1)/x.
    T = ratio(
        add(s, neg(prod(B, e)), neg(prod(a, e, C, add(constant(1), c))), neg(L1)), D1
    )
    # w/(1+w^2) increases to w=1 and then decreases on this range.
    if w[0] < -7 * S // 10:
        raise ArithmeticError(w)
    p, q = endpoint(w[0]), endpoint(w[1])
    ww = prod(
        constant(8), (min(p[0], q[0]), S // 2 if w[0] <= S <= w[1] else max(p[1], q[1]))
    )
    G = add(constant(3), ratio(w, m), neg(ww))
    A = add(
        prod(W, E(2, Y)),
        neg(prod(constant(2), C)),
        prod(ratio(w, m), s),
        neg(prod(ww, T)),
        neg(prod(G, H)),
    )
    if w[0] >= 0:
        d = add(constant(3), ratio(prod(X, sq(m)), constant(5)))
    else:
        if w[1] > 0:
            raise ArithmeticError(w)
        d = constant(3)
    L = add(A, ratio(prod(w, m, e), d))
    if L[0] <= 0:
        return False
    if G[0] >= 0:
        return True
    b = ratio(sq(add(m, neg(w))), constant(6))
    u = prod(X, b)
    term = add(constant(1), neg(ratio(u, constant(2))), ratio(sq(u), constant(6)))
    L2 = add(L, prod(G, add(constant(1), prod(X, H)), b, term))
    return L2[0] > 0


def certify(X, M):
    stack = [
        (((0, X * S // 1000), (S, M * S // 100), w), 0)
        for w in [(-7 * S // 10, 0), (0, (2 * M + 70) * S // 100)]
    ]
    n = mx = skip = 0
    while stack:
        box, i = stack.pop()
        n += 1
        mx = max(mx, i)
        X, m, w = box
        if w[0] > 2 * m[1] + 7 * S // 10:
            skip += 1
            continue
        if check(*box):
            continue
        if i >= 62:
            raise ArithmeticError((box, i, n))
        j = max(range(3), key=lambda a: (box[a][1] - box[a][0]) * (11, 1, 4)[a])
        lo, hi = box[j]
        mi = (lo + hi) // 2
        for s in ((lo, mi), (mi, hi)):
            stack.append((box[:j] + (s,) + box[j + 1 :], i + 1))
    print(f"m <= {M}/100, {n} cells at depth {mx}, {skip} outside.")
    return n, mx


if __name__ == "__main__":
    if certify(160, 500) != (2010, 16) or certify(124, 655) != (11472, 29):
        raise ArithmeticError("cell count or depth")
    print("PASS: independent finite-kernel enclosure")
